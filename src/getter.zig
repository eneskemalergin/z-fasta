//! Extracts sequence for `z-fasta get` and for `IndexedReader.fetchInto`.
//! Requests are one-based inclusive; an end past the record is clamped, and a suffix that does not
//! parse as a range stays part of the name, as `:START` and `:-END` do when a record has that name.
//! Lookups are first-wins. A caller passes only `Options` combinations the CLI accepts.
//! A list in a file is checked to its end before the first write, a list from a pipe in batches.
//! Byte spans come from the uniform line formula or a side-table search, and requests within 4 KiB
//! on disk share one read. A record found by its name's hash is used, or blamed for an error, only
//! once its header line has proved the name. `fetchSymbols` needs an input buffer that does not
//! alias `dst`; `extractRegion` leaves the flush to its caller. Complements sample each record's
//! first 256 bases, gaps and stops left out. Output is wrapped at 60 and flushed every 64 KiB.

const std = @import("std");
const fasta = @import("fasta.zig");
const bed_parser = @import("bed_parser.zig");
const index_format = @import("index_format.zig");
const diagnostics = @import("diagnostics");

pub const Region = struct {
    name: []const u8,
    start: u64,
    end: ?u64,
    is_full: bool,
};

pub const Orientation = struct {
    reverse: bool = false,
    complement: bool = false,

    pub fn compose(self: Orientation, other: Orientation) Orientation {
        return .{
            .reverse = self.reverse != other.reverse,
            .complement = self.complement != other.complement,
        };
    }

    pub fn isIdentity(self: Orientation) bool {
        return !self.reverse and !self.complement;
    }

    pub fn reverseComplement() Orientation {
        return .{ .reverse = true, .complement = true };
    }

    pub fn reverseOnly() Orientation {
        return .{ .reverse = true, .complement = false };
    }

    pub fn complementOnly() Orientation {
        return .{ .reverse = false, .complement = true };
    }
};

pub const Options = struct {
    source: RequestSource,
    honor_strand: bool = false,
    measure_elapsed: bool = false,
    orientation: Orientation = .{},
    annotate_transform: bool = false,
};

pub const RequestSource = union(enum) {
    positional: []const []const u8,
    names: []const u8,
    bed: []const u8,
};

pub const Result = struct { region_count: usize, total_bases: u64, elapsed_ns: u64 };

pub fn parseRegion(input: []const u8) Region {
    if (std.mem.findScalarLast(u8, input, ':')) |cp| {
        const suffix = input[cp + 1 ..];

        if (parseRangeSuffix(suffix)) |range| {
            return Region{
                .name = input[0..cp],
                .start = range.start,
                .end = range.end,
                .is_full = false,
            };
        }
    }

    return Region{
        .name = input,
        .start = 1,
        .end = null,
        .is_full = true,
    };
}

pub const ResolvedRegion = struct {
    name: []const u8,
    start: u64,
    display_end: u64,
    is_full: bool,
    seq_offset: u64,
    num_bases: u64,
    line_bases: u32,
    line_bytes: u32,
    side_table: []const LineRun,
    record_index: usize,
    record_len: u64,
    orientation: Orientation,
    annotate_transform: bool,
    claim: ?*NameClaim = null,
};

pub fn resolveRegion(idx: *const LoadedIndex, region_str: []const u8, failure: *diagnostics.Failure) diagnostics.Error!ResolvedRegion {
    failure.reset(.get);
    failure.sources.set(.request_snapshot, .{ .label = .{ .borrowed = region_str }, .kind = .memory });
    var context = Diagnostics{ .failure = failure, .lookup_scope = .retained_matches, .index_source = if (idx.source == .zfi) .zfi else .fai, .at = .{ .source = .request_snapshot, .request = 1 } };
    const result = try resolveRegionText(idx, region_str, &context);
    failure.succeed();
    return result;
}

pub fn extractRegion(idx: *const LoadedIndex, region_str: []const u8, writer: anytype, failure: *diagnostics.Failure) diagnostics.Error!void {
    failure.reset(.get);
    failure.sources.set(.output, .{ .label = .{ .borrowed = "caller writer" }, .kind = .stream });
    failure.sources.set(.request_snapshot, .{ .label = .{ .borrowed = region_str }, .kind = .memory });
    var context = Diagnostics{ .failure = failure, .output_source = .output, .lookup_scope = .retained_matches, .index_source = if (idx.source == .zfi) .zfi else .fai, .at = .{ .source = .request_snapshot, .request = 1 } };
    const diag = &context;
    const resolved = try resolveRegionText(idx, region_str, diag);
    var buffers: GetBuffers = undefined;
    try emitRegion(resolved, fastaSource(idx), &buffers, writer, diag);
    failure.succeed();
}

pub fn fetchSymbols(idx: *const LoadedIndex, ordinal: usize, start: u64, end: u64, dst: []u8, input_buffer: []u8, failure: *diagnostics.Failure) diagnostics.Error![]u8 {
    failure.reset(.get);
    failure.sources.set(.output, .{ .label = .{ .borrowed = "caller buffer" }, .kind = .memory });
    const index_source: diagnostics.SourceId = if (idx.source == .zfi) .zfi else .fai;
    var context = Diagnostics{ .failure = failure, .output_source = .output, .index_source = index_source, .at = .{ .source = index_source } };
    const diag = &context;
    if (ordinal >= idx.records.len()) return diag.fail(.{ .@"request.ordinal_out_of_range" = .{ .ordinal = ordinal, .record_count = idx.records.len() } }, .resolve, index_source, null, null);
    const rec = try idx.checkedRecord(ordinal, failure);
    if (end < start) return diag.fail(.{ .@"request.end_before_start" = .{ .start = start, .end = end } }, .resolve, index_source, null, null);
    if (end > rec.seq_len) return diag.fail(.{ .@"request.end_after_sequence" = .{ .end = end, .sequence_length = rec.seq_len } }, .resolve, index_source, null, null);
    const count = end - start;
    if (count > dst.len) return diag.fail(.{ .@"request.output_buffer_too_small" = .{ .required_bytes = count, .available_bytes = dst.len } }, .resolve, .output, null, null);
    const symbols = dst[0..@intCast(count)];
    if (count == 0) {
        failure.succeed();
        return symbols;
    }

    if (rec.isUniformWidth() and (rec.line_bases == 0 or rec.line_bytes < rec.line_bases)) return diag.consistency(.traversal_position);
    const resolved = ResolvedRegion{
        .name = "",
        .start = start + 1,
        .display_end = end,
        .is_full = false,
        .seq_offset = rec.seq_offset,
        .num_bases = count,
        .line_bases = rec.line_bases,
        .line_bytes = rec.line_bytes,
        .side_table = rec.side_table,
        .record_index = ordinal,
        .record_len = rec.seq_len,
        .orientation = .{},
        .annotate_transform = false,
    };
    var source = fastaSource(idx);
    const span = try regionSpan(resolved, source, diag);
    if (idx.fastaBytesAt(span.start)) |bytes| source.at_hand = .{ .start = span.start, .bytes = bytes };
    var output = RegionOutput{ .bytes = symbols, .diag = diag, .wrap = false };
    var unused: std.Io.Writer = .failing;
    try copyRegion(resolved, span, source, input_buffer, &.{}, &output, &unused, diag);
    if (output.stray) return diag.mismatch(resolved, span, fasta.countBases(symbols));
    failure.succeed();
    return symbols;
}

pub fn runGet(backing_allocator: std.mem.Allocator, io: std.Io, fasta_path: []const u8, options: Options, failure: *diagnostics.Failure) diagnostics.Error!Result {
    failure.reset(.get);
    failure.sources.set(.stdout, .{ .label = .{ .borrowed = "stdout" }, .kind = .stream });
    var context = Diagnostics{ .failure = failure };
    const buffers = backing_allocator.create(GetBuffers) catch return context.oom(.reader_buffer);
    defer backing_allocator.destroy(buffers);
    const start_ns = if (options.measure_elapsed) monotonicNs(io) else 0;
    switch (options.source) {
        .positional => {
            context.at.source = .request_snapshot;
            failure.sources.set(.request_snapshot, .{ .label = .{ .borrowed = "positional requests" }, .kind = .memory });
        },
        .names, .bed => |path| {
            const stdin = std.mem.eql(u8, path, "-");
            context.at.source = if (stdin) .stdin else if (options.source == .bed) .bed else .names;
            failure.sources.set(context.at.source.?, .{ .label = .{ .borrowed = if (stdin) "stdin" else path }, .kind = if (stdin) .stream else .path });
        },
    }
    const totals = switch (options.source) {
        .positional => |regions| try runPositionalGet(backing_allocator, io, fasta_path, options, regions, &context, buffers),
        .names => |path| try runFileGet(backing_allocator, io, fasta_path, path, .{ .names = options.orientation }, options, &context, buffers),
        .bed => |path| try runFileGet(backing_allocator, io, fasta_path, path, .{ .bed = .{ .honor_strand = options.honor_strand, .global_orientation = options.orientation } }, options, &context, buffers),
    };
    failure.succeed();
    return .{ .region_count = totals.region_count, .total_bases = totals.total_bases, .elapsed_ns = if (options.measure_elapsed) monotonicNs(io) - start_ns else 0 };
}

const LoadedIndex = index_format.LoadedIndex;
const LineRun = index_format.LineRun;
const NameClaim = index_format.NameClaim;

const Diagnostics = struct {
    failure: *diagnostics.Failure,
    at: diagnostics.Reference = .{},
    index_source: diagnostics.SourceId = .zfi,
    lookup_scope: diagnostics.LookupScope = .complete_catalog,
    request_reader: ?*std.Io.File.Reader = null,
    output_source: diagnostics.SourceId = .stdout,

    fn output(self: *@This()) *diagnostics.OutputState {
        return if (self.output_source == .stdout) &self.failure.outputs.stdout else &self.failure.outputs.file;
    }

    fn fail(self: *@This(), details: diagnostics.Details, stage: diagnostics.Stage, source: diagnostics.SourceId, offset: ?u64, cause: ?anyerror) diagnostics.Error {
        @branchHint(.cold);
        var at = if (self.at.source == source) self.at else diagnostics.Reference{ .source = source, .request = self.at.request };
        if (offset) |value| at.location.offset = value;
        return self.failure.fail(.{
            .details = details,
            .stage = stage,
            .at = at,
            .related = if (self.at.source != null and self.at.source != source) self.at else null,
            .cause = if (cause) |err| .{ .zig = err } else null,
        });
    }

    fn oom(self: *@This(), role: diagnostics.AllocationRole) diagnostics.Error {
        @branchHint(.cold);
        return self.fail(.{ .@"resource.out_of_memory" = .{ .allocation_role = role } }, .allocate, self.at.source orelse .fasta, null, error.OutOfMemory);
    }

    fn missing(self: *@This(), name: []const u8) diagnostics.Error {
        @branchHint(.cold);
        if (self.at.source == .request_snapshot and isRegionWithCommas(name)) return self.fail(.{ .@"request.commas_in_region" = .{ .region = self.failure.retain(name, 32) } }, .resolve, .request_snapshot, null, null);
        return self.fail(.{ .@"request.sequence_not_found" = .{
            .lookup_scope = self.lookup_scope,
            .index_source = self.index_source,
            .identifier = self.failure.retain(name, 32),
        } }, .resolve, self.at.source orelse .request_snapshot, null, null);
    }

    fn consistency(self: *@This(), check: diagnostics.Check) diagnostics.Error {
        @branchHint(.cold);
        return self.fail(.{ .@"internal.consistency_failed" = .{ .component = .getter, .check = check } }, .resolve, self.index_source, null, null);
    }

    fn read(self: *@This(), offset: u64, wanted: u64, received: ?u64, cause: ?anyerror) diagnostics.Error {
        @branchHint(.cold);
        return self.fail(diagnostics.readFailure(wanted, received), .read, .fasta, offset, cause);
    }

    fn span(self: *@This(), end: u128, size: u64) diagnostics.Error {
        @branchHint(.cold);
        return self.fail(.{ .@"index.sequence_span_out_of_bounds" = .{
            .required_end = end,
            .source_bytes = size,
        } }, .resolve, self.index_source, null, null);
    }

    fn capacity(self: *@This(), role: diagnostics.CapacityRole, required: u128) diagnostics.Error {
        @branchHint(.cold);
        return self.fail(.{ .@"resource.capacity_limit_exceeded" = .{
            .capacity_role = role,
            .limit = std.math.maxInt(usize),
            .required = .{ .exact = required },
        } }, .allocate, self.at.source orelse .fasta, null, null);
    }

    fn add(self: *@This(), counter: diagnostics.Counter, current: u64, increment: u64) diagnostics.Error!u64 {
        return std.math.add(u64, current, increment) catch return self.countOverflow(counter, current, increment);
    }

    fn countOverflow(self: *@This(), counter: diagnostics.Counter, current: u64, increment: u64) diagnostics.Error {
        @branchHint(.cold);
        return self.fail(.{ .@"resource.count_overflow" = .{
            .counter = counter,
            .max_value = std.math.maxInt(u64),
            .current = current,
            .increment = increment,
        } }, if (counter == .source_bytes or counter == .physical_lines) .read else .resolve, self.at.source orelse .fasta, null, null);
    }

    fn requestLineTooLong(self: *@This()) diagnostics.Error {
        @branchHint(.cold);
        return self.fail(.{ .@"resource.line_buffer_exceeded" = .{
            .buffer_bytes = REQUEST_LINE_READER_BUFFER_BYTES,
            .observed_bytes = .{ .at_least = REQUEST_LINE_READER_BUFFER_BYTES },
        } }, .read, self.at.source orelse .names, null, null);
    }

    fn mismatch(self: *@This(), resolved: ResolvedRegion, span_value: DiskSpan, observed: u64) diagnostics.Error {
        @branchHint(.cold);
        return self.fail(.{ .@"pair.region_length_mismatch" = .{
            .requested_symbols = resolved.num_bases,
            .observed_symbols = observed,
            .interval = .{ .start = resolved.start, .end = resolved.start + resolved.num_bases - 1 },
            .examined_span = .{ .start = span_value.start, .end = span_value.end },
        } }, .read, .fasta, span_value.start, null);
    }
};

const MAX_REQUEST_NAME_BYTES = std.math.maxInt(u16);
const REQUEST_LINE_READER_BUFFER_BYTES = MAX_REQUEST_NAME_BYTES + 4096;
const ACTIVE_NAME_BYTES = 4 * 1024 * 1024;
const MAX_ACTIVE_NAME_BYTES = ACTIVE_NAME_BYTES + MAX_REQUEST_NAME_BYTES;
const PIPED_SHARE_OF_FAI = 16;
const NAMES_REQUEST_BATCH_SIZE = 65536;
const BED_REQUEST_BATCH_SIZE = 7168;
const BED_NAME_BYTES = 640 * 1024;
const REGION_WINDOW = 1024;
const TYPE_SAMPLE_BASES: u64 = 256;

const ParsedRequest = struct {
    region: Region,
    orientation: Orientation,

    fn lineNumber(_: ParsedRequest) ?u64 {
        return null;
    }

    fn parsed(self: ParsedRequest, _: []const u8) ParsedRequest {
        return self;
    }
};

const OwnedRequest = struct {
    line: u64,
    name_offset: u32,
    name_len: u16,
    start: u64,
    end: u64,
    orientation: Orientation,

    fn lineNumber(self: OwnedRequest) ?u64 {
        return self.line;
    }

    fn parsed(self: OwnedRequest, names: []const u8) ParsedRequest {
        const name_offset: usize = self.name_offset;
        const name_end = name_offset + self.name_len;
        return .{
            .region = .{
                .name = names[name_offset..name_end],
                .start = self.start,
                .end = if (self.end == 0) null else self.end,
                .is_full = self.end == 0,
            },
            .orientation = self.orientation,
        };
    }
};

const RequestWorkspace = struct {
    names: std.ArrayList(u8) = .empty,
    requests: std.ArrayList(OwnedRequest) = .empty,
    scratch: std.heap.ArenaAllocator,

    fn init(allocator: std.mem.Allocator) RequestWorkspace {
        return .{ .scratch = std.heap.ArenaAllocator.init(allocator) };
    }

    fn deinit(self: *RequestWorkspace, allocator: std.mem.Allocator) void {
        self.names.deinit(allocator);
        self.requests.deinit(allocator);
        self.scratch.deinit();
    }

    fn clearRetainingCapacity(self: *RequestWorkspace) void {
        self.names.clearRetainingCapacity();
        self.requests.clearRetainingCapacity();
        _ = self.scratch.reset(.retain_capacity);
    }
};

const BatchStats = struct {
    region_count: usize = 0,
    total_bases: u64 = 0,
};

const ParsedRange = struct {
    start: u64,
    end: ?u64,
};

fn parseRangeSuffix(suffix: []const u8) ?ParsedRange {
    const dash_pos = std.mem.findScalar(u8, suffix, '-') orelse return null;

    const start_str = suffix[0..dash_pos];
    const end_str = suffix[dash_pos + 1 ..];

    const start = switch (bed_parser.parseCoordinate(start_str)) {
        .value => |value| value,
        .invalid, .out_of_range => return null,
    };

    if (end_str.len == 0) return .{ .start = start, .end = null };

    const end = switch (bed_parser.parseCoordinate(end_str)) {
        .value => |value| value,
        .invalid, .out_of_range => return null,
    };
    return .{ .start = start, .end = end };
}

fn parseOpenRegion(input: []const u8) ?Region {
    const colon = std.mem.findScalarLast(u8, input, ':') orelse return null;
    const suffix = input[colon + 1 ..];
    const has_end = suffix.len != 0 and suffix[0] == '-';
    const bound = switch (bed_parser.parseCoordinate(suffix[@intFromBool(has_end)..])) {
        .value => |value| value,
        .invalid, .out_of_range => return null,
    };
    return .{ .name = input[0..colon], .start = if (has_end) 1 else bound, .end = if (has_end) bound else null, .is_full = false };
}

fn isRegionWithCommas(input: []const u8) bool {
    const colon = std.mem.findScalarLast(u8, input, ':') orelse return false;
    var plain: [64]u8 = undefined;
    var length: usize = 0;
    for (input[colon..]) |byte| {
        if (byte == ',') continue;
        if (length == plain.len) return false;
        plain[length] = byte;
        length += 1;
    }
    if (length == input.len - colon) return false;
    return !parseRegion(plain[0..length]).is_full or parseOpenRegion(plain[0..length]) != null;
}

fn readRegion(idx: *const LoadedIndex, input: []const u8, failure: *diagnostics.Failure) diagnostics.Error!Region {
    const literal = parseRegion(input);
    const open = parseOpenRegion(input) orelse return literal;
    if (try idx.findName(input, failure) != null or try idx.findName(open.name, failure) == null) return literal;
    return open;
}

fn resolveRegionText(idx: *const LoadedIndex, region_str: []const u8, diag: *Diagnostics) diagnostics.Error!ResolvedRegion {
    var requests = [_]ParsedRequest{.{ .region = try readRegion(idx, region_str, diag.failure), .orientation = .{} }};
    _ = try takeAsNames(idx, &requests, &.{region_str}, diag.failure);
    const region = requests[0].region;
    const rec_idx = try idx.findName(region.name, diag.failure) orelse return diag.missing(region.name);
    return resolveParsedRequest(requests[0], rec_idx, try idx.checkedRecord(rec_idx, diag.failure), false, diag);
}

fn takeAsNames(idx: *const LoadedIndex, requests: []ParsedRequest, inputs: []const []const u8, failure: *diagnostics.Failure) diagnostics.Error!bool {
    var changed = false;
    for (requests, inputs) |*request, input| {
        if (request.region.is_full or try idx.findName(request.region.name, failure) != null or try idx.findName(input, failure) == null) continue;
        request.region = .{ .name = input, .start = 1, .end = null, .is_full = true };
        changed = true;
    }
    return changed;
}

fn resolveParsedRequest(
    request: ParsedRequest,
    rec_idx: usize,
    rec: index_format.IndexRecord,
    annotate_transform: bool,
    diag: *Diagnostics,
) diagnostics.Error!ResolvedRegion {
    const region = request.region;

    var start = region.start;
    var end = region.end orelse rec.seq_len;
    const display_end = end;

    if (region.is_full) {
        start = 1;
        end = rec.seq_len;
    }

    if (start < 1) {
        return diag.fail(.{ .@"request.start_before_one" = .{ .start = start, .coordinate_system = .one_based_inclusive } }, .resolve, diag.at.source orelse .request_snapshot, null, null);
    }
    if (start > rec.seq_len) {
        return diag.fail(.{ .@"request.start_after_sequence" = .{ .start = start, .sequence_length = rec.seq_len } }, .resolve, diag.at.source orelse .request_snapshot, null, null);
    }
    if (end < start) {
        return diag.fail(.{ .@"request.end_before_start" = .{ .start = start, .end = end } }, .resolve, diag.at.source orelse .request_snapshot, null, null);
    }

    if (end > rec.seq_len) {
        end = rec.seq_len;
    }

    const num_bases = end - start + 1;

    if (rec.isUniformWidth() and (rec.line_bases == 0 or rec.line_bytes < rec.line_bases)) return diag.consistency(.traversal_position);

    return ResolvedRegion{
        .name = region.name,
        .start = start,
        .display_end = display_end,
        .is_full = region.is_full,
        .seq_offset = rec.seq_offset,
        .num_bases = num_bases,
        .line_bases = rec.line_bases,
        .line_bytes = rec.line_bytes,
        .side_table = rec.side_table,
        .record_index = rec_idx,
        .record_len = rec.seq_len,
        .orientation = request.orientation,
        .annotate_transform = annotate_transform,
    };
}

fn detectRegionType(source: FastaSource, resolved: ResolvedRegion, diag: *Diagnostics) diagnostics.Error!fasta.SequenceType {
    const span = try diskSpanForRegion(resolved, diag);
    if (span.end > source.size) return diag.span(span.end, source.size);
    if (span.start >= span.end) return diag.consistency(.traversal_position);

    var sample = SampleCounts{ .skip = span.leading_bases, .wanted = resolved.num_bases };
    var local: [4096]u8 = undefined;
    const input = &local;
    var offset = span.start;
    while (offset < span.end and sample.total < resolved.num_bases) {
        const wanted: usize = @intCast(@min(@as(u64, input.len), span.end - offset));
        const got = std.Io.File.readPositionalAll(source.file, source.io, input[0..wanted], offset) catch |err| return diag.read(offset, wanted, null, err);
        if (got != wanted) return diag.read(offset, wanted, got, null);
        sample.add(input[0..got]);
        offset += got;
    }
    if (sample.total != resolved.num_bases) return diag.mismatch(resolved, span, sample.total);
    return fasta.typeFromCounts(sample.nucleotides, sample.classified);
}

fn detectBufferedType(resolved: ResolvedRegion, bytes: []const u8, bytes_start: u64, diag: *Diagnostics) diagnostics.Error!fasta.SequenceType {
    const span = try diskSpanForRegion(resolved, diag);
    if (span.start < bytes_start or span.end - bytes_start > bytes.len) return diag.consistency(.traversal_position);
    var sample = SampleCounts{ .skip = span.leading_bases, .wanted = resolved.num_bases };
    sample.add(bytes[@intCast(span.start - bytes_start)..@intCast(span.end - bytes_start)]);
    if (sample.total != resolved.num_bases) return diag.mismatch(resolved, span, sample.total);
    return fasta.typeFromCounts(sample.nucleotides, sample.classified);
}

const SampleCounts = struct {
    nucleotides: u64 = 0,
    classified: u64 = 0,
    total: u64 = 0,
    skip: u64,
    wanted: u64,

    fn add(self: *SampleCounts, bytes: []const u8) void {
        for (bytes) |byte| {
            if (self.total == self.wanted) return;
            if (!fasta.isBase(byte)) continue;
            if (self.skip != 0) {
                self.skip -= 1;
                continue;
            }
            self.total += 1;
            if (byte == '-' or byte == '*') continue;
            self.nucleotides += @intFromBool(fasta.isIupacNucleotide(byte));
            self.classified += 1;
        }
    }
};

const TypedRecord = struct { record: usize, kind: fasta.SequenceType, sample: diagnostics.Sample };

fn checkComplement(region: ResolvedRegion, typed: *?TypedRecord, buffered: ?struct { bytes: []const u8, start: u64 }, source: FastaSource, diag: *Diagnostics) diagnostics.Error!void {
    const known = if (typed.*) |record| record.record == region.record_index else false;
    if (!known) {
        var sample = region;
        sample.start = 1;
        sample.num_bases = @min(region.record_len, TYPE_SAMPLE_BASES);
        const inside = region.start == 1 and region.num_bases >= sample.num_bases;
        const kind = if (buffered != null and inside) try detectBufferedType(sample, buffered.?.bytes, buffered.?.start, diag) else try detectRegionType(source, sample, diag);
        typed.* = .{ .record = region.record_index, .kind = kind, .sample = .{ .symbols = @intCast(sample.num_bases), .rule = .nucleotide_above_90_percent, .interval = .{ .start = sample.start, .end = sample.start + sample.num_bases - 1 }, .request = diag.at.request } };
    }
    const record = typed.*.?;
    if (record.kind == .protein) return diag.fail(.{ .@"transform.complement_on_protein" = .{
        .transform = .{ .reverse = region.orientation.reverse, .complement = region.orientation.complement },
        .classification = .protein,
        .sample = record.sample,
        .identifier = diag.failure.retain(region.name, 32),
    } }, .transform, diag.at.source orelse .request_snapshot, null, null);
}

const FastaSource = struct {
    io: std.Io,
    file: std.Io.File,
    size: u64,
    at_hand: struct { start: u64 = 0, bytes: []const u8 = &.{} } = .{},

    fn read(self: FastaSource, buffer: []u8, offset: u64, diag: *Diagnostics) diagnostics.Error![]const u8 {
        if (offset >= self.at_hand.start) {
            const skipped = offset - self.at_hand.start;
            if (skipped <= self.at_hand.bytes.len and buffer.len <= self.at_hand.bytes.len - skipped) return self.at_hand.bytes[@intCast(skipped)..][0..buffer.len];
        }
        const got = std.Io.File.readPositionalAll(self.file, self.io, buffer, offset) catch |err| return diag.read(offset, buffer.len, null, err);
        if (got != buffer.len) return diag.read(offset, buffer.len, got, null);
        return buffer;
    }
};

fn fastaSource(idx: *const LoadedIndex) FastaSource {
    return .{ .io = idx.io, .file = idx.fasta_file, .size = idx.fasta_size };
}

const FASTA_INPUT_BUFFER_BYTES: usize = 256 * 1024;
const REGION_OUTPUT_BUFFER_BYTES: usize = 64 * 1024;
const REVERSED_BUFFER_BYTES: usize = 64 * 1024;
const STDOUT_BUFFER_BYTES: usize = 64 * 1024;

const GetBuffers = struct {
    input: [FASTA_INPUT_BUFFER_BYTES]u8,
    output: [REGION_OUTPUT_BUFFER_BYTES]u8,
    reversed: [REVERSED_BUFFER_BYTES]u8,
    stdout: [STDOUT_BUFFER_BYTES]u8,
    request: [REQUEST_LINE_READER_BUFFER_BYTES]u8,
};

const DiskSpan = struct {
    start: u64,
    end: u64,
    leading_bases: u64,
    trailing_bases: u64,
};

const COALESCE_GAP_BYTES = 4096;

fn spansNear(first_start: u64, first_end: u64, second_start: u64, second_end: u64) bool {
    return first_start <= second_end + COALESCE_GAP_BYTES and second_start <= first_end + COALESCE_GAP_BYTES;
}

const Line = struct { base_start: u64, offset: u64, bases: u64, bytes: u64 };

fn lineOfBase(runs: []const LineRun, base_index: u64) Line {
    var lo: usize = 0;
    var hi = runs.len;
    while (lo < hi) {
        const mid = lo + (hi - lo) / 2;
        if (runs[mid].base_start <= base_index) {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    const run = runs[lo -| 1];
    const lines_before = (base_index - run.base_start) / run.line_bases;
    return .{
        .base_start = run.base_start + lines_before * run.line_bases,
        .offset = run.byte_offset + lines_before * run.line_bytes,
        .bases = run.line_bases,
        .bytes = run.line_bytes,
    };
}

fn uniformByteOffset(resolved: ResolvedRegion, base_index: u64, diag: *Diagnostics) diagnostics.Error!u64 {
    const line_number = base_index / resolved.line_bases;
    const column = base_index % resolved.line_bases;
    const line_delta = std.math.mul(u64, line_number, resolved.line_bytes) catch {
        return diag.consistency(.traversal_position);
    };
    const line_start = std.math.add(u64, resolved.seq_offset, line_delta) catch {
        return diag.consistency(.traversal_position);
    };
    return std.math.add(u64, line_start, column) catch {
        return diag.consistency(.traversal_position);
    };
}

fn diskSpanForRegion(resolved: ResolvedRegion, diag: *Diagnostics) diagnostics.Error!DiskSpan {
    const first_base = resolved.start - 1;
    const last_base = first_base + resolved.num_bases - 1;

    if (resolved.side_table.len == 0) {
        const start = try uniformByteOffset(resolved, first_base, diag);
        const last = try uniformByteOffset(resolved, last_base, diag);
        return .{
            .start = start,
            .end = std.math.add(u64, last, 1) catch return diag.consistency(.traversal_position),
            .leading_bases = 0,
            .trailing_bases = 0,
        };
    }

    const first_line = lineOfBase(resolved.side_table, first_base);
    const last_line = lineOfBase(resolved.side_table, last_base);
    return .{
        .start = first_line.offset,
        .end = last_line.offset + last_line.bytes,
        .leading_bases = first_base - first_line.base_start,
        .trailing_bases = last_line.base_start + last_line.bases - 1 - last_base,
    };
}

const OUTPUT_LINE_BASES = 60;

const RegionOutput = struct {
    line_pos: usize = 0,
    len: usize = 0,
    bases_written: u64 = 0,
    bytes: []u8,
    diag: *Diagnostics,
    wrap: bool = true,
    stray: bool = false,

    fn flush(self: *RegionOutput, writer: anytype) diagnostics.Error!void {
        if (self.len == 0) return;
        writer.writeAll(self.bytes[0..self.len]) catch |err| return self.diag.fail(.{ .@"io.write_failed" = {} }, .write, self.diag.output_source, null, err);
        self.len = 0;
    }

    fn appendForward(self: *RegionOutput, src: []const u8, do_complement: bool, writer: anytype) diagnostics.Error!void {
        var start: usize = 0;
        while (start < src.len) {
            const chunk = if (self.wrap) @min(src.len - start, OUTPUT_LINE_BASES - self.line_pos) else src.len - start;
            if (self.bytes.len - self.len < chunk + @intFromBool(self.wrap)) try self.flush(writer);
            const dst = self.bytes[self.len .. self.len + chunk];
            if (do_complement) {
                fasta.complementInto(dst, src[start .. start + chunk]);
            } else if (chunk <= 64) {
                copyShort(dst, src[start .. start + chunk]);
            } else {
                @memcpy(dst, src[start .. start + chunk]);
            }
            self.len += chunk;
            self.bases_written += chunk;
            self.line_pos += chunk;
            start += chunk;
            if (self.wrap and self.line_pos == OUTPUT_LINE_BASES) {
                self.bytes[self.len] = '\n';
                self.len += 1;
                self.line_pos = 0;
            }
        }
    }

    fn passLines(self: *RegionOutput, block: []const u8, lines: usize, writer: anytype) diagnostics.Error!void {
        std.debug.assert(self.wrap and self.line_pos == 0);
        try self.flush(writer);
        writer.writeAll(block) catch |err| return self.diag.fail(.{ .@"io.write_failed" = {} }, .write, self.diag.output_source, null, err);
        self.bases_written += lines * OUTPUT_LINE_BASES;
    }

    fn finish(self: *RegionOutput, writer: anytype) diagnostics.Error!void {
        if (self.line_pos != 0) {
            if (self.len == self.bytes.len) try self.flush(writer);
            self.bytes[self.len] = '\n';
            self.len += 1;
        }
        try self.flush(writer);
    }
};

fn copyShort(dst: []u8, src: []const u8) void {
    std.debug.assert(dst.len == src.len and src.len <= 64);
    const n = src.len;
    if (n >= 32) {
        const head: @Vector(32, u8) = src[0..32].*;
        const tail: @Vector(32, u8) = src[n - 32 ..][0..32].*;
        dst[0..32].* = head;
        dst[n - 32 ..][0..32].* = tail;
    } else if (n >= 16) {
        const head: @Vector(16, u8) = src[0..16].*;
        const tail: @Vector(16, u8) = src[n - 16 ..][0..16].*;
        dst[0..16].* = head;
        dst[n - 16 ..][0..16].* = tail;
    } else if (n >= 8) {
        const head = std.mem.readInt(u64, src[0..8], .little);
        const tail = std.mem.readInt(u64, src[n - 8 ..][0..8], .little);
        std.mem.writeInt(u64, dst[0..8], head, .little);
        std.mem.writeInt(u64, dst[n - 8 ..][0..8], tail, .little);
    } else {
        for (dst, src) |*d, b| d.* = b;
    }
}

fn forwardUniform(resolved: ResolvedRegion, bytes: []const u8, start_pos: usize, start_column: u64, output: *RegionOutput, writer: anytype) diagnostics.Error!usize {
    var pos = start_pos;
    var column = start_column;
    const line_bases: usize = resolved.line_bases;
    const terminator: usize = resolved.line_bytes - resolved.line_bases;
    const same_lines = output.wrap and !resolved.orientation.complement and line_bases == OUTPUT_LINE_BASES and terminator == 1;
    var pass = same_lines;
    while (output.bases_written < resolved.num_bases and pos < bytes.len) {
        if (same_lines and column != 0 and output.line_pos == 0) {
            const rest = OUTPUT_LINE_BASES - column;
            while (resolved.num_bases - output.bases_written >= OUTPUT_LINE_BASES and bytes.len - pos >= 2 * 64) {
                if (output.bytes.len - output.len < 2 * 64) try output.flush(writer);
                const dst = output.bytes[output.len..];
                dst[0..64].* = bytes[pos..][0..64].*;
                dst[rest..][0..64].* = bytes[pos + rest + 1 ..][0..64].*;
                dst[OUTPUT_LINE_BASES] = '\n';
                output.len += OUTPUT_LINE_BASES + 1;
                output.bases_written += OUTPUT_LINE_BASES;
                pos += OUTPUT_LINE_BASES + 1;
            }
        }
        if (pass and column == 0 and output.line_pos == 0) {
            const lines: usize = @intCast(@min((bytes.len - pos) / (line_bases + 1), (resolved.num_bases - output.bases_written) / line_bases));
            const block = bytes[pos..][0 .. lines * (line_bases + 1)];
            if (lines != 0) {
                if (newlinesEvery(block, line_bases + 1)) {
                    try output.passLines(block, lines, writer);
                    pos += block.len;
                    continue;
                }
                pass = false;
            }
        }
        var take: usize = @intCast(@min(line_bases - column, resolved.num_bases - output.bases_written, bytes.len - pos));
        if (same_lines) take = @min(take, OUTPUT_LINE_BASES - output.line_pos);
        if (!output.wrap and fasta.countBasesInLineSlice(bytes, pos, pos + take) != take) output.stray = true;
        try output.appendForward(bytes[pos..][0..take], resolved.orientation.complement, writer);
        pos += take;
        column += take;
        if (column == line_bases) {
            column = 0;
            pos += terminator;
        }
    }
    return pos;
}

fn newlinesEvery(block: []const u8, stride: usize) bool {
    var at = stride - 1;
    while (at < block.len) : (at += stride) {
        if (block[at] != '\n') return false;
    }
    return true;
}

fn writeRegionHeader(resolved: ResolvedRegion, writer: anytype, diag: *Diagnostics) diagnostics.Error!void {
    diag.output().state = .streaming;
    diag.output().may_be_partial = true;
    const annotation = headerAnnotation(resolved.orientation, resolved.annotate_transform);
    if (resolved.is_full) {
        writer.print(">{s}{s}\n", .{ resolved.name, annotation }) catch |err| return diag.fail(.{ .@"io.write_failed" = {} }, .write, diag.output_source, null, err);
    } else {
        writer.print(">{s}:{d}-{d}{s}\n", .{ resolved.name, resolved.start, resolved.display_end, annotation }) catch |err| return diag.fail(.{ .@"io.write_failed" = {} }, .write, diag.output_source, null, err);
    }
}

fn consumeForwardBytes(
    resolved: ResolvedRegion,
    bytes: []const u8,
    skip: *u64,
    output: *RegionOutput,
    writer: anytype,
) diagnostics.Error!void {
    var pos: usize = 0;
    while (pos < bytes.len and output.bases_written < resolved.num_bases) {
        const run_start = findBaseOrNot(bytes, pos, true);
        pos = findBaseOrNot(bytes, run_start, false);
        var run = bytes[run_start..pos];
        if (skip.* != 0) {
            const skipped: usize = @intCast(@min(skip.*, @as(u64, run.len)));
            skip.* -= @intCast(skipped);
            run = run[skipped..];
        }
        const remaining: usize = @intCast(resolved.num_bases - output.bases_written);
        run = run[0..@min(run.len, remaining)];
        try output.appendForward(run, resolved.orientation.complement, writer);
    }
}

fn findBaseOrNot(bytes: []const u8, start: usize, base: bool) usize {
    const Block = @Vector(32, u8);
    var pos = start;
    while (bytes.len - pos >= 32) : (pos += 32) {
        const block: Block = bytes[pos..][0..32].*;
        const bases: u32 = @bitCast(block > @as(Block, @splat(' ')));
        const hits = if (base) bases else ~bases;
        if (hits != 0) return pos + @ctz(hits);
    }
    while (pos < bytes.len and fasta.isBase(bytes[pos]) != base) pos += 1;
    return pos;
}

fn emitUniformFromSpan(
    resolved: ResolvedRegion,
    span_start: u64,
    bytes: []const u8,
    output: *RegionOutput,
    writer: anytype,
    diag: *Diagnostics,
) diagnostics.Error!void {
    const base_index = resolved.start - 1;
    const source_start = try uniformByteOffset(resolved, base_index, diag);
    if (source_start < span_start or source_start - span_start > bytes.len) return diag.consistency(.traversal_position);
    _ = try forwardUniform(resolved, bytes, @intCast(source_start - span_start), base_index % resolved.line_bases, output, writer);
    if (output.bases_written != resolved.num_bases) return diag.consistency(.traversal_position);
}

fn consumeUniformForwardChunk(
    resolved: ResolvedRegion,
    chunk_start: u64,
    bytes: []const u8,
    base_index: *u64,
    output: *RegionOutput,
    writer: anytype,
    diag: *Diagnostics,
) diagnostics.Error!void {
    if (output.bases_written >= resolved.num_bases) return;
    const chunk_end = std.math.add(u64, chunk_start, bytes.len) catch {
        return diag.consistency(.traversal_position);
    };
    const source_start = try uniformByteOffset(resolved, base_index.*, diag);
    if (source_start >= chunk_end) return;
    if (source_start < chunk_start) return diag.consistency(.traversal_position);
    _ = try forwardUniform(resolved, bytes, @intCast(source_start - chunk_start), base_index.* % resolved.line_bases, output, writer);
    base_index.* = resolved.start - 1 + output.bases_written;
}

fn consumeReversed(
    resolved: ResolvedRegion,
    bytes: []const u8,
    bytes_end: u64,
    scratch: []u8,
    base_index: *u64,
    skip: *u64,
    output: *RegionOutput,
    writer: anytype,
    diag: *Diagnostics,
) diagnostics.Error!void {
    if (output.bases_written >= resolved.num_bases) return;
    const reversed = scratch[0..bytes.len];
    fasta.reverseInto(reversed, bytes, resolved.orientation.complement);
    var forward = resolved;
    forward.orientation = .{};
    if (resolved.side_table.len != 0) return consumeForwardBytes(forward, reversed, skip, output, writer);
    const position = try uniformByteOffset(resolved, base_index.*, diag);
    if (position >= bytes_end) return diag.consistency(.traversal_position);
    if (bytes_end - position > bytes.len) return;
    _ = try forwardUniform(forward, reversed, @intCast(bytes_end - 1 - position), resolved.line_bases - 1 - base_index.* % resolved.line_bases, output, writer);
    base_index.* = resolved.start - 1 + resolved.num_bases - 1 - @min(output.bases_written, resolved.num_bases - 1);
}

fn emitRegionFromSpan(
    resolved: ResolvedRegion,
    span: DiskSpan,
    span_start: u64,
    bytes: []const u8,
    buffers: *GetBuffers,
    writer: anytype,
    diag: *Diagnostics,
) diagnostics.Error!void {
    try writeRegionHeader(resolved, writer, diag);
    const relative_start = std.math.cast(usize, span.start - span_start) orelse {
        return diag.capacity(.disk_span, span.end - span_start);
    };
    const relative_end = std.math.cast(usize, span.end - span_start) orelse {
        return diag.capacity(.disk_span, span.end - span_start);
    };
    if (relative_end > bytes.len or relative_start > relative_end) {
        return diag.consistency(.traversal_position);
    }
    var output = RegionOutput{ .bytes = &buffers.output, .diag = diag };
    if (resolved.orientation.reverse) {
        var base_index = resolved.start - 1 + resolved.num_bases - 1;
        var skip = span.trailing_bases;
        var end = relative_end;
        while (end > relative_start) {
            const start = end - @min(end - relative_start, buffers.reversed.len);
            try consumeReversed(resolved, bytes[start..end], span_start + end, &buffers.reversed, &base_index, &skip, &output, writer, diag);
            end = start;
        }
    } else if (resolved.side_table.len == 0) {
        try emitUniformFromSpan(resolved, span_start, bytes, &output, writer, diag);
    } else {
        var skip = span.leading_bases;
        try consumeForwardBytes(resolved, bytes[relative_start..relative_end], &skip, &output, writer);
    }
    if (output.bases_written != resolved.num_bases) return diag.mismatch(resolved, span, output.bases_written);
    try output.finish(writer);
    diag.output().records = (diag.output().records orelse 0) + 1;
}

fn emitRegion(
    resolved: ResolvedRegion,
    source: FastaSource,
    buffers: *GetBuffers,
    writer: anytype,
    diag: *Diagnostics,
) diagnostics.Error!void {
    const span = try regionSpan(resolved, source, diag);
    try writeRegionHeader(resolved, writer, diag);
    var output = RegionOutput{ .bytes = &buffers.output, .diag = diag };
    try copyRegion(resolved, span, source, &buffers.input, &buffers.reversed, &output, writer, diag);
    try output.finish(writer);
    diag.output().records = (diag.output().records orelse 0) + 1;
}

fn regionSpan(resolved: ResolvedRegion, source: FastaSource, diag: *Diagnostics) diagnostics.Error!DiskSpan {
    const span = try diskSpanForRegion(resolved, diag);
    if (span.end > source.size) return diag.span(span.end, source.size);
    if (span.start >= span.end) return diag.consistency(.traversal_position);
    return span;
}

fn copyRegion(
    resolved: ResolvedRegion,
    span: DiskSpan,
    source: FastaSource,
    input_buffer: []u8,
    scratch: []u8,
    output: *RegionOutput,
    writer: anytype,
    diag: *Diagnostics,
) diagnostics.Error!void {
    std.debug.assert(input_buffer.len != 0);
    var skip = if (resolved.orientation.reverse) span.trailing_bases else span.leading_bases;
    var base_index = if (resolved.orientation.reverse)
        resolved.start - 1 + resolved.num_bases - 1
    else
        resolved.start - 1;

    if (!resolved.orientation.reverse) {
        var offset = span.start;
        while (offset < span.end and output.bases_written < resolved.num_bases) {
            const wanted: usize = @intCast(@min(@as(u64, input_buffer.len), span.end - offset));
            const bytes = try source.read(input_buffer[0..wanted], offset, diag);
            if (resolved.side_table.len == 0) {
                try consumeUniformForwardChunk(resolved, offset, bytes, &base_index, output, writer, diag);
            } else {
                try consumeForwardBytes(resolved, bytes, &skip, output, writer);
            }
            offset += wanted;
        }
    } else {
        var end = span.end;
        while (end > span.start and output.bases_written < resolved.num_bases) {
            const wanted: usize = @intCast(@min(@as(u64, @min(input_buffer.len, scratch.len)), end - span.start));
            const offset = end - wanted;
            const bytes = try source.read(input_buffer[0..wanted], offset, diag);
            try consumeReversed(resolved, bytes, end, scratch, &base_index, &skip, output, writer, diag);
            end = offset;
        }
    }

    if (output.bases_written != resolved.num_bases) return diag.mismatch(resolved, span, output.bases_written);
}

fn RequestBatch(comptime Entry: type) type {
    return struct {
        idx: *const LoadedIndex,
        entries: []const Entry,
        active_names: []const u8,
        annotate_transform: bool,
        request_source: ?diagnostics.SourceId,
        request_base: usize,
        owners: []u32,
        claims: []NameClaim,
        regions: []ResolvedRegion = &.{},
        resolved: usize = 0,
        diag: *Diagnostics,
        only_nucleotides: ?bool = null,

        const Self = @This();

        fn referTo(self: *Self, i: usize) void {
            self.diag.at = requestReference(self.request_source, self.entries[i].lineNumber(), self.request_base + i + 1);
        }

        pub fn nameAt(self: *const Self, i: usize) []const u8 {
            return self.entries[i].parsed(self.active_names).region.name;
        }

        fn shareClaims(self: *Self, allocator: std.mem.Allocator, buffer: []u8) void {
            for (self.owners, self.claims, 0..) |*owner, *claim, i| {
                owner.* = if (i != 0 and std.mem.eql(u8, self.nameAt(i), self.nameAt(i - 1))) self.owners[i - 1] else @intCast(i);
                claim.* = .{};
            }
            if (self.entries.len >= CLAIM_MIN_REQUESTS) self.idx.claimNames(allocator, self, self.owners, self.claims, buffer) catch {};
        }

        fn checkAll(self: *Self) diagnostics.Error!void {
            const preview_len = self.diag.failure.preview_len;
            var i: usize = 0;
            while (i < self.entries.len) {
                if (self.check(i)) |_| {
                    i += 1;
                    continue;
                } else |_| self.diag.failure.withdraw(preview_len);
                if (self.withdrawClaim(i)) {
                    i = self.owners[i];
                    continue;
                }
                for (0..i + 1) |j| {
                    _ = self.withdrawClaim(j);
                    try self.check(j);
                }
            }
            if (self.fitsWindow()) self.resolved = self.entries.len;
        }

        fn fitsWindow(self: *const Self) bool {
            return self.entries.len == self.regions.len;
        }

        fn check(self: *Self, i: usize) diagnostics.Error!void {
            if (self.fitsWindow()) {
                _ = try self.resolve(i);
                return;
            }
            const claim = try self.known(i);
            const record = try self.idx.claimedRecord(claim.*, self.diag.failure);
            const region = self.entries[i].parsed(self.active_names).region;
            if (region.start == 0 or region.start > record.seq_len or region.start > region.end orelse record.seq_len) _ = try self.resolve(i);
        }

        fn known(self: *Self, i: usize) diagnostics.Error!*NameClaim {
            const claim = &self.claims[self.owners[i]];
            if (claim.state == .by_hash or claim.state == .proven) return claim;
            self.referTo(i);
            if (claim.state == .unknown) {
                const found = try self.idx.findName(self.nameAt(i), self.diag.failure);
                claim.* = if (found) |ordinal| .{ .state = .proven, .ordinal = @intCast(ordinal) } else .{ .state = .missing };
            }
            return if (claim.state == .missing) self.diag.missing(self.nameAt(i)) else claim;
        }

        fn withdrawClaim(self: *Self, i: usize) bool {
            const claim = &self.claims[self.owners[i]];
            if (claim.state != .by_hash) return false;
            claim.* = .{};
            return true;
        }

        fn resolve(self: *Self, i: usize) diagnostics.Error!*ResolvedRegion {
            const claim = try self.known(i);
            self.referTo(i);
            const record = try self.idx.claimedRecord(claim.*, self.diag.failure);
            const region = &self.regions[i % self.regions.len];
            region.* = try resolveParsedRequest(self.entries[i].parsed(self.active_names), claim.ordinal, record, self.annotate_transform, self.diag);
            region.claim = claim;
            return region;
        }

        fn ahead(self: *Self, i: usize) diagnostics.Error!*ResolvedRegion {
            if (i < self.resolved) return &self.regions[i % self.regions.len];
            self.resolved = i + 1;
            const preview_len = self.diag.failure.preview_len;
            return self.resolve(i) catch |err| {
                if (!self.withdrawClaim(i)) return err;
                self.diag.failure.withdraw(preview_len);
                return self.resolve(i);
            };
        }

        fn prove(self: *Self, i: usize, nearby: []const u8, nearby_start: u64) diagnostics.Error!*ResolvedRegion {
            const region = &self.regions[i % self.regions.len];
            const claim = region.claim.?;
            if (claim.state == .by_hash) try self.idx.settleClaim(claim, region.name, nearby, nearby_start, self.diag.failure);
            return if (claim.state == .proven and claim.ordinal == region.record_index) region else self.resolve(i);
        }

        fn mustCheckComplement(self: *Self, region: ResolvedRegion) diagnostics.Error!bool {
            if (!region.orientation.complement) return false;
            if (self.only_nucleotides == null) {
                var letters: fasta.Letters = undefined;
                self.only_nucleotides = try self.idx.readLetters(&letters, self.diag.failure) and letters.onlyNucleotides();
            }
            return !self.only_nucleotides.?;
        }

        fn emitAll(self: *Self, source: FastaSource, writer: anytype, total_base: u64, buffers: *GetBuffers) diagnostics.Error!u64 {
            const diag = self.diag;
            const count = self.entries.len;
            const shared = &buffers.input;
            var total_bases = total_base;
            var typed: ?TypedRecord = null;
            var i: usize = 0;

            while (i < count) {
                const first = try self.ahead(i);
                self.referTo(i);
                const first_span = try diskSpanForRegion(first.*, diag);
                var shared_start = startWithHeader(first.*, first_span.start);
                var shared_end = first_span.end;
                var shared_first_base = first.start - 1;
                var shared_last_base = shared_first_base + first.num_bases - 1;
                var group_end = i + 1;

                while (group_end < count and group_end - i < self.regions.len) : (group_end += 1) {
                    const region = try self.ahead(group_end);
                    self.referTo(group_end);
                    const next = try diskSpanForRegion(region.*, diag);
                    const next_first_base = region.start - 1;
                    const next_last_base = next_first_base + region.num_bases - 1;
                    const merged_start = @min(shared_start, startWithHeader(region.*, next.start));
                    const merged_end = @max(shared_end, next.end);
                    const separated_after = next_first_base > shared_last_base and next_first_base - shared_last_base > 1;
                    const separated_before = shared_first_base > next_last_base and shared_first_base - next_last_base > 1;
                    const logical_neighbor = region.record_index == first.record_index and
                        !separated_after and !separated_before;
                    const disk_neighbor = spansNear(shared_start, shared_end, next.start, next.end);
                    if ((!logical_neighbor and !disk_neighbor) or merged_end - merged_start > shared.len) break;
                    shared_start = merged_start;
                    shared_end = merged_end;
                    shared_first_base = @min(shared_first_base, next_first_base);
                    shared_last_base = @max(shared_last_base, next_last_base);
                }

                self.referTo(i);
                if (shared_end - shared_start <= shared.len) {
                    if (shared_end > source.size) return diag.span(shared_end, source.size);
                    const bytes = try source.read(shared[0..@intCast(shared_end - shared_start)], shared_start, diag);
                    while (i < group_end) : (i += 1) {
                        self.referTo(i);
                        const region = (try self.prove(i, bytes, shared_start)).*;
                        const span = try diskSpanForRegion(region, diag);
                        if (span.start < shared_start or span.end > shared_end) break;
                        const next_total = try diag.add(.total_symbols, total_bases, region.num_bases);
                        if (try self.mustCheckComplement(region)) try checkComplement(region, &typed, .{ .bytes = bytes, .start = shared_start }, source, diag);
                        try emitRegionFromSpan(region, span, shared_start, bytes, buffers, writer, diag);
                        total_bases = next_total;
                    }
                    continue;
                }

                const region = (try self.prove(i, &.{}, 0)).*;
                const next_total = try diag.add(.total_symbols, total_bases, region.num_bases);
                if (try self.mustCheckComplement(region)) try checkComplement(region, &typed, null, source, diag);
                try emitRegion(region, source, buffers, writer, diag);
                total_bases = next_total;
                i += 1;
            }

            return total_bases - total_base;
        }
    };
}

fn startWithHeader(region: ResolvedRegion, span_start: u64) u64 {
    const claim = region.claim.?;
    if (claim.state != .by_hash) return span_start;
    const header_offset = claim.facts().?.header_offset;
    return if (header_offset < span_start and span_start - header_offset <= COALESCE_GAP_BYTES) header_offset else span_start;
}

fn headerAnnotation(orientation: Orientation, annotate_transform: bool) []const u8 {
    if (!annotate_transform or orientation.isIdentity()) return "";
    if (orientation.reverse and orientation.complement) return " (reverse complement)";
    if (orientation.reverse) return " (reverse)";
    if (orientation.complement) return " (complement)";
    return "";
}

fn monotonicNs(io: std.Io) u64 {
    const now = std.Io.Clock.Timestamp.now(io, .awake);
    return @intCast(now.raw.toNanoseconds());
}

const OwnedName = struct {
    offset: u32,
    len: u16,
};

fn ownRequestName(allocator: std.mem.Allocator, workspace: *RequestWorkspace, name: []const u8, diag: *Diagnostics) diagnostics.Error!OwnedName {
    if (workspace.requests.getLastOrNull()) |last| {
        const offset: usize = last.name_offset;
        if (std.mem.eql(u8, workspace.names.items[offset .. offset + last.name_len], name)) return .{ .offset = last.name_offset, .len = last.name_len };
    }
    const offset = workspace.names.items.len;
    const required_capacity = offset + name.len;
    if (required_capacity > workspace.names.capacity) {
        const doubled = @max(workspace.names.capacity, 4096) * 2;
        const new_capacity = @min(MAX_ACTIVE_NAME_BYTES, @max(required_capacity, doubled));
        workspace.names.ensureTotalCapacityPrecise(allocator, new_capacity) catch return diag.oom(.request_names);
    }
    workspace.names.appendSliceAssumeCapacity(name);
    return .{ .offset = @intCast(offset), .len = @intCast(name.len) };
}

fn appendOwnedRequest(allocator: std.mem.Allocator, workspace: *RequestWorkspace, name: []const u8, start: u64, end: u64, orientation: Orientation, diag: *Diagnostics) diagnostics.Error!void {
    const owned_name = try ownRequestName(allocator, workspace, name, diag);
    workspace.requests.append(allocator, .{
        .line = diag.at.location.line.?,
        .name_offset = owned_name.offset,
        .name_len = owned_name.len,
        .start = start,
        .end = end,
        .orientation = orientation,
    }) catch return diag.oom(.requests);
}

fn appendBedLineRequest(allocator: std.mem.Allocator, workspace: *RequestWorkspace, line: []const u8, line_number: usize, honor_strand: bool, global_orientation: Orientation, diag: *Diagnostics) diagnostics.Error!void {
    diag.at.location.line = line_number;
    const parsed = try bed_parser.parseBedLine(line, honor_strand, &diag.at, diag.failure);
    switch (parsed) {
        .skip => {},
        .region => |region| {
            if (region.chrom.len > MAX_REQUEST_NAME_BYTES) return diag.fail(.{ .@"request.identifier_too_long" = .{
                .identifier_bytes = region.chrom.len,
                .limit_bytes = MAX_REQUEST_NAME_BYTES,
            } }, .parse, diag.at.source orelse .bed, null, null);
            try appendOwnedRequest(allocator, workspace, region.chrom, region.start_1based, region.end_1based, (if (honor_strand and region.strand == .reverse) Orientation.reverseComplement() else Orientation{}).compose(global_orientation), diag);
        },
    }
}

fn appendNamesLine(allocator: std.mem.Allocator, workspace: *RequestWorkspace, line: []const u8, line_number: usize, orientation: Orientation, diag: *Diagnostics) diagnostics.Error!void {
    diag.at.location.line = line_number;
    const name = bed_parser.requestText(line) orelse return;
    if (name.len > MAX_REQUEST_NAME_BYTES) return diag.fail(.{ .@"request.identifier_too_long" = .{
        .identifier_bytes = name.len,
        .limit_bytes = MAX_REQUEST_NAME_BYTES,
    } }, .parse, diag.at.source orelse .names, null, null);
    try appendOwnedRequest(allocator, workspace, name, 1, 0, orientation, diag);
}

fn appendCliRequests(allocator: std.mem.Allocator, requests: *std.ArrayList(ParsedRequest), region_strs: []const []const u8, orientation: Orientation, diag: *Diagnostics) diagnostics.Error!void {
    for (region_strs, 0..) |region_str, i| {
        diag.at.request = try diag.add(.requests, i, 1);
        requests.append(allocator, .{ .region = parseRegion(region_str), .orientation = orientation }) catch return diag.oom(.requests);
    }
}

fn requestReference(source: ?diagnostics.SourceId, line: ?u64, ordinal: u64) diagnostics.Reference {
    return .{ .source = source, .location = .{ .line = line }, .request = ordinal };
}

const CLAIM_MIN_REQUESTS = 32;

const BatchWork = enum { check, emit, check_and_emit };
const ListState = enum { checked_in_batches, unchecked, checked };

fn processParsedRequests(
    allocator: std.mem.Allocator,
    idx: *LoadedIndex,
    request_entries: anytype,
    active_names: []const u8,
    annotate_transform: bool,
    writer: anytype,
    source: FastaSource,
    diag: *Diagnostics,
    request_base: usize,
    total_base: u64,
    buffers: *GetBuffers,
    work: BatchWork,
) diagnostics.Error!BatchStats {
    if (request_entries.len == 0) return .{};
    _ = try diag.add(.requests, request_base, request_entries.len);
    const owners = allocator.alloc(u32, request_entries.len) catch return diag.oom(.resolved_requests);
    defer allocator.free(owners);
    const claims = allocator.alloc(NameClaim, request_entries.len) catch return diag.oom(.resolved_requests);
    defer allocator.free(claims);
    var batch = RequestBatch(std.meta.Elem(@TypeOf(request_entries))){
        .idx = idx,
        .entries = request_entries,
        .active_names = active_names,
        .annotate_transform = annotate_transform,
        .request_source = diag.at.source,
        .request_base = request_base,
        .owners = owners,
        .claims = claims,
        .diag = diag,
    };
    batch.shareClaims(allocator, &buffers.input);
    batch.regions = allocator.alloc(ResolvedRegion, @min(request_entries.len, REGION_WINDOW)) catch return diag.oom(.resolved_requests);
    defer allocator.free(batch.regions);
    if (work != .emit) try batch.checkAll();
    if (work == .check) return .{ .region_count = request_entries.len };
    return .{ .region_count = request_entries.len, .total_bases = try batch.emitAll(source, writer, total_base, buffers) };
}

const StreamRequestSource = union(enum) {
    names: Orientation,
    bed: struct {
        honor_strand: bool,
        global_orientation: Orientation,
    },
};

fn readAhead(reader: *std.Io.Reader, source: StreamRequestSource, sink: anytype) error{OutOfMemory}!bool {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    while (true) {
        const available = reader.buffered();
        const line = if (std.mem.findScalar(u8, available, '\n')) |end| buffered: {
            reader.toss(end + 1);
            break :buffered available[0..end];
        } else (reader.takeDelimiter('\n') catch return false) orelse return true;
        const name, const start = switch (source) {
            .names => .{ bed_parser.requestText(line) orelse continue, 1 },
            .bed => |bed| switch (bed_parser.parseBedLine(line, bed.honor_strand, &.{}, &failure) catch return false) {
                .skip => continue,
                .region => |region| .{ region.chrom, region.start_1based },
            },
        };
        if (name.len > MAX_REQUEST_NAME_BYTES or !try sink.add(name, start)) return false;
    }
}

const NamedRequests = struct {
    allocator: std.mem.Allocator,
    names: index_format.NameSet = .{},
    furthest: std.ArrayList(u64) = .empty,
    latest: ?usize = null,
    has_starts: bool,

    fn deinit(self: *NamedRequests) void {
        self.names.deinit(self.allocator);
        self.furthest.deinit(self.allocator);
    }

    fn add(self: *NamedRequests, name: []const u8, start: u64) error{OutOfMemory}!bool {
        const is_latest = if (self.latest) |ordinal| std.mem.eql(u8, self.names.nameAt(ordinal), name) else false;
        const ordinal = if (is_latest) self.latest.? else try self.names.add(self.allocator, name);
        self.latest = ordinal;
        if (!self.has_starts) return true;
        if (ordinal == self.furthest.items.len) try self.furthest.append(self.allocator, start);
        self.furthest.items[ordinal] = @max(self.furthest.items[ordinal], start);
        return true;
    }

    fn fit(self: *const NamedRequests, idx: *const LoadedIndex) bool {
        if (idx.requested == null) return false;
        for (idx.records.owned, 0..) |record, i| {
            if (record.seq_len < if (self.has_starts) self.furthest.items[i] else 1) return false;
        }
        return true;
    }
};

const HashedRequests = struct {
    idx: *const LoadedIndex,
    hashes: []u64,
    starts: []u64,
    keys: []u64,
    scratch: []u64,
    buffer: []u8,
    count: usize = 0,

    fn add(self: *HashedRequests, name: []const u8, start: u64) error{OutOfMemory}!bool {
        const name_hash = index_format.NameTable.hash(name);
        if (self.count != 0 and self.hashes[self.count - 1] == name_hash) {
            self.starts[self.count - 1] = @max(self.starts[self.count - 1], start);
            return true;
        }
        if (self.count == self.hashes.len and !self.fit()) return false;
        self.hashes[self.count] = name_hash;
        self.starts[self.count] = start;
        self.count += 1;
        return true;
    }

    fn fit(self: *HashedRequests) bool {
        const n = self.count;
        self.count = 0;
        return self.idx.reaches(self.hashes[0..n], self.starts[0..n], self.keys[0..n], self.scratch[0..n], self.buffer);
    }
};

fn restFits(allocator: std.mem.Allocator, idx: *const LoadedIndex, file: std.Io.File, offset: u64, source: StreamRequestSource, limit: usize, buffers: *GetBuffers) error{OutOfMemory}!bool {
    var reader = file.reader(idx.io, &buffers.output);
    reader.seekTo(offset) catch return false;
    var requests = HashedRequests{
        .idx = idx,
        .hashes = try allocator.alloc(u64, limit),
        .starts = try allocator.alloc(u64, limit),
        .keys = try allocator.alloc(u64, limit),
        .scratch = try allocator.alloc(u64, limit),
        .buffer = &buffers.input,
    };
    return try readAhead(&reader.interface, source, &requests) and requests.fit();
}

const SeekableRequest = struct {
    file: std.Io.File,
    size: u64,
    mtime_ns: i128,
};

fn openSeekableRequest(io: std.Io, path: []const u8) ?SeekableRequest {
    if (std.mem.eql(u8, path, "-")) return null;
    const stat = std.Io.Dir.cwd().statFile(io, path, .{}) catch return null;
    if (stat.kind != .file) return null;
    const file = std.Io.Dir.cwd().openFile(io, path, .{}) catch return null;
    const opened_stat = file.stat(io) catch {
        file.close(io);
        return null;
    };
    if (opened_stat.kind != .file) {
        file.close(io);
        return null;
    }
    return .{ .file = file, .size = opened_stat.size, .mtime_ns = opened_stat.mtime.toNanoseconds() };
}

fn checkRequestSource(io: std.Io, opened: SeekableRequest, diag: *Diagnostics) diagnostics.Error!void {
    const stat = opened.file.stat(io) catch |err| return diag.fail(.{ .@"io.stat_failed" = {} }, .compare_source, diag.at.source orelse .names, null, err);
    const mtime = stat.mtime.toNanoseconds();
    if (stat.size != opened.size or mtime != opened.mtime_ns) return diag.fail(.{ .@"input.changed" = .{
        .changed_fields = .{ .size = stat.size != opened.size, .mtime = mtime != opened.mtime_ns },
        .before = .{ .bytes = opened.size, .mtime_ns = opened.mtime_ns },
        .after = .{ .bytes = stat.size, .mtime_ns = mtime },
    } }, .compare_source, diag.at.source orelse .names, null, null);
}

fn processRequestReader(
    allocator: std.mem.Allocator,
    idx: *LoadedIndex,
    reader: *std.Io.Reader,
    source: StreamRequestSource,
    name_reservation: usize,
    annotate_transform: bool,
    writer: anytype,
    fasta_source: FastaSource,
    diag: *Diagnostics,
    replay: ?SeekableRequest,
    buffers: *GetBuffers,
    state: ListState,
) diagnostics.Error!BatchStats {
    var list = state;
    var total = BatchStats{};
    var line_number: usize = 0;
    var line_offset: u64 = 0;
    var reached_end = false;
    var workspace = RequestWorkspace.init(allocator);
    defer workspace.deinit(allocator);
    const request_source = diag.at.source;
    const request_limit: usize, const name_limit: usize = switch (source) {
        .names => .{ NAMES_REQUEST_BATCH_SIZE, ACTIVE_NAME_BYTES },
        .bed => .{ BED_REQUEST_BATCH_SIZE, BED_NAME_BYTES },
    };
    workspace.requests.ensureTotalCapacityPrecise(allocator, request_limit) catch return diag.oom(.requests);
    if (name_reservation > 0) workspace.names.ensureTotalCapacityPrecise(allocator, name_reservation) catch return diag.oom(.request_names);
    while (true) {
        const requests_fit = total.region_count <= std.math.maxInt(usize) - request_limit;
        diag.at = .{ .source = request_source, .location = .{ .offset = line_offset, .line = try diag.add(.physical_lines, line_number, 1) } };
        if (replay) |opened| try checkRequestSource(idx.io, opened, diag);
        diag.at.location.column = 1;
        while (workspace.requests.items.len < request_limit and workspace.names.items.len < name_limit) {
            const next_line = try diag.add(.physical_lines, line_number, 1);
            diag.at.location.offset = line_offset;
            diag.at.location.line = next_line;
            const request: u64 = if (requests_fit) total.region_count + workspace.requests.items.len + 1 else try diag.add(.requests, total.region_count, workspace.requests.items.len + 1);
            diag.at.request = request;
            const bytes = reader.takeDelimiterInclusive('\n') catch |err| switch (err) {
                error.EndOfStream => remaining: {
                    const buffered = reader.buffered();
                    if (buffered.len == 0) {
                        reached_end = true;
                        break;
                    }
                    reader.toss(buffered.len);
                    break :remaining buffered;
                },
                error.ReadFailed => {
                    const cause: anyerror = if (diag.request_reader) |file_reader| file_reader.err orelse err else err;
                    const offset: ?u64 = if (diag.request_reader) |file_reader| file_reader.pos else null;
                    diag.at.location.column = null;
                    return diag.fail(.{ .@"io.read_failed" = .{} }, .read, request_source orelse .names, offset, cause);
                },
                error.StreamTooLong => return diag.requestLineTooLong(),
            };
            if (bytes.len > REQUEST_LINE_READER_BUFFER_BYTES) return diag.requestLineTooLong();
            const line = if (bytes.len > 0 and bytes[bytes.len - 1] == '\n') bytes[0 .. bytes.len - 1] else bytes;
            line_number = @intCast(next_line);
            switch (source) {
                .names => |orientation| try appendNamesLine(allocator, &workspace, line, line_number, orientation, diag),
                .bed => |bed| try appendBedLineRequest(allocator, &workspace, line, line_number, bed.honor_strand, bed.global_orientation, diag),
            }
            line_offset = try diag.add(.source_bytes, line_offset, bytes.len);
        }
        const is_first = total.region_count == 0;
        if (list == .unchecked and is_first) {
            if (reached_end or (replay != null and restFits(workspace.scratch.allocator(), idx, replay.?.file, line_offset, source, request_limit + request_limit / 2, buffers) catch false)) list = .checked;
            _ = workspace.scratch.reset(.free_all);
        }
        const work: BatchWork = switch (list) {
            .checked_in_batches => .check_and_emit,
            .unchecked => .check,
            .checked => if (is_first) .check_and_emit else .emit,
        };
        const batch = try processParsedRequests(workspace.scratch.allocator(), idx, workspace.requests.items, workspace.names.items, annotate_transform, writer, fasta_source, diag, total.region_count, total.total_bases, buffers, work);
        total.region_count = if (requests_fit) total.region_count + batch.region_count else @intCast(try diag.add(.requests, total.region_count, batch.region_count));
        total.total_bases += batch.total_bases;
        if (reached_end and list != .unchecked) break;
        workspace.clearRetainingCapacity();
        if (!reached_end) continue;
        list = .checked;
        reached_end = false;
        total = .{};
        line_number = 0;
        line_offset = 0;
        if (diag.request_reader) |file_reader| {
            file_reader.seekTo(0) catch |err| return diag.fail(.{ .@"io.read_failed" = .{} }, .read, request_source orelse .names, 0, err);
        } else reader.seek = 0;
    }
    return total;
}

fn processRequestPath(
    allocator: std.mem.Allocator,
    io: std.Io,
    idx: *LoadedIndex,
    path: []const u8,
    opened_file: ?SeekableRequest,
    prepared_reader: ?*std.Io.Reader,
    prepared_file_reader: ?*std.Io.File.Reader,
    source: StreamRequestSource,
    annotate_transform: bool,
    writer: anytype,
    fasta_source: FastaSource,
    diag: *Diagnostics,
    buffers: *GetBuffers,
    state: ListState,
) diagnostics.Error!BatchStats {
    if (opened_file == null) if (prepared_reader) |reader| {
        diag.request_reader = prepared_file_reader;
        return processRequestReader(allocator, idx, reader, source, 0, annotate_transform, writer, fasta_source, diag, null, buffers, if (prepared_file_reader == null) state else .checked_in_batches);
    };
    if (std.mem.eql(u8, path, "-")) {
        var reader = std.Io.File.stdin().reader(io, &buffers.request);
        diag.request_reader = &reader;
        return processRequestReader(allocator, idx, &reader.interface, source, 0, annotate_transform, writer, fasta_source, diag, null, buffers, .checked_in_batches);
    }
    const file = if (opened_file) |opened| opened.file else std.Io.Dir.cwd().openFile(io, path, .{}) catch |err| return diag.fail(diagnostics.openFailure(err), .open, diag.at.source orelse .names, null, err);
    defer if (opened_file == null) file.close(io);
    const name_reservation: usize = switch (source) {
        .names => blk: {
            if (opened_file) |opened| break :blk @intCast(@min(opened.size, MAX_ACTIVE_NAME_BYTES));
            const stat = file.stat(io) catch break :blk 0;
            break :blk @intCast(@min(stat.size, MAX_ACTIVE_NAME_BYTES));
        },
        .bed => 0,
    };
    var reader = file.reader(io, &buffers.request);
    diag.request_reader = if (prepared_reader != null) prepared_file_reader else &reader;
    return processRequestReader(allocator, idx, prepared_reader orelse &reader.interface, source, name_reservation, annotate_transform, writer, fasta_source, diag, if (prepared_reader != null and prepared_file_reader == null) null else opened_file, buffers, if (opened_file != null) state else .checked_in_batches);
}

fn runPositionalGet(backing_allocator: std.mem.Allocator, io: std.Io, fasta_path: []const u8, options: Options, regions: []const []const u8, diag: *Diagnostics, buffers: *GetBuffers) diagnostics.Error!BatchStats {
    var input_arena = std.heap.ArenaAllocator.init(backing_allocator);
    defer input_arena.deinit();
    const allocator = input_arena.allocator();
    var requests = std.ArrayList(ParsedRequest).empty;
    try appendCliRequests(allocator, &requests, regions, options.orientation, diag);
    var names = std.ArrayList([]const u8).initCapacity(allocator, 2 * regions.len) catch return diag.oom(.request_names);
    for (requests.items, regions) |request, input| {
        names.appendAssumeCapacity(request.region.name);
        if (parseOpenRegion(input)) |open| names.appendAssumeCapacity(open.name);
    }
    var idx = try index_format.loadIndex(backing_allocator, io, fasta_path, .automatic, .{ .requested = names.items }, diag.failure);
    defer idx.deinit();
    for (requests.items, regions) |*request, input| request.region = try readRegion(&idx, input, diag.failure);
    diag.index_source = if (idx.source == .zfi) .zfi else .fai;
    const unblamed = diag.failure.*;
    return emitGet(allocator, io, &idx, options, requests.items, null, null, null, diag, buffers, .checked_in_batches) catch |err| {
        if ((diag.failure.primary() orelse return err).code() != .@"request.sequence_not_found") return err;
        const blamed = diag.failure.*;
        diag.failure.* = unblamed;
        names.clearRetainingCapacity();
        for (requests.items, regions) |request, input| names.appendSliceAssumeCapacity(&.{ request.region.name, input });
        var again = try index_format.loadIndex(backing_allocator, io, fasta_path, .automatic, .{ .requested = names.items }, diag.failure);
        defer again.deinit();
        if (try takeAsNames(&again, requests.items, regions, diag.failure)) return emitGet(allocator, io, &again, options, requests.items, null, null, null, diag, buffers, .checked_in_batches);
        diag.failure.* = blamed;
        return err;
    };
}

fn runFileGet(backing_allocator: std.mem.Allocator, io: std.Io, fasta_path: []const u8, request_path: []const u8, source: StreamRequestSource, options: Options, diag: *Diagnostics, buffers: *GetBuffers) diagnostics.Error!BatchStats {
    const request_file = openSeekableRequest(io, request_path);
    defer if (request_file) |opened| opened.file.close(io);
    const request_buffer = &buffers.request;
    const has_zfi = index_format.sidecarBytes(io, fasta_path, ".zfi") != null;
    const fai_bytes = if (request_file == null and !has_zfi) index_format.sidecarBytes(io, fasta_path, ".fai") else null;
    const pipe_buffer: []u8 = if (fai_bytes) |bytes| backing_allocator.alloc(u8, @intCast(@max(request_buffer.len, bytes / PIPED_SHARE_OF_FAI))) catch &.{} else &.{};
    defer backing_allocator.free(pipe_buffer);
    const is_stdin = std.mem.eql(u8, request_path, "-");
    const pipe: ?std.Io.File = if (pipe_buffer.len == 0) null else if (is_stdin) .stdin() else std.Io.Dir.cwd().openFile(io, request_path, .{}) catch null;
    defer if (pipe) |file| if (!is_stdin) file.close(io);
    var request_reader: ?std.Io.File.Reader = if (request_file) |opened| opened.file.reader(io, request_buffer) else if (pipe) |file| file.reader(io, pipe_buffer) else null;
    const buffered_requests = if (request_file) |opened| buffered: {
        if (opened.size == 0 or opened.size > request_buffer.len) break :buffered null;
        const size: usize = @intCast(opened.size);
        const got = std.Io.File.readPositionalAll(opened.file, io, request_buffer[0..size], 0) catch break :buffered null;
        if (got != size) break :buffered null;
        break :buffered request_buffer[0..size];
    } else if (request_reader) |*reader| readToEnd(&reader.interface) else null;
    var small_reader = std.Io.Reader.fixed(buffered_requests orelse &.{});
    var gathered = NamedRequests{ .allocator = backing_allocator, .has_starts = source == .bed };
    defer gathered.deinit();
    var idx = load: {
        const load_mode: index_format.LoadMode = if (!has_zfi and (request_file != null or buffered_requests != null)) matched: {
            const reader = if (buffered_requests != null) &small_reader else &request_reader.?.interface;
            const complete = readAhead(reader, source, &gathered) catch return diag.oom(.request_collection);
            if (!complete) break :matched .lookup_full_map;
            if (buffered_requests == null) diag.lookup_scope = .retained_matches;
            break :matched .{ .gathered = &gathered.names };
        } else .lookup_full_map;
        break :load try index_format.loadIndex(backing_allocator, io, fasta_path, .automatic, load_mode, diag.failure);
    };
    defer idx.deinit();
    diag.index_source = if (idx.source == .zfi) .zfi else .fai;
    if (idx.source == .zfi) diag.lookup_scope = .complete_catalog;
    if (buffered_requests) |bytes| {
        small_reader = std.Io.Reader.fixed(bytes);
        request_reader = null;
    } else if (request_file) |opened| request_reader = opened.file.reader(io, request_buffer);
    return emitGet(backing_allocator, io, &idx, options, &.{}, request_file, if (buffered_requests != null) &small_reader else if (request_reader) |*reader| &reader.interface else null, if (request_reader) |*reader| reader else null, diag, buffers, if (gathered.fit(&idx)) .checked else .unchecked);
}

fn readToEnd(reader: *std.Io.Reader) ?[]const u8 {
    while (reader.bufferedLen() < reader.buffer.len) reader.fillMore() catch |err| return if (err == error.EndOfStream) reader.buffered() else null;
    return null;
}

fn emitGet(
    allocator: std.mem.Allocator,
    io: std.Io,
    idx: *LoadedIndex,
    options: Options,
    requests: []const ParsedRequest,
    request_file: ?SeekableRequest,
    prepared_reader: ?*std.Io.Reader,
    prepared_file_reader: ?*std.Io.File.Reader,
    diag: *Diagnostics,
    buffers: *GetBuffers,
    state: ListState,
) diagnostics.Error!BatchStats {
    const fasta_source = fastaSource(idx);
    var stdout_fw = std.Io.File.Writer.initStreaming(.stdout(), io, &buffers.stdout);
    const writer = &stdout_fw.interface;
    errdefer {
        writer.end = 0;
        if (diag.failure.primary()) |primary| {
            if (primary.at.source == .stdout) {
                if (stdout_fw.err) |err| diag.failure.primary_storage.cause = .{ .zig = err };
            }
        }
    }
    const totals = switch (options.source) {
        .positional => try processParsedRequests(allocator, idx, requests, &.{}, options.annotate_transform, writer, fasta_source, diag, 0, 0, buffers, .check_and_emit),
        .names => |path| try processRequestPath(allocator, io, idx, path, request_file, prepared_reader, prepared_file_reader, .{ .names = options.orientation }, options.annotate_transform, writer, fasta_source, diag, buffers, state),
        .bed => |path| try processRequestPath(allocator, io, idx, path, request_file, prepared_reader, prepared_file_reader, .{ .bed = .{ .honor_strand = options.honor_strand, .global_orientation = options.orientation } }, options.annotate_transform, writer, fasta_source, diag, buffers, state),
    };
    if (totals.region_count == 0) return diag.fail(.{ .@"request.no_regions" = .{ .request_source = switch (options.source) {
        .positional => .positional,
        .names => .names,
        .bed => .bed,
    } } }, .resolve, diag.at.source orelse .request_snapshot, null, null);
    diag.failure.work_complete = true;
    if (diagnostics.flushOutput(&stdout_fw, &diag.failure.outputs.stdout)) |cause| return diag.fail(.{ .@"io.flush_failed" = {} }, .flush, .stdout, null, cause);
    return totals;
}

fn loadTestIndex(test_io: std.Io, fasta_path: []const u8) diagnostics.Error!LoadedIndex {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    return index_format.loadIndex(std.testing.allocator, test_io, fasta_path, .automatic, .on_access, &failure);
}

fn readAheadForAllocationCheck(allocator: std.mem.Allocator) !void {
    var gathered = NamedRequests{ .allocator = allocator, .has_starts = false };
    defer gathered.deinit();
    var buffer: [8192]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try writer.writeAll("# skip\na\nb\na\ncolon:name\na\n");
    for (0..300) |i| try writer.print("name{d}\n", .{i});
    var reader = std.Io.Reader.fixed(writer.buffered());
    try std.testing.expect(try readAhead(&reader, .{ .names = .{} }, &gathered));
    try std.testing.expectEqual(@as(usize, 303), gathered.names.count());
    try std.testing.expectEqualStrings("name299", gathered.names.nameAt(302));
}

fn checkGetRequestAllocations(allocator: std.mem.Allocator) !void {
    var idx = try loadTestIndex(std.testing.io, "tests/data/simple.fasta");
    defer idx.deinit();
    var output = std.Io.Writer.Allocating.init(std.testing.allocator);
    defer output.deinit();
    var reader = std.Io.Reader.fixed("# skip\nseq1\t0\t2\nseq2\t0\t2\n");
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    var context = Diagnostics{ .failure = &failure, .at = .{ .source = .bed } };
    var storage: GetBuffers = undefined;
    const buffers = &storage;
    const result = processRequestReader(allocator, &idx, &reader, .{ .bed = .{ .honor_strand = false, .global_orientation = .{} } }, 0, false, &output.writer, fastaSource(&idx), &context, null, buffers, .unchecked) catch |err| {
        try std.testing.expectEqual(diagnostics.Code.@"resource.out_of_memory", failure.primary().?.code());
        try std.testing.expectEqual(error.OutOfMemory, failure.primary().?.cause.?.zig);
        return err;
    };
    try std.testing.expectEqual(@as(u64, 4), result.total_bases);
}

test "[unit] - [get regions]: range bounds are ASCII digits only" {
    const ranged = parseRegion("a:3-5");
    try std.testing.expectEqualStrings("a", ranged.name);
    try std.testing.expectEqual(@as(u64, 3), ranged.start);
    try std.testing.expectEqual(@as(?u64, 5), ranged.end);
    for ([_][]const u8{ "a:1_0-1_2", "a:+2-+4", "a:3-+5", "a: 3-5", "a:3-5 ", "a:-3", "a:99999999999999999999-1" }) |text| {
        const region = parseRegion(text);
        try std.testing.expectEqualStrings(text, region.name);
        try std.testing.expect(region.is_full);
    }
}

test "[failure] - [get requests]: releases partial collection" {
    try std.testing.checkAllAllocationFailures(std.testing.allocator, readAheadForAllocationCheck, .{});
}

test "[unit] - [get extraction]: shares a read across overlap and small gaps in either order" {
    try std.testing.expect(spansNear(10, 20, 20, 30));
    try std.testing.expect(spansNear(20, 30, 10, 20));
    try std.testing.expect(spansNear(10, 20, 15, 25));
    try std.testing.expect(spansNear(15, 25, 10, 20));
    try std.testing.expect(spansNear(10, 20, 20 + COALESCE_GAP_BYTES, 30 + COALESCE_GAP_BYTES));
    try std.testing.expect(spansNear(20 + COALESCE_GAP_BYTES, 30 + COALESCE_GAP_BYTES, 10, 20));
    try std.testing.expect(!spansNear(10, 20, 21 + COALESCE_GAP_BYTES, 30 + COALESCE_GAP_BYTES));
    try std.testing.expect(!spansNear(21 + COALESCE_GAP_BYTES, 30 + COALESCE_GAP_BYTES, 10, 20));
}

test "[property] - [get extraction]: uniform copy matches a byte-by-byte copy across layouts, chunks, and orientations" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(0x5eed);
    const random = prng.random();
    var file: std.ArrayList(u8) = .empty;
    defer file.deinit(allocator);
    var expected: std.ArrayList(u8) = .empty;
    defer expected.deinit(allocator);
    var output_storage: [REGION_OUTPUT_BUFFER_BYTES]u8 = undefined;
    var scratch: [4096]u8 = undefined;
    const layouts = [_][2]u32{ .{ 60, 61 }, .{ 60, 62 }, .{ 1, 2 }, .{ 7, 8 }, .{ 59, 60 }, .{ 61, 62 }, .{ 130, 131 } };
    for (layouts) |layout| for (0..12) |round| {
        const line_bases = layout[0];
        const line_bytes = layout[1];
        const seq_len = if (round == 0) 1000 else 1 + random.uintLessThan(u64, 2000);
        const seq_offset = random.uintLessThan(u64, 5);
        file.clearRetainingCapacity();
        try file.appendNTimes(allocator, '>', @intCast(seq_offset));
        for (0..@intCast(seq_len)) |k| {
            try file.append(allocator, "ACGTacgtN"[random.uintLessThan(usize, 9)]);
            if ((k + 1) % line_bases == 0 or k + 1 == seq_len) {
                try file.append(allocator, if (round == 0 and k / line_bases == 1) 'X' else if (line_bytes - line_bases == 2) '\r' else '\n');
                if (line_bytes - line_bases == 2) try file.append(allocator, '\n');
            }
        }
        const start = if (round == 0) 0 else if (round % 2 == 0) random.uintLessThan(u64, (seq_len + line_bases - 1) / line_bases) * line_bases else random.uintLessThan(u64, seq_len);
        const count = if (round == 0) seq_len else 1 + random.uintLessThan(u64, seq_len - start);
        const orientations = [_]Orientation{ .{}, .reverseComplement(), .reverseOnly(), .complementOnly() };
        for (orientations) |orientation| for ([_]bool{ true, false }) |wrap| {
            const resolved = ResolvedRegion{ .name = "r", .start = start + 1, .display_end = start + count, .is_full = false, .seq_offset = seq_offset, .num_bases = count, .line_bases = line_bases, .line_bytes = line_bytes, .side_table = &.{}, .record_index = 0, .record_len = start + count, .orientation = orientation, .annotate_transform = false };
            expected.clearRetainingCapacity();
            for (0..@intCast(count)) |i| {
                const k = if (orientation.reverse) start + count - 1 - i else start + i;
                const byte = file.items[@intCast(seq_offset + k / line_bases * line_bytes + k % line_bases)];
                try expected.append(allocator, if (orientation.complement) fasta.complement(byte) else byte);
                if (wrap and ((i + 1) % OUTPUT_LINE_BASES == 0 or i + 1 == count)) try expected.append(allocator, '\n');
            }
            for ([_]usize{ 1, 7, 61, 4096 }) |chunk| {
                var failure: diagnostics.Failure = undefined;
                failure.reset(.get);
                var context = Diagnostics{ .failure = &failure, .output_source = .output };
                var sink = std.Io.Writer.Allocating.init(allocator);
                defer sink.deinit();
                var output = RegionOutput{ .bytes = &output_storage, .diag = &context, .wrap = wrap };
                const span = try diskSpanForRegion(resolved, &context);
                if (orientation.reverse) {
                    var base_index = start + count - 1;
                    var skip: u64 = 0;
                    var end = span.end;
                    while (end > span.start) {
                        const offset = if (end - span.start > chunk) end - chunk else span.start;
                        try consumeReversed(resolved, file.items[@intCast(offset)..@intCast(end)], end, &scratch, &base_index, &skip, &output, &sink.writer, &context);
                        end = offset;
                    }
                } else {
                    var base_index = start;
                    var offset = span.start;
                    while (offset < span.end) : (offset += chunk) {
                        const end = @min(offset + chunk, span.end);
                        try consumeUniformForwardChunk(resolved, offset, file.items[@intCast(offset)..@intCast(end)], &base_index, &output, &sink.writer, &context);
                    }
                }
                if (wrap) try output.finish(&sink.writer) else try output.flush(&sink.writer);
                try std.testing.expectEqualStrings(expected.items, sink.written());
            }
        };
    };
}

test "[property] - [get extraction]: side-table byte filter keeps exactly the bases after the skip" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(0xb17e);
    const random = prng.random();
    var bytes: [700]u8 = undefined;
    var expected: std.ArrayList(u8) = .empty;
    defer expected.deinit(allocator);
    var output_storage: [REGION_OUTPUT_BUFFER_BYTES]u8 = undefined;
    for (0..200) |_| {
        for (&bytes) |*byte| byte.* = if (random.uintLessThan(u8, 5) == 0) " \t\r\n"[random.uintLessThan(usize, 4)] else "ACGTN"[random.uintLessThan(usize, 5)];
        const len = random.uintLessThan(usize, bytes.len + 1);
        var bases: u64 = 0;
        for (bytes[0..len]) |byte| bases += @intFromBool(fasta.isBase(byte));
        if (bases == 0) continue;
        const skip_start = random.uintLessThan(u64, bases);
        const count = 1 + random.uintLessThan(u64, bases - skip_start);
        expected.clearRetainingCapacity();
        var seen: u64 = 0;
        for (bytes[0..len]) |byte| {
            if (!fasta.isBase(byte)) continue;
            if (seen >= skip_start and seen < skip_start + count) try expected.append(allocator, byte);
            seen += 1;
        }
        var failure: diagnostics.Failure = undefined;
        failure.reset(.get);
        var context = Diagnostics{ .failure = &failure, .output_source = .output };
        var sink = std.Io.Writer.Allocating.init(allocator);
        defer sink.deinit();
        var output = RegionOutput{ .bytes = &output_storage, .diag = &context, .wrap = false };
        const resolved = ResolvedRegion{ .name = "r", .start = skip_start + 1, .display_end = skip_start + count, .is_full = false, .seq_offset = 0, .num_bases = count, .line_bases = 0, .line_bytes = 0, .side_table = &.{}, .record_index = 0, .record_len = skip_start + count, .orientation = .{}, .annotate_transform = false };
        var skip = skip_start;
        try consumeForwardBytes(resolved, bytes[0..len], &skip, &output, &sink.writer);
        try output.flush(&sink.writer);
        try std.testing.expectEqualStrings(expected.items, sink.written());
    }
}

test "[unit] - [get requests]: reuses consecutive names" {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    var context = Diagnostics{ .failure = &failure, .at = .{ .source = .names } };
    const diag = &context;
    var workspace = RequestWorkspace.init(std.testing.allocator);
    defer workspace.deinit(std.testing.allocator);

    try appendNamesLine(std.testing.allocator, &workspace, "seq1", 1, .{}, diag);
    try appendNamesLine(std.testing.allocator, &workspace, "seq1", 2, .{}, diag);
    try appendNamesLine(std.testing.allocator, &workspace, "seq2", 3, .{}, diag);

    try std.testing.expectEqualStrings("seq1seq2", workspace.names.items);
    try std.testing.expectEqual(@as(usize, 3), workspace.requests.items.len);
    try std.testing.expectEqualStrings("seq1", workspace.requests.items[0].parsed(workspace.names.items).region.name);
    try std.testing.expectEqualStrings("seq1", workspace.requests.items[1].parsed(workspace.names.items).region.name);
    try std.testing.expectEqualStrings("seq2", workspace.requests.items[2].parsed(workspace.names.items).region.name);
}

test "[edge] - [get requests]: retains the name crossing its byte target" {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    var context = Diagnostics{ .failure = &failure, .at = .{ .source = .names } };
    const diag = &context;
    var workspace = RequestWorkspace.init(std.testing.allocator);
    defer workspace.deinit(std.testing.allocator);
    const name = try std.testing.allocator.alloc(u8, MAX_REQUEST_NAME_BYTES);
    defer std.testing.allocator.free(name);
    @memset(name, 'A');

    for (0..64) |i| {
        name[0] = if (i % 2 == 0) 'A' else 'B';
        try appendNamesLine(std.testing.allocator, &workspace, name, i + 1, .{}, diag);
    }
    try std.testing.expect(workspace.names.items.len < ACTIVE_NAME_BYTES);

    name[0] = 'A';
    try appendNamesLine(std.testing.allocator, &workspace, name, 65, .{}, diag);

    try std.testing.expect(workspace.names.items.len >= ACTIVE_NAME_BYTES);
    try std.testing.expect(workspace.names.items.len <= MAX_ACTIVE_NAME_BYTES);
    try std.testing.expect(workspace.names.capacity <= MAX_ACTIVE_NAME_BYTES);
}

fn streamRequests(idx: *LoadedIndex, input: []const u8, source: StreamRequestSource, out: *std.Io.Writer) diagnostics.Error!BatchStats {
    var reader = std.Io.Reader.fixed(input);
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    var context = Diagnostics{ .failure = &failure, .at = .{ .source = if (source == .bed) .bed else .names } };
    var storage: GetBuffers = undefined;
    return processRequestReader(std.testing.allocator, idx, &reader, source, 0, false, out, fastaSource(idx), &context, null, &storage, .unchecked);
}

test "[unit] - [get names]: reads LF, CRLF, and a final unterminated line" {
    const test_io = std.testing.io;
    var idx = try loadTestIndex(test_io, "tests/data/simple.fasta");
    defer idx.deinit();
    var writer = std.Io.Writer.Allocating.init(std.testing.allocator);
    defer writer.deinit();

    const result = try streamRequests(&idx, "# comment\r\n\r\nseq2\r\nseq1\nseq2", .{ .names = .{} }, &writer.writer);

    try std.testing.expectEqual(@as(usize, 3), result.region_count);
    try std.testing.expectEqual(@as(u64, 48), result.total_bases);
    try std.testing.expectEqualStrings(
        ">seq2\nGGGGCCCCAAAA\n>seq1\nACGTACGTACGTACGTACGTACGT\n>seq2\nGGGGCCCCAAAA\n",
        writer.written(),
    );
}

test "[edge] - [get names]: resets storage at the request-count boundary" {
    const test_io = std.testing.io;
    var idx = try loadTestIndex(test_io, "tests/data/simple.fasta");
    defer idx.deinit();
    var names = std.Io.Writer.Allocating.init(std.testing.allocator);
    defer names.deinit();
    const request_count = NAMES_REQUEST_BATCH_SIZE + 1;
    for (0..request_count) |_| try names.writer.writeAll("seq1\n");
    var writer = std.Io.Writer.Allocating.init(std.testing.allocator);
    defer writer.deinit();

    const result = try streamRequests(&idx, names.written(), .{ .names = .{} }, &writer.writer);

    const one_output = ">seq1\nACGTACGTACGTACGTACGTACGT\n";
    try std.testing.expectEqual(request_count, result.region_count);
    try std.testing.expectEqual(@as(u64, request_count * 24), result.total_bases);
    try std.testing.expectEqual(one_output.len * request_count, writer.written().len);
    try std.testing.expectEqualStrings(one_output, writer.written()[0..one_output.len]);
    try std.testing.expectEqualStrings(one_output, writer.written()[writer.written().len - one_output.len ..]);
}

test "[unit] - [get bed]: streams rows in source order" {
    const test_io = std.testing.io;
    var idx = try loadTestIndex(test_io, "tests/data/simple.fasta");
    defer idx.deinit();

    const bed_data =
        "# comment\r\n" ++
        "seq2\t0\t4\r\n" ++
        "seq1\t0\t4\n" ++
        "seq1\t4\t8";

    var writer = std.Io.Writer.Allocating.init(std.testing.allocator);
    defer writer.deinit();

    const result = try streamRequests(&idx, bed_data, .{ .bed = .{ .honor_strand = false, .global_orientation = .{} } }, &writer.writer);

    try std.testing.expectEqual(@as(usize, 3), result.region_count);
    try std.testing.expectEqual(@as(u64, 12), result.total_bases);
    try std.testing.expectEqualStrings(
        ">seq2:1-4\nGGGG\n>seq1:1-4\nACGT\n>seq1:5-8\nACGT\n",
        writer.written(),
    );
}

test "[edge] - [get bed]: preserves output across request-batch boundaries" {
    const test_io = std.testing.io;
    var idx = try loadTestIndex(test_io, "tests/data/simple.fasta");
    defer idx.deinit();

    const counts = [_]usize{
        BED_REQUEST_BATCH_SIZE - 1,
        BED_REQUEST_BATCH_SIZE,
        BED_REQUEST_BATCH_SIZE + 1,
    };
    for (counts) |count| {
        var bed = std.Io.Writer.Allocating.init(std.testing.allocator);
        defer bed.deinit();
        var expected = std.Io.Writer.Allocating.init(std.testing.allocator);
        defer expected.deinit();

        for (0..count) |i| {
            if (count > BED_REQUEST_BATCH_SIZE and i + 1 == count) {
                try bed.writer.writeAll("seq1\t0\t5\tname\t0\t-\n");
                try expected.writer.writeAll(">seq1:1-5\nTACGT\n");
            } else {
                try bed.writer.writeAll("seq1\t0\t1\tname\t0\t+\n");
                try expected.writer.writeAll(">seq1:1-1\nA\n");
            }
        }

        var output = std.Io.Writer.Allocating.init(std.testing.allocator);
        defer output.deinit();
        const result = try streamRequests(&idx, bed.written(), .{ .bed = .{ .honor_strand = true, .global_orientation = .{} } }, &output.writer);

        const expected_bases: u64 = count + @as(usize, @intFromBool(count > BED_REQUEST_BATCH_SIZE)) * 4;
        try std.testing.expectEqual(count, result.region_count);
        try std.testing.expectEqual(expected_bases, result.total_bases);
        try std.testing.expectEqualStrings(expected.written(), output.written());
    }
}

test "[failure] - [get requests]: keeps original rows and ordinals across skipped rows and batches" {
    var idx = try loadTestIndex(std.testing.io, "tests/data/simple.fasta");
    defer idx.deinit();
    var rows = std.Io.Writer.Allocating.init(std.testing.allocator);
    defer rows.deinit();
    try rows.writer.writeAll("# skip\n\n");
    for (0..BED_REQUEST_BATCH_SIZE) |_| try rows.writer.writeAll("seq1\t0\t1\n");
    for (0..REGION_WINDOW + 1) |_| try rows.writer.writeAll("seq1\t0\t1\n");
    try rows.writer.writeAll("# later skip\nmissing\t0\t1\n");
    for ([_]ListState{ .checked_in_batches, .unchecked }, [_]usize{ BED_REQUEST_BATCH_SIZE, 0 }) |state, written| {
        var reader = std.Io.Reader.fixed(rows.written());
        var output = std.Io.Writer.Allocating.init(std.testing.allocator);
        defer output.deinit();
        var failure: diagnostics.Failure = undefined;
        failure.reset(.get);
        var context = Diagnostics{ .failure = &failure, .at = .{ .source = .bed } };
        var storage: GetBuffers = undefined;
        const buffers = &storage;
        try std.testing.expectError(error.InvalidRequest, processRequestReader(std.testing.allocator, &idx, &reader, .{ .bed = .{ .honor_strand = false, .global_orientation = .{} } }, 0, false, &output.writer, fastaSource(&idx), &context, null, buffers, state));
        const primary = failure.primary().?;
        try std.testing.expectEqual(@as(?u64, BED_REQUEST_BATCH_SIZE + REGION_WINDOW + 5), primary.at.location.line);
        try std.testing.expectEqual(@as(?u64, BED_REQUEST_BATCH_SIZE + REGION_WINDOW + 2), primary.at.request);
        try std.testing.expectEqual(@as(u64, written), failure.outputs.stdout.records orelse 0);
        try std.testing.expect(primary.at.location.offset == null);
        try std.testing.expectEqualStrings("missing", failure.preview(primary.details.@"request.sequence_not_found".identifier.?));
        try std.testing.expectEqual(12 * written, output.written().len);
    }
}

test "[failure] - [get requests]: a record refused while writing names its row, checked list or not" {
    const io = std.testing.io;
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const root = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(root);
    const fasta_path = try std.fmt.allocPrint(allocator, "{s}/ref.fa", .{root});
    defer allocator.free(fasta_path);
    try directory.dir.writeFile(io, .{ .sub_path = "ref.fa", .data = ">n\nACGT\n>p\nMKVLWLEE\n" });
    try directory.dir.writeFile(io, .{ .sub_path = "ref.fa.fai", .data = "n\t4\t3\t4\t5\np\t8\t11\t8\t9\n" });
    var idx = try loadTestIndex(io, fasta_path);
    defer idx.deinit();
    const rows = "n\t0\t1\n" ** BED_REQUEST_BATCH_SIZE ++ "# no request\np\t0\t1\n";
    for ([_]ListState{ .checked_in_batches, .unchecked, .checked }) |state| {
        var reader = std.Io.Reader.fixed(rows);
        var output = std.Io.Writer.Discarding.init(&.{});
        var failure: diagnostics.Failure = undefined;
        failure.reset(.get);
        var context = Diagnostics{ .failure = &failure, .at = .{ .source = .bed } };
        var storage: GetBuffers = undefined;
        try std.testing.expectError(error.UnsupportedTransform, processRequestReader(allocator, &idx, &reader, .{ .bed = .{ .honor_strand = false, .global_orientation = .reverseComplement() } }, 0, false, &output.writer, fastaSource(&idx), &context, null, &storage, state));
        const primary = failure.primary().?;
        try std.testing.expectEqual(diagnostics.Code.@"transform.complement_on_protein", primary.code());
        try std.testing.expectEqual(@as(?u64, BED_REQUEST_BATCH_SIZE + 2), primary.at.location.line);
        try std.testing.expectEqual(@as(?u64, BED_REQUEST_BATCH_SIZE + 1), primary.at.request);
        try std.testing.expectEqual(@as(?u64, BED_REQUEST_BATCH_SIZE), failure.outputs.stdout.records);
    }
}

test "[failure] - [get requests]: rejects repeated-request overflow before writing another region" {
    var idx = try loadTestIndex(std.testing.io, "tests/data/simple.fasta");
    defer idx.deinit();
    var output = std.Io.Writer.Allocating.init(std.testing.allocator);
    defer output.deinit();
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    var context = Diagnostics{ .failure = &failure, .at = .{ .source = .request_snapshot } };
    var storage: GetBuffers = undefined;
    const buffers = &storage;
    const request = [_]ParsedRequest{.{ .region = parseRegion("seq1:1-2"), .orientation = .{} }};
    try std.testing.expectError(error.CountOverflow, processParsedRequests(std.testing.allocator, &idx, &request, &.{}, false, &output.writer, fastaSource(&idx), &context, 0, std.math.maxInt(u64) - 1, buffers, .check_and_emit));
    try std.testing.expectEqual(@as(usize, 0), output.written().len);
    const detail = failure.primary().?.details.@"resource.count_overflow";
    try std.testing.expectEqual(diagnostics.Counter.total_symbols, detail.counter);
    try std.testing.expectEqual(@as(?u128, 2), detail.increment);
}

test "[failure] - [get requests]: releases partial batches on allocation failure" {
    try std.testing.checkAllAllocationFailures(std.testing.allocator, checkGetRequestAllocations, .{});
}

test "[failure] - [get requests]: detects metadata changes and finds uncollected names through a .zfi" {
    const io = std.testing.io;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const file = try directory.dir.createFile(io, "requests.txt", .{ .read = true });
    defer file.close(io);
    try file.writePositionalAll(io, "seq1\n", 0);
    const before = try file.stat(io);
    const opened = SeekableRequest{ .file = file, .size = before.size, .mtime_ns = before.mtime.toNanoseconds() };
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    var context = Diagnostics{ .failure = &failure, .at = .{ .source = .names }, .lookup_scope = .retained_matches };
    var storage: GetBuffers = undefined;
    const buffers = &storage;
    try file.writePositionalAll(io, "seq2\nextra\n", 0);
    try std.testing.expectError(error.InputChanged, checkRequestSource(io, opened, &context));
    try std.testing.expect(failure.primary().?.details.@"input.changed".changed_fields.size);

    try file.setLength(io, before.size);
    try file.setTimestamps(io, .{ .modify_timestamp = .{ .new = before.mtime } });
    failure.reset(.get);
    var idx = try index_format.loadIndex(std.testing.allocator, io, "tests/data/simple.fasta", .automatic, .{ .requested = &.{"seq1"} }, &failure);
    defer idx.deinit();
    try checkRequestSource(io, opened, &context);
    var input: [64]u8 = undefined;
    var reader = file.reader(io, &input);
    var output = std.Io.Writer.Allocating.init(std.testing.allocator);
    defer output.deinit();
    _ = try processRequestReader(std.testing.allocator, &idx, &reader.interface, .{ .names = .{} }, 0, false, &output.writer, fastaSource(&idx), &context, opened, buffers, .unchecked);
    try std.testing.expectEqualStrings(">seq2\nGGGGCCCCAAAA\n", output.written());
}

test "[failure] - [get requests]: retains required read and comparison causes" {
    const io = std.testing.io;
    const Fault = struct {
        fn read(_: ?*anyopaque, _: std.Io.File, _: []const []u8, _: u64) std.Io.File.ReadPositionalError!usize {
            return error.InputOutput;
        }
        fn stat(_: ?*anyopaque, _: std.Io.File) std.Io.File.StatError!std.Io.File.Stat {
            return error.AccessDenied;
        }
    };
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const file = try directory.dir.createFile(io, "requests.txt", .{ .read = true });
    defer file.close(io);
    try file.writePositionalAll(io, "seq1\n", 0);
    const stat = try file.stat(io);
    var vtable = io.vtable.*;
    const fault_io = std.Io{ .userdata = io.userdata, .vtable = &vtable };
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    var context = Diagnostics{ .failure = &failure, .at = .{ .source = .names } };
    var storage: GetBuffers = undefined;
    const buffers = &storage;
    vtable.fileStat = Fault.stat;
    try std.testing.expectError(error.Io, checkRequestSource(fault_io, .{
        .file = file,
        .size = stat.size,
        .mtime_ns = stat.mtime.toNanoseconds(),
    }, &context));
    try std.testing.expectEqual(diagnostics.Code.@"io.stat_failed", failure.primary().?.code());
    try std.testing.expectEqual(error.AccessDenied, failure.primary().?.cause.?.zig);
    try std.testing.expectEqual(diagnostics.Stage.compare_source, failure.primary().?.stage);
    failure.reset(.get);
    vtable.fileStat = io.vtable.fileStat;
    vtable.fileReadPositional = Fault.read;
    var buffer: [128]u8 = undefined;
    var reader = file.reader(fault_io, &buffer);
    context.request_reader = &reader;
    var idx = try loadTestIndex(io, "tests/data/simple.fasta");
    defer idx.deinit();
    var writer = std.Io.Writer.Allocating.init(std.testing.allocator);
    defer writer.deinit();
    try std.testing.expectError(error.Io, processRequestReader(std.testing.allocator, &idx, &reader.interface, .{ .names = .{} }, 0, false, &writer.writer, fastaSource(&idx), &context, null, buffers, .checked_in_batches));
    try std.testing.expectEqual(diagnostics.Code.@"io.read_failed", failure.primary().?.code());
    try std.testing.expectEqual(error.InputOutput, failure.primary().?.cause.?.zig);
    try std.testing.expectEqual(@as(?u64, 1), failure.primary().?.at.location.line);
    try std.testing.expectEqual(@as(?u64, 0), failure.primary().?.at.location.offset);
    try std.testing.expect(failure.primary().?.at.location.column == null);
    try std.testing.expectEqual(@as(usize, 0), writer.written().len);
}

test "[property] - [get requests]: checking a right list of several batches takes one more read of it" {
    const io = std.testing.io;
    const Count = struct {
        var handle: std.Io.File.Handle = undefined;
        var bytes: u64 = 0;

        fn read(userdata: ?*anyopaque, file: std.Io.File, data: []const []u8, offset: u64) std.Io.File.ReadPositionalError!usize {
            const got = try std.testing.io.vtable.fileReadPositional(userdata, file, data, offset);
            if (file.handle == handle) bytes += got;
            return got;
        }
    };
    var vtable = io.vtable.*;
    vtable.fileReadPositional = Count.read;
    const count_io = std.Io{ .userdata = io.userdata, .vtable = &vtable };
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    var idx = try loadTestIndex(count_io, "tests/data/simple.fasta");
    defer idx.deinit();
    const storage = try std.testing.allocator.create(GetBuffers);
    defer std.testing.allocator.destroy(storage);
    const bed = StreamRequestSource{ .bed = .{ .honor_strand = true, .global_orientation = .{} } };
    for ([_]StreamRequestSource{ .{ .names = .{} }, bed }, [_][]const u8{ "seq2\nseq1\r\n", "seq2\t11\t12\nseq1\t23\t99\tx\t0\t-\n" }, [_]usize{ NAMES_REQUEST_BATCH_SIZE, BED_REQUEST_BATCH_SIZE }) |source, rows, batch| {
        var list = std.Io.Writer.Allocating.init(std.testing.allocator);
        defer list.deinit();
        for (0..2 * batch) |_| try list.writer.writeAll(rows);
        try list.writer.writeAll("# end");
        const file = try directory.dir.createFile(io, "requests.txt", .{ .read = true });
        defer file.close(io);
        try file.writePositionalAll(io, list.written(), 0);
        const stat = try file.stat(io);
        var input: [REQUEST_LINE_READER_BUFFER_BYTES]u8 = undefined;
        var reader = file.reader(count_io, &input);
        var failure: diagnostics.Failure = undefined;
        failure.reset(.get);
        var context = Diagnostics{ .failure = &failure, .at = .{ .source = if (source == .bed) .bed else .names }, .request_reader = &reader };
        var output = std.Io.Writer.Discarding.init(&.{});
        Count.handle = file.handle;
        Count.bytes = 0;
        const result = try processRequestReader(std.testing.allocator, &idx, &reader.interface, source, 0, false, &output.writer, fastaSource(&idx), &context, .{ .file = file, .size = stat.size, .mtime_ns = stat.mtime.toNanoseconds() }, storage, .unchecked);
        try std.testing.expectEqual(4 * batch, result.region_count);
        try std.testing.expect(Count.bytes > stat.size and Count.bytes < 2 * stat.size);
    }
}

test "[unit] - [get requests]: gathered names fit a .fai whose records reach every start" {
    const io = std.testing.io;
    const allocator = std.testing.allocator;
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const root = try directory.dir.realPathFileAlloc(io, ".", allocator);
    defer allocator.free(root);
    const fasta_path = try std.fmt.allocPrint(allocator, "{s}/ref.fa", .{root});
    defer allocator.free(fasta_path);
    try directory.dir.writeFile(io, .{ .sub_path = "ref.fa", .data = ">a\nACGT\n>b\nGG\n" });
    try directory.dir.writeFile(io, .{ .sub_path = "ref.fa.fai", .data = "a\t4\t3\t4\t5\nb\t2\t11\t2\t3\n" });
    const bed = StreamRequestSource{ .bed = .{ .honor_strand = false, .global_orientation = .{} } };
    for ([_]struct { source: StreamRequestSource, rows: []const u8, is_read: bool = true, fits: bool }{
        .{ .source = .{ .names = .{} }, .rows = "b\na\nb\n", .fits = true },
        .{ .source = .{ .names = .{} }, .rows = "b\na\nc\n", .fits = false },
        .{ .source = bed, .rows = "b\t1\t2\na\t3\t9\nb\t0\t1\n", .fits = true },
        .{ .source = bed, .rows = "b\t2\t3\na\t3\t9\nb\t0\t1\n", .fits = false },
        .{ .source = bed, .rows = "a\t0\t1\nc\t0\t1\n", .fits = false },
        .{ .source = bed, .rows = "a\t0\t1\na\t1\t1\n", .is_read = false, .fits = false },
    }) |case| {
        var gathered = NamedRequests{ .allocator = allocator, .has_starts = case.source == .bed };
        defer gathered.deinit();
        var reader = std.Io.Reader.fixed(case.rows);
        try std.testing.expectEqual(case.is_read, try readAhead(&reader, case.source, &gathered));
        var failure: diagnostics.Failure = undefined;
        failure.reset(.get);
        var idx = try index_format.loadIndex(allocator, io, fasta_path, .automatic, if (case.is_read) .{ .gathered = &gathered.names } else .lookup_full_map, &failure);
        defer idx.deinit();
        try std.testing.expectEqual(case.fits, gathered.fit(&idx));
    }
}

test "[regression] - [get requests]: retries interrupted discovery with the full catalog" {
    const io = std.testing.io;
    const Fault = struct {
        var scenario: enum { first, partial, persistent } = .first;
        var request_handle: ?std.Io.File.Handle = null;
        var read_count: usize = 0;
        var first_row_bytes: usize = 0;
        var failed: bool = false;
        var output: [128]u8 = undefined;
        var output_len: usize = 0;

        fn read(userdata: ?*anyopaque, file: std.Io.File, data: []const []u8, offset: u64) std.Io.File.ReadPositionalError!usize {
            if (request_handle == null) request_handle = file.handle;
            if (file.handle == request_handle.?) {
                const attempt = read_count;
                read_count += 1;
                if (scenario == .persistent or (!failed and attempt == @as(usize, if (scenario == .partial) 1 else 0))) {
                    failed = true;
                    return error.InputOutput;
                }
                if (scenario == .partial and attempt == 0) {
                    return std.testing.io.vtable.fileReadPositional(userdata, file, &.{data[0][0..first_row_bytes]}, offset);
                }
            }
            return std.testing.io.vtable.fileReadPositional(userdata, file, data, offset);
        }

        fn operate(userdata: ?*anyopaque, operation: std.Io.Operation) std.Io.Cancelable!std.Io.Operation.Result {
            switch (operation) {
                .file_write_streaming => |write| {
                    const start = output_len;
                    @memcpy(output[output_len..][0..write.header.len], write.header);
                    output_len += write.header.len;
                    for (write.data, 0..) |part, i| {
                        const repeats = if (i + 1 == write.data.len) write.splat else 1;
                        for (0..repeats) |_| {
                            @memcpy(output[output_len..][0..part.len], part);
                            output_len += part.len;
                        }
                    }
                    return .{ .file_write_streaming = output_len - start };
                },
                else => return std.testing.io.vtable.operate(userdata, operation),
            }
        }
    };
    var directory = std.testing.tmpDir(.{});
    defer directory.cleanup();
    const path = try directory.dir.realPathFileAlloc(io, ".", std.testing.allocator);
    defer std.testing.allocator.free(path);
    const request_path = try std.fmt.allocPrint(std.testing.allocator, "{s}/requests.txt", .{path});
    defer std.testing.allocator.free(request_path);
    const fasta_path = try std.fmt.allocPrint(std.testing.allocator, "{s}/ref.fa", .{path});
    defer std.testing.allocator.free(fasta_path);
    try directory.dir.writeFile(io, .{ .sub_path = "ref.fa", .data = ">seq1 test sequence\nACGTACGTACGT\nACGTACGTACGT\n>seq2 another sequence\nGGGGCCCCAAAA\n" });
    try directory.dir.writeFile(io, .{ .sub_path = "ref.fa.fai", .data = "seq1\t24\t20\t12\t13\nseq2\t12\t69\t12\t13\n" });
    var vtable = io.vtable.*;
    vtable.fileReadPositional = Fault.read;
    vtable.operate = Fault.operate;
    const fault_io = std.Io{ .userdata = io.userdata, .vtable = &vtable };
    for ([_]bool{ false, true }) |bed| {
        const first = if (bed) "seq1\t0\t2\n" else "seq1\n";
        const last = if (bed) "seq2\t0\t2\n" else "seq2\n";
        const padding = "#\n" ** (REQUEST_LINE_READER_BUFFER_BYTES / 2 + 1);
        {
            const file = try directory.dir.createFile(io, "requests.txt", .{});
            defer file.close(io);
            try file.writePositionalAll(io, first, 0);
            try file.writePositionalAll(io, padding, first.len);
            try file.writePositionalAll(io, last, first.len + padding.len);
        }
        const options = Options{ .source = if (bed) .{ .bed = request_path } else .{ .names = request_path } };
        for ([_]@TypeOf(Fault.scenario){ .first, .partial, .persistent }) |scenario| {
            Fault.scenario = scenario;
            Fault.request_handle = null;
            Fault.read_count = 0;
            Fault.first_row_bytes = first.len;
            Fault.failed = false;
            Fault.output_len = 0;
            var failure: diagnostics.Failure = undefined;
            if (scenario == .persistent) {
                try std.testing.expectError(error.Io, runGet(std.testing.allocator, fault_io, fasta_path, options, &failure));
                const primary = failure.primary().?;
                try std.testing.expectEqual(diagnostics.Code.@"io.read_failed", primary.code());
                try std.testing.expectEqual(error.InputOutput, primary.cause.?.zig);
                try std.testing.expectEqual(if (bed) diagnostics.SourceId.bed else .names, primary.at.source);
                try std.testing.expectEqual(@as(?u64, 1), primary.at.location.line);
                try std.testing.expectEqual(@as(?u64, 0), primary.at.location.offset);
                try std.testing.expectEqual(@as(usize, 0), Fault.output_len);
                try std.testing.expect(!failure.complete and !failure.work_complete);
            } else {
                const result = try runGet(std.testing.allocator, fault_io, fasta_path, options, &failure);
                try std.testing.expectEqual(@as(usize, 2), result.region_count);
                try std.testing.expectEqual(@as(u64, if (bed) 4 else 36), result.total_bases);
                const expected = if (bed) ">seq1:1-2\nAC\n>seq2:1-2\nGG\n" else ">seq1\nACGTACGTACGTACGTACGTACGT\n>seq2\nGGGGCCCCAAAA\n";
                try std.testing.expectEqualStrings(expected, Fault.output[0..Fault.output_len]);
                try std.testing.expect(failure.primary() == null);
                try std.testing.expect(failure.complete and failure.work_complete);
            }
            try std.testing.expect(Fault.failed);
        }
    }
}
