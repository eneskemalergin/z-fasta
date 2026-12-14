//! Computes `z-fasta stats`. Record lengths are kept, one number each. A `.zfi` gives them and the
//! letters of the whole file, so only the headers of the shortest and longest records are read from
//! the FASTA. With a `.fai`, each record's span is read once, in file order, through one fixed
//! window; records listed out of file order are scanned after the stream, from the loaded index.
//! Without an index, or from a pipe, the scanner of `index` reads the FASTA once and gives
//! the same report as a `.zfi`. Names and the path are escaped, as diagnostics escape them.
//! `describe` lists the values once, and a sink prints them as text, a table row, or JSON.

const std = @import("std");

const index_format = @import("index_format.zig");
const fasta = @import("fasta.zig");
const indexer = @import("indexer.zig");
const platform = @import("platform.zig");
const reporting = @import("reporting.zig");
const diagnostics = @import("diagnostics");

pub const Format = enum { text, table, json };

pub const Options = struct {
    format: Format = .text,
    genome_size: ?u64 = null,
    assembly: bool = false,
    follows_output: bool = false,
    producer_version: ?[]const u8 = null,
};

pub fn runStats(allocator: std.mem.Allocator, io: std.Io, fasta_path: []const u8, options: Options, failure: *diagnostics.Failure) diagnostics.Error!void {
    failure.reset(.stats);
    failure.sources.set(.stdout, .{ .label = .{ .borrowed = "stdout" }, .kind = .stream });
    var diag = Diagnostics{ .failure = failure };
    var computed: ComputedStats = undefined;
    const buffer = allocator.alloc(u8, STATS_READ_BUFFER_BYTES) catch return diag.oom(.reader_buffer);
    defer allocator.free(buffer);
    try computeStats(allocator, io, fasta_path, options, &computed, buffer, &diag);
    defer computed.deinit(allocator);
    var stdout_fw = std.Io.File.Writer.initStreaming(.stdout(), io, buffer[0..65536]);
    errdefer {
        stdout_fw.interface.end = 0;
        if (stdout_fw.err) |cause| {
            if (failure.primary()) |primary| {
                if (primary.code() == .@"io.write_failed") failure.primary_storage.cause = .{ .zig = cause };
            }
        }
    }
    try writeReport(&stdout_fw.interface, fasta_path, &computed, options, &diag);
    if (diagnostics.flushOutput(&stdout_fw, &failure.outputs.stdout)) |cause| return diag.fail(.{ .@"io.flush_failed" = {} }, .flush, .stdout, null, cause);
    failure.succeed();
}

const IndexRecord = index_format.IndexRecord;

const Diagnostics = struct {
    failure: *diagnostics.Failure,
    index_source: diagnostics.SourceId = .zfi,
    record: ?u64 = null,
    output_source: diagnostics.SourceId = .stdout,

    fn fail(self: *@This(), details: diagnostics.Details, stage: diagnostics.Stage, source: diagnostics.SourceId, offset: ?u64, cause: ?anyerror) diagnostics.Error {
        @branchHint(.cold);
        return self.failure.fail(.{
            .details = details,
            .stage = stage,
            .at = .{ .source = source, .location = .{ .offset = offset }, .record = self.record },
            .cause = if (cause) |err| .{ .zig = err } else null,
        });
    }

    fn consistency(self: *@This(), check: diagnostics.Check) diagnostics.Error {
        @branchHint(.cold);
        return self.fail(.{ .@"internal.consistency_failed" = .{ .component = .stats, .check = check } }, .scan, self.index_source, null, null);
    }

    fn overflow(self: *@This(), counter: diagnostics.Counter, current: u128, increment: u128, maximum: u128, source: diagnostics.SourceId) diagnostics.Error {
        @branchHint(.cold);
        return self.fail(.{ .@"resource.count_overflow" = .{
            .counter = counter,
            .current = current,
            .increment = increment,
            .max_value = maximum,
        } }, .scan, source, null, null);
    }

    fn oom(self: *@This(), role: diagnostics.AllocationRole) diagnostics.Error {
        @branchHint(.cold);
        return self.fail(.{ .@"resource.out_of_memory" = .{ .allocation_role = role } }, .allocate, self.index_source, null, error.OutOfMemory);
    }

    fn span(self: *@This(), end: u128, size: u64, entry: ?u64) diagnostics.Error {
        @branchHint(.cold);
        return self.fail(.{ .@"index.sequence_span_out_of_bounds" = .{
            .required_end = end,
            .source_bytes = size,
            .entry = entry,
        } }, .scan, self.index_source, null, null);
    }

    fn damagedRuns(self: *@This()) diagnostics.Error {
        @branchHint(.cold);
        return self.fail(.{ .@"index.checksum_mismatch" = .{ .section = .n_runs } }, .scan, self.index_source, null, null);
    }

    fn read(self: *@This(), offset: u64, wanted: u64, received: ?u64, cause: ?anyerror) diagnostics.Error {
        @branchHint(.cold);
        return self.fail(diagnostics.readFailure(wanted, received), .read, .fasta, offset, cause);
    }
};

const LengthSummary = struct {
    record_count: usize,
    total_symbols: u64,
    shortest_length: u64,
    longest_length: u64,
    shortest_ordinal: usize,
    longest_ordinal: usize,
    mean: u64,
    q1: u64,
    median: u64,
    q3: u64,
    range: u64,
    nx: Marks,
    ngx: Marks,
    aun_numerator: u128,
};

const Marks = struct {
    n50: ?u64 = null,
    l50: ?u64 = null,
    n90: ?u64 = null,
    l90: ?u64 = null,

    fn of(comptime T: type, sorted: []const T, size: u64) Marks {
        const half = (@as(u128, size) * 50 + 99) / 100;
        const most = (@as(u128, size) * 90 + 99) / 100;
        var marks = Marks{};
        var seen: u128 = 0;
        for (1..sorted.len + 1) |rank| {
            const length = sorted[sorted.len - rank];
            seen += length;
            if (marks.l50 == null and seen >= half) {
                marks.n50 = length;
                marks.l50 = rank;
            }
            if (seen >= most) {
                marks.n90 = length;
                marks.l90 = rank;
                break;
            }
        }
        return marks;
    }
};

const NucleotideSummary = struct {
    type_name: []const u8,
    categories: [10]u64,
    canonical: u64,
    gc_total: u64,
};

const ProteinSummary = struct {
    categories: [PROTEIN_FIELDS.len]u64,
    gap: u64,
    stop: u64,
    invalid: u64,
};

const CompositionSummary = union(enum) {
    nucleotide: NucleotideSummary,
    protein: ProteinSummary,
};

const ProteinField = struct {
    key: []const u8,
    code: u8,
};

const PROTEIN_FIELDS = [_]ProteinField{
    .{ .key = "a_alanine", .code = 'A' },
    .{ .key = "r_arginine", .code = 'R' },
    .{ .key = "n_asparagine", .code = 'N' },
    .{ .key = "d_aspartate", .code = 'D' },
    .{ .key = "c_cysteine", .code = 'C' },
    .{ .key = "e_glutamate", .code = 'E' },
    .{ .key = "q_glutamine", .code = 'Q' },
    .{ .key = "g_glycine", .code = 'G' },
    .{ .key = "h_histidine", .code = 'H' },
    .{ .key = "i_isoleucine", .code = 'I' },
    .{ .key = "l_leucine", .code = 'L' },
    .{ .key = "k_lysine", .code = 'K' },
    .{ .key = "m_methionine", .code = 'M' },
    .{ .key = "f_phenylalanine", .code = 'F' },
    .{ .key = "p_proline", .code = 'P' },
    .{ .key = "s_serine", .code = 'S' },
    .{ .key = "t_threonine", .code = 'T' },
    .{ .key = "w_tryptophan", .code = 'W' },
    .{ .key = "y_tyrosine", .code = 'Y' },
    .{ .key = "v_valine", .code = 'V' },
    .{ .key = "b_asx", .code = 'B' },
    .{ .key = "z_glx", .code = 'Z' },
    .{ .key = "j_xle", .code = 'J' },
    .{ .key = "x_unknown", .code = 'X' },
    .{ .key = "u_selenocysteine", .code = 'U' },
    .{ .key = "o_pyrrolysine", .code = 'O' },
};

fn medianSorted(comptime T: type, values: []const T) u64 {
    const middle = values.len / 2;
    if (values.len % 2 == 1) return values[middle];
    const lower: u64 = values[middle - 1];
    return lower + (values[middle] - lower) / 2;
}

const Lengths = struct {
    narrow: std.ArrayList(u32) = .empty,
    wide: std.ArrayList(u64) = .empty,

    fn deinit(self: *Lengths, allocator: std.mem.Allocator) void {
        self.narrow.deinit(allocator);
        self.wide.deinit(allocator);
    }

    fn len(self: *const Lengths) usize {
        return self.narrow.items.len + self.wide.items.len;
    }

    fn at(self: *const Lengths, ordinal: usize) u64 {
        return if (self.wide.items.len != 0) self.wide.items[ordinal] else self.narrow.items[ordinal];
    }

    fn sort(self: *Lengths) void {
        sortKeys(u32, self.narrow.items);
        sortKeys(u64, self.wide.items);
    }

    fn marks(self: *const Lengths, size: u64) Marks {
        return if (self.wide.items.len != 0) .of(u64, self.wide.items, size) else .of(u32, self.narrow.items, size);
    }

    inline fn append(self: *Lengths, allocator: std.mem.Allocator, length: u64, diag: *Diagnostics) diagnostics.Error!void {
        if (length > std.math.maxInt(u32) or self.wide.items.len != 0 or self.narrow.items.len == self.narrow.capacity) return self.appendAndGrow(allocator, length, diag);
        self.narrow.appendAssumeCapacity(@intCast(length));
    }

    fn appendAndGrow(self: *Lengths, allocator: std.mem.Allocator, length: u64, diag: *Diagnostics) diagnostics.Error!void {
        if (self.wide.items.len == 0) {
            if (std.math.cast(u32, length)) |narrow| {
                self.narrow.append(allocator, narrow) catch return diag.oom(.lengths);
                return;
            }
            self.wide.ensureTotalCapacityPrecise(allocator, self.narrow.items.len + 1) catch return diag.oom(.lengths);
            for (self.narrow.items) |value| self.wide.appendAssumeCapacity(value);
            self.narrow.clearAndFree(allocator);
        }
        self.wide.append(allocator, length) catch return diag.oom(.lengths);
    }

    fn appendBlock(self: *Lengths, allocator: std.mem.Allocator, block: []const u64, diag: *Diagnostics) diagnostics.Error!void {
        var bits: u64 = 0;
        for (block) |length| bits |= length;
        if (self.wide.items.len != 0 or bits > std.math.maxInt(u32)) {
            for (block) |length| try self.append(allocator, length, diag);
            return;
        }
        const kept = self.narrow.addManyAsSlice(allocator, block.len) catch return diag.oom(.lengths);
        for (kept, block) |*narrow, length| narrow.* = @intCast(length);
    }

    fn summarize(self: *Lengths, genome_size: ?u64, diag: *Diagnostics) diagnostics.Error!LengthSummary {
        if (self.wide.items.len != 0) return summarizeLengths(u64, self.wide.items, genome_size, diag);
        return summarizeLengths(u32, self.narrow.items, genome_size, diag);
    }
};

const SHORTEST_GAP = 10;

const SIZE_MARKS = [_]u32{ 1_000, 5_000, 10_000, 25_000, 50_000 };

const Tally = struct {
    count: u64 = 0,
    symbols: u64 = 0,

    fn add(self: *Tally, length: u64) void {
        self.count += 1;
        self.symbols += length;
    }
};

const Pieces = struct {
    all: Tally = .{},
    at_least: [SIZE_MARKS.len]Tally = @splat(.{}),

    fn add(self: *Pieces, length: u64) void {
        self.all.add(length);
        for (SIZE_MARKS, &self.at_least) |mark, *tally| if (length >= mark) tally.add(length);
    }
};

const Assembly = struct {
    records: Pieces = .{},
    gaps: Tally = .{},
    contigs: Pieces = .{},
    longest: u64 = 0,
    squares: u128 = 0,
    nx: Marks = .{},
    ngx: Marks = .{},

    fn of(allocator: std.mem.Allocator, records: *const Lengths, runs: []const fasta.NRun, genome_size: ?u64, diag: *Diagnostics) diagnostics.Error!Assembly {
        var self = Assembly{};
        var contigs = Lengths{};
        defer contigs.deinit(allocator);
        contigs.narrow.ensureTotalCapacityPrecise(allocator, records.len() + runs.len) catch return diag.oom(.lengths);
        var next: usize = 0;
        for (0..records.len()) |ordinal| {
            const length = records.at(ordinal);
            if (length > std.math.maxInt(u64) - self.records.all.symbols) return diag.overflow(.total_symbols, self.records.all.symbols, length, std.math.maxInt(u64), diag.index_source);
            self.records.add(length);
            var start: u64 = 0;
            while (next < runs.len and runs[next].record == ordinal) {
                const gap_start = runs[next].start;
                var gap_end = gap_start;
                while (next < runs.len and runs[next].record == ordinal and runs[next].start == gap_end and gap_end < length) : (next += 1) gap_end +|= runs[next].length;
                if (gap_start < start or gap_end > length or gap_end == gap_start) return diag.damagedRuns();
                if (gap_end - gap_start < SHORTEST_GAP) continue;
                self.gaps.add(gap_end - gap_start);
                if (gap_start != start) try self.addContig(allocator, &contigs, gap_start - start, diag);
                start = gap_end;
            }
            if (start != length) try self.addContig(allocator, &contigs, length - start, diag);
        }
        if (next != runs.len) return diag.damagedRuns();
        contigs.sort();
        self.nx = contigs.marks(self.contigs.all.symbols);
        if (genome_size) |size| self.ngx = contigs.marks(size);
        return self;
    }

    fn addContig(self: *Assembly, allocator: std.mem.Allocator, contigs: *Lengths, length: u64, diag: *Diagnostics) diagnostics.Error!void {
        self.contigs.add(length);
        self.longest = @max(self.longest, length);
        self.squares += @as(u128, length) * length;
        try contigs.append(allocator, length, diag);
    }
};

fn sortKeys(comptime T: type, keys: []T) void {
    var used: T = 0;
    for (keys) |key| used |= key;
    if (used == 0) return;
    sortByte(T, keys, @intCast((@bitSizeOf(T) - 1 - @clz(used)) / 8 * 8));
}

fn sortByte(comptime T: type, keys: []T, shift: std.math.Log2Int(T)) void {
    if (keys.len <= 32) {
        for (1..keys.len) |i| {
            const key = keys[i];
            var j = i;
            while (j > 0 and keys[j - 1] > key) : (j -= 1) keys[j] = keys[j - 1];
            keys[j] = key;
        }
        return;
    }
    var ends: [256]usize = @splat(0);
    for (keys) |key| ends[@as(u8, @truncate(key >> shift))] += 1;
    var heads: [256]usize = undefined;
    var total: usize = 0;
    for (&heads, &ends) |*head, *end| {
        head.* = total;
        total += end.*;
        end.* = total;
    }
    for (0..256) |bucket| {
        while (heads[bucket] < ends[bucket]) {
            var key = keys[heads[bucket]];
            var digit: u8 = @truncate(key >> shift);
            while (digit != bucket) {
                const displaced = keys[heads[digit]];
                keys[heads[digit]] = key;
                key = displaced;
                heads[digit] += 1;
                digit = @truncate(key >> shift);
            }
            keys[heads[bucket]] = key;
            heads[bucket] += 1;
        }
    }
    if (shift == 0) return;
    var start: usize = 0;
    for (ends) |end| {
        if (end - start > 1) sortByte(T, keys[start..end], shift - 8);
        start = end;
    }
}

fn summarizeLengths(comptime T: type, lengths: []T, genome_size: ?u64, diag: *Diagnostics) diagnostics.Error!LengthSummary {
    if (lengths.len == 0) return diag.consistency(.record_reservation);
    var total: u64 = 0;
    var shortest_index: usize = 0;
    var longest_index: usize = 0;
    var aun_numerator: u128 = 0;
    for (lengths, 0..) |narrow, i| {
        const length: u64 = narrow;
        diag.record = i + 1;
        total = std.math.add(u64, total, length) catch return diag.overflow(.total_symbols, total, length, std.math.maxInt(u64), diag.index_source);
        if (narrow < lengths[shortest_index]) shortest_index = i;
        if (narrow > lengths[longest_index]) longest_index = i;
        aun_numerator += @as(u128, length) * length;
    }
    const shortest_length: u64 = lengths[shortest_index];
    const longest_length: u64 = lengths[longest_index];

    diag.record = null;
    sortKeys(T, lengths);
    const half = lengths.len / 2;
    const q1: u64 = if (lengths.len == 1) lengths[0] else medianSorted(T, lengths[0..half]);
    const q3: u64 = if (lengths.len == 1) lengths[0] else medianSorted(T, lengths[lengths.len - half ..]);

    return .{
        .record_count = lengths.len,
        .total_symbols = total,
        .shortest_length = shortest_length,
        .longest_length = longest_length,
        .shortest_ordinal = shortest_index,
        .longest_ordinal = longest_index,
        .mean = total / lengths.len,
        .q1 = q1,
        .median = medianSorted(T, lengths),
        .q3 = q3,
        .range = longest_length - shortest_length,
        .nx = .of(T, lengths, total),
        .ngx = if (genome_size) |size| .of(T, lengths, size) else .{},
        .aun_numerator = aun_numerator,
    };
}

fn writeFixedUnsigned(writer: *std.Io.Writer, numerator: u128, denominator: u128, decimals: u8) std.Io.Writer.Error!void {
    const scale = std.math.powi(u128, 10, decimals) catch unreachable;
    var whole = numerator / denominator;
    const remainder = numerator % denominator;
    var fraction = (remainder * scale + denominator / 2) / denominator;
    if (fraction == scale) {
        whole += 1;
        fraction = 0;
    }
    try writer.print("{d}.", .{whole});
    var divisor = scale / 10;
    while (divisor > 0) : (divisor /= 10) {
        try writer.writeByte(@intCast('0' + (fraction / divisor) % 10));
    }
}

fn writeFixedSigned(writer: *std.Io.Writer, numerator: i128, denominator: u128, decimals: u8) std.Io.Writer.Error!void {
    const magnitude: u128 = @intCast(if (numerator < 0) -numerator else numerator);
    const scale = std.math.powi(u128, 10, decimals) catch unreachable;
    const rounded = (magnitude % denominator * scale + denominator / 2) / denominator;
    if (numerator < 0 and (magnitude / denominator != 0 or rounded != 0)) try writer.writeByte('-');
    try writeFixedUnsigned(writer, magnitude, denominator, decimals);
}

fn summarizeComposition(letters: *const fasta.Letters, total: u64, diag: *Diagnostics) diagnostics.Error!CompositionSummary {
    if (total == 0 or letters.lowercase > total) return diag.consistency(.composition_accounting);
    const counts = &letters.counts;
    if (fasta.detectSequenceType(counts, total) == .nucleotide) {
        const canonical = [_]u64{ counts['A'], counts['C'], counts['G'], counts['T'], counts['U'] };
        var ambiguous: u128 = 0;
        for ("RYSWKMBDHV") |code| ambiguous += counts[code];
        const gap = counts['-'];
        const stop = counts['*'];
        var assigned: u128 = ambiguous + counts['N'] + gap + stop;
        for (canonical) |count| assigned += count;
        if (assigned > total) return diag.consistency(.composition_accounting);
        const a, const c, const g, const t, const u = canonical;
        return .{ .nucleotide = .{
            .type_name = if (t > 0 and u > 0)
                "nucleotide_mixed_tu"
            else if (t > 0)
                "nucleotide_t"
            else if (u > 0)
                "nucleotide_u"
            else
                "nucleotide",
            .categories = .{ a, c, g, t, u, counts['N'], @intCast(ambiguous), gap, stop, @intCast(total - assigned) },
            .canonical = a + c + g + t + u,
            .gc_total = g + c,
        } };
    }

    var categories: [PROTEIN_FIELDS.len]u64 = undefined;
    var assigned: u128 = @as(u128, counts['-']) + counts['*'];
    for (PROTEIN_FIELDS, &categories) |field, *category| {
        category.* = counts[field.code];
        assigned += category.*;
    }
    if (assigned > total) return diag.consistency(.composition_accounting);
    return .{ .protein = .{ .categories = categories, .gap = counts['-'], .stop = counts['*'], .invalid = @intCast(total - assigned) } };
}

const Value = union(enum) {
    count: u64,
    share: u64,
    tally: Tally,
    fixed: Fixed,
    percent: Fixed,
    word: []const u8,
    bytes: []const u8,
    index: struct { path: []const u8, source: ?index_format.LoadedIndex.IndexSource },
    unavailable,
};

const Fixed = struct { numerator: i128, denominator: u128, decimals: u8 };

const Section = enum {
    file,
    lengths,
    nx,
    composition,
    genome_size,
    assembly,

    fn title(self: Section) []const u8 {
        return switch (self) {
            .file => "File",
            .lengths => "Lengths",
            .nx => "Nx",
            .composition => "Composition",
            .genome_size => "Genome size",
            .assembly => "Assembly",
        };
    }
};

const Sink = union(enum) {
    text: TextSink,
    table: TableSink,
    json: JsonSink,

    fn section(self: *Sink, next: Section) std.Io.Writer.Error!void {
        switch (self.*) {
            .table => {},
            inline .text, .json => |*sink| try sink.section(next),
        }
    }

    fn field(self: *Sink, key: []const u8, value: Value) std.Io.Writer.Error!void {
        switch (self.*) {
            inline else => |*sink| try sink.field(key, value),
        }
    }
};

fn describe(fasta_path: []const u8, computed: *const ComputedStats, sink: *Sink) std.Io.Writer.Error!void {
    const path = if (isStdin(fasta_path)) "stdin" else fasta_path;
    const lengths = &computed.summary;
    try sink.section(.file);
    try sink.field("path", .{ .bytes = path });
    try sink.field("index", .{ .index = .{ .path = path, .source = computed.source } });
    try sink.field("size_bytes", .{ .count = computed.fasta_size });
    try sink.section(.lengths);
    try sink.field("records", .{ .count = lengths.record_count });
    try sink.field("total_symbols", .{ .count = lengths.total_symbols });
    try sink.field("shortest_length", .{ .count = lengths.shortest_length });
    try sink.field("shortest_name", .{ .bytes = computed.shortest_name });
    try sink.field("longest_length", .{ .count = lengths.longest_length });
    try sink.field("longest_name", .{ .bytes = computed.longest_name });
    try sink.field("mean", .{ .count = lengths.mean });
    try sink.field("q1", .{ .count = lengths.q1 });
    try sink.field("median", .{ .count = lengths.median });
    try sink.field("q3", .{ .count = lengths.q3 });
    try sink.field("range", .{ .count = lengths.range });
    try sink.section(.nx);
    try describeMarks("", "", lengths.nx, lengths.aun_numerator, lengths.total_symbols, sink);
    try sink.section(.composition);
    try sink.field("type", .{ .word = switch (computed.composition) {
        .nucleotide => |nucleotide| nucleotide.type_name,
        .protein => "protein",
    } });
    try sink.field("percent_denominator", .{ .word = "total_symbols" });
    switch (computed.composition) {
        .nucleotide => |*nucleotide| try describeNucleotide(nucleotide, sink),
        .protein => |*protein| {
            for (PROTEIN_FIELDS, protein.categories) |field, count| try sink.field(field.key, .{ .share = count });
            try sink.field("gap", .{ .share = protein.gap });
            try sink.field("stop", .{ .share = protein.stop });
            try sink.field("invalid", .{ .share = protein.invalid });
        },
    }
    try sink.field("lowercase", .{ .share = computed.lowercase });
    if (computed.genome_size) |size| {
        try sink.section(.genome_size);
        try sink.field("genome_size", .{ .count = size });
        try sink.field("span_ratio", .{ .fixed = .{ .numerator = lengths.total_symbols, .denominator = size, .decimals = 4 } });
        try describeMarks("", "g", lengths.ngx, lengths.aun_numerator, size, sink);
    }
    if (computed.assembly) |*assembly| try describeAssembly(assembly, computed.genome_size, sink);
}

fn describeAssembly(assembly: *const Assembly, genome_size: ?u64, sink: *Sink) std.Io.Writer.Error!void {
    try sink.section(.assembly);
    try sink.field("gap_min_length", .{ .count = SHORTEST_GAP });
    try sink.field("gaps", .{ .count = assembly.gaps.count });
    try sink.field("gap_symbols", .{ .count = assembly.gaps.symbols });
    try sink.field("contigs", .{ .count = assembly.contigs.all.count });
    try sink.field("contig_symbols", .{ .count = assembly.contigs.all.symbols });
    try sink.field("longest_contig", .{ .count = assembly.longest });
    try describeMarks("contig_", "", assembly.nx, assembly.squares, assembly.contigs.all.symbols, sink);
    if (genome_size) |size| try describeMarks("contig_", "g", assembly.ngx, assembly.squares, size, sink);
    inline for (.{ "records", "contigs" }, .{ &assembly.records, &assembly.contigs }) |kind, pieces| {
        inline for (SIZE_MARKS, 0..) |mark, i| try sink.field(std.fmt.comptimePrint("{s}_at_least_{d}", .{ kind, mark }), .{ .tally = pieces.at_least[i] });
    }
}

fn describeMarks(comptime prefix: []const u8, comptime g: []const u8, marks: Marks, squares: u128, size: u64, sink: *Sink) std.Io.Writer.Error!void {
    inline for (.{ "n" ++ g ++ "50", "l" ++ g ++ "50", "n" ++ g ++ "90", "l" ++ g ++ "90" }, .{ marks.n50, marks.l50, marks.n90, marks.l90 }) |key, mark| {
        try sink.field(prefix ++ key, if (mark) |reached| .{ .count = reached } else .unavailable);
    }
    try sink.field(prefix ++ "aun" ++ g, if (size == 0) .unavailable else .{ .fixed = .{ .numerator = @intCast(squares), .denominator = size, .decimals = 2 } });
}

fn describeNucleotide(summary: *const NucleotideSummary, sink: *Sink) std.Io.Writer.Error!void {
    const keys = [_][]const u8{ "a", "c", "g", "t", "u", "n", "iupac_ambiguous", "gap", "stop", "invalid" };
    for (keys, summary.categories) |key, count| try sink.field(key, .{ .share = count });
    try sink.field("gc", if (summary.canonical == 0) .unavailable else .{ .percent = .{ .numerator = @as(i128, summary.gc_total) * 100, .denominator = summary.canonical, .decimals = 2 } });
    const skew = @as(i128, summary.categories[2]) - @as(i128, summary.categories[1]);
    try sink.field("gc_skew", if (summary.gc_total == 0) .unavailable else .{ .fixed = .{ .numerator = skew, .denominator = summary.gc_total, .decimals = 3 } });
}

fn writeValue(writer: *std.Io.Writer, value: Value) std.Io.Writer.Error!void {
    switch (value) {
        .count, .share => |count| try writer.print("{d}", .{count}),
        .tally => |tally| try writer.print("{d} {d}", .{ tally.count, tally.symbols }),
        .fixed, .percent => |fixed| try writeFixedSigned(writer, fixed.numerator, fixed.denominator, fixed.decimals),
        .word => |word| try writer.writeAll(word),
        .bytes => |bytes| try reporting.writeEscapedBytes(writer, bytes),
        .index => |index| if (index.source) |source| {
            try reporting.writeEscapedBytes(writer, index.path);
            try writer.writeAll(if (source == .zfi) ".zfi" else ".fai");
        } else try writer.writeAll("none"),
        .unavailable => try writer.writeAll("n/a"),
    }
}

const TextSink = struct {
    writer: *std.Io.Writer,
    total: u64,
    follows_output: bool,

    fn section(self: *TextSink, next: Section) std.Io.Writer.Error!void {
        if (self.follows_output) try self.writer.writeByte('\n');
        self.follows_output = true;
        try self.writer.print("{s}:\n", .{next.title()});
    }

    fn field(self: *TextSink, key: []const u8, value: Value) std.Io.Writer.Error!void {
        try self.writer.print("  {s}: ", .{key});
        try writeValue(self.writer, value);
        if (value == .share) {
            try self.writer.writeByte(' ');
            try writeFixedSigned(self.writer, @as(i128, value.share) * 100, self.total, 2);
        }
        try self.writer.writeAll(if (value == .share or value == .percent) "%\n" else "\n");
    }
};

const TableSink = struct {
    const REPORT = [_][]const u8{ "type", "records", "total_symbols", "shortest_length", "mean", "longest_length", "n50", "l50", "gc", "n" };
    const GENOME_SIZE = [_][]const u8{ "ng50", "lg50" };
    const ASSEMBLY = [_][]const u8{ "gaps", "contigs", "contig_n50", "contig_l50" };
    const COLUMNS = REPORT ++ GENOME_SIZE ++ ASSEMBLY;
    const CELL_BYTES = 48;

    writer: *std.Io.Writer,
    options: Options,
    cells: [COLUMNS.len][CELL_BYTES]u8 = undefined,
    used: [COLUMNS.len]usize = @splat(0),

    fn isShown(self: *const TableSink, column: usize) bool {
        if (column < REPORT.len) return true;
        return if (column < REPORT.len + GENOME_SIZE.len) self.options.genome_size != null else self.options.assembly;
    }

    fn writeHead(self: *const TableSink) std.Io.Writer.Error!void {
        try self.writer.writeAll("path");
        for (COLUMNS, 0..) |column, i| if (self.isShown(i)) try self.writer.print("\t{s}", .{column});
        try self.writer.writeByte('\n');
    }

    fn field(self: *TableSink, key: []const u8, value: Value) std.Io.Writer.Error!void {
        if (std.mem.eql(u8, key, "path")) return writeValue(self.writer, value);
        for (COLUMNS, &self.cells, &self.used) |column, *cell, *used| {
            if (!std.mem.eql(u8, key, column)) continue;
            var writer = std.Io.Writer.fixed(cell);
            try writeValue(&writer, value);
            used.* = writer.end;
        }
    }

    fn finish(self: *TableSink) std.Io.Writer.Error!void {
        for (&self.cells, self.used, 0..) |*cell, used, i| if (self.isShown(i)) try self.writer.print("\t{s}", .{if (used == 0) "n/a" else cell[0..used]});
        try self.writer.writeByte('\n');
    }
};

const JsonSink = struct {
    json: *std.json.Stringify,
    is_open: bool = false,

    fn section(self: *JsonSink, next: Section) std.Io.Writer.Error!void {
        if (self.is_open) try self.json.endObject();
        self.is_open = true;
        try self.json.objectField(@tagName(next));
        try self.json.beginObject();
    }

    fn field(self: *JsonSink, key: []const u8, value: Value) std.Io.Writer.Error!void {
        if (std.mem.eql(u8, key, "percent_denominator")) return;
        try self.json.objectField(key);
        switch (value) {
            .bytes => |bytes| try reporting.writeIdentifier(self.json, bytes),
            .index => |index| if (index.source) |source| try self.json.write(@tagName(source)) else try self.json.write(null),
            .unavailable => try self.json.write(null),
            .tally => |tally| {
                try self.json.beginObject();
                try self.json.objectField("count");
                try self.writeNumber(.{ .count = tally.count });
                try self.json.objectField("symbols");
                try self.writeNumber(.{ .count = tally.symbols });
                try self.json.endObject();
            },
            else => try self.writeNumber(value),
        }
    }

    fn writeNumber(self: *JsonSink, value: Value) std.Io.Writer.Error!void {
        var number: [TableSink.CELL_BYTES]u8 = undefined;
        var writer = std.Io.Writer.fixed(&number);
        try writeValue(&writer, value);
        try self.json.write(writer.buffered());
    }
};

const JsonBody = struct {
    fasta_path: []const u8,
    computed: *const ComputedStats,

    fn write(context: *const anyopaque, json: *std.json.Stringify) std.Io.Writer.Error!void {
        const self: *const JsonBody = @ptrCast(@alignCast(context));
        try json.beginObject();
        var sink = Sink{ .json = .{ .json = json } };
        try describe(self.fasta_path, self.computed, &sink);
        try json.endObject();
        try json.endObject();
    }
};

const ComputedStats = struct {
    summary: LengthSummary,
    lowercase: u64,
    composition: CompositionSummary,
    shortest_name: []u8,
    longest_name: []u8,
    fasta_size: u64,
    genome_size: ?u64,
    assembly: ?Assembly,
    source: ?index_format.LoadedIndex.IndexSource,

    fn deinit(self: *ComputedStats, allocator: std.mem.Allocator) void {
        allocator.free(self.shortest_name);
        allocator.free(self.longest_name);
    }
};

fn isStdin(fasta_path: []const u8) bool {
    return std.mem.eql(u8, fasta_path, "-");
}

fn cannotHaveIndex(io: std.Io, fasta_path: []const u8) bool {
    if (isStdin(fasta_path)) return true;
    const stat = std.Io.Dir.cwd().statFile(io, fasta_path, .{}) catch return false;
    return stat.kind != .file;
}

fn computeStats(allocator: std.mem.Allocator, io: std.Io, fasta_path: []const u8, options: Options, computed: *ComputedStats, buffer: []u8, diag: *Diagnostics) diagnostics.Error!void {
    computed.genome_size = options.genome_size;
    computed.assembly = null;
    if (cannotHaveIndex(io, fasta_path) or (options.assembly and !index_format.hasZfiBeside(io, fasta_path))) return computeWithoutIndex(allocator, io, fasta_path, options, computed, buffer, diag);
    const stream = allocator.create(index_format.EntryStream) catch return diag.oom(.reader_buffer);
    defer allocator.destroy(stream);
    const unblamed = diag.failure.*;
    stream.open(allocator, io, fasta_path, .automatic, diag.failure) catch |err| {
        if ((diag.failure.primary() orelse return err).code() != .@"index.not_found") return err;
        diag.failure.* = unblamed;
        return computeWithoutIndex(allocator, io, fasta_path, options, computed, buffer, diag);
    };
    defer stream.close();
    const index = &stream.index;
    const runs: []const fasta.NRun = if (options.assembly) try index.readNRuns(allocator, diag.failure) orelse {
        diag.failure.* = unblamed;
        return computeWithoutIndex(allocator, io, fasta_path, options, computed, buffer, diag);
    } else &.{};
    defer allocator.free(runs);
    diag.index_source = if (index.source == .zfi) .zfi else .fai;
    computed.source = index.source;
    computed.fasta_size = index.fasta_size;

    var population = Population{ .allocator = allocator, .diag = diag };
    defer population.deinit();
    if (stream.recordCount()) |count| {
        population.lengths.narrow.ensureTotalCapacityPrecise(allocator, count) catch return diag.oom(.lengths);
        while (true) {
            const block = try stream.nextLengths();
            if (block.len == 0) break;
            try population.lengths.appendBlock(allocator, block, diag);
        }
    }
    var letters: fasta.Letters = undefined;
    if (!try index.readLetters(&letters, diag.failure)) try scanLetters(allocator, io, fasta_path, stream, &population, &letters, buffer, diag);
    if (options.assembly) {
        var symbols: u64 = 0;
        for (runs) |run| symbols +|= run.length;
        if (symbols != letters.counts['N']) return diag.damagedRuns();
        computed.assembly = try .of(allocator, &population.lengths, runs, options.genome_size, diag);
    }
    computed.summary = try population.lengths.summarize(computed.genome_size, diag);
    if (index.source == .zfi) {
        try keepName(allocator, &population.shortest, try index.recordName(computed.summary.shortest_ordinal, diag.failure), diag);
        try keepName(allocator, &population.longest, try index.recordName(computed.summary.longest_ordinal, diag.failure), diag);
    }
    try finishStats(computed, &letters, &population, diag);
}

fn finishStats(computed: *ComputedStats, letters: *const fasta.Letters, population: *Population, diag: *Diagnostics) diagnostics.Error!void {
    const allocator = population.allocator;
    try checkTotal(computed.summary.total_symbols, letters.total(), diag);
    computed.composition = try summarizeComposition(letters, computed.summary.total_symbols, diag);
    computed.lowercase = letters.lowercase;
    computed.shortest_name = population.shortest.toOwnedSlice(allocator) catch return diag.oom(.retained_names);
    computed.longest_name = population.longest.toOwnedSlice(allocator) catch {
        allocator.free(computed.shortest_name);
        return diag.oom(.retained_names);
    };
    diag.failure.work_complete = true;
}

const Population = struct {
    allocator: std.mem.Allocator,
    diag: *Diagnostics,
    lengths: Lengths = .{},
    shortest: std.ArrayList(u8) = .empty,
    longest: std.ArrayList(u8) = .empty,
    fewest: u64 = std.math.maxInt(u64),
    most: u64 = 0,

    fn deinit(self: *Population) void {
        self.lengths.deinit(self.allocator);
        self.shortest.deinit(self.allocator);
        self.longest.deinit(self.allocator);
    }

    fn add(self: *Population, length: u64, name: []const u8) diagnostics.Error!void {
        try self.lengths.append(self.allocator, length, self.diag);
        if (length < self.fewest) {
            self.fewest = length;
            try keepName(self.allocator, &self.shortest, name, self.diag);
        }
        if (length > self.most) {
            self.most = length;
            try keepName(self.allocator, &self.longest, name, self.diag);
        }
    }

    fn addScanned(self: *Population, record: fasta.ScannedRecord) !void {
        try self.add(record.seq_len, record.name);
    }
};

fn computeWithoutIndex(allocator: std.mem.Allocator, io: std.Io, fasta_path: []const u8, options: Options, computed: *ComputedStats, buffer: []u8, diag: *Diagnostics) diagnostics.Error!void {
    diag.index_source = .fasta;
    const from_stdin = isStdin(fasta_path);
    diag.failure.sources.set(.fasta, if (from_stdin) .{ .label = .{ .borrowed = "stdin" }, .kind = .stream } else .{ .label = .{ .borrowed = fasta_path }, .kind = .path });
    const file = if (from_stdin) std.Io.File.stdin() else platform.openWithoutWaiting(io, fasta_path) catch |err| return diag.fail(diagnostics.openFailure(err), .open, .fasta, null, err);
    defer if (!from_stdin) file.close(io);
    const stat = file.stat(io) catch |err| return diag.fail(.{ .@"io.stat_failed" = {} }, .stat, .fasta, null, err);
    if (stat.kind == .directory) return diag.fail(.{ .@"io.invalid_path" = .{ .reason = .directory } }, .stat, .fasta, null, null);
    const counter = allocator.create(fasta.LetterCounter) catch return diag.oom(.reader_buffer);
    defer allocator.destroy(counter);
    counter.* = .{ .allocator = allocator, .n_runs = if (options.assembly) .empty else null, .n_runs_limit = std.math.maxInt(usize), .shortest_run = SHORTEST_GAP };
    defer counter.deinit();
    var population = Population{ .allocator = allocator, .diag = diag };
    defer population.deinit();
    var reader = file.readerStreaming(io, &.{});
    const count = indexer.scanFastaReader(allocator, &reader.interface, buffer, .{ .require_initial_header = true, .refuse_damage = true, .letters = counter, .failure = diag.failure }, &population, Population.addScanned) catch |err| {
        diagnostics.retainReaderCause(diag.failure, &reader);
        if (diag.failure.primary()) |primary| return diagnostics.metadata(primary.code()).returned_error;
        return diag.fail(.{ .@"internal.consistency_failed" = .{ .component = .stats, .check = .codec_state } }, .scan, .fasta, null, err);
    };
    if (count == 0) return diag.fail(.{ .@"index.no_indexable_records" = {} }, .scan, .fasta, null, null);
    const letters = counter.finish();
    if (letters.counts['>'] != 0) return diag.fail(.{ .@"fasta.sequence_header_marker" = {} }, .scan, .fasta, null, null);
    computed.source = null;
    computed.fasta_size = reader.logicalPos();
    if (options.assembly) {
        const runs = counter.n_runs orelse return diag.fail(.{ .@"usage.option_requires" = .{ .option = .assembly, .required = .nucleotides } }, .scan, .fasta, null, null);
        computed.assembly = try .of(allocator, &population.lengths, runs.items, options.genome_size, diag);
    }
    computed.summary = try population.lengths.summarize(computed.genome_size, diag);
    try finishStats(computed, letters, &population, diag);
}

fn keepName(allocator: std.mem.Allocator, kept: *std.ArrayList(u8), name: []const u8, diag: *Diagnostics) diagnostics.Error!void {
    kept.clearRetainingCapacity();
    kept.appendSlice(allocator, name) catch return diag.oom(.retained_names);
}

fn scanLetters(allocator: std.mem.Allocator, io: std.Io, fasta_path: []const u8, stream: *index_format.EntryStream, population: *Population, letters: *fasta.Letters, buffer: []u8, diag: *Diagnostics) diagnostics.Error!void {
    const counter = allocator.create(fasta.LetterCounter) catch return diag.oom(.reader_buffer);
    defer allocator.destroy(counter);
    counter.* = .{ .allocator = allocator };
    var reader = BoundedFastaReader{ .io = io, .file = stream.index.fasta_file, .file_size = stream.index.fasta_size, .buffer = buffer, .diag = diag };
    var in_file_order = true;
    var previous_offset: u64 = 0;
    while (try stream.next()) |entry| {
        const record = entry.record;
        try population.add(record.seq_len, entry.name);
        if (!in_file_order or record.seq_offset < previous_offset) {
            in_file_order = false;
            continue;
        }
        previous_offset = record.seq_offset;
        diag.record = entry.ordinal;
        try scanRecord(&reader, record, counter);
    }
    diag.record = null;
    if (!in_file_order) {
        counter.* = .{ .allocator = allocator };
        try scanOutOfOrder(allocator, io, fasta_path, buffer, counter, diag);
    }
    letters.* = counter.finish().*;
}

fn scanOutOfOrder(allocator: std.mem.Allocator, io: std.Io, fasta_path: []const u8, buffer: []u8, counter: *fasta.LetterCounter, diag: *Diagnostics) diagnostics.Error!void {
    var path_buffer: [std.Io.Dir.max_path_bytes]u8 = undefined;
    const fai_path = std.fmt.bufPrint(&path_buffer, "{s}.fai", .{fasta_path}) catch return diag.consistency(.reader_buffer);
    var index = try index_format.loadIndex(allocator, io, fasta_path, .{ .fai = fai_path }, .stats_scan, diag.failure);
    defer index.deinit();
    const order = allocator.alloc(u128, index.records.len()) catch return diag.oom(.traversal_order);
    defer allocator.free(order);
    for (order, 0..) |*key, i| key.* = @as(u128, index.records.get(i).seq_offset) << 64 | i;
    sortKeys(u128, order);
    var reader = BoundedFastaReader{ .io = io, .file = index.fasta_file, .file_size = index.fasta_size, .buffer = buffer, .diag = diag };
    for (order) |key| {
        const ordinal: usize = @intCast(key & std.math.maxInt(u64));
        diag.record = ordinal + 1;
        try scanRecord(&reader, index.records.get(ordinal), counter);
    }
    diag.record = null;
}

fn checkTotal(indexed: u64, observed: u64, diag: *Diagnostics) diagnostics.Error!void {
    if (observed != indexed) return diag.fail(.{ .@"pair.total_length_mismatch" = .{
        .indexed_total = indexed,
        .observed_total = observed,
    } }, .scan, if (diag.index_source == .zfi) .zfi else .fasta, null, null);
}

fn writeReport(writer: *std.Io.Writer, fasta_path: []const u8, computed: *const ComputedStats, options: Options, diag: *Diagnostics) diagnostics.Error!void {
    const output = if (diag.output_source == .stdout) &diag.failure.outputs.stdout else &diag.failure.outputs.file;
    output.state = .streaming;
    output.may_be_partial = true;
    renderReport(writer, fasta_path, computed, options, diag.failure) catch |err| return diag.fail(.{ .@"io.write_failed" = {} }, .write, diag.output_source, null, err);
}

fn renderReport(writer: *std.Io.Writer, fasta_path: []const u8, computed: *const ComputedStats, options: Options, failure: *diagnostics.Failure) std.Io.Writer.Error!void {
    switch (options.format) {
        .text => {
            var sink = Sink{ .text = .{ .writer = writer, .total = computed.summary.total_symbols, .follows_output = options.follows_output } };
            try describe(fasta_path, computed, &sink);
        },
        .table => {
            var sink = Sink{ .table = .{ .writer = writer, .options = options } };
            if (!options.follows_output) try sink.table.writeHead();
            try describe(fasta_path, computed, &sink);
            try sink.table.finish();
        },
        .json => {
            failure.succeed();
            const body = JsonBody{ .fasta_path = fasta_path, .computed = computed };
            try reporting.writeJson(writer, failure, .{ .version = options.producer_version, .accepted = true, .stats = .{ .context = &body, .write = JsonBody.write } });
        },
    }
}

const STATS_READ_BUFFER_BYTES: usize = 256 * 1024;

const BoundedFastaReader = struct {
    io: std.Io,
    file: std.Io.File,
    file_size: u64,
    buffer: []u8,
    start: u64 = 0,
    len: usize = 0,
    diag: *Diagnostics,

    fn read(self: *BoundedFastaReader, offset: u64, limit: u64) diagnostics.Error![]const u8 {
        if (self.buffer.len == 0) return self.diag.consistency(.reader_buffer);
        if (limit == 0) return self.diag.consistency(.traversal_position);
        if (offset >= self.file_size) return self.diag.span(@as(u128, offset) + 1, self.file_size, null);

        const buffered_end = std.math.add(u64, self.start, self.len) catch return self.diag.consistency(.traversal_position);
        if (offset >= self.start and offset < buffered_end) {
            const relative: usize = @intCast(offset - self.start);
            const available = self.len - relative;
            const take: usize = @intCast(@min(@as(u64, available), limit));
            return self.buffer[relative..][0..take];
        }

        const wanted: usize = @intCast(@min(@as(u64, self.buffer.len), self.file_size - offset));
        const got = std.Io.File.readPositionalAll(
            self.file,
            self.io,
            self.buffer[0..wanted],
            offset,
        ) catch |err| return self.diag.read(offset, wanted, null, err);
        if (got != wanted) return self.diag.read(offset, wanted, got, null);
        self.start = offset;
        self.len = got;
        const take: usize = @intCast(@min(@as(u64, got), limit));
        return self.buffer[0..take];
    }
};

fn scanRecord(reader: *BoundedFastaReader, rec: IndexRecord, counter: *fasta.LetterCounter) diagnostics.Error!void {
    if (rec.seq_len == 0) return;
    if (rec.line_bases == 0 or rec.line_bytes < rec.line_bases) return reader.diag.consistency(.traversal_position);

    const last_base = rec.seq_len - 1;
    const line = last_base / rec.line_bases;
    const column = last_base % rec.line_bases;
    const line_offset = std.math.mul(u64, line, rec.line_bytes) catch return reader.diag.consistency(.traversal_position);
    const last_offset = std.math.add(u64, line_offset, column) catch return reader.diag.consistency(.traversal_position);
    const span_len = std.math.add(u64, last_offset, 1) catch return reader.diag.consistency(.traversal_position);
    const span_end = std.math.add(u64, rec.seq_offset, span_len) catch return reader.diag.consistency(.traversal_position);
    if (span_end > reader.file_size) return reader.diag.span(span_end, reader.file_size, null);

    var offset = rec.seq_offset;
    while (offset < span_end) {
        const data = try reader.read(offset, span_end - offset);
        counter.add(data, fasta.countBases(data), 0) catch return reader.diag.oom(.n_runs);
        offset += data.len;
    }
}

fn testIndexRecord(seq_offset: u64, seq_len: u64, line_bases: u32, line_bytes: u32) IndexRecord {
    return .{
        .name_offset = 0,
        .name_len = 0,
        .seq_offset = seq_offset,
        .seq_len = seq_len,
        .line_bases = line_bases,
        .line_bytes = line_bytes,
    };
}

fn checkStatsAllocationFailure(allocator: std.mem.Allocator, path: []const u8, options: Options, seen: *u64) !void {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.stats);
    var diag = Diagnostics{ .failure = &failure, .output_source = .output };
    var computed: ComputedStats = undefined;
    var buffer: [STATS_READ_BUFFER_BYTES]u8 = undefined;
    computeStats(allocator, std.testing.io, path, options, &computed, &buffer, &diag) catch |err| {
        try recordStatsAllocationFailure(err, &failure, seen);
        return error.OutOfMemory;
    };
    defer computed.deinit(allocator);
    var writer = std.Io.Writer.fixed(buffer[0..8192]);
    try writeReport(&writer, path, &computed, .{}, &diag);
    try std.testing.expect(failure.work_complete and !failure.complete);
    try std.testing.expect(std.mem.indexOf(u8, writer.buffered(), "Composition:\n") != null);
}

fn recordStatsAllocationFailure(err: diagnostics.Error, failure: *const diagnostics.Failure, seen: *u64) !void {
    try std.testing.expectEqual(error.OutOfMemory, err);
    try std.testing.expectEqual(diagnostics.Code.@"resource.out_of_memory", failure.primary().?.code());
    const role = failure.primary().?.details.@"resource.out_of_memory".allocation_role;
    seen.* |= @as(u64, 1) << @intCast(@intFromEnum(role));
    try std.testing.expect(!failure.work_complete);
    try std.testing.expectEqual(.not_started, failure.outputs.file.state);
}

test "[integration] - [stats composition]: scans uniform line-ending variants" {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.stats);
    var diag = Diagnostics{ .failure = &failure };
    const Case = struct {
        bytes: []const u8,
        record: IndexRecord,
    };
    const cases = [_]Case{
        .{
            .bytes = "prefixACGT\nacgt\nNN",
            .record = testIndexRecord(6, 10, 4, 5),
        },
        .{
            .bytes = "xACGT\r\nacgt\r\nNN\r\nsuffix",
            .record = testIndexRecord(1, 10, 4, 6),
        },
    };
    const buffer_sizes = [_]usize{ 1, 2, 3, 4, 5, 6, 7, 15, 16, 17, 32, 33 };

    for (cases) |case| {
        var tmp = std.testing.tmpDir(.{});
        defer tmp.cleanup();
        const file = try tmp.dir.createFile(std.testing.io, "source.fa", .{ .read = true });
        defer file.close(std.testing.io);
        try std.Io.File.writeStreamingAll(file, std.testing.io, case.bytes);
        for (buffer_sizes) |buffer_size| {
            var letters = fasta.LetterCounter{ .allocator = std.testing.allocator };
            var storage: [33]u8 = undefined;
            var reader = BoundedFastaReader{
                .io = std.testing.io,
                .file = file,
                .file_size = case.bytes.len,
                .buffer = storage[0..buffer_size],
                .diag = &diag,
            };

            try scanRecord(&reader, case.record, &letters);
            const found = letters.finish();
            try std.testing.expectEqual(@as(u64, 10), found.total());
            try std.testing.expectEqual(@as(u64, 4), found.lowercase);
            try std.testing.expectEqual(@as(u64, 2), found.counts['A']);
            try std.testing.expectEqual(@as(u64, 2), found.counts['N']);
        }
    }
}

test "[integration] - [stats composition]: excludes bytes outside indexed spans" {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.stats);
    var diag = Diagnostics{ .failure = &failure };
    const bytes = ">one\nAC\nGT\n>two\nTT\n";
    const buffer_sizes = [_]usize{ 3, 32 };
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();
    const file = try tmp.dir.createFile(std.testing.io, "source.fa", .{ .read = true });
    defer file.close(std.testing.io);
    try std.Io.File.writeStreamingAll(file, std.testing.io, bytes);
    for (buffer_sizes) |buffer_size| {
        var storage: [32]u8 = undefined;
        var letters = fasta.LetterCounter{ .allocator = std.testing.allocator };
        var reader = BoundedFastaReader{
            .io = std.testing.io,
            .file = file,
            .file_size = bytes.len,
            .buffer = storage[0..buffer_size],
            .diag = &diag,
        };

        try scanRecord(&reader, testIndexRecord(5, 4, 2, 3), &letters);
        try scanRecord(&reader, testIndexRecord(16, 2, 2, 3), &letters);
        const found = letters.finish();

        try std.testing.expectEqual(@as(u64, 6), found.total());
        try std.testing.expectEqual(@as(u64, 1), found.counts['A']);
        try std.testing.expectEqual(@as(u64, 1), found.counts['C']);
        try std.testing.expectEqual(@as(u64, 1), found.counts['G']);
        try std.testing.expectEqual(@as(u64, 3), found.counts['T']);
        try std.testing.expectEqual(@as(u64, 0), found.counts['>']);
    }
}

test "[failure] - [stats composition]: rejects invalid uniform geometry" {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.stats);
    var diag = Diagnostics{ .failure = &failure };
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();
    const file = try tmp.dir.createFile(std.testing.io, "source.fa", .{});
    defer file.close(std.testing.io);
    try std.Io.File.writeStreamingAll(file, std.testing.io, "ACGT");
    var storage: [2]u8 = undefined;
    var letters = fasta.LetterCounter{ .allocator = std.testing.allocator };
    var reader = BoundedFastaReader{
        .io = std.testing.io,
        .file = file,
        .file_size = 4,
        .buffer = &storage,
        .diag = &diag,
    };
    const invalid = [_]IndexRecord{
        testIndexRecord(0, 1, 0, 0),
        testIndexRecord(0, 1, 2, 1),
        testIndexRecord(0, 5, 5, 6),
        testIndexRecord(std.math.maxInt(u64), 1, 1, 1),
        testIndexRecord(0, std.math.maxInt(u64), 1, std.math.maxInt(u32)),
    };

    for (invalid) |record| {
        failure.reset(.stats);
        const expected: diagnostics.Error = if (record.seq_offset == 0 and record.seq_len == 5) error.InvalidIndex else error.Internal;
        try std.testing.expectError(expected, scanRecord(&reader, record, &letters));
        const primary = failure.primary().?;
        if (expected == error.InvalidIndex) {
            const detail = primary.details.@"index.sequence_span_out_of_bounds";
            try std.testing.expectEqual(@as(u128, 5), detail.required_end);
            try std.testing.expectEqual(@as(u64, 4), detail.source_bytes);
        } else {
            try std.testing.expectEqual(diagnostics.Check.traversal_position, primary.details.@"internal.consistency_failed".check);
        }
    }
}

test "[failure] - [stats composition]: propagates positional read failure" {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.stats);
    var diag = Diagnostics{ .failure = &failure };
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();
    const file = try tmp.dir.createFile(std.testing.io, "source.fa", .{ .read = true });
    std.Io.File.writeStreamingAll(file, std.testing.io, "A") catch |err| {
        file.close(std.testing.io);
        return err;
    };
    file.close(std.testing.io);

    var storage: [1]u8 = undefined;
    var reader = BoundedFastaReader{
        .io = std.testing.io,
        .file = file,
        .file_size = 1,
        .buffer = &storage,
        .diag = &diag,
    };

    try std.testing.expectError(error.Io, reader.read(0, 1));
}

test "[property] - [stats lengths]: narrow and widened lengths sort and summarize as u64" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(0x1e9);
    const random = prng.random();
    for ([_]bool{ false, true }) |widen| {
        for ([_]usize{ 1, 2, 7, 4095, 4096, 9000 }) |count| {
            var failure: diagnostics.Failure = undefined;
            failure.reset(.stats);
            var diag = Diagnostics{ .failure = &failure };
            var lengths: Lengths = .{};
            defer lengths.deinit(allocator);
            const reference = try allocator.alloc(u64, count);
            defer allocator.free(reference);
            for (reference, 0..) |*value, i| {
                value.* = if (widen and i == count / 2) (1 << 40) + random.uintLessThan(u64, 1000) else random.uintLessThan(u64, 1 << 30);
                try lengths.append(allocator, value.*, &diag);
            }
            const expected = try summarizeLengths(u64, reference, null, &diag);
            const actual = try lengths.summarize(null, &diag);
            try std.testing.expectEqualDeep(expected, actual);
            try std.testing.expect(std.sort.isSorted(u64, reference, {}, std.sort.asc(u64)));
            if (widen) {
                try std.testing.expectEqualSlices(u64, reference, lengths.wide.items);
            } else {
                for (reference, lengths.narrow.items) |want, got| try std.testing.expectEqual(want, got);
            }
        }
    }
}

test "[property] - [stats lengths]: quartiles and Nx match a direct reference" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(0x4e78);
    const random = prng.random();
    for ([_]usize{ 1, 2, 3, 4, 5, 10, 11, 101, 1000 }) |count| {
        var failure: diagnostics.Failure = undefined;
        failure.reset(.stats);
        var diag = Diagnostics{ .failure = &failure };
        const lengths = try allocator.alloc(u64, count);
        defer allocator.free(lengths);
        for (lengths) |*value| value.* = random.intRangeAtMost(u64, 1, if (random.boolean()) 20 else 1_000_000);
        const sorted = try allocator.dupe(u64, lengths);
        defer allocator.free(sorted);
        std.mem.sort(u64, sorted, {}, std.sort.asc(u64));
        var total: u64 = 0;
        for (sorted) |value| total += value;
        const genome_size = random.intRangeAtMost(u64, 1, total * 2);
        const summary = try summarizeLengths(u64, lengths, genome_size, &diag);

        const median = struct {
            fn of(values: []const u64) u64 {
                const n = values.len;
                if (n % 2 == 1) return values[n / 2];
                return @intCast((@as(u128, values[n / 2 - 1]) + values[n / 2]) / 2);
            }
        }.of;
        try std.testing.expectEqual(median(sorted), summary.median);
        const half = count / 2;
        try std.testing.expectEqual(if (count == 1) sorted[0] else median(sorted[0..half]), summary.q1);
        try std.testing.expectEqual(if (count == 1) sorted[0] else median(sorted[count - half ..]), summary.q3);
        for ([_]u64{ total, genome_size }, [_]Marks{ summary.nx, summary.ngx }) |size, marks| {
            for ([_]u8{ 50, 90 }) |percent| {
                var held: u128 = 0;
                const rank: ?usize = for (1..count + 1) |rank| {
                    held += sorted[count - rank];
                    if (held * 100 >= @as(u128, size) * percent) break rank;
                } else null;
                try std.testing.expectEqual(rank, if (percent == 50) marks.l50 else marks.l90);
                try std.testing.expectEqual(if (rank) |reached| sorted[count - reached] else null, if (percent == 50) marks.n50 else marks.n90);
            }
        }
    }
}

test "[property] - [stats lengths]: in-place sort matches a reference sort" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(0x50a7);
    const random = prng.random();
    inline for (.{ u32, u64, u128 }) |T| {
        for ([_]usize{ 0, 1, 32, 33, 257, 5000 }) |count| {
            for ([_]T{ 1, 40, 70_000, std.math.maxInt(T) }) |bound| {
                const keys = try allocator.alloc(T, count);
                defer allocator.free(keys);
                const expected = try allocator.alloc(T, count);
                defer allocator.free(expected);
                for (keys, expected) |*key, *want| {
                    key.* = random.uintAtMost(T, bound);
                    want.* = key.*;
                }
                std.mem.sortUnstable(T, expected, {}, std.sort.asc(T));
                sortKeys(T, keys);
                try std.testing.expectEqualSlices(T, expected, keys);
            }
        }
    }
}

test "[edge] - [stats lengths]: computes a near-maximum median without overflow" {
    const near_max = [_]u64{ std.math.maxInt(u64) - 1, std.math.maxInt(u64) };

    try std.testing.expectEqual(std.math.maxInt(u64) - 1, medianSorted(u64, &near_max));
}

test "[failure] - [stats lengths]: rejects total-symbol overflow" {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.stats);
    var diag = Diagnostics{ .failure = &failure };
    var lengths = [_]u64{ std.math.maxInt(u64), 1 };

    try std.testing.expectError(error.CountOverflow, summarizeLengths(u64, &lengths, null, &diag));
    const primary = failure.primary().?;
    const detail = primary.details.@"resource.count_overflow";
    try std.testing.expectEqual(diagnostics.Counter.total_symbols, detail.counter);
    try std.testing.expectEqual(@as(?u128, std.math.maxInt(u64)), detail.current);
    try std.testing.expectEqual(@as(?u128, 1), detail.increment);
    try std.testing.expectEqual(@as(?u64, 2), primary.at.record);
    try std.testing.expectEqual(@as(?diagnostics.SourceId, .zfi), primary.at.source);
}

test "[edge] - [stats lengths]: accumulates and formats auN above u64" {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.stats);
    var diag = Diagnostics{ .failure = &failure };
    const length: u64 = 1 << 32;
    var lengths = [_]u64{ length, length };
    const summary = try summarizeLengths(u64, &lengths, null, &diag);
    try std.testing.expectEqual(@as(u64, 1) << 33, summary.total_symbols);
    try std.testing.expectEqual(@as(u128, 1) << 65, summary.aun_numerator);

    var buffer: [32]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try writeFixedUnsigned(&writer, summary.aun_numerator, summary.total_symbols, 2);
    try std.testing.expectEqualStrings("4294967296.00", writer.buffered());
}

test "[unit] - [stats report]: rounds fixed decimals exactly" {
    var buffer: [64]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try writeFixedUnsigned(&writer, 100, 32, 2);
    try writer.writeByte(' ');
    try writeFixedUnsigned(&writer, 200, 3, 2);
    try writer.writeByte(' ');
    try writeFixedUnsigned(&writer, 226, 16, 2);
    try writer.writeByte(' ');
    try writeFixedSigned(&writer, -30, 32, 3);
    try writer.writeByte(' ');
    try writeFixedSigned(&writer, -1, 10_000, 3);

    try std.testing.expectEqualStrings("3.13 66.67 14.13 -0.938 0.000", writer.buffered());
}

test "[failure] - [stats report]: propagates a full destination" {
    const summary = LengthSummary{
        .record_count = 1,
        .total_symbols = 4,
        .shortest_length = 4,
        .longest_length = 4,
        .shortest_ordinal = 0,
        .longest_ordinal = 0,
        .mean = 4,
        .q1 = 4,
        .median = 4,
        .q3 = 4,
        .range = 0,
        .nx = .{ .n50 = 4, .l50 = 1, .n90 = 4, .l90 = 1 },
        .ngx = .{},
        .aun_numerator = 16,
    };
    var letters = fasta.Letters{};
    letters.counts['A'] = 4;
    for (std.enums.values(Format)) |format| {
        var failure: diagnostics.Failure = undefined;
        failure.reset(.stats);
        var diag = Diagnostics{ .failure = &failure };
        var name = "x".*;
        const computed = ComputedStats{ .summary = summary, .lowercase = 0, .composition = try summarizeComposition(&letters, 4, &diag), .shortest_name = &name, .longest_name = &name, .fasta_size = 8, .genome_size = null, .assembly = null, .source = .zfi };
        var buffer: [1]u8 = undefined;
        var writer = std.Io.Writer.fixed(&buffer);

        try std.testing.expectError(error.Io, writeReport(&writer, "x.fa", &computed, .{ .format = format }, &diag));
        try std.testing.expectEqual(diagnostics.Code.@"io.write_failed", failure.primary().?.code());
        try std.testing.expectEqual(error.WriteFailed, failure.primary().?.cause.?.zig);
        try std.testing.expect(failure.outputs.stdout.may_be_partial and !failure.complete);
        try std.testing.expectEqual(.not_attempted, failure.outputs.stdout.final_flush);
    }
}

test "[failure] - [stats composition]: rejects letters that do not fit the total" {
    var failure: diagnostics.Failure = undefined;
    var diag = Diagnostics{ .failure = &failure };
    var nucleotides = fasta.Letters{};
    nucleotides.counts['A'] = 5;
    var protein = fasta.Letters{};
    protein.counts['L'] = 5;
    var masked = fasta.Letters{ .lowercase = 5 };
    masked.counts['A'] = 4;
    for ([_]fasta.Letters{ nucleotides, protein, masked }) |letters| {
        failure.reset(.stats);
        try std.testing.expectError(error.Internal, summarizeComposition(&letters, 4, &diag));
        try std.testing.expectEqual(diagnostics.Check.composition_accounting, failure.primary().?.details.@"internal.consistency_failed".check);
    }
}

test "[failure] - [stats composition]: retains read causes, short counts and original record" {
    const Fault = struct {
        fn read(_: ?*anyopaque, _: std.Io.File, _: []const []u8, _: u64) std.Io.File.ReadPositionalError!usize {
            return error.InputOutput;
        }
        fn short(_: ?*anyopaque, _: std.Io.File, _: []const []u8, _: u64) std.Io.File.ReadPositionalError!usize {
            return 0;
        }
    };
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();
    const file = try tmp.dir.createFile(std.testing.io, "reader.fa", .{ .read = true });
    defer file.close(std.testing.io);
    for (0..2) |i| {
        var failure: diagnostics.Failure = undefined;
        failure.reset(.stats);
        var diag = Diagnostics{ .failure = &failure, .record = 7 };
        var vtable = std.testing.io.vtable.*;
        vtable.fileReadPositional = if (i == 0) Fault.read else Fault.short;
        var storage: [8]u8 = undefined;
        var reader = BoundedFastaReader{ .io = .{ .userdata = std.testing.io.userdata, .vtable = &vtable }, .file = file, .file_size = 16, .buffer = &storage, .diag = &diag };
        try std.testing.expectError(error.Io, reader.read(3, 2));
        const primary = failure.primary().?;
        try std.testing.expectEqual(@as(?u64, 3), primary.at.location.offset);
        try std.testing.expectEqual(@as(?u64, 7), primary.at.record);
        try std.testing.expectEqual(@as(?diagnostics.SourceId, .fasta), primary.at.source);
        if (i == 0) {
            try std.testing.expectEqual(diagnostics.Code.@"io.read_failed", primary.code());
            try std.testing.expectEqual(error.InputOutput, primary.cause.?.zig);
            try std.testing.expectEqual(@as(?u64, 8), primary.details.@"io.read_failed".requested_bytes);
        } else {
            try std.testing.expectEqual(diagnostics.Code.@"io.unexpected_eof", primary.code());
            const detail = primary.details.@"io.unexpected_eof".exact;
            try std.testing.expectEqual(@as(u64, 8), detail.requested_bytes);
            try std.testing.expectEqual(@as(u64, 0), detail.received_bytes);
            try std.testing.expect(primary.cause == null);
        }
    }
}

test "[failure] - [stats diagnostics]: reports the indexed and observed totals" {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.stats);
    var diag = Diagnostics{ .failure = &failure };
    try std.testing.expectError(error.InvalidIndex, checkTotal(10, 9, &diag));
    const detail = failure.primary().?.details.@"pair.total_length_mismatch";
    try std.testing.expectEqual(@as(u64, 10), detail.indexed_total);
    try std.testing.expectEqual(@as(u64, 9), detail.observed_total);
    try std.testing.expect(failure.primary().?.at.record == null);
}

test "[failure] - [stats diagnostics]: releases required lengths and unsorted traversal storage" {
    var seen: u64 = 0;
    try std.testing.checkAllAllocationFailures(std.testing.allocator, checkStatsAllocationFailure, .{ "tests/data/simple.fasta", .{}, &seen });
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();
    const directory = try tmp.dir.realPathFileAlloc(std.testing.io, ".", std.testing.allocator);
    defer std.testing.allocator.free(directory);
    const path = try std.fs.path.join(std.testing.allocator, &.{ directory, "unsorted.fa" });
    defer std.testing.allocator.free(path);
    const file = try tmp.dir.createFile(std.testing.io, "unsorted.fa", .{});
    try std.Io.File.writeStreamingAll(file, std.testing.io, ">one\nA\n>two\nC\n");
    file.close(std.testing.io);
    const fai = try tmp.dir.createFile(std.testing.io, "unsorted.fa.fai", .{});
    try std.Io.File.writeStreamingAll(fai, std.testing.io, "two\t1\t12\t1\t2\none\t1\t5\t1\t2\n");
    fai.close(std.testing.io);
    try std.testing.checkAllAllocationFailures(std.testing.allocator, checkStatsAllocationFailure, .{ path, .{}, &seen });
    try std.testing.expect(seen & (@as(u64, 1) << @intFromEnum(diagnostics.AllocationRole.lengths)) != 0);
    try std.testing.expect(seen & (@as(u64, 1) << @intFromEnum(diagnostics.AllocationRole.traversal_order)) != 0);
}

test "[failure] - [stats diagnostics]: releases the runs of N and the contigs" {
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();
    const directory = try tmp.dir.realPathFileAlloc(std.testing.io, ".", std.testing.allocator);
    defer std.testing.allocator.free(directory);
    const path = try std.fs.path.join(std.testing.allocator, &.{ directory, "gaps.fa" });
    defer std.testing.allocator.free(path);
    try tmp.dir.writeFile(std.testing.io, .{ .sub_path = "gaps.fa", .data = ">a\nACGTNNNNNNNNNNNNAC\n>b\nNNNNNNNNNNNACGNNNNNNNNNNG\n" });
    var seen: u64 = 0;
    for ([_]bool{ false, true }) |indexed| {
        if (indexed) {
            var failure: diagnostics.Failure = undefined;
            _ = try indexer.runIndex(std.testing.allocator, std.testing.io, .empty, path, .{}, &failure);
        }
        seen = 0;
        try std.testing.checkAllAllocationFailures(std.testing.allocator, checkStatsAllocationFailure, .{ path, .{ .assembly = true, .genome_size = 30 }, &seen });
        for ([_]diagnostics.AllocationRole{ .n_runs, .lengths, .retained_names }) |role| try std.testing.expect(seen & (@as(u64, 1) << @intFromEnum(role)) != 0);
    }
}
