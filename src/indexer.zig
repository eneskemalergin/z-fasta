//! Builds `.zfi` and `.fai` indexes in one pass through a 256 KiB reader. A header starts with `>`
//! at line start; names and bases follow `fasta.zig`. Empty records are skipped; every other record
//! is kept, duplicate names included. A record is uniform when all lines but the last share one
//! width; any other layout gets a side table of line runs, and `--emit-fai` rejects it. Dense runs
//! of lines are checked in vector blocks; the first odd byte drops back to the line parser. Memory
//! does not grow with the records: a `.zfi` streams them to a staged file, and past a limit side
//! tables and name hashes wait in temporary files, the hashes in parts, from which the table of
//! names is built one part at a time. Those files lose their name at once, so a killed run leaves
//! none. Output is published only after re-checking the FASTA's size and mtime; `.fai` reaches
//! stdout once the whole file is accepted. A scanned record is valid until its callback ends.

const std = @import("std");
const builtin = @import("builtin");
const index_format = @import("index_format.zig");
const fasta = @import("fasta.zig");
const platform = @import("platform.zig");
const diagnostics = @import("diagnostics");

pub const INDEX_READ_BUFFER_BYTES = 256 * 1024;

pub const MAX_INDEX_NAME_LEN = fasta.MAX_NAME_BYTES;

const ScannedRecord = fasta.ScannedRecord;

const NameTable = index_format.NameTable;

const ScanOptions = struct {
    collect_side_tables: bool = false,
    require_initial_header: bool = false,
    letters: ?*fasta.LetterCounter = null,
    refuse_damage: bool = false,
    measures_lines: bool = true,
    failure: *diagnostics.Failure,
};

pub const Options = struct {
    emit_fai: bool = false,
};

pub const Result = struct { record_count: u32, foreign: ?fasta.Foreign = null };

pub fn scanFastaReader(
    allocator: std.mem.Allocator,
    reader: *std.Io.Reader,
    read_buf: []u8,
    options: ScanOptions,
    ctx: anytype,
    comptime emitRecord: fn (@TypeOf(ctx), ScannedRecord) anyerror!void,
) !u32 {
    try checkReadBufferSize(read_buf.len, options.failure);
    var state = RecordScanner{
        .allocator = allocator,
        .collect_side_tables = options.collect_side_tables,
        .letters = options.letters,
        .refuse_damage = options.refuse_damage,
        .measures_lines = options.measures_lines,
        .diag = .{ .failure = options.failure, .format = if (options.collect_side_tables) .zfi else .fai },
    };
    defer state.name.deinit(allocator);
    defer if (options.collect_side_tables) state.side_table.deinit(allocator);
    var record_count: u32 = 0;
    var emitter = CountedEmitter(@TypeOf(ctx), emitRecord){ .ctx = ctx, .record_count = &record_count, .diag = state.diag };
    const max_name_len: usize = MAX_INDEX_NAME_LEN;
    var file_offset: u64 = 0;
    var preamble = options.require_initial_header;
    var preamble_line_start: u64 = 0;

    while (true) {
        var read_diag = state.diag;
        read_diag.at = .{ .source = .fasta, .location = .{ .offset = file_offset } };
        const n = reader.readSliceShort(read_buf) catch |err| return read_diag.fail(diagnostics.readFailure(read_buf.len, null), .read, .fasta, err);
        if (n == 0) break;
        if (file_offset == 0) if (diagnostics.compressedInput(read_buf[0..n])) |found| return read_diag.fail(found.details, found.stage, .fasta, null);
        if (preamble) {
            for (read_buf[0..n], 0..) |byte, i| {
                const at = file_offset + i;
                switch (byte) {
                    ' ', '\t', '\r' => {},
                    '\n' => preamble_line_start = at + 1,
                    else => {
                        if (byte == '>' and at == preamble_line_start) {
                            preamble = false;
                            break;
                        }
                        read_diag.at.location.offset = at;
                        return read_diag.fail(.{ .@"index.initial_header_required" = .{ .byte = byte, .required_offset = preamble_line_start } }, .scan, .fasta, null);
                    },
                }
            }
        }
        const next_offset = std.math.add(u64, file_offset, n) catch return read_diag.fail(.{ .@"resource.count_overflow" = .{ .counter = .source_bytes, .max_value = std.math.maxInt(u64), .current = file_offset, .increment = n } }, .scan, .fasta, null);
        try state.processChunk(read_buf[0..n], file_offset, max_name_len, &emitter, @TypeOf(emitter).emit);
        file_offset = next_offset;
    }

    if (preamble) return state.diag.fail(.{ .@"fasta.no_records" = {} }, .scan, .fasta, null);

    if (state.active) {
        try state.emitRecord(&emitter, @TypeOf(emitter).emit);
    }

    return record_count;
}

pub fn scanFaiData(
    allocator: std.mem.Allocator,
    data: []const u8,
    writer: anytype,
) !u32 {
    var r = std.Io.Reader.fixed(data);
    var read_buf: [INDEX_READ_BUFFER_BYTES]u8 = undefined;
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    return scanFaiReader(allocator, &r, &read_buf, writer, .{ .failure = &failure });
}

pub fn runIndex(
    allocator: std.mem.Allocator,
    io: std.Io,
    environ: std.process.Environ,
    path: []const u8,
    options: Options,
    failure: *diagnostics.Failure,
) diagnostics.Error!Result {
    failure.reset(.index);
    failure.sources.set(.fasta, .{ .label = .{ .borrowed = path }, .kind = .path });
    failure.sources.set(.zfi, .{ .label = .{ .borrowed = path }, .kind = .path, .suffix = .zfi });
    failure.sources.set(.stdout, .{ .label = .{ .borrowed = "stdout" }, .kind = .stream });
    const diag = Diagnostics{ .failure = failure, .format = if (options.emit_fai) .fai else .zfi };
    const file = platform.openWithoutWaiting(io, path) catch |err| return failure.fail(.{
        .details = diagnostics.openFailure(err),
        .stage = .open,
        .at = .{ .source = .fasta },
        .cause = .{ .zig = err },
    });
    defer file.close(io);
    const stat = file.stat(io) catch |err| return failure.fail(.{ .details = .{ .@"io.stat_failed" = {} }, .stage = .stat, .at = .{ .source = .fasta }, .cause = .{ .zig = err } });
    if (stat.kind != .file) return failure.fail(.{ .details = .{ .@"io.invalid_path" = .{ .reason = if (stat.kind == .directory) .directory else .not_regular_file } }, .stage = .stat, .at = .{ .source = .fasta } });
    if (stat.size == 0) return failure.fail(.{ .details = .{ .@"fasta.no_records" = {} }, .stage = .stat, .at = .{ .source = .fasta } });
    if (!options.emit_fai and stat.size > index_format.MAX_ZFI_SOURCE_BYTES) return failure.fail(.{ .details = .{ .@"resource.capacity_limit_exceeded" = .{ .capacity_role = .input_bytes, .limit = index_format.MAX_ZFI_SOURCE_BYTES, .required = .{ .exact = stat.size } } }, .stage = .stat, .at = .{ .source = .fasta } });
    const buffers = allocator.create(IndexBuffers) catch return diag.oom(.reader_buffer, @sizeOf(IndexBuffers));
    defer allocator.destroy(buffers);
    var reader = file.reader(io, &buffers.file_io);
    const count = (if (options.emit_fai) indexFai(allocator, io, environ, path, stat, &reader, buffers, diag) else indexZfi(allocator, io, environ, path, stat, &reader, buffers, diag)) catch |err| {
        if (failure.primary()) |primary| return diagnostics.metadata(primary.code()).returned_error;
        return failure.fail(.{ .details = .{ .@"internal.consistency_failed" = .{ .component = .indexer, .check = .codec_state } }, .stage = .scan, .at = .{ .source = .fasta }, .cause = .{ .zig = err } });
    };
    failure.work_complete = true;
    try failure.finishDeferred();
    failure.succeed();
    return .{ .record_count = count, .foreign = if (options.emit_fai) null else buffers.letters.finish().foreign() };
}

const FILE_IO_BUFFER_BYTES = 8 * 1024;
const INDEX_OUTPUT_BUFFER_BYTES = 64 * 1024;
const INDEX_PATH_BUFFER_BYTES = std.Io.Dir.max_path_bytes;

const IndexBuffers = struct {
    file_io: [FILE_IO_BUFFER_BYTES]u8,
    read: [INDEX_READ_BUFFER_BYTES]u8,
    path: [INDEX_PATH_BUFFER_BYTES]u8,
    output: OutputBuffers,
    letters: fasta.LetterCounter,
};
const OutputBuffers = [3][INDEX_OUTPUT_BUFFER_BYTES]u8;
const FAI_SPOOL_NAME_BUFFER_BYTES = 64;
const FAI_U64_DECIMAL_DIGITS = 20;
const FAI_SUFFIX_BUFFER_BYTES = 4 * (1 + FAI_U64_DECIMAL_DIGITS) + 1;
const FAI_SPOOL_CREATE_ATTEMPTS = 16;

const IndexReference = struct {
    source: ?diagnostics.SourceId = null,
    location: struct { offset: ?u64 = null } = .{},
    record: ?u64 = null,

    fn reference(self: @This()) diagnostics.Reference {
        return .{ .source = self.source, .location = .{ .offset = self.location.offset }, .record = self.record };
    }
};

const Diagnostics = struct {
    failure: *diagnostics.Failure,
    format: diagnostics.Format = .zfi,
    deferred: bool = false,
    at: IndexReference = .{ .source = .fasta },

    fn forRecord(self: @This(), record: ScannedRecord) @This() {
        var diag = self;
        diag.at = .{ .source = .fasta, .location = .{ .offset = record.header_offset }, .record = record.reference.record };
        return diag;
    }

    fn failReadAt(self: @This(), source: diagnostics.SourceId, offset: u64, requested: u64, received: ?u64, cause: ?anyerror) diagnostics.Error {
        @branchHint(.cold);
        var diag = self;
        diag.at = .{ .source = source, .location = .{ .offset = offset } };
        return diag.fail(diagnostics.readFailure(requested, received), .read, source, cause);
    }

    pub fn fail(self: @This(), details: diagnostics.Details, stage: diagnostics.Stage, source: diagnostics.SourceId, cause: ?anyerror) diagnostics.Error {
        @branchHint(.cold);
        const failure = self.failure;
        var at = self.at;
        if (at.source != source) at = .{};
        at.source = source;
        const diagnostic = diagnostics.Diagnostic{ .details = details, .stage = stage, .at = at.reference(), .cause = if (cause) |err| .{ .zig = err } else null };
        if (self.deferred) {
            failure.deferFailure(diagnostic);
            return diagnostics.metadata(diagnostic.code()).returned_error;
        }
        return failure.fail(diagnostic);
    }

    pub fn oom(self: @This(), role: diagnostics.AllocationRole, bytes: ?u64) error{OutOfMemory} {
        @branchHint(.cold);
        switch (self.failure.fail(.{ .details = .{ .@"resource.out_of_memory" = .{ .allocation_role = role, .requested_bytes = bytes } }, .stage = .allocate, .at = self.at.reference(), .cause = .{ .zig = error.OutOfMemory } })) {
            else => {},
        }
        return error.OutOfMemory;
    }

    pub fn capacity(self: @This(), role: diagnostics.CapacityRole, limit: u128, required: u128) diagnostics.Error {
        @branchHint(.cold);
        return self.fail(.{ .@"resource.capacity_limit_exceeded" = .{ .capacity_role = role, .limit = limit, .required = .{ .exact = required } } }, .allocate, self.at.source orelse .fasta, null);
    }

    pub fn consistency(self: @This(), check: diagnostics.Check) diagnostics.Error {
        @branchHint(.cold);
        return self.fail(.{ .@"internal.consistency_failed" = .{ .component = .indexer, .check = check } }, .scan, self.at.source orelse .fasta, null);
    }

    pub fn recordLimit(self: @This(), count: u64) diagnostics.Error {
        return self.fail(.{ .@"index.record_count_limit_exceeded" = .{ .record_count = .{ .exact = count }, .max_records = std.math.maxInt(u32), .format = self.format } }, .scan, .fasta, null);
    }
};

const RecordScanner = fasta.RecordScannerWith(Diagnostics);

fn CountedEmitter(comptime Ctx: type, comptime emitRecord: fn (Ctx, ScannedRecord) anyerror!void) type {
    return struct {
        ctx: Ctx,
        record_count: *u32,
        diag: Diagnostics,

        fn emit(self: *@This(), record: ScannedRecord) anyerror!void {
            if (self.record_count.* == std.math.maxInt(u32)) {
                @branchHint(.cold);
                return self.diag.forRecord(record).recordLimit(@as(u64, self.record_count.*) + 1);
            }
            try emitRecord(self.ctx, record);
            self.record_count.* += 1;
        }
    };
}

fn checkReadBufferSize(len: usize, failure: *diagnostics.Failure) !void {
    if (len == 0 or len > std.math.maxInt(u32)) {
        @branchHint(.cold);
        const diag = Diagnostics{ .failure = failure };
        if (len == 0) return diag.fail(.{ .@"usage.invalid_option_value" = .{ .option = .read_buffer, .expected = .nonempty_buffer } }, .scan, .fasta, null);
        return diag.capacity(.reader_buffer, std.math.maxInt(u32), len);
    }
}

const FaiEmitBuffer = struct {
    diag: Diagnostics,
    writer: *std.Io.Writer,
    buf: [INDEX_OUTPUT_BUFFER_BYTES]u8 = undefined,
    len: usize = 0,

    fn flush(self: *FaiEmitBuffer) !void {
        if (self.len == 0) return;
        self.writer.writeAll(self.buf[0..self.len]) catch |err| return self.diag.fail(.{ .@"io.write_failed" = {} }, .write, .fai_spool, err);
        self.len = 0;
    }

    fn emitRecord(self: *FaiEmitBuffer, record: ScannedRecord) !void {
        if (!record.uses_uniform_formula) {
            const established: diagnostics.Geometry = .{ .line_bases = record.line_bases, .line_bytes = record.line_bytes };
            const facts: diagnostics.Nonuniform = if (record.nonuniform_line) |offending|
                .{ .reason = record.nonuniform_reason, .expected = established, .observed = offending }
            else
                .{ .reason = record.nonuniform_reason, .observed = established };
            return self.diag.forRecord(record).fail(.{ .@"index.nonuniform_fai" = facts }, .scan, .fasta, null);
        }
        var suffix_buf: [FAI_SUFFIX_BUFFER_BYTES]u8 = undefined;
        const suffix = formatFaiSuffix(&suffix_buf, .{ record.seq_len, record.seq_offset, record.line_bases, record.line_bytes });
        const total = record.name.len + suffix.len;
        if (total > self.buf.len) {
            try self.flush();
            self.writer.writeAll(record.name) catch |err| return self.diag.fail(.{ .@"io.write_failed" = {} }, .write, .fai_spool, err);
            self.writer.writeAll(suffix) catch |err| return self.diag.fail(.{ .@"io.write_failed" = {} }, .write, .fai_spool, err);
            return;
        }
        if (self.len + total > self.buf.len) try self.flush();
        @memcpy(self.buf[self.len..][0..record.name.len], record.name);
        self.len += record.name.len;
        @memcpy(self.buf[self.len..][0..suffix.len], suffix);
        self.len += suffix.len;
    }
};

fn appendUnsignedDecimal(buffer: []u8, value: u64) usize {
    var reversed: [FAI_U64_DECIMAL_DIGITS]u8 = undefined;
    var remaining = value;
    var digit_count: usize = 0;
    while (true) {
        reversed[digit_count] = @intCast('0' + remaining % 10);
        digit_count += 1;
        remaining /= 10;
        if (remaining == 0) break;
    }

    for (0..digit_count) |index| {
        buffer[index] = reversed[digit_count - index - 1];
    }
    return digit_count;
}

fn formatFaiSuffix(buffer: *[FAI_SUFFIX_BUFFER_BYTES]u8, values: [4]u64) []const u8 {
    var len: usize = 0;
    for (values) |value| {
        buffer[len] = '\t';
        len += 1;
        len += appendUnsignedDecimal(buffer[len..], value);
    }
    buffer[len] = '\n';
    return buffer[0 .. len + 1];
}

const TemporaryFile = struct {
    diag: Diagnostics,
    role: diagnostics.SourceId = .fai_spool,
    dir: std.Io.Dir,
    close_dir: bool,
    file: std.Io.File,
    name: [FAI_SPOOL_NAME_BUFFER_BYTES]u8,
    name_len: usize,

    fn deinit(self: *TemporaryFile, io: std.Io) void {
        self.file.close(io);
        if (self.name_len != 0) self.dir.deleteFile(io, self.name[0..self.name_len]) catch |err| {
            if (err != error.FileNotFound) {
                switch (self.diag.failure.fail(.{ .details = .{ .@"io.cleanup_failed" = .{ .resource_role = self.role } }, .stage = .cleanup, .at = .{ .source = self.role }, .cause = .{ .zig = err } })) {
                    else => {},
                }
            }
        };
        if (self.close_dir) self.dir.close(io);
    }
};

const SPOOL_PERMISSIONS: std.Io.File.Permissions = .fromMode(0o600);

fn tryCreateTemporary(io: std.Io, dir: std.Io.Dir, close_dir: bool, diag: Diagnostics, role: diagnostics.SourceId, place: diagnostics.TemporaryPlace, directory: []const u8, attempts: *diagnostics.TempAttempts) ?TemporaryFile {
    for (0..FAI_SPOOL_CREATE_ATTEMPTS) |_| {
        var nonce: u128 = undefined;
        std.Io.randomSecure(io, std.mem.asBytes(&nonce)) catch |err| {
            attempts.append(.{ .place = place, .stage = .create, .reason = .randomness, .cause = .{ .zig = err } });
            return null;
        };

        var name_buf: [FAI_SPOOL_NAME_BUFFER_BYTES]u8 = undefined;
        const name = std.fmt.bufPrint(&name_buf, "z-fasta-{x}.fai.tmp", .{nonce}) catch unreachable;
        const file = dir.createFile(io, name, .{ .read = true, .exclusive = true, .permissions = SPOOL_PERMISSIONS }) catch |err| switch (err) {
            error.PathAlreadyExists => continue,
            else => {
                attempts.append(.{ .place = place, .stage = .create, .reason = .creation, .cause = .{ .zig = err } });
                return null;
            },
        };

        const is_unlinked = if (dir.deleteFile(io, name)) true else |_| false;
        var spool = TemporaryFile{
            .diag = diag,
            .role = role,
            .dir = dir,
            .close_dir = close_dir,
            .file = file,
            .name = undefined,
            .name_len = if (is_unlinked) 0 else name.len,
        };
        @memcpy(spool.name[0..name.len], name);
        diagnostics.registerTemporaryPath(diag.failure, role, directory, name);
        return spool;
    }
    attempts.append(.{ .place = place, .stage = .create, .reason = .collisions, .cause = .{ .zig = error.PathAlreadyExists } });
    return null;
}

fn tryTemporaryDir(io: std.Io, path: []const u8, diag: Diagnostics, role: diagnostics.SourceId, place: diagnostics.TemporaryPlace, attempts: *diagnostics.TempAttempts) ?TemporaryFile {
    const dir = std.Io.Dir.cwd().openDir(io, path, .{}) catch |err| {
        attempts.append(.{ .place = place, .stage = .open, .reason = .directory_open, .cause = .{ .zig = err } });
        return null;
    };
    return tryCreateTemporary(io, dir, true, diag, role, place, path, attempts) orelse {
        dir.close(io);
        return null;
    };
}

fn openTemporaryFile(io: std.Io, environ: std.process.Environ, diag: Diagnostics, role: diagnostics.SourceId) !TemporaryFile {
    var attempts: diagnostics.TempAttempts = .{};
    const env_names = [_][]const u8{ "TMPDIR", "TEMP", "TMP" };
    for (env_names) |env_name| {
        const path = std.process.Environ.getPosix(environ, env_name) orelse continue;
        if (path.len == 0) continue;
        if (tryTemporaryDir(io, path, diag, role, .environment, &attempts)) |spool| return spool;
    }
    for ([_][]const u8{ "/var/tmp", "/tmp" }) |path| if (tryTemporaryDir(io, path, diag, role, .system, &attempts)) |spool| return spool;
    if (tryCreateTemporary(io, .cwd(), false, diag, role, .current_directory, ".", &attempts)) |spool| return spool;
    return diag.fail(.{ .@"io.temp_unavailable" = .{ .purpose = switch (role) {
        .name_spool => .names,
        .side_spool => .side_tables,
        else => .fai,
    }, .attempts = attempts } }, .create, role, null);
}

fn checkSourceUnchanged(io: std.Io, dir: std.Io.Dir, path: []const u8, before: std.Io.File.Stat, diag: Diagnostics) !void {
    const after = dir.statFile(io, path, .{}) catch |err| {
        if (err == error.FileNotFound) return diag.fail(.{ .@"input.changed" = .{ .changed_fields = .{ .path = true }, .before = .{ .bytes = before.size, .mtime_ns = before.mtime.nanoseconds }, .after = null, .disappeared = true } }, .compare_source, .fasta, err);
        return diag.fail(.{ .@"io.stat_failed" = {} }, .compare_source, .fasta, err);
    };
    if (!sourceMetadataMatches(before, after)) return diag.fail(.{ .@"input.changed" = .{ .changed_fields = .{ .size = before.size != after.size, .mtime = before.mtime.nanoseconds != after.mtime.nanoseconds }, .before = .{ .bytes = before.size, .mtime_ns = before.mtime.nanoseconds }, .after = .{ .bytes = after.size, .mtime_ns = after.mtime.nanoseconds } } }, .compare_source, .fasta, null);
}

fn sourceMetadataMatches(before: std.Io.File.Stat, after: std.Io.File.Stat) bool {
    return before.size == after.size and before.mtime.nanoseconds == after.mtime.nanoseconds;
}

pub fn scanFaiReader(
    allocator: std.mem.Allocator,
    reader: *std.Io.Reader,
    read_buf: []u8,
    writer: anytype,
    options: ScanOptions,
) !u32 {
    try checkReadBufferSize(read_buf.len, options.failure);
    const diag = Diagnostics{ .failure = options.failure, .format = .fai };
    const fai_buf = allocator.create(FaiEmitBuffer) catch return diag.oom(.output_buffer, @sizeOf(FaiEmitBuffer));
    defer allocator.destroy(fai_buf);
    fai_buf.* = .{ .writer = writer, .diag = diag };
    const Ctx = struct {
        buffer: *FaiEmitBuffer,

        fn emit(ctx: *@This(), record: ScannedRecord) !void {
            try ctx.buffer.emitRecord(record);
        }
    };

    var ctx = Ctx{ .buffer = fai_buf };
    const count = try scanFastaReader(allocator, reader, read_buf, options, &ctx, Ctx.emit);
    try fai_buf.flush();
    return count;
}

fn sourceTimestamp(stat: std.Io.File.Stat, diag: Diagnostics) !u64 {
    return index_format.timestampToNs(stat.mtime) catch return diag.fail(.{ .@"index.source_timestamp_out_of_range" = .{ .timestamp_ns = stat.mtime.nanoseconds, .min_ns = 0, .max_ns = std.math.maxInt(u64) } }, .stat, .fasta, null);
}

fn keepPermissions(io: std.Io, dir: std.Io.Dir, path: []const u8, atomic: *std.Io.File.Atomic, diag: Diagnostics) !void {
    const existing = dir.statFile(io, path, .{}) catch return;
    atomic.file.setPermissions(io, existing.permissions) catch |err| return diag.fail(.{ .@"io.create_failed" = {} }, .create, .zfi, err);
}

fn noIndexableRecords(diag: Diagnostics) anyerror {
    return diag.fail(.{ .@"index.no_indexable_records" = {} }, .scan, .fasta, null);
}

fn zfiOutputPath(io: std.Io, buffer: []u8, path: []const u8, diag: Diagnostics) ![]const u8 {
    const zfi_path = std.fmt.bufPrint(buffer, "{s}.zfi", .{path}) catch return diag.fail(.{ .@"io.invalid_path" = .{ .reason = .too_long, .limit_bytes = buffer.len } }, .create, .zfi, null);
    const existing = std.Io.Dir.cwd().statFile(io, zfi_path, .{}) catch return zfi_path;
    if (existing.kind == .directory) return diag.fail(.{ .@"io.invalid_path" = .{ .reason = .directory } }, .create, .zfi, null);
    return zfi_path;
}

fn retainScanCause(destination: *diagnostics.Failure, reader: *std.Io.File.Reader, writer: ?*std.Io.File.Writer) void {
    if (!destination.has_primary) return;
    diagnostics.retainReaderCause(destination, reader);
    const primary = &destination.primary_storage;
    if ((primary.stage == .write or primary.stage == .flush) and primary.at.source == .fai_spool) {
        if (writer) |output| if (output.err) |err| {
            primary.cause = .{ .zig = err };
        };
    }
}

fn indexFai(
    allocator: std.mem.Allocator,
    io: std.Io,
    environ: std.process.Environ,
    path: []const u8,
    stat: std.Io.File.Stat,
    reader: *std.Io.File.Reader,
    buffers: *IndexBuffers,
    diag: Diagnostics,
) !u32 {
    var spool = try openTemporaryFile(io, environ, diag, .fai_spool);
    defer spool.deinit(io);
    var tmp_fw = spool.file.writer(io, &buffers.output[0]);
    const count = scanFaiReader(allocator, &reader.interface, &buffers.read, &tmp_fw.interface, .{ .require_initial_header = true, .refuse_damage = true, .failure = diag.failure }) catch |err| {
        retainScanCause(diag.failure, reader, &tmp_fw);
        return err;
    };
    if (diagnostics.flushOutput(&tmp_fw, null)) |cause| return diag.fail(.{ .@"io.flush_failed" = {} }, .flush, .fai_spool, cause);
    if (count == 0) return noIndexableRecords(diag);
    try checkSourceUnchanged(io, .cwd(), path, stat, diag);
    const tmp_size = (spool.file.stat(io) catch |err| return diag.fail(.{ .@"io.stat_failed" = {} }, .stat, .fai_spool, err)).size;
    var stdout_fw = std.Io.File.Writer.initStreaming(.stdout(), io, &buffers.output[1]);
    var offset: u64 = 0;
    const copy_buf = &buffers.output[2];
    while (offset < tmp_size) {
        const want: usize = @intCast(@min(copy_buf.len, tmp_size - offset));
        const n = spool.file.readPositionalAll(io, copy_buf[0..want], offset) catch |err| return diag.failReadAt(.fai_spool, offset, want, null, err);
        if (n == 0) return diag.failReadAt(.fai_spool, offset, want, n, null);
        diag.failure.outputs.stdout.state = .streaming;
        diag.failure.outputs.stdout.may_be_partial = true;
        stdout_fw.interface.writeAll(copy_buf[0..n]) catch |err| return diag.fail(.{ .@"io.write_failed" = {} }, .write, .stdout, if (stdout_fw.err) |cause| cause else err);
        offset += n;
        diag.failure.outputs.stdout.logical_bytes = offset;
    }
    if (diagnostics.flushOutput(&stdout_fw, &diag.failure.outputs.stdout)) |cause| return diag.fail(.{ .@"io.flush_failed" = {} }, .flush, .stdout, cause);
    diag.failure.outputs.stdout.records = count;
    diag.failure.work_complete = true;
    return count;
}

fn publishZfi(atomic: *std.Io.File.Atomic, io: std.Io, path: []const u8, stat: std.Io.File.Stat, count: u32, diag: Diagnostics) !u32 {
    try checkSourceUnchanged(io, .cwd(), path, stat, diag);
    atomic.replace(io) catch |err| {
        diag.failure.outputs.file.state = .unknown;
        return diag.fail(.{ .@"io.publish_failed" = {} }, .publish, .zfi, err);
    };
    diag.failure.outputs.file.state = .published;
    diag.failure.outputs.file.records = count;
    diag.failure.work_complete = true;
    return count;
}

fn indexZfi(
    allocator: std.mem.Allocator,
    io: std.Io,
    environ: std.process.Environ,
    path: []const u8,
    stat: std.Io.File.Stat,
    reader: *std.Io.File.Reader,
    buffers: *IndexBuffers,
    diag: Diagnostics,
) !u32 {
    const zfi_path = try zfiOutputPath(io, &buffers.path, path, diag);
    var deferred = diag;
    deferred.deferred = true;
    var writer = ZfiWriter.init(allocator, io, environ, zfi_path, &buffers.output, deferred);
    defer writer.deinit();
    buffers.letters = .{ .allocator = allocator, .n_runs = .empty };
    defer buffers.letters.deinit();
    const count = scanFastaReader(allocator, &reader.interface, &buffers.read, .{ .require_initial_header = true, .refuse_damage = true, .collect_side_tables = true, .letters = &buffers.letters, .failure = diag.failure }, &writer, ZfiWriter.emit) catch |err| {
        retainScanCause(diag.failure, reader, null);
        return err;
    };
    if (count == 0) return noIndexableRecords(diag);
    if (buffers.letters.finish().counts['>'] != 0) return diag.fail(.{ .@"fasta.sequence_header_marker" = {} }, .scan, .fasta, null);
    const mtime = try sourceTimestamp(stat, diag);
    try diag.failure.finishDeferred();
    writer.reportDirectly();
    try writer.finish(count, stat.size, mtime, &buffers.letters);
    return publishZfi(&writer.staged.?, io, path, stat, count, diag);
}

const Spool = struct {
    diag: Diagnostics,
    allocator: std.mem.Allocator,
    io: std.Io,
    environ: std.process.Environ,
    role: diagnostics.SourceId,
    buffer: []u8,
    memory: std.ArrayList(u8) = .empty,
    temporary: ?TemporaryFile = null,
    buffered: usize = 0,
    len: u64 = 0,
    const MEMORY_BYTES = 1024 * 1024;

    fn deinit(self: *Spool) void {
        self.memory.deinit(self.allocator);
        if (self.temporary) |*file| file.deinit(self.io);
    }

    inline fn append(self: *Spool, data: []const u8) !void {
        if (data.len > self.buffer.len - self.buffered) return self.appendAcross(data);
        @memcpy(self.buffer[self.buffered..][0..data.len], data);
        self.buffered += data.len;
        self.len += data.len;
    }

    fn appendAcross(self: *Spool, data: []const u8) !void {
        var rest = data;
        while (rest.len > self.buffer.len - self.buffered) {
            const n = self.buffer.len - self.buffered;
            @memcpy(self.buffer[self.buffered..], rest[0..n]);
            self.buffered += n;
            self.len += n;
            rest = rest[n..];
            try self.flush();
        }
        @memcpy(self.buffer[self.buffered..][0..rest.len], rest);
        self.buffered += rest.len;
        self.len += rest.len;
    }

    fn flush(self: *Spool) !void {
        const fresh = self.buffer[0..self.buffered];
        if (self.temporary == null and self.len <= MEMORY_BYTES) {
            self.memory.appendSlice(self.allocator, fresh) catch return self.diag.oom(if (self.role == .side_spool) .side_tables else .names, fresh.len);
        } else {
            if (self.temporary == null) {
                self.temporary = try openTemporaryFile(self.io, self.environ, self.diag, self.role);
                try self.write(self.memory.items, 0);
                self.memory.clearAndFree(self.allocator);
            }
            try self.write(fresh, self.len - fresh.len);
        }
        self.buffered = 0;
    }

    fn write(self: *Spool, data: []const u8, offset: u64) !void {
        self.temporary.?.file.writePositionalAll(self.io, data, offset) catch |err| return self.diag.fail(.{ .@"io.write_failed" = {} }, .write, self.role, err);
    }

    fn read(self: *Spool, offset: u64) ![]const u8 {
        std.debug.assert(self.buffered == 0);
        const file = self.temporary orelse return self.memory.items[@intCast(offset)..];
        const wanted = self.buffer[0..@intCast(@min(self.buffer.len, self.len - offset))];
        const got = file.file.readPositionalAll(self.io, wanted, offset) catch |err| return self.diag.failReadAt(self.role, offset, wanted.len, null, err);
        if (got != wanted.len) return self.diag.failReadAt(self.role, offset, wanted.len, got, null);
        return wanted;
    }
};

const NameHashes = struct {
    diag: Diagnostics,
    allocator: std.mem.Allocator,
    io: std.Io,
    environ: std.process.Environ,
    kept: std.ArrayList(u64) = .empty,
    split: ?*Split = null,
    temporary: ?TemporaryFile = null,
    owners: std.ArrayList(u8) = .empty,
    written: usize = 0,
    count: u32 = 0,

    const KEPT = 1 << 16;
    const BLOCK_NAMES = 818;
    const Block = extern struct { first: u32, used: u32, names: [BLOCK_NAMES]NameTable.Name };
    const Spaced = struct { block: Block, _: [std.atomic.cache_line - @sizeOf(Block) % std.atomic.cache_line + std.atomic.cache_line]u8 };
    const Split = struct { used: [NameTable.PARTS]u32, last: [NameTable.PARTS]u32, started: [NameTable.PARTS]Spaced, staged: [8]Block, read: Block };

    fn deinit(self: *NameHashes) void {
        self.kept.deinit(self.allocator);
        if (self.split) |split| self.allocator.destroy(split);
        self.owners.deinit(self.allocator);
        if (self.temporary) |*file| file.deinit(self.io);
    }

    inline fn add(self: *NameHashes, name_hash: u64) !void {
        return if (self.split) |split| self.addTo(split, name_hash) else self.keep(name_hash);
    }

    fn keep(self: *NameHashes, name_hash: u64) !void {
        if (self.kept.items.len < KEPT) {
            self.kept.ensureTotalCapacityPrecise(self.allocator, KEPT) catch return self.diag.oom(.names, KEPT * @sizeOf(u64));
            self.kept.appendAssumeCapacity(name_hash);
            self.count += 1;
            return;
        }
        const split = self.allocator.create(Split) catch return self.diag.oom(.names, @sizeOf(Split));
        split.used = @splat(0);
        self.split = split;
        self.count = 0;
        for (self.kept.items) |kept| try self.addTo(split, kept);
        self.kept.clearAndFree(self.allocator);
        try self.addTo(split, name_hash);
    }

    inline fn addTo(self: *NameHashes, split: *Split, name_hash: u64) !void {
        const part = NameTable.partOf(name_hash);
        const ordinal = self.count;
        const step = ordinal -% split.last[part];
        const used = split.used[part];
        self.count = ordinal + 1;
        split.last[part] = ordinal;
        if (used == 0 or used == BLOCK_NAMES or step > std.math.maxInt(u16)) return self.startBlock(split, part, ordinal, name_hash);
        split.started[part].block.names[used] = .{ .hash = name_hash, .step = @truncate(step) };
        split.used[part] = used + 1;
    }

    fn startBlock(self: *NameHashes, split: *Split, part: u8, ordinal: u32, name_hash: u64) !void {
        if (split.used[part] != 0) try self.stage(split, part);
        const started = &split.started[part].block;
        started.first = ordinal;
        started.names[0] = .{ .hash = name_hash, .step = 0 };
        split.used[part] = 1;
    }

    fn finished(split: *Split, part: usize) *const Block {
        const started = &split.started[part].block;
        started.used = split.used[part];
        return started;
    }

    fn stage(self: *NameHashes, split: *Split, part: u8) !void {
        const staged = self.owners.items.len - self.written;
        if (staged == split.staged.len) {
            if (self.temporary == null) self.temporary = try openTemporaryFile(self.io, self.environ, self.diag, .name_spool);
            self.temporary.?.file.writePositionalAll(self.io, std.mem.asBytes(&split.staged), self.written * @sizeOf(Block)) catch |err| return self.diag.fail(.{ .@"io.write_failed" = {} }, .write, .name_spool, err);
            self.written += staged;
        }
        split.staged[self.owners.items.len - self.written] = finished(split, part).*;
        self.owners.append(self.allocator, part) catch return self.diag.oom(.names, null);
    }

    fn block(self: *NameHashes, split: *Split, index: usize) !*const Block {
        if (index >= self.written) return &split.staged[index - self.written];
        const bytes = std.mem.asBytes(&split.read);
        const offset = @as(u64, index) * @sizeOf(Block);
        const got = self.temporary.?.file.readPositionalAll(self.io, bytes, offset) catch |err| return self.diag.failReadAt(.name_spool, offset, bytes.len, null, err);
        if (got != bytes.len) return self.diag.failReadAt(.name_spool, offset, bytes.len, got, null);
        return &split.read;
    }

    fn writeTable(self: *NameHashes, output: *std.Io.File.Writer) !void {
        const split = self.split orelse return self.writeKept(output);
        var table = NameTable.PartBuilder.init(self.allocator, self.count) catch return self.diag.oom(.name_map, null);
        defer table.deinit();
        output.interface.flush() catch return error.WriteFailed;
        const start = output.pos;
        _ = try self.fillPart(split, &table, NameTable.PARTS - 1);
        var wrapped: std.ArrayList(u32) = .empty;
        defer wrapped.deinit(self.allocator);
        for (0..2) |_| {
            wrapped.clearRetainingCapacity();
            wrapped.appendSlice(self.allocator, table.incoming.items) catch return self.diag.oom(.name_map, null);
            output.interface.end = 0;
            output.pos = start;
            var writer = NameTable.Writer{ .output = &output.interface };
            for (0..NameTable.PARTS) |part| writer.write(try self.fillPart(split, &table, part)) catch return error.WriteFailed;
            writer.finish() catch return error.WriteFailed;
            if (std.mem.eql(u32, wrapped.items, table.incoming.items)) return;
        }
        return self.diag.consistency(.codec_state);
    }

    fn writeKept(self: *NameHashes, output: *std.Io.File.Writer) !void {
        var table = NameTable.Builder.init(self.allocator, self.count) catch return self.diag.oom(.name_map, null);
        defer table.deinit(self.allocator);
        for (self.kept.items) |name_hash| table.insertHash(name_hash);
        var writer = NameTable.Writer{ .output = &output.interface };
        writer.write(table.finish()) catch return error.WriteFailed;
        writer.finish() catch return error.WriteFailed;
    }

    fn fillPart(self: *NameHashes, split: *Split, table: *NameTable.PartBuilder, part: usize) ![]const u32 {
        table.begin(part);
        var index: usize = 0;
        while (std.mem.findScalarPos(u8, self.owners.items, index, @intCast(part))) |found| : (index = found + 1) {
            const stored = try self.block(split, found);
            table.add(stored.first, stored.names[0..stored.used]) catch return self.diag.oom(.name_map, null);
        }
        const last = finished(split, part);
        table.add(last.first, last.names[0..last.used]) catch return self.diag.oom(.name_map, null);
        return table.finish() catch return self.diag.oom(.name_map, null);
    }
};

const ZfiWriter = struct {
    diag: Diagnostics,
    io: std.Io,
    dir: std.Io.Dir = .cwd(),
    path: []const u8,
    name_hashes: NameHashes,
    side_tables: Spool,
    records: []u8,
    staged: ?std.Io.File.Atomic = null,
    buffered: usize = 0,
    record_bytes: u64 = 0,
    write_failed: bool = false,

    const ZfiRecord = index_format.ZfiRecord;

    fn init(allocator: std.mem.Allocator, io: std.Io, environ: std.process.Environ, path: []const u8, buffers: *OutputBuffers, diag: Diagnostics) ZfiWriter {
        return .{
            .diag = diag,
            .io = io,
            .path = path,
            .records = &buffers[0],
            .name_hashes = .{ .diag = diag, .allocator = allocator, .io = io, .environ = environ },
            .side_tables = .{ .diag = diag, .allocator = allocator, .io = io, .environ = environ, .role = .side_spool, .buffer = &buffers[1] },
        };
    }

    fn deinit(self: *ZfiWriter) void {
        self.name_hashes.deinit();
        self.side_tables.deinit();
        if (self.staged) |*file| diagnostics.discardStaged(file, self.io, self.diag.failure, .zfi);
    }

    fn reportDirectly(self: *ZfiWriter) void {
        self.diag.deferred = false;
        self.name_hashes.diag.deferred = false;
        self.side_tables.diag.deferred = false;
    }

    fn emit(self: *ZfiWriter, record: ScannedRecord) !void {
        if (self.write_failed) return;
        self.add(record) catch |err| {
            if (err == error.OutOfMemory) return err;
            self.write_failed = true;
        };
    }

    fn add(self: *ZfiWriter, record: ScannedRecord) !void {
        const wire = ZfiRecord.withoutSideTable(record) orelse try self.addSideTable(record);
        if (self.buffered == self.records.len) try self.flushRecords();
        self.records[self.buffered..][0..@sizeOf(ZfiRecord)].* = std.mem.toBytes(wire);
        self.buffered += @sizeOf(ZfiRecord);
        self.record_bytes += @sizeOf(ZfiRecord);
        try self.name_hashes.add(NameTable.hash(record.name));
    }

    fn addSideTable(self: *ZfiWriter, record: ScannedRecord) !ZfiRecord {
        const offset = self.side_tables.len;
        const wire = ZfiRecord.encode(.{ .header_offset = record.header_offset, .seq_len = record.seq_len, .shape = .{ .side_table = offset } }) orelse {
            const diag = self.diag.forRecord(record);
            if (record.seq_len > ZfiRecord.MAX_SEQUENCE_LENGTH) return diag.capacity(.sequence_length, ZfiRecord.MAX_SEQUENCE_LENGTH, record.seq_len);
            return diag.capacity(.side_offset, ZfiRecord.MAX_SIDE_TABLE_OFFSET, offset);
        };
        var storage: [2]index_format.LineRun = undefined;
        const runs = index_format.lineRuns(record, &storage);
        try self.side_tables.append(std.mem.asBytes(&index_format.SideTableHead.of(runs)));
        try self.side_tables.append(std.mem.sliceAsBytes(runs));
        return wire;
    }

    fn flushRecords(self: *ZfiWriter) !void {
        if (self.staged == null) {
            self.staged = self.dir.createFileAtomic(self.io, self.path, .{ .replace = true }) catch |err| return self.diag.fail(.{ .@"io.create_failed" = {} }, .create, .zfi, err);
            self.diag.failure.outputs.file.state = .staged;
            try keepPermissions(self.io, self.dir, self.path, &self.staged.?, self.diag);
        }
        self.staged.?.file.writePositionalAll(self.io, self.records[0..self.buffered], index_format.ZFI_FRONT_BYTES + self.record_bytes - self.buffered) catch |err| return self.writeFailed(err);
        self.buffered = 0;
    }

    fn writeFailed(self: *ZfiWriter, err: anyerror) diagnostics.Error {
        @branchHint(.cold);
        return self.diag.fail(.{ .@"io.write_failed" = {} }, .write, .zfi, err);
    }

    fn finish(self: *ZfiWriter, count: u32, size: u64, mtime: u64, counter: *fasta.LetterCounter) !void {
        if (self.write_failed) {
            try self.diag.failure.finishDeferred();
            return self.diag.consistency(.codec_state);
        }
        try self.flushRecords();
        try self.side_tables.flush();
        const file = self.staged.?.file;
        var output = file.writer(self.io, self.records);
        output.pos = index_format.ZFI_FRONT_BYTES + self.record_bytes;
        var offset: u64 = 0;
        while (offset < self.side_tables.len) {
            const block = try self.side_tables.read(offset);
            output.interface.writeAll(block) catch |err| return self.writeFailed(output.err orelse err);
            offset += block.len;
        }
        var letters = index_format.EncodedLetters{};
        letters.encode(counter.finish());
        const n_runs = if (counter.n_runs) |runs| runs.items else null;
        const name_table_bytes = index_format.NameTable.storedBytes(count);
        self.name_hashes.writeTable(&output) catch |err| return if (err == error.WriteFailed) self.writeFailed(output.err orelse err) else err;
        writeLastSections(&output.interface, name_table_bytes, &letters, n_runs) catch |err| return self.writeFailed(output.err orelse err);
        if (diagnostics.flushOutput(&output, &self.diag.failure.outputs.file)) |cause| return self.diag.fail(.{ .@"io.flush_failed" = {} }, .flush, .zfi, cause);
        const front = index_format.encodeZfiFront(count, size, mtime, .{ self.record_bytes, self.side_tables.len, name_table_bytes, letters.bytes().len, if (n_runs) |runs| index_format.nRunsBytes(runs.len) else null });
        file.writePositionalAll(self.io, &front, 0) catch |err| return self.writeFailed(err);
    }

    fn writeLastSections(writer: *std.Io.Writer, name_table_bytes: u64, letters: *const index_format.EncodedLetters, n_runs: ?[]const fasta.NRun) std.Io.Writer.Error!void {
        try writer.splatByteAll(0, @intCast(index_format.sectionPadding(name_table_bytes)));
        try writer.writeAll(letters.bytes());
        if (n_runs) |runs| try index_format.writeNRuns(runs, writer);
    }
};

test "[property] - [fai output]: matches standard formatting at integer boundaries" {
    const long = std.math.maxInt(u64);
    const wide = std.math.maxInt(u32);
    for ([_][4]u64{ .{ 0, 0, 0, 0 }, .{ long, long, wide, wide }, .{ 0, long, 0, wide }, .{ long, 0, wide, 0 } }) |values| {
        var actual_buf: [FAI_SUFFIX_BUFFER_BYTES]u8 = undefined;
        var expected_buf: [128]u8 = undefined;
        const expected = try std.fmt.bufPrint(&expected_buf, "\t{d}\t{d}\t{d}\t{d}\n", .{ values[0], values[1], values[2], values[3] });
        try std.testing.expectEqualStrings(expected, formatFaiSuffix(&actual_buf, values));
    }
}

test "[unit] - [fasta scanner]: gates initial-header validation by option" {
    const data = "not-fasta\n";
    var read_buf: [4]u8 = undefined;
    var output = std.Io.Writer.Allocating.init(std.testing.allocator);
    defer output.deinit();
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);

    var unchecked_reader = std.Io.Reader.fixed(data);
    try std.testing.expectEqual(@as(u32, 0), try scanFaiReader(std.testing.allocator, &unchecked_reader, &read_buf, &output.writer, .{ .failure = &failure }));

    var checked_reader = std.Io.Reader.fixed(data);
    try std.testing.expectError(error.InvalidIndex, scanFaiReader(std.testing.allocator, &checked_reader, &read_buf, &output.writer, .{ .require_initial_header = true, .failure = &failure }));
    try std.testing.expectEqual(diagnostics.Code.@"index.initial_header_required", failure.primary().?.code());
}

test "[property] - [fasta scanner]: a scan that measures no lines finds the same records, letters, and damage" {
    const allocator = std.testing.allocator;
    const Scan = struct {
        records: std.Io.Writer.Allocating,
        counter: fasta.LetterCounter,
        failure: diagnostics.Failure,
        outcome: anyerror!u32,

        fn run(self: *@This(), data: []const u8, buffer: []u8, measures_lines: bool) void {
            self.* = .{ .records = .init(allocator), .counter = .{ .allocator = allocator, .n_runs = .empty }, .failure = undefined, .outcome = undefined };
            self.failure.reset(.index);
            var reader = std.Io.Reader.fixed(data);
            self.outcome = scanFastaReader(allocator, &reader, buffer, .{ .refuse_damage = true, .measures_lines = measures_lines, .letters = &self.counter, .failure = &self.failure }, &self.records.writer, emit);
            _ = self.counter.finish();
        }

        fn emit(writer: *std.Io.Writer, record: ScannedRecord) !void {
            try writer.print("{s} {d} {d}\n", .{ record.name, record.header_offset, record.seq_len });
        }

        fn deinit(self: *@This()) void {
            self.records.deinit();
            self.counter.deinit();
        }
    };
    var prng = std.Random.DefaultPrng.init(std.testing.random_seed);
    const random = prng.random();
    var data = std.Io.Writer.Allocating.init(allocator);
    defer data.deinit();
    var expected = std.Io.Writer.Allocating.init(allocator);
    defer expected.deinit();
    var runs: std.ArrayList(fasta.NRun) = .empty;
    defer runs.deinit(allocator);
    const buffer = try allocator.alloc(u8, 30_000);
    defer allocator.free(buffer);
    for (0..100) |case| {
        errdefer std.debug.print("seed={d} case={d}\n", .{ std.testing.random_seed, case });
        data.clearRetainingCapacity();
        expected.clearRetainingCapacity();
        runs.clearRetainingCapacity();
        var record: u32 = 0;
        var counts: [256]u64 = @splat(0);
        const alphabet: []const u8 = ([_][]const u8{ "ACGT", "ACGTacgtNn", "NNNNNNNNNA", "MKVLAGWY*x>" })[random.uintLessThan(usize, 4)];
        for (0..random.intRangeAtMost(usize, 1, 8)) |i| {
            const header = data.written().len;
            const line_end: []const u8 = if (random.boolean()) "\n" else "\r\n";
            try data.writer.print(">r{d}{s}{s}", .{ i, ([_][]const u8{ "", " text > text", "\ttext" })[random.uintLessThan(usize, 3)], line_end });
            const width = ([_]usize{ 1, 7, 60, 61, 4095, 4096, 20_000 })[random.uintLessThan(usize, 7)];
            const lines = random.uintAtMost(usize, @min(100, 20_000 / width));
            const mess = random.enumValue(enum { none, last_line, every_line, blank_lines, blank_at_end, blank_inside });
            var bases: u64 = 0;
            for (0..lines) |line| {
                const is_short = mess == .every_line or (mess != .none and line + 1 == lines);
                const length = if (is_short) random.intRangeAtMost(usize, 1, width) else width;
                for (0..length) |at| {
                    const letter = alphabet[random.uintLessThan(usize, if (at == 0) 4 else alphabet.len)];
                    counts[letter] += 1;
                    if (letter | 0x20 == 'n') {
                        const start = bases + at;
                        const last = runs.getLastOrNull() orelse fasta.NRun{ .start = 0, .record = 0, .length = 0 };
                        if (last.length != 0 and last.record == record and last.start + last.length == start) runs.items[runs.items.len - 1].length += 1 else try runs.append(allocator, .{ .start = start, .record = record, .length = 1 });
                    }
                    try data.writer.writeByte(letter);
                    if (mess == .blank_inside and at == 2) try data.writer.writeByte(' ');
                }
                bases += length;
                if (mess == .blank_at_end) try data.writer.writeByte('\t');
                try data.writer.writeAll(line_end);
                if (mess == .blank_lines and random.boolean()) try data.writer.writeAll(line_end);
            }
            if (bases == 0) continue;
            try expected.writer.print("r{d} {d} {d}\n", .{ i, header, bases });
            record += 1;
        }
        const bytes = data.written();
        const window = buffer[0..([_]usize{ 1, 13, 64, 5000, 17_000, 30_000 })[random.uintLessThan(usize, 6)]];
        var measured: Scan = undefined;
        measured.run(bytes, window, true);
        defer measured.deinit();
        var unmeasured: Scan = undefined;
        unmeasured.run(bytes, window, false);
        defer unmeasured.deinit();
        for ('a'..'z' + 1) |lower| {
            counts[std.ascii.toUpper(@intCast(lower))] += counts[lower];
            counts[lower] = 0;
        }
        for ([_]*Scan{ &measured, &unmeasured }) |scan| {
            _ = try scan.outcome;
            try std.testing.expectEqualStrings(expected.written(), scan.records.written());
            try std.testing.expectEqualSlices(u64, &counts, &scan.counter.letters.counts);
            try std.testing.expectEqual(measured.counter.letters.lowercase, scan.counter.letters.lowercase);
            if (alphabet[0] != 'M') try std.testing.expectEqualSlices(fasta.NRun, runs.items, scan.counter.n_runs.?.items);
        }

        const zero = random.uintLessThan(usize, bytes.len);
        if (zero == 0) continue;
        bytes[zero] = 0;
        var refused: Scan = undefined;
        refused.run(bytes, window, true);
        defer refused.deinit();
        var also_refused: Scan = undefined;
        also_refused.run(bytes, window, false);
        defer also_refused.deinit();
        try std.testing.expectEqualStrings(refused.records.written(), also_refused.records.written());
        const primary = refused.failure.primary() orelse {
            try std.testing.expectEqual(null, also_refused.failure.primary());
            continue;
        };
        try std.testing.expectEqual(primary.code(), also_refused.failure.primary().?.code());
        try std.testing.expectEqual(primary.at, also_refused.failure.primary().?.at);
        try std.testing.expectEqual(zero, primary.at.location.offset.?);
    }
}

test "[failure] - [fasta scanner]: rejects sequence lines above u32 geometry" {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    var state = RecordScanner{
        .diag = .{ .failure = &failure },
        .allocator = std.testing.allocator,
        .in_pending_line = true,
        .pending_line_bases = std.math.maxInt(u32),
    };
    const Ctx = struct {
        fn emit(_: *@This(), _: fasta.ScannedRecord) !void {
            unreachable;
        }
    };
    var ctx = Ctx{};
    try std.testing.expectError(error.InvalidIndex, state.processChunk("A", 0, null, &ctx, Ctx.emit));
    try std.testing.expectEqual(diagnostics.Code.@"index.sequence_line_too_long", failure.primary().?.code());

    failure.reset(.index);
    state.pending_line_bases = 0;
    state.pending_line_bytes = std.math.maxInt(u32);
    try std.testing.expectError(error.InvalidIndex, state.processChunk("\n", 0, null, &ctx, Ctx.emit));
    try std.testing.expectEqual(diagnostics.Code.@"index.sequence_line_too_long", failure.primary().?.code());

    failure.reset(.index);
    state.pending_line_bases = 1;
    try std.testing.expectError(error.InvalidIndex, state.emitRecord(&ctx, Ctx.emit));
    try std.testing.expectEqual(diagnostics.Code.@"index.sequence_line_too_long", failure.primary().?.code());
}

test "[edge] - [fasta scanner]: rejects excess records before emitting" {
    const Ctx = struct {
        count: usize = 0,
        fn emit(self: *@This(), _: ScannedRecord) !void {
            self.count += 1;
        }
    };
    const reference = diagnostics.Reference{ .source = .fasta, .location = .{ .offset = 0 }, .record = 1 };
    const record = fasta.ScannedRecord{
        .name = "limit",
        .header_offset = 0,
        .reference = &reference,
        .seq_offset = 7,
        .seq_len = 1,
        .line_bases = 1,
        .line_bytes = 2,
        .uses_uniform_formula = true,
    };
    var ctx = Ctx{};
    var count: u32 = std.math.maxInt(u32) - 1;
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    var plain = CountedEmitter(*Ctx, Ctx.emit){ .ctx = &ctx, .record_count = &count, .diag = .{ .failure = &failure } };
    try plain.emit(record);
    try std.testing.expectEqual(std.math.maxInt(u32), count);
    try std.testing.expectError(error.InvalidIndex, plain.emit(record));
    try std.testing.expectEqual(diagnostics.Code.@"index.record_count_limit_exceeded", failure.primary().?.code());
    try std.testing.expectEqual(@as(usize, 1), ctx.count);
    try std.testing.expectEqual(std.math.maxInt(u32), count);
}

test "[failure] - [fasta scanner]: reports a failed read of the FASTA" {
    var reader: std.Io.Reader = .failing;
    var read_buf: [4]u8 = undefined;
    var output = std.Io.Writer.Allocating.init(std.testing.allocator);
    defer output.deinit();
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);

    try std.testing.expectError(error.Io, scanFaiReader(std.testing.allocator, &reader, &read_buf, &output.writer, .{ .failure = &failure }));
    try std.testing.expectEqual(diagnostics.Code.@"io.read_failed", failure.primary().?.code());
    try std.testing.expectEqual(diagnostics.SourceId.fasta, failure.primary().?.at.source.?);
}

test "[failure] - [fai scanner]: reports a failed write to the FAI spool" {
    var reader = std.Io.Reader.fixed(">seq\nA\n");
    var read_buf: [4]u8 = undefined;
    var writer: std.Io.Writer = .failing;
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);

    try std.testing.expectError(error.Io, scanFaiReader(std.testing.allocator, &reader, &read_buf, &writer, .{ .failure = &failure }));
    try std.testing.expectEqual(diagnostics.Code.@"io.write_failed", failure.primary().?.code());
    try std.testing.expectEqual(diagnostics.SourceId.fai_spool, failure.primary().?.at.source.?);
}

test "[integration] - [fai output]: uses exclusive owner-only files and cleans them" {
    var tmp = std.testing.tmpDir(.{ .iterate = true });
    defer tmp.cleanup();

    {
        var attempts: diagnostics.TempAttempts = .{};
        var failure: diagnostics.Failure = undefined;
        failure.reset(.index);
        var first = tryCreateTemporary(std.testing.io, tmp.dir, false, .{ .failure = &failure }, .fai_spool, .current_directory, ".", &attempts) orelse
            return error.TestUnexpectedResult;
        defer first.deinit(std.testing.io);
        var second = tryCreateTemporary(std.testing.io, tmp.dir, false, .{ .failure = &failure }, .fai_spool, .current_directory, ".", &attempts) orelse
            return error.TestUnexpectedResult;
        defer second.deinit(std.testing.io);

        var entries = tmp.dir.iterate();
        try std.testing.expectEqual(null, try entries.next(std.testing.io));
        try first.file.writePositionalAll(std.testing.io, "first", 0);
        try second.file.writePositionalAll(std.testing.io, "other", 0);
        var written: [8]u8 = undefined;
        try std.testing.expectEqualStrings("first", written[0..try first.file.readPositionalAll(std.testing.io, &written, 0)]);
        const permissions = (try first.file.stat(std.testing.io)).permissions;
        try std.testing.expectEqual(@as(std.posix.mode_t, 0o600), permissions.toMode() & 0o777);
    }

    var entries = tmp.dir.iterate();
    try std.testing.expectEqual(null, try entries.next(std.testing.io));
}

test "[integration] - [index]: detects path replacement" {
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();

    const original = try tmp.dir.createFile(std.testing.io, "source.fa", .{});
    try std.Io.File.writeStreamingAll(original, std.testing.io, ">seq\nAAAA\n");
    const before = try original.stat(std.testing.io);
    original.close(std.testing.io);

    try tmp.dir.rename("source.fa", tmp.dir, "old.fa", std.testing.io);
    const replacement = try tmp.dir.createFile(std.testing.io, "source.fa", .{});
    try std.Io.File.writeStreamingAll(replacement, std.testing.io, ">seq\nA\n");
    replacement.close(std.testing.io);

    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    try std.testing.expectError(error.InputChanged, checkSourceUnchanged(std.testing.io, tmp.dir, "source.fa", before, .{ .failure = &failure }));
    const details = failure.primary().?.details.@"input.changed";
    try std.testing.expect(details.changed_fields.size);
    try std.testing.expectEqual(before.size, details.before.bytes.?);
    try std.testing.expectEqual(before.mtime.nanoseconds, details.before.mtime_ns.?);
    try std.testing.expect(details.after != null);
    try std.testing.expect(!details.disappeared);
}

const FLUSHED_RECORDS = INDEX_OUTPUT_BUFFER_BYTES / @sizeOf(index_format.ZfiRecord) + 1;

fn testSpool(failure: *diagnostics.Failure, role: diagnostics.SourceId, buffer: []u8) Spool {
    return .{ .allocator = std.testing.allocator, .io = std.testing.io, .environ = .empty, .diag = .{ .failure = failure }, .role = role, .buffer = buffer };
}

fn readSpool(spool: *Spool, writer: *std.Io.Writer) !void {
    try spool.flush();
    var offset: u64 = 0;
    while (offset < spool.len) {
        const block = try spool.read(offset);
        try writer.writeAll(block);
        offset += block.len;
    }
}

test "[integration] - [spool]: keeps its bytes in memory up to 1 MiB, then in a file it removes" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    const data = try allocator.alloc(u8, Spool.MEMORY_BYTES + 333);
    defer allocator.free(data);
    for (data, 0..) |*byte, i| byte.* = @truncate(i * 7 + i / 251);
    for ([_]usize{ 0, 1, 24, INDEX_OUTPUT_BUFFER_BYTES, Spool.MEMORY_BYTES, data.len }) |len| {
        for ([_]usize{ 8, 1000, INDEX_OUTPUT_BUFFER_BYTES + 1 }) |piece| {
            var failure: diagnostics.Failure = undefined;
            failure.reset(.index);
            var buffer: [INDEX_OUTPUT_BUFFER_BYTES]u8 = undefined;
            var spool = testSpool(&failure, .side_spool, &buffer);
            var directory: ?std.Io.Dir = null;
            defer if (directory) |dir| dir.close(io);
            var name: [FAI_SPOOL_NAME_BUFFER_BYTES]u8 = undefined;
            var name_len: usize = 0;
            {
                defer spool.deinit();
                var pieces = std.mem.window(u8, data[0..len], piece, piece);
                while (pieces.next()) |part| try spool.append(part);
                var output = std.Io.Writer.Allocating.init(allocator);
                defer output.deinit();
                try readSpool(&spool, &output.writer);
                try std.testing.expectEqualSlices(u8, data[0..len], output.written());
                try std.testing.expectEqual(len > Spool.MEMORY_BYTES, spool.temporary != null);
                if (spool.temporary) |file| {
                    directory = try file.dir.openDir(io, ".", .{});
                    name_len = file.name_len;
                    @memcpy(name[0..name_len], file.name[0..name_len]);
                }
            }
            if (directory) |dir| try std.testing.expectError(error.FileNotFound, dir.statFile(io, name[0..name_len], .{}));
        }
    }
}

fn expectSameTable(hashes: []const u64, spills: bool) !void {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    const before = "bytes that wait in the buffer";
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    var names = NameHashes{ .diag = .{ .failure = &failure }, .allocator = allocator, .io = io, .environ = .empty };
    defer names.deinit();
    var whole = try NameTable.Builder.init(allocator, hashes.len);
    defer whole.deinit(allocator);
    for (hashes) |name_hash| {
        try names.add(name_hash);
        whole.insertHash(name_hash);
    }
    var expected = std.Io.Writer.Allocating.init(allocator);
    defer expected.deinit();
    try expected.writer.writeAll(before);
    var writer = NameTable.Writer{ .output = &expected.writer };
    try writer.write(whole.finish());
    try writer.finish();

    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();
    const file = try tmp.dir.createFile(io, "table", .{});
    defer file.close(io);
    var buffer: [4096]u8 = undefined;
    var output = file.writer(io, &buffer);
    try output.interface.writeAll(before);
    try names.writeTable(&output);
    try output.interface.flush();
    const written = try tmp.dir.readFileAlloc(io, "table", allocator, .unlimited);
    defer allocator.free(written);
    try std.testing.expectEqualSlices(u8, expected.written(), written);
    try std.testing.expectEqual(spills, names.temporary != null);
}

test "[property] - [zfi writer]: a table of names built in parts equals one built whole" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(std.testing.random_seed);
    const random = prng.random();
    errdefer std.debug.print("seed={d}\n", .{std.testing.random_seed});
    const many = 130_000;
    const hashes = try allocator.alloc(u64, many);
    defer allocator.free(hashes);
    for (hashes) |*name_hash| name_hash.* = random.int(u64);
    for ([_]usize{ 1, 200, NameHashes.KEPT, NameHashes.KEPT + 1 }) |count| try expectSameTable(hashes[0..count], false);
    try expectSameTable(hashes, true);
    for (hashes, 0..) |*name_hash, i| if (i % 3 == 0) {
        name_hash.* = hashes[random.uintLessThan(usize, 5) * 3 + 1];
    };
    try expectSameTable(hashes, true);
}

test "[edge] - [zfi writer]: a table built in parts holds one name repeated, names that wrap around, and a part long unused" {
    const allocator = std.testing.allocator;
    const hashes = try allocator.alloc(u64, NameHashes.KEPT + 5000);
    defer allocator.free(hashes);
    const last_part = std.math.maxInt(u64) - (std.math.maxInt(u64) / NameTable.PARTS);
    for ([_]u64{ 0, 1 << 63, last_part - 1, last_part + 1, std.math.maxInt(u64) }) |repeated| {
        @memset(hashes, repeated);
        try expectSameTable(hashes, true);
    }
    for (hashes, 0..) |*name_hash, i| name_hash.* = if (i % 2 == 0) last_part - 1 - i else std.math.maxInt(u64) - i;
    try expectSameTable(hashes, true);
    for (hashes, 0..) |*name_hash, i| name_hash.* = if (i == 0 or i > hashes.len - 3) i else @as(u64, 1) << 60 | NameTable.hash(std.mem.asBytes(&i)) >> 8;
    try expectSameTable(hashes, true);
}

test "[failure] - [zfi writer]: parse errors precede record write failures" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var data: std.ArrayList(u8) = .empty;
    defer data.deinit(allocator);
    for (0..FLUSHED_RECORDS) |_| try data.appendSlice(allocator, ">name\nACGT\n");
    try data.append(allocator, '>');
    try data.appendNTimes(allocator, 'A', MAX_INDEX_NAME_LEN + 1);
    try data.appendSlice(allocator, "\nACGT\n");
    var temporary = std.testing.tmpDir(.{});
    defer temporary.cleanup();
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    const buffers = try allocator.create(OutputBuffers);
    defer allocator.destroy(buffers);
    var writer = ZfiWriter.init(allocator, io, .empty, "missing/out.zfi", buffers, .{ .failure = &failure, .deferred = true });
    writer.dir = temporary.dir;
    defer writer.deinit();
    var reader = std.Io.Reader.fixed(data.items);
    var buffer: [8192]u8 = undefined;
    try std.testing.expectError(error.InvalidIndex, scanFastaReader(allocator, &reader, &buffer, .{ .failure = &failure }, &writer, ZfiWriter.emit));
    try std.testing.expect(writer.write_failed);
    try std.testing.expectEqual(diagnostics.Code.@"index.identifier_too_long", failure.primary().?.code());
    var letters = fasta.LetterCounter{ .allocator = allocator };
    try std.testing.expectError(error.InvalidIndex, writer.finish(FLUSHED_RECORDS, data.items.len, 0, &letters));
    try std.testing.expectEqual(diagnostics.Code.@"index.identifier_too_long", failure.primary().?.code());
}

test "[edge] - [fasta scanner]: a last line that fills a line with the next header still takes one step" {
    const allocator = std.testing.allocator;
    const Steps = struct {
        chunk: []const u8,
        whole: usize = 0,
        fn emit(self: *@This(), record: ScannedRecord) !void {
            const name = @intFromPtr(record.name.ptr);
            self.whole += @intFromBool(name >= @intFromPtr(self.chunk.ptr) and name < @intFromPtr(self.chunk.ptr) + self.chunk.len);
        }
    };
    const header = ">" ++ "n" ** 25 ++ "\n";
    const line = "ACGT" ** 15 ++ "\n";
    const filling = line[0 .. 60 - header.len] ++ "\n";
    const records = [_][]const u8{ header ++ line ++ filling, header ++ line ** 34 ++ filling, header ++ line ** 7 ++ filling, header ++ line ++ "AC\n" };
    for ([_][]const usize{ &.{0}, &.{1}, &.{ 0, 1, 2 }, &.{ 3, 0, 3, 3, 2 } }) |order| {
        for ([_]bool{ false, true }) |counts_letters| {
            var data: std.ArrayList(u8) = .empty;
            defer data.deinit(allocator);
            for (0..300) |i| try data.appendSlice(allocator, records[order[i % order.len]]);
            var letters = fasta.LetterCounter{ .allocator = allocator };
            var failure: diagnostics.Failure = undefined;
            var state = RecordScanner{ .allocator = allocator, .diag = .{ .failure = &failure }, .letters = if (counts_letters) &letters else null };
            defer state.name.deinit(allocator);
            var steps = Steps{ .chunk = data.items };
            try state.processChunk(data.items, 0, null, &steps, Steps.emit);
            try std.testing.expectEqual(@as(usize, 299), steps.whole);
            if (order.len == 1) try std.testing.expectEqual(records[order[0]].len, state.expected_record_bytes);
        }
    }
}

test "[failure] - [index diagnostics]: retains scanner limit operands and source positions" {
    var failure: diagnostics.Failure = undefined;
    var state = RecordScanner{ .allocator = std.testing.allocator, .diag = .{ .failure = &failure } };
    defer state.name.deinit(std.testing.allocator);
    defer state.side_table.deinit(std.testing.allocator);
    const max = std.math.maxInt(u32);
    const Ctx = struct {
        fn emit(_: *@This(), _: ScannedRecord) !void {
            unreachable;
        }
    };
    var ctx = Ctx{};
    var count: u32 = max;
    var emitter = CountedEmitter(*Ctx, Ctx.emit){ .ctx = &ctx, .record_count = &count, .diag = state.diag };
    const Emitter = @TypeOf(emitter);
    for (0..3) |i| {
        failure.reset(.index);
        state.in_pending_line = true;
        state.pending_line_file_offset = 700;
        state.pending_line_bases = if (i == 0) max else 0;
        state.pending_line_bytes = if (i == 0) 0 else max;
        if (i == 2) {
            try std.testing.expectError(error.InvalidIndex, state.emitRecord(&emitter, Emitter.emit));
        } else {
            try std.testing.expectError(error.InvalidIndex, state.processChunk("A", 700, null, &emitter, Emitter.emit));
        }
        const primary = failure.primary().?;
        const details = primary.details.@"index.sequence_line_too_long";
        try std.testing.expectEqual(@as(u128, max) + 1, details.observed.exact);
        try std.testing.expectEqual(if (i == 0) diagnostics.IndexField.line_bases else .line_bytes, details.field);
        try std.testing.expectEqual(if (i == 2) diagnostics.LineWidthRole.synthetic_separator else .index_geometry, details.width_role);
        try std.testing.expectEqual(@as(?u64, 700), primary.at.location.offset);
    }
    failure.reset(.index);
    state.in_pending_line = false;
    state.pending_line_bytes = 0;
    state.pending_line_bases = 0;
    try state.processChunk(">name\nA\n", 42, null, &emitter, Emitter.emit);
    try std.testing.expectError(error.InvalidIndex, state.emitRecord(&emitter, Emitter.emit));
    const primary = failure.primary().?;
    try std.testing.expectEqual(@as(u128, max) + 1, primary.details.@"index.record_count_limit_exceeded".record_count.exact);
    try std.testing.expectEqual(@as(?u64, 42), primary.at.location.offset);
    try std.testing.expectEqual(@as(?u64, 1), primary.at.record);

    failure.reset(.index);
    state.in_pending_line = true;
    state.pending_line_file_offset = 48;
    state.pending_line_bytes = max;
    try std.testing.expectError(error.InvalidIndex, state.processChunk("\n", 48, null, &emitter, Emitter.emit));
    try std.testing.expectEqual(diagnostics.Code.@"index.sequence_line_too_long", failure.primary().?.code());
    try std.testing.expectEqual(@as(?u64, 48), failure.primary().?.at.location.offset);
    try std.testing.expectEqual(@as(?u64, 1), failure.primary().?.at.record);

    failure.reset(.index);
    var failing = std.testing.FailingAllocator.init(std.testing.allocator, .{ .fail_index = 0 });
    var naming = RecordScanner{ .allocator = failing.allocator(), .diag = .{ .failure = &failure } };
    try std.testing.expectError(error.OutOfMemory, naming.processChunk(">name", 0, null, &emitter, Emitter.emit));
    try std.testing.expectEqual(diagnostics.AllocationRole.names, failure.primary().?.details.@"resource.out_of_memory".allocation_role);
    try std.testing.expectEqual(@as(?u64, 0), failure.primary().?.at.location.offset);
    try std.testing.expectEqual(@as(?u64, 1), failure.primary().?.at.record);
}

test "[failure] - [index diagnostics]: parser failure promotes over deferred catalog cause" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var data: std.ArrayList(u8) = .empty;
    defer data.deinit(allocator);
    for (0..FLUSHED_RECORDS) |_| try data.appendSlice(allocator, ">name\nACGT\n");
    try data.append(allocator, '>');
    try data.appendNTimes(allocator, 'A', MAX_INDEX_NAME_LEN + 1);
    var temporary = std.testing.tmpDir(.{});
    defer temporary.cleanup();
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    const buffers = try allocator.create(OutputBuffers);
    defer allocator.destroy(buffers);
    var writer = ZfiWriter.init(allocator, io, .empty, "missing/out.zfi", buffers, .{ .failure = &failure, .deferred = true, .at = .{} });
    writer.dir = temporary.dir;
    defer writer.deinit();
    var reader = std.Io.Reader.fixed(data.items);
    var buffer: [8192]u8 = undefined;
    try std.testing.expectError(error.InvalidIndex, scanFastaReader(allocator, &reader, &buffer, .{ .failure = &failure }, &writer, ZfiWriter.emit));
    try std.testing.expectEqual(diagnostics.Code.@"index.identifier_too_long", failure.primary().?.code());
    try std.testing.expectEqual(@as(?u64, FLUSHED_RECORDS + 1), failure.primary().?.at.record);
    try std.testing.expectEqual(@as(?u64, FLUSHED_RECORDS * ">name\nACGT\n".len), failure.primary().?.at.location.offset);
    try std.testing.expectEqual(@as(usize, 1), failure.secondaryItems().len);
    try std.testing.expectEqual(diagnostics.Code.@"io.create_failed", failure.secondaryItems()[0].code());
    try std.testing.expectEqual(error.FileNotFound, failure.secondaryItems()[0].cause.?.zig);
}

test "[failure] - [index diagnostics]: spill IO retains causes and exact short reads" {
    const Fault = struct {
        fn write(_: ?*anyopaque, _: std.Io.File, _: []const u8, _: []const []const u8, _: usize, _: u64) std.Io.File.WritePositionalError!usize {
            return error.NoSpaceLeft;
        }
        fn read(_: ?*anyopaque, _: std.Io.File, _: []const []u8, _: u64) std.Io.File.ReadPositionalError!usize {
            return error.InputOutput;
        }
        fn short(_: ?*anyopaque, _: std.Io.File, _: []const []u8, _: u64) std.Io.File.ReadPositionalError!usize {
            return 0;
        }
        fn laterRead(userdata: ?*anyopaque, file: std.Io.File, data: []const []u8, offset: u64) std.Io.File.ReadPositionalError!usize {
            if (offset != 0) return error.InputOutput;
            return std.testing.io.vtable.fileReadPositional(userdata, file, data, offset);
        }
    };
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    const data = try allocator.alloc(u8, Spool.MEMORY_BYTES + 1);
    defer allocator.free(data);
    @memset(data, 'A');
    for (0..4) |i| {
        var failure: diagnostics.Failure = undefined;
        failure.reset(.index);
        var buffer: [INDEX_OUTPUT_BUFFER_BYTES]u8 = undefined;
        var spool = testSpool(&failure, .side_spool, &buffer);
        defer spool.deinit();
        var vtable = io.vtable.*;
        if (i == 0) {
            vtable.fileWritePositional = Fault.write;
            spool.io = .{ .userdata = io.userdata, .vtable = &vtable };
            try spool.append(data);
            try std.testing.expectError(error.Io, spool.flush());
            try std.testing.expectEqual(diagnostics.Code.@"io.write_failed", failure.primary().?.code());
            try std.testing.expectEqual(error.NoSpaceLeft, failure.primary().?.cause.?.zig);
        } else {
            try spool.append(data);
            try spool.flush();
            vtable.fileReadPositional = switch (i) {
                1 => Fault.read,
                2 => Fault.short,
                else => Fault.laterRead,
            };
            spool.io = .{ .userdata = io.userdata, .vtable = &vtable };
            var output = std.Io.Writer.Allocating.init(allocator);
            defer output.deinit();
            try std.testing.expectError(error.Io, readSpool(&spool, &output.writer));
            if (i == 1 or i == 3) {
                try std.testing.expectEqual(diagnostics.Code.@"io.read_failed", failure.primary().?.code());
                try std.testing.expectEqual(error.InputOutput, failure.primary().?.cause.?.zig);
            } else {
                const details = failure.primary().?.details.@"io.unexpected_eof".exact;
                try std.testing.expectEqual(@as(u64, INDEX_OUTPUT_BUFFER_BYTES), details.requested_bytes);
                try std.testing.expectEqual(@as(u64, 0), details.received_bytes);
                try std.testing.expectEqual(@as(?diagnostics.Cause, null), failure.primary().?.cause);
            }
            const expected_offset: u64 = if (i == 3) INDEX_OUTPUT_BUFFER_BYTES else 0;
            try std.testing.expectEqual(expected_offset, output.written().len);
            try std.testing.expectEqual(@as(?u64, expected_offset), failure.primary().?.at.location.offset);
        }
        try std.testing.expectEqual(diagnostics.SourceId.side_spool, failure.primary().?.at.source.?);
    }
    for ([_]struct { diagnostics.Code, ?@TypeOf(&Fault.read) }{ .{ .@"io.write_failed", null }, .{ .@"io.read_failed", Fault.read }, .{ .@"io.unexpected_eof", Fault.short } }) |case| {
        const code, const read = case;
        var failure: diagnostics.Failure = undefined;
        failure.reset(.index);
        var vtable = io.vtable.*;
        if (read) |fault| vtable.fileReadPositional = fault else vtable.fileWritePositional = Fault.write;
        var names = NameHashes{ .diag = .{ .failure = &failure }, .allocator = allocator, .io = .{ .userdata = io.userdata, .vtable = &vtable }, .environ = .empty };
        defer names.deinit();
        var output: std.Io.File.Writer = .init(undefined, io, data);
        try std.testing.expectError(error.Io, for (0..2 * NameHashes.KEPT) |i| {
            names.add(NameTable.hash(std.mem.asBytes(&i))) catch |err| break err;
        } else names.writeTable(&output));
        try std.testing.expectEqual(code, failure.primary().?.code());
        try std.testing.expectEqual(diagnostics.SourceId.name_spool, failure.primary().?.at.source.?);
    }
}

test "[regression] - [index diagnostics]: removed staging does not remain staged" {
    const io = std.testing.io;
    var temporary = std.testing.tmpDir(.{});
    defer temporary.cleanup();
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    var atomic = try temporary.dir.createFileAtomic(io, "out.zfi", .{ .replace = true });
    const basename = std.fmt.hex(atomic.file_basename_hex);
    failure.outputs.file.state = .staged;
    try std.testing.expectEqual(error.Io, failure.fail(.{ .details = .{ .@"io.write_failed" = {} }, .stage = .write, .cause = .{ .zig = error.NoSpaceLeft } }));

    diagnostics.discardStaged(&atomic, io, &failure, .zfi);

    try std.testing.expectError(error.FileNotFound, temporary.dir.statFile(io, &basename, .{}));
    try std.testing.expectEqual(.aborted, failure.outputs.file.state);
    try std.testing.expectEqual(error.NoSpaceLeft, failure.primary().?.cause.?.zig);
}

test "[failure] - [index diagnostics]: cleanup uncertainty preserves primary and published state" {
    const Fault = struct {
        fn remove(_: ?*anyopaque, _: std.Io.Dir, _: []const u8) std.Io.Dir.DeleteFileError!void {
            return error.AccessDenied;
        }
    };
    const io = std.testing.io;
    var temporary = std.testing.tmpDir(.{});
    defer temporary.cleanup();
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    var atomic = try temporary.dir.createFileAtomic(io, "out.zfi", .{ .replace = true });
    const basename = std.fmt.hex(atomic.file_basename_hex);
    defer temporary.dir.deleteFile(io, &basename) catch {};
    failure.outputs.file.state = .staged;
    try std.testing.expectEqual(error.Io, failure.fail(.{ .details = .{ .@"io.write_failed" = {} }, .stage = .write, .cause = .{ .zig = error.NoSpaceLeft } }));
    var vtable = io.vtable.*;
    vtable.dirDeleteFile = Fault.remove;

    diagnostics.discardStaged(&atomic, .{ .userdata = io.userdata, .vtable = &vtable }, &failure, .zfi);

    try std.testing.expectEqual(.unknown, failure.outputs.file.state);
    try std.testing.expectEqual(error.NoSpaceLeft, failure.primary().?.cause.?.zig);
    try std.testing.expectEqual(@as(usize, 1), failure.secondaryItems().len);
    try std.testing.expectEqual(error.AccessDenied, failure.secondaryItems()[0].cause.?.zig);
    _ = try temporary.dir.statFile(io, &basename, .{});

    failure.reset(.index);
    atomic = try temporary.dir.createFileAtomic(io, "published.zfi", .{ .replace = true });
    try atomic.file.writePositionalAll(io, "index", 0);
    try atomic.replace(io);
    failure.outputs.file.state = .published;
    diagnostics.discardStaged(&atomic, io, &failure, .zfi);
    try std.testing.expectEqual(.published, failure.outputs.file.state);
    try std.testing.expect(failure.primary() == null);
    try std.testing.expectEqual(@as(u64, 5), (try temporary.dir.statFile(io, "published.zfi", .{})).size);
}

test "[edge] - [index diagnostics]: a buffer wider than u32 rejects before narrowing" {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    var reader = std.Io.Reader.fixed(">name\nACGT\n");
    var empty_buffer: [0]u8 = .{};
    var output_bytes: [16]u8 = undefined;
    var output = std.Io.Writer.fixed(&output_bytes);
    var failing = std.testing.FailingAllocator.init(std.testing.allocator, .{ .fail_index = 0 });
    try std.testing.expectError(error.InvalidArgument, scanFaiReader(failing.allocator(), &reader, &empty_buffer, &output, .{ .failure = &failure }));
    try std.testing.expectEqual(@as(usize, 0), output.buffered().len);
    try std.testing.expectEqual(@as(usize, 0), reader.seek);
    try std.testing.expectEqual(@as(usize, 0), failing.allocations);
    try std.testing.expectEqual(diagnostics.Code.@"usage.invalid_option_value", failure.primary().?.code());
    failure.reset(.index);
    try checkReadBufferSize(1, &failure);
    try checkReadBufferSize(std.math.maxInt(u32), &failure);
    try std.testing.expect(failure.primary() == null);
    if (comptime @sizeOf(usize) > @sizeOf(u32)) {
        const count: usize = @as(usize, std.math.maxInt(u32)) + 1;
        try std.testing.expectError(error.CapacityExceeded, checkReadBufferSize(count, &failure));
        const capacity = failure.primary().?.details.@"resource.capacity_limit_exceeded";
        try std.testing.expectEqual(diagnostics.CapacityRole.reader_buffer, capacity.capacity_role);
        try std.testing.expectEqual(@as(u128, std.math.maxInt(u32)), capacity.limit);
        try std.testing.expectEqual(@as(u128, count), capacity.required.exact);
    }
}

test "[edge] - [zfi writer]: a sequence or a side table past its encoded limit fails with the limit" {
    const allocator = std.testing.allocator;
    const ZfiRecord = index_format.ZfiRecord;
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    const buffers = try allocator.create(OutputBuffers);
    defer allocator.destroy(buffers);
    var writer = ZfiWriter.init(allocator, std.testing.io, .empty, "unused", buffers, .{ .failure = &failure });
    defer writer.deinit();
    const reference = diagnostics.Reference{ .source = .fasta, .location = .{ .offset = 70 }, .record = 3 };
    const runs = [_]index_format.LineRun{.{ .base_start = 0, .byte_offset = 73, .line_bytes = 9, .line_bases = 8 }};
    var record = ScannedRecord{ .name = "x", .header_offset = 70, .reference = &reference, .seq_offset = 73, .seq_len = ZfiRecord.MAX_SEQUENCE_LENGTH, .line_bases = 60, .line_bytes = 61, .uses_uniform_formula = true };
    try writer.add(record);
    record.seq_len += 1;
    try std.testing.expectError(error.CapacityExceeded, writer.add(record));
    try std.testing.expectEqual(diagnostics.CapacityRole.sequence_length, failure.primary().?.details.@"resource.capacity_limit_exceeded".capacity_role);
    try std.testing.expectEqual(@as(?u64, 3), failure.primary().?.at.record);

    failure.reset(.index);
    record.seq_len = 8;
    record.uses_uniform_formula = false;
    record.side_table = &runs;
    writer.side_tables.len = ZfiRecord.MAX_SIDE_TABLE_OFFSET;
    _ = try writer.addSideTable(record);
    writer.side_tables.len = ZfiRecord.MAX_SIDE_TABLE_OFFSET + 8;
    try std.testing.expectError(error.CapacityExceeded, writer.addSideTable(record));
    const details = failure.primary().?.details.@"resource.capacity_limit_exceeded";
    try std.testing.expectEqual(diagnostics.CapacityRole.side_offset, details.capacity_role);
    try std.testing.expectEqual(@as(u128, ZfiRecord.MAX_SIDE_TABLE_OFFSET), details.limit);
}

test "[failure] - [index diagnostics]: reports the known ZFI path buffer limit" {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    var buffer: [8]u8 = undefined;
    try std.testing.expectError(error.Io, zfiOutputPath(std.testing.io, &buffer, "input", .{ .failure = &failure }));
    const primary = failure.primary().?;
    try std.testing.expectEqual(diagnostics.Code.@"io.invalid_path", primary.code());
    try std.testing.expectEqual(diagnostics.Stage.create, primary.stage);
    try std.testing.expectEqual(diagnostics.SourceId.zfi, primary.at.source);
    try std.testing.expect(primary.cause == null);
    const details = primary.details.@"io.invalid_path";
    try std.testing.expectEqual(diagnostics.PathReason.too_long, details.reason);
    try std.testing.expectEqual(@as(?u64, buffer.len), details.limit_bytes);
}
