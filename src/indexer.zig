//! Builds `.zfi` and `.fai` indexes in one pass through a 256 KiB reader. A header starts with `>`
//! at line start; names and bases follow `fasta.zig`. Empty records are skipped; every other
//! record is kept, duplicate names included. A record is uniform when all lines share one width (a
//! shorter last line is allowed); any other layout gets a side table of line runs, and
//! `--emit-fai` rejects it. Dense runs of lines are checked in vector blocks; the first odd byte
//! drops back to the line parser at that byte. A `.zfi` streams its records to a staged file; name
//! hashes and side tables wait in memory, and from 1 MiB on in temporary files that lose their
//! name at once, so a killed run leaves none. Output is published only after re-checking the
//! FASTA's size and mtime and keeps a replaced `.zfi`'s permissions; `.fai` reaches stdout only
//! once the whole file is accepted. A scanned record borrows the scanner until its callback ends.

const std = @import("std");
const builtin = @import("builtin");
const index_format = @import("index_format.zig");
const fasta = @import("fasta.zig");
const platform = @import("platform.zig");
const diagnostics = @import("diagnostics");

pub const INDEX_READ_BUFFER_BYTES = 256 * 1024;

pub const MAX_INDEX_NAME_LEN = fasta.MAX_NAME_BYTES;

const ScannedRecord = fasta.ScannedRecord;

const ScanOptions = struct {
    collect_side_tables: bool = false,
    require_initial_header: bool = false,
    letters: ?*fasta.LetterCounter = null,
    refuse_damage: bool = false,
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

const ZfiWriter = struct {
    diag: Diagnostics,
    io: std.Io,
    dir: std.Io.Dir = .cwd(),
    path: []const u8,
    name_hashes: Spool,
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
            .name_hashes = .{ .diag = diag, .allocator = allocator, .io = io, .environ = environ, .role = .name_spool, .buffer = &buffers[1] },
            .side_tables = .{ .diag = diag, .allocator = allocator, .io = io, .environ = environ, .role = .side_spool, .buffer = &buffers[2] },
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
        try self.name_hashes.append(std.mem.asBytes(&index_format.NameTable.hash(record.name)));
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
        const table = try self.nameTable(count);
        defer self.name_hashes.allocator.free(table);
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
        writeLastSections(&output.interface, table, name_table_bytes, &letters, n_runs) catch |err| return self.writeFailed(output.err orelse err);
        if (diagnostics.flushOutput(&output, &self.diag.failure.outputs.file)) |cause| return self.diag.fail(.{ .@"io.flush_failed" = {} }, .flush, .zfi, cause);
        const front = index_format.encodeZfiFront(count, size, mtime, .{ self.record_bytes, self.side_tables.len, name_table_bytes, letters.bytes().len, if (n_runs) |runs| index_format.nRunsBytes(runs.len) else null });
        file.writePositionalAll(self.io, &front, 0) catch |err| return self.writeFailed(err);
    }

    fn writeLastSections(writer: *std.Io.Writer, name_table: []const u32, name_table_bytes: u64, letters: *const index_format.EncodedLetters, n_runs: ?[]const fasta.NRun) std.Io.Writer.Error!void {
        try index_format.NameTable.write(name_table, writer);
        try writer.splatByteAll(0, @intCast(index_format.sectionPadding(name_table_bytes)));
        try writer.writeAll(letters.bytes());
        if (n_runs) |runs| try index_format.writeNRuns(runs, writer);
    }

    fn nameTable(self: *ZfiWriter, count: u32) ![]const u32 {
        const hashes = &self.name_hashes;
        var table = index_format.NameTable.Builder.init(hashes.allocator, count) catch return self.diag.oom(.name_map, null);
        errdefer table.deinit(hashes.allocator);
        try hashes.flush();
        var offset: u64 = 0;
        while (offset < hashes.len) {
            const block = try hashes.read(offset);
            for (std.mem.bytesAsSlice(u64, block)) |name_hash| table.insertHash(name_hash);
            offset += block.len;
        }
        return table.finish();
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

test "[integration] - [zfi writer]: spilled name hashes give the table that the names give" {
    const allocator = std.testing.allocator;
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    const buffers = try allocator.create(OutputBuffers);
    defer allocator.destroy(buffers);
    var writer = ZfiWriter.init(allocator, std.testing.io, .empty, "unused", buffers, .{ .failure = &failure });
    defer writer.deinit();
    const count = Spool.MEMORY_BYTES / @sizeOf(u64) + 4096;
    var expected = try index_format.NameTable.Builder.init(allocator, count);
    defer expected.deinit(allocator);
    for (0..count) |i| {
        var buffer: [16]u8 = undefined;
        const name = try std.fmt.bufPrint(&buffer, "n{d}", .{i / 2});
        try writer.name_hashes.append(std.mem.asBytes(&index_format.NameTable.hash(name)));
        expected.insert(name);
    }
    const table = try writer.nameTable(count);
    defer allocator.free(table);
    try std.testing.expect(writer.name_hashes.temporary != null);
    try std.testing.expectEqualSlices(u32, expected.finish(), table);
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
        var spool = testSpool(&failure, .name_spool, &buffer);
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
