//! Builds `.zfi` and `.fai` indexes in one pass through a 256 KiB reader.
//! A header starts with `>` at line start; names and bases follow `fasta.zig`. Empty records are
//! skipped; every other record is kept, duplicate names included.
//! A record is uniform when all lines share one width (a shorter last line is allowed); any other
//! layout gets a side table, and `--emit-fai` rejects it. Dense runs of lines are checked in
//! vector blocks; the first odd byte drops back to the line parser at that byte.
//! Inputs over 32 MiB stream records to the output and spill names and side tables to owner-only
//! temporary files after 1 MiB. Output is published only after re-checking the FASTA's size and
//! mtime and keeps a replaced `.zfi`'s permissions; `.fai` reaches stdout only after the whole
//! file is accepted. A record handed to an emit callback borrows the scanner until it returns.

const std = @import("std");
const builtin = @import("builtin");
const index_format = @import("index_format.zig");
const fasta = @import("fasta.zig");
const platform = @import("platform.zig");
const diagnostics = @import("diagnostics");

pub const INDEX_READ_BUFFER_BYTES = 256 * 1024;

pub const MAX_INDEX_NAME_LEN = std.math.maxInt(u16);

const ScanOptions = struct {
    collect_side_tables: bool = false,
    require_initial_header: bool = false,
    failure: *diagnostics.Failure,
};

pub const Options = struct {
    emit_fai: bool = false,
};

pub const Result = struct { record_count: u32 };

pub const FastaRecordEmit = struct {
    record: IndexRecord,
    name: []const u8,
    source_reference: ?*const diagnostics.Reference = null,
    nonuniform_reason: diagnostics.NonuniformReason = .nonuniform_layout,
    nonuniform_line: ?diagnostics.Geometry = null,
    uses_uniform_formula: bool,
    side_table: []const u8 = &.{},
};

pub const ZfiIndex = struct {
    records: std.ArrayList(IndexRecord),
    side_tables: std.ArrayList(u8),
    name_blob: std.ArrayList(u8),
    name_table: []u32 = &.{},

    pub fn deinit(self: *ZfiIndex, allocator: std.mem.Allocator) void {
        self.records.deinit(allocator);
        self.side_tables.deinit(allocator);
        self.name_blob.deinit(allocator);
        allocator.free(self.name_table);
    }
};

pub fn scanZfiReader(
    allocator: std.mem.Allocator,
    reader: *std.Io.Reader,
    read_buf: []u8,
    options: ScanOptions,
) !ZfiIndex {
    var index = ZfiIndex{
        .records = .empty,
        .side_tables = .empty,
        .name_blob = .empty,
    };
    errdefer index.deinit(allocator);
    const diag = Diagnostics{ .failure = options.failure };
    try checkReadBufferSize(read_buf.len, options.failure);
    index.records.ensureTotalCapacity(allocator, ZFI_INITIAL_RECORD_CAPACITY) catch return diag.oom(.records, ZFI_INITIAL_RECORD_CAPACITY * @sizeOf(IndexRecord));

    const Ctx = struct {
        index: *ZfiIndex,
        allocator: std.mem.Allocator,
        diag: Diagnostics,

        fn emit(ctx: *@This(), emit_info: FastaRecordEmit) !void {
            var rec = emit_info.record;
            if (!emit_info.uses_uniform_formula) {
                const local_offset = ctx.index.side_tables.items.len;
                ctx.index.side_tables.appendSlice(ctx.allocator, emit_info.side_table) catch return ctx.diag.forRecord(emit_info).oom(.side_tables, emit_info.side_table.len);
                try ctx.diag.forRecord(emit_info).markNonUniform(&rec, local_offset, .local);
            }
            try embedZfiName(ctx.allocator, &rec, emit_info.name, &ctx.index.name_blob, ctx.diag.forRecord(emit_info));
            ctx.index.records.append(ctx.allocator, rec) catch return ctx.diag.forRecord(emit_info).oom(.records, @sizeOf(IndexRecord));
        }
    };

    var ctx = Ctx{ .index = &index, .allocator = allocator, .diag = diag };
    _ = try scanFastaReader(
        allocator,
        reader,
        read_buf,
        .{
            .collect_side_tables = true,
            .require_initial_header = options.require_initial_header,
            .failure = options.failure,
        },
        &ctx,
        Ctx.emit,
    );
    try finalizeSideTableOffsets(&index, diag);
    var table = index_format.NameTable.Builder.init(allocator, index.records.items.len) catch return diag.oom(.name_map, null);
    for (index.records.items) |rec| table.insertHash(index_format.NameTable.hash(index.name_blob.items[rec.name_offset..][0..rec.name_len]));
    index.name_table = table.finish();
    return index;
}

pub fn scanZfiData(
    allocator: std.mem.Allocator,
    data: []const u8,
) !ZfiIndex {
    var r = std.Io.Reader.fixed(data);
    var read_buf: [INDEX_READ_BUFFER_BYTES]u8 = undefined;
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    return scanZfiReader(allocator, &r, &read_buf, .{ .failure = &failure });
}

pub fn writeZfiIndexFile(
    io: std.Io,
    path: []const u8,
    index: *const ZfiIndex,
    source_size: u64,
    source_mtime_ns: u64,
) !void {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    _ = try checkedZfiRecordCount(index.records.items.len, .{ .failure = &failure });
    const file = try std.Io.Dir.cwd().createFile(io, path, .{});
    defer file.close(io);

    var file_buf: [INDEX_OUTPUT_BUFFER_BYTES]u8 = undefined;
    var file_fw = file.writer(io, &file_buf);
    try writeZfiIndex(&file_fw.interface, index, source_size, source_mtime_ns);
    try file_fw.flush();
}

pub fn zfiIndexToBytes(allocator: std.mem.Allocator, index: *const ZfiIndex, source_size: u64, source_mtime_ns: u64, failure: *diagnostics.Failure) diagnostics.Error![]u8 {
    return serializeZfiIndex(allocator, index, source_size, source_mtime_ns, .{ .failure = failure }) catch return diagnostics.metadata(failure.primary().?.code()).returned_error;
}

pub fn scanFastaReader(
    allocator: std.mem.Allocator,
    reader: *std.Io.Reader,
    read_buf: []u8,
    options: ScanOptions,
    ctx: anytype,
    comptime emitRecord: fn (@TypeOf(ctx), FastaRecordEmit) anyerror!void,
) !u32 {
    try checkReadBufferSize(read_buf.len, options.failure);
    var state = RecordScanner{
        .allocator = allocator,
        .collect_side_tables = options.collect_side_tables,
        .diag = .{ .failure = options.failure, .format = if (options.collect_side_tables) .zfi else .fai },
    };
    defer state.name.deinit(allocator);
    defer if (options.collect_side_tables) state.side_table.deinit(allocator);
    var record_count: u32 = 0;
    var emitter = IndexEmitter(@TypeOf(ctx), emitRecord){ .ctx = ctx, .record_count = &record_count, .diag = state.diag };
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
    if (!options.emit_fai and stat.size > index_format.MAX_ZFI_SOURCE_OFFSET) return failure.fail(.{ .details = .{ .@"resource.capacity_limit_exceeded" = .{ .capacity_role = .input_bytes, .limit = index_format.MAX_ZFI_SOURCE_OFFSET, .required = .{ .exact = stat.size } } }, .stage = .stat, .at = .{ .source = .fasta } });
    const buffers = allocator.create(IndexBuffers) catch return diag.oom(.reader_buffer, @sizeOf(IndexBuffers));
    defer allocator.destroy(buffers);
    const count = (if (stat.size <= SMALL_INDEX_MAX_BYTES)
        runIndexSmall(allocator, io, environ, path, options, file, stat, diag, buffers)
    else
        runIndexLarge(allocator, io, environ, path, options, file, stat, diag, buffers)) catch |err| {
        if (failure.primary()) |primary| return diagnostics.metadata(primary.code()).returned_error;
        return failure.fail(.{ .details = .{ .@"internal.consistency_failed" = .{ .component = .indexer, .check = .codec_state } }, .stage = .scan, .at = .{ .source = .fasta }, .cause = .{ .zig = err } });
    };
    failure.work_complete = true;
    try failure.finishDeferred();
    failure.succeed();
    return .{ .record_count = count };
}

const IndexRecord = index_format.IndexRecord;
const ZfiHeader = index_format.ZfiHeader;
const ZFI_MAGIC = index_format.ZFI_MAGIC;

const FILE_IO_BUFFER_BYTES = 8 * 1024;
const INDEX_OUTPUT_BUFFER_BYTES = 64 * 1024;
const INDEX_PATH_BUFFER_BYTES = std.Io.Dir.max_path_bytes;
const SMALL_INDEX_MAX_BYTES = 32 * 1024 * 1024;

const IndexBuffers = struct {
    file_io: [FILE_IO_BUFFER_BYTES]u8,
    read: [INDEX_READ_BUFFER_BYTES]u8,
    path: [INDEX_PATH_BUFFER_BYTES]u8,
    output: [INDEX_OUTPUT_BUFFER_BYTES]u8,
    spool: [INDEX_OUTPUT_BUFFER_BYTES]u8,
    stdout: [INDEX_OUTPUT_BUFFER_BYTES]u8,
    copy: [INDEX_OUTPUT_BUFFER_BYTES]u8,
};
const ZFI_INITIAL_RECORD_CAPACITY = 4096;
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

    fn forRecord(self: @This(), info: FastaRecordEmit) @This() {
        var diag = self;
        if (info.source_reference) |reference| diag.at = .{ .source = reference.source, .location = .{ .offset = reference.location.offset }, .record = reference.record };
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
        return self.fail(.{ .@"index.record_count_limit_exceeded" = .{ .record_count = .{ .exact = count }, .max_records = std.math.maxInt(u32), .format = self.format, .limit_role = .scanner_count } }, .scan, .fasta, null);
    }

    fn markNonUniform(self: @This(), record: *IndexRecord, offset: u64, role: diagnostics.OffsetRole) !void {
        record.markNonUniform(offset) catch return self.fail(.{ .@"index.side_table_offset_limit_exceeded" = .{ .offset = offset, .max_offset = index_format.MAX_SIDE_TABLE_OFFSET, .offset_role = role } }, .scan, .zfi, null);
    }
};

const RecordScanner = fasta.RecordScannerWith(Diagnostics);

comptime {
    if (@sizeOf(fasta.LineEntry) != @sizeOf(index_format.SideTableLine)) @compileError("side-table line layout differs");
    for (.{ "base_start", "byte_offset", "line_bytes", "line_bases" }) |field| {
        if (@offsetOf(fasta.LineEntry, field) != @offsetOf(index_format.SideTableLine, field)) @compileError("side-table line layout differs");
    }
}

fn IndexEmitter(comptime Ctx: type, comptime emitRecord: fn (Ctx, FastaRecordEmit) anyerror!void) type {
    return struct {
        ctx: Ctx,
        record_count: *u32,
        diag: Diagnostics,

        fn emit(self: *@This(), info: fasta.ScannedRecord) anyerror!void {
            if (self.record_count.* == std.math.maxInt(u32)) {
                @branchHint(.cold);
                var diag = self.diag;
                diag.at.location.offset = info.header_offset;
                diag.at.record = info.reference.record;
                return diag.recordLimit(@as(u64, self.record_count.*) + 1);
            }
            try emitRecord(self.ctx, .{
                .record = .{
                    .name_offset = info.header_offset + 1,
                    .name_len = @intCast(info.name.len),
                    .seq_offset = info.seq_offset,
                    .seq_len = info.seq_len,
                    .line_bases = info.line_bases,
                    .line_bytes = info.line_bytes,
                },
                .name = info.name,
                .source_reference = info.reference,
                .nonuniform_reason = info.nonuniform_reason,
                .nonuniform_line = info.nonuniform_line,
                .uses_uniform_formula = info.uses_uniform_formula,
                .side_table = info.side_table,
            });
            self.record_count.* += 1;
        }
    };
}

fn finalizeSideTableOffsets(index: *ZfiIndex, diag: Diagnostics) !void {
    const side_table_base = @sizeOf(index_format.ZfiHeader) + index.records.items.len * index_format.ZFI_INDEX_RECORD_BYTES;
    for (index.records.items) |*rec| {
        if (!rec.isUniformWidth()) {
            const local_offset = rec.sideTableOffset();
            try diag.markNonUniform(rec, side_table_base + local_offset, .wire);
        }
    }
}

fn embedZfiName(
    allocator: std.mem.Allocator,
    rec: *IndexRecord,
    name: []const u8,
    name_blob: *std.ArrayList(u8),
    diag: Diagnostics,
) !void {
    try checkNameOffset(name_blob.items.len, diag);
    rec.name_offset = name_blob.items.len;
    rec.name_len = @intCast(name.len);
    name_blob.appendSlice(allocator, name) catch return diag.oom(.names, name.len);
}

fn checkNameOffset(offset: u64, diag: Diagnostics) !void {
    if (offset > index_format.MAX_ZFI_NAME_OFFSET) return diag.capacity(.name_offset, index_format.MAX_ZFI_NAME_OFFSET, offset);
}

fn writeZfiIndex(
    writer: *std.Io.Writer,
    index: *const ZfiIndex,
    source_size: u64,
    source_mtime_ns: u64,
) !void {
    const header = ZfiHeader{
        .magic = ZFI_MAGIC,
        .record_count = @intCast(index.records.items.len),
        .source_size = source_size,
    };
    try writer.writeAll(&index_format.encodeZfiHeader(header));
    for (index.records.items) |rec| try writer.writeAll(std.mem.asBytes(&index_format.ZfiRecord.encode(rec)));
    try writer.writeAll(index.side_tables.items);
    try writer.writeAll(index.name_blob.items);
    try writer.writeAll(std.mem.sliceAsBytes(index.name_table));
    try writer.writeAll(&index_format.encodeZfiSourceId(source_mtime_ns));
    try writer.writeAll(&index_format.encodeZfiNameFooter(index.name_blob.items.len));
}

fn serializeZfiIndex(allocator: std.mem.Allocator, index: *const ZfiIndex, source_size: u64, source_mtime_ns: u64, diag: Diagnostics) ![]u8 {
    _ = try checkedZfiRecordCount(index.records.items.len, diag);
    var aw: std.Io.Writer.Allocating = .init(allocator);
    errdefer aw.deinit();
    writeZfiIndex(&aw.writer, index, source_size, source_mtime_ns) catch return diag.oom(.serialized_index, null);
    return aw.toOwnedSlice() catch return diag.oom(.serialized_index, null);
}

fn checkedZfiRecordCount(count: usize, diag: Diagnostics) !u32 {
    return std.math.cast(u32, count) orelse return diag.fail(.{ .@"index.record_count_limit_exceeded" = .{ .record_count = .{ .exact = count }, .max_records = std.math.maxInt(u32), .format = .zfi, .limit_role = .zfi_header } }, .write, .zfi, null);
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

    fn emitRecord(self: *FaiEmitBuffer, emit_info: FastaRecordEmit) !void {
        if (!emit_info.uses_uniform_formula) {
            const scan_diag = self.diag.forRecord(emit_info);
            const established: diagnostics.Geometry = .{ .line_bases = emit_info.record.line_bases, .line_bytes = emit_info.record.line_bytes };
            const facts: diagnostics.Nonuniform = if (emit_info.nonuniform_line) |offending|
                .{ .reason = emit_info.nonuniform_reason, .expected = established, .observed = offending }
            else
                .{ .reason = emit_info.nonuniform_reason, .observed = established };
            return scan_diag.fail(.{ .@"index.nonuniform_fai" = facts }, .scan, .fasta, null);
        }
        const rec = emit_info.record;
        var suffix_buf: [FAI_SUFFIX_BUFFER_BYTES]u8 = undefined;
        const suffix = formatFaiSuffix(&suffix_buf, rec);
        const total = emit_info.name.len + suffix.len;
        if (total > self.buf.len) {
            try self.flush();
            self.writer.writeAll(emit_info.name) catch |err| return self.diag.fail(.{ .@"io.write_failed" = {} }, .write, .fai_spool, err);
            self.writer.writeAll(suffix) catch |err| return self.diag.fail(.{ .@"io.write_failed" = {} }, .write, .fai_spool, err);
            return;
        }
        if (self.len + total > self.buf.len) try self.flush();
        @memcpy(self.buf[self.len..][0..emit_info.name.len], emit_info.name);
        self.len += emit_info.name.len;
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

fn formatFaiSuffix(buffer: *[FAI_SUFFIX_BUFFER_BYTES]u8, rec: IndexRecord) []const u8 {
    const values = [_]u64{ rec.seq_len, rec.seq_offset, rec.line_bases, rec.line_bytes };
    var len: usize = 0;
    for (values) |value| {
        buffer[len] = '\t';
        len += 1;
        len += appendUnsignedDecimal(buffer[len..], value);
    }
    buffer[len] = '\n';
    return buffer[0 .. len + 1];
}

const FaiSpool = struct {
    diag: Diagnostics,
    role: diagnostics.SourceId = .fai_spool,
    dir: std.Io.Dir,
    close_dir: bool,
    file: std.Io.File,
    name: [FAI_SPOOL_NAME_BUFFER_BYTES]u8,
    name_len: usize,

    fn deinit(self: *FaiSpool, io: std.Io) void {
        self.file.close(io);
        self.dir.deleteFile(io, self.name[0..self.name_len]) catch |err| {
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

fn tryCreateSpool(io: std.Io, dir: std.Io.Dir, close_dir: bool, diag: Diagnostics, role: diagnostics.SourceId, place: diagnostics.TemporaryPlace, directory: []const u8, attempts: *diagnostics.TempAttempts) ?FaiSpool {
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

        var spool = FaiSpool{
            .diag = diag,
            .role = role,
            .dir = dir,
            .close_dir = close_dir,
            .file = file,
            .name = undefined,
            .name_len = name.len,
        };
        @memcpy(spool.name[0..name.len], name);
        diagnostics.registerTemporaryPath(diag.failure, role, directory, name);
        return spool;
    }
    attempts.append(.{ .place = place, .stage = .create, .reason = .collisions, .cause = .{ .zig = error.PathAlreadyExists } });
    return null;
}

fn tryOpenSpoolDir(io: std.Io, path: []const u8, diag: Diagnostics, role: diagnostics.SourceId, place: diagnostics.TemporaryPlace, attempts: *diagnostics.TempAttempts) ?FaiSpool {
    const dir = std.Io.Dir.cwd().openDir(io, path, .{}) catch |err| {
        attempts.append(.{ .place = place, .stage = .open, .reason = .directory_open, .cause = .{ .zig = err } });
        return null;
    };
    return tryCreateSpool(io, dir, true, diag, role, place, path, attempts) orelse {
        dir.close(io);
        return null;
    };
}

fn openFaiSpool(io: std.Io, environ: std.process.Environ, diag: Diagnostics, role: diagnostics.SourceId) !FaiSpool {
    var attempts: diagnostics.TempAttempts = .{};
    const env_names = [_][]const u8{ "TMPDIR", "TEMP", "TMP" };
    for (env_names) |env_name| {
        const path = std.process.Environ.getPosix(environ, env_name) orelse continue;
        if (path.len == 0) continue;
        if (tryOpenSpoolDir(io, path, diag, role, .environment, &attempts)) |spool| return spool;
    }
    if (tryOpenSpoolDir(io, "/tmp", diag, role, .system, &attempts)) |spool| return spool;
    if (tryCreateSpool(io, .cwd(), false, diag, role, .current_directory, ".", &attempts)) |spool| return spool;
    return diag.fail(.{ .@"io.temp_unavailable" = .{ .purpose = switch (role) {
        .name_spool => .names,
        .side_spool => .side_tables,
        .catalog_spool => .catalog,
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

        fn emit(ctx: *@This(), emit_info: FastaRecordEmit) !void {
            try ctx.buffer.emitRecord(emit_info);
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
    var spool = try openFaiSpool(io, environ, diag, .fai_spool);
    defer spool.deinit(io);
    var tmp_fw = spool.file.writer(io, &buffers.spool);
    const count = scanFaiReader(allocator, &reader.interface, &buffers.read, &tmp_fw.interface, .{ .require_initial_header = true, .failure = diag.failure }) catch |err| {
        retainScanCause(diag.failure, reader, &tmp_fw);
        return err;
    };
    if (diagnostics.flushOutput(&tmp_fw, null)) |cause| return diag.fail(.{ .@"io.flush_failed" = {} }, .flush, .fai_spool, cause);
    if (count == 0) return noIndexableRecords(diag);
    try checkSourceUnchanged(io, .cwd(), path, stat, diag);
    const tmp_size = (spool.file.stat(io) catch |err| return diag.fail(.{ .@"io.stat_failed" = {} }, .stat, .fai_spool, err)).size;
    var stdout_fw = std.Io.File.Writer.initStreaming(.stdout(), io, &buffers.stdout);
    var offset: u64 = 0;
    const copy_buf = &buffers.copy;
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

fn runIndexSmall(allocator: std.mem.Allocator, io: std.Io, environ: std.process.Environ, path: []const u8, options: Options, file: std.Io.File, stat: std.Io.File.Stat, diag: Diagnostics, buffers: *IndexBuffers) !u32 {
    var file_reader = file.reader(io, &buffers.file_io);
    if (options.emit_fai) return indexFai(allocator, io, environ, path, stat, &file_reader, buffers, diag);
    const zfi_path = try zfiOutputPath(io, &buffers.path, path, diag);
    var index = scanZfiReader(allocator, &file_reader.interface, &buffers.read, .{ .require_initial_header = true, .failure = diag.failure }) catch |err| {
        retainScanCause(diag.failure, &file_reader, null);
        return err;
    };
    defer index.deinit(allocator);
    const count: u32 = @intCast(index.records.items.len);
    if (count == 0) return noIndexableRecords(diag);
    const mtime = try sourceTimestamp(stat, diag);
    var atomic = std.Io.Dir.cwd().createFileAtomic(io, zfi_path, .{ .replace = true }) catch |err| return diag.fail(.{ .@"io.create_failed" = {} }, .create, .zfi, err);
    defer diagnostics.discardStaged(&atomic, io, diag.failure, .zfi);
    try keepPermissions(io, std.Io.Dir.cwd(), zfi_path, &atomic, diag);
    diag.failure.outputs.file.state = .staged;
    var output = atomic.file.writer(io, &buffers.output);
    writeZfiIndex(&output.interface, &index, stat.size, mtime) catch |err| return diag.fail(.{ .@"io.write_failed" = {} }, .write, .zfi, if (output.err) |cause| cause else err);
    if (diagnostics.flushOutput(&output, &diag.failure.outputs.file)) |cause| return diag.fail(.{ .@"io.flush_failed" = {} }, .flush, .zfi, cause);
    return publishZfi(&atomic, io, path, stat, count, diag);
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

fn runIndexLarge(allocator: std.mem.Allocator, io: std.Io, environ: std.process.Environ, path: []const u8, options: Options, file: std.Io.File, stat: std.Io.File.Stat, diag: Diagnostics, buffers: *IndexBuffers) !u32 {
    var reader = file.reader(io, &buffers.file_io);
    if (options.emit_fai) return indexFai(allocator, io, environ, path, stat, &reader, buffers, diag);
    const zfi_path = try zfiOutputPath(io, &buffers.path, path, diag);
    var deferred = diag;
    deferred.deferred = true;
    deferred.at = .{ .source = .fasta };
    const catalog = allocator.create(StreamedCatalog) catch return diag.oom(.catalog, @sizeOf(StreamedCatalog));
    defer allocator.destroy(catalog);
    catalog.* = .{
        .io = io,
        .path = zfi_path,
        .diag = deferred,
        .names = .{
            .raw = .{ .allocator = allocator, .io = io, .environ = environ, .diag = deferred, .role = .name_spool },
            .lengths = .{ .allocator = allocator, .io = io, .environ = environ, .diag = deferred, .role = .name_spool },
            .compressed = .{ .encoded = .{ .allocator = allocator, .io = io, .environ = environ, .diag = deferred, .role = .name_spool } },
        },
        .sides = .{ .allocator = allocator, .io = io, .environ = environ, .diag = deferred, .role = .side_spool },
    };
    defer catalog.deinit();
    const count = scanFastaReader(allocator, &reader.interface, &buffers.read, .{ .require_initial_header = true, .collect_side_tables = true, .failure = diag.failure }, catalog, StreamedCatalog.emit) catch |err| {
        retainScanCause(diag.failure, &reader, null);
        return err;
    };
    if (count == 0) return noIndexableRecords(diag);
    const mtime = try sourceTimestamp(stat, diag);
    try diag.failure.finishDeferred();
    catalog.diag.deferred = false;
    catalog.names.raw.diag.deferred = false;
    catalog.names.lengths.diag.deferred = false;
    catalog.names.compressed.encoded.diag.deferred = false;
    catalog.sides.diag.deferred = false;
    try catalog.finish(count, stat.size, mtime);
    return publishZfi(&catalog.atomic_file.?, io, path, stat, count, diag);
}

const CatalogBytes = struct {
    diag: Diagnostics,
    allocator: std.mem.Allocator,
    io: std.Io,
    environ: std.process.Environ,
    role: diagnostics.SourceId = .catalog_spool,
    bytes: std.ArrayList(u8) = .empty,
    spool: ?FaiSpool = null,
    buffer: [INDEX_OUTPUT_BUFFER_BYTES]u8 = undefined,
    buffered: usize = 0,
    len: u64 = 0,
    const MEMORY_BYTES = 1024 * 1024;

    fn deinit(self: *@This()) void {
        self.bytes.deinit(self.allocator);
        if (self.spool) |*spool| spool.deinit(self.io);
    }

    fn append(self: *@This(), data: []const u8) !void {
        if (self.spool == null and self.len + data.len <= MEMORY_BYTES) {
            self.bytes.appendSlice(self.allocator, data) catch return self.diag.oom(if (self.role == .side_spool) .side_tables else .names, data.len);
            self.len += data.len;
            return;
        }
        if (self.spool == null) {
            self.spool = try openFaiSpool(self.io, self.environ, self.diag, self.role);
            self.spool.?.file.writePositionalAll(self.io, self.bytes.items, 0) catch |err| return self.diag.fail(.{ .@"io.write_failed" = {} }, .write, self.role, err);
            self.bytes.deinit(self.allocator);
            self.bytes = .empty;
        }
        var remaining = data;
        while (remaining.len > 0) {
            const n = @min(self.buffer.len - self.buffered, remaining.len);
            @memcpy(self.buffer[self.buffered..][0..n], remaining[0..n]);
            self.buffered += n;
            self.len += n;
            remaining = remaining[n..];
            if (self.buffered == self.buffer.len) try self.flush();
        }
    }

    fn flush(self: *@This()) !void {
        if (self.buffered == 0) return;
        self.spool.?.file.writePositionalAll(self.io, self.buffer[0..self.buffered], self.len - self.buffered) catch |err| return self.diag.fail(.{ .@"io.write_failed" = {} }, .write, self.role, err);
        self.buffered = 0;
    }

    fn take(self: *@This(), reader: *std.Io.Reader, file_reader: ?*std.Io.File.Reader, count: usize) ![]const u8 {
        const bytes = try self.peek(reader, file_reader, count);
        reader.toss(count);
        return bytes;
    }

    fn peek(self: *@This(), reader: *std.Io.Reader, file_reader: ?*std.Io.File.Reader, count: usize) ![]const u8 {
        return reader.peek(count) catch |err| {
            if (self.spool == null) return self.diag.consistency(.codec_state);
            const cause: anyerror = if (file_reader) |input| if (input.err) |failure| failure else err else err;
            if (err == error.EndOfStream) return self.diag.fail(diagnostics.readFailure(count, reader.bufferedLen()), .read, self.role, null);
            return self.diag.fail(diagnostics.readFailure(count, null), .read, self.role, cause);
        };
    }

    fn copyTo(self: *@This(), writer: *std.Io.Writer) !void {
        try self.flush();
        if (self.spool == null) {
            writer.writeAll(self.bytes.items) catch |err| return self.diag.fail(.{ .@"io.write_failed" = {} }, .write, .zfi, err);
            return;
        }
        var offset: u64 = 0;
        const buffer = &self.buffer;
        while (offset < self.len) {
            const wanted: usize = @intCast(@min(buffer.len, self.len - offset));
            const n = self.spool.?.file.readPositionalAll(self.io, buffer[0..wanted], offset) catch |err| return self.diag.failReadAt(self.role, offset, wanted, null, err);
            if (n != wanted) return self.diag.failReadAt(self.role, offset, wanted, n, null);
            writer.writeAll(buffer[0..n]) catch |err| return self.diag.fail(.{ .@"io.write_failed" = {} }, .write, .zfi, err);
            offset += n;
        }
    }
};

const CompressedNames = struct {
    encoded: CatalogBytes,
    anchor: [MAX_INDEX_NAME_LEN]u8 = undefined,
    anchor_len: usize = 0,
    block_bytes: usize = 0,
    count: u32 = 0,

    fn deinit(self: *@This()) void {
        self.encoded.deinit();
    }

    fn append(self: *@This(), name: []const u8) !void {
        var prefix: usize = 0;
        var suffix: usize = 0;
        if (self.count != 0) {
            prefix = fasta.commonPrefix(name, self.anchor[0..self.anchor_len]);
            suffix = fasta.commonSuffix(name, self.anchor[0..self.anchor_len], prefix);
        }
        var middle = name[prefix .. name.len - suffix];
        if (self.count == 0 or self.block_bytes + 6 + middle.len > 128 * 1024) {
            prefix = MAX_INDEX_NAME_LEN;
            suffix = MAX_INDEX_NAME_LEN;
            middle = name;
            @memcpy(self.anchor[0..name.len], name);
            self.anchor_len = name.len;
            self.block_bytes = 0;
        }
        var header: [6]u8 = undefined;
        std.mem.writeInt(u16, header[0..2], @intCast(prefix), .little);
        std.mem.writeInt(u16, header[2..4], @intCast(suffix), .little);
        std.mem.writeInt(u16, header[4..6], @intCast(middle.len), .little);
        try self.encoded.append(&header);
        try self.encoded.append(middle);
        self.block_bytes += 6 + middle.len;
        self.count += 1;
    }

    fn write(self: *@This(), writer: *std.Io.Writer, table: *index_format.NameTable.Builder, name_buffer: *[MAX_INDEX_NAME_LEN]u8) !void {
        try self.encoded.flush();
        var memory_reader = std.Io.Reader.fixed(self.encoded.bytes.items);
        var file_reader: std.Io.File.Reader = undefined;
        const reader = if (self.encoded.spool) |spool| blk: {
            file_reader = spool.file.reader(self.encoded.io, &self.encoded.buffer);
            break :blk &file_reader.interface;
        } else &memory_reader;
        var anchor_len: usize = 0;
        for (0..self.count) |_| {
            const header = (try self.encoded.take(reader, if (self.encoded.spool != null) &file_reader else null, 6))[0..6].*;
            const prefix = std.mem.readInt(u16, header[0..2], .little);
            const suffix = std.mem.readInt(u16, header[2..4], .little);
            const middle_len = std.mem.readInt(u16, header[4..6], .little);
            const middle = try self.encoded.take(reader, if (self.encoded.spool != null) &file_reader else null, middle_len);
            var name = middle;
            if (prefix == MAX_INDEX_NAME_LEN and suffix == MAX_INDEX_NAME_LEN) {
                @memcpy(self.anchor[0..middle.len], middle);
                anchor_len = middle.len;
            } else {
                @memcpy(name_buffer[0..prefix], self.anchor[0..prefix]);
                @memcpy(name_buffer[prefix..][0..middle.len], middle);
                @memcpy(name_buffer[prefix + middle.len ..][0..suffix], self.anchor[anchor_len - suffix .. anchor_len]);
                name = name_buffer[0 .. prefix + middle.len + suffix];
            }
            table.insert(name);
            writer.writeAll(name) catch |err| return self.encoded.diag.fail(.{ .@"io.write_failed" = {} }, .write, .zfi, err);
        }
    }
};

const StreamedCatalog = struct {
    diag: Diagnostics,
    io: std.Io,
    dir: std.Io.Dir = .cwd(),
    path: []const u8,
    names: StagedNames,
    sides: CatalogBytes,
    atomic_file: ?std.Io.File.Atomic = null,
    records: [INDEX_OUTPUT_BUFFER_BYTES]u8 align(@alignOf(index_format.ZfiRecord)) = undefined,
    buffered: usize = 0,
    record_bytes: u64 = 0,
    write_failed: bool = false,

    fn deinit(self: *@This()) void {
        self.names.deinit();
        self.sides.deinit();
        if (self.atomic_file) |*file| diagnostics.discardStaged(file, self.io, self.diag.failure, .zfi);
    }

    fn flushRecords(self: *@This()) !void {
        if (self.buffered == 0) return;
        if (self.atomic_file == null) {
            self.atomic_file = self.dir.createFileAtomic(self.io, self.path, .{ .replace = true }) catch |err| return self.diag.fail(.{ .@"io.create_failed" = {} }, .create, .zfi, err);
            self.diag.failure.outputs.file.state = .staged;
            try keepPermissions(self.io, self.dir, self.path, &self.atomic_file.?, self.diag);
        }
        self.atomic_file.?.file.writePositionalAll(self.io, self.records[0..self.buffered], @sizeOf(ZfiHeader) + self.record_bytes - self.buffered) catch |err| return self.diag.fail(.{ .@"io.write_failed" = {} }, .write, .zfi, err);
        self.buffered = 0;
    }

    fn openRecordsReader(self: *@This()) !std.Io.File {
        const atomic = &self.atomic_file.?;
        std.debug.assert(atomic.file_exists);
        const basename = std.fmt.hex(atomic.file_basename_hex);
        return atomic.dir.openFile(self.io, &basename, .{ .mode = .read_only }) catch |err| return self.diag.fail(diagnostics.openFailure(err), .open, .catalog_spool, err);
    }

    fn emit(self: *@This(), info: FastaRecordEmit) !void {
        if (self.write_failed) return;
        self.emitInner(info) catch |err| {
            if (err == error.OutOfMemory) return err;
            self.write_failed = true;
        };
    }

    fn emitInner(self: *@This(), info: FastaRecordEmit) !void {
        var record = info.record;
        try checkNameOffset(self.names.raw_len, self.diag);
        record.name_offset = self.names.raw_len;
        record.name_len = @intCast(info.name.len);
        try self.names.append(info.name);
        if (!info.uses_uniform_formula) {
            try self.diag.markNonUniform(&record, self.sides.len, .local);
            try self.sides.append(info.side_table);
        }
        const wire = index_format.ZfiRecord.encode(record);
        if (self.buffered + @sizeOf(index_format.ZfiRecord) > self.records.len) try self.flushRecords();
        @memcpy(self.records[self.buffered..][0..@sizeOf(index_format.ZfiRecord)], std.mem.asBytes(&wire));
        self.buffered += @sizeOf(index_format.ZfiRecord);
        self.record_bytes += @sizeOf(index_format.ZfiRecord);
    }

    fn finish(self: *@This(), count: u32, size: u64, mtime: u64) !void {
        if (self.write_failed) {
            try self.diag.failure.finishDeferred();
            return self.diag.consistency(.codec_state);
        }
        try self.flushRecords();
        const file = self.atomic_file.?.file;
        const header = ZfiHeader{ .magic = ZFI_MAGIC, .record_count = count, .source_size = size };
        file.writePositionalAll(self.io, &index_format.encodeZfiHeader(header), 0) catch |err| return self.diag.fail(.{ .@"io.write_failed" = {} }, .write, .zfi, err);
        if (self.sides.len != 0) {
            const read_file = try self.openRecordsReader();
            defer read_file.close(self.io);
            const records = std.mem.bytesAsSlice(index_format.ZfiRecord, self.records[0 .. 1024 * @sizeOf(index_format.ZfiRecord)]);
            const bytes = std.mem.sliceAsBytes(records);
            const base = @sizeOf(ZfiHeader) + self.record_bytes;
            var offset: u64 = 0;
            while (offset < self.record_bytes) {
                const wanted: usize = @intCast(@min(bytes.len, self.record_bytes - offset));
                const actual = read_file.readPositionalAll(self.io, bytes[0..wanted], @sizeOf(ZfiHeader) + offset) catch |err| return self.diag.failReadAt(.catalog_spool, @sizeOf(ZfiHeader) + offset, wanted, null, err);
                if (actual != wanted) return self.diag.failReadAt(.catalog_spool, @sizeOf(ZfiHeader) + offset, wanted, actual, null);
                for (records[0 .. wanted / @sizeOf(index_format.ZfiRecord)]) |*wire| {
                    var record = wire.decode();
                    if (record.isUniformWidth()) continue;
                    try self.diag.markNonUniform(&record, base + record.sideTableOffset(), .wire);
                    wire.* = .encode(record);
                }
                file.writePositionalAll(self.io, bytes[0..wanted], @sizeOf(ZfiHeader) + offset) catch |err| return self.diag.fail(.{ .@"io.write_failed" = {} }, .write, .zfi, err);
                offset += wanted;
            }
        }
        var output = file.writer(self.io, &self.records);
        output.pos = @sizeOf(ZfiHeader) + self.record_bytes;
        self.sides.copyTo(&output.interface) catch |err| {
            self.retainWriteCause(output.err);
            return err;
        };
        var table = index_format.NameTable.Builder.init(self.sides.allocator, count) catch return self.diag.oom(.name_map, null);
        defer table.deinit(self.sides.allocator);
        self.names.write(&output.interface, &table, self.sides.buffer[0..MAX_INDEX_NAME_LEN]) catch |err| {
            self.retainWriteCause(output.err);
            return err;
        };
        output.interface.writeAll(table.bytes()) catch |err| return self.diag.fail(.{ .@"io.write_failed" = {} }, .write, .zfi, if (output.err) |cause| cause else err);
        output.interface.writeAll(&index_format.encodeZfiSourceId(mtime)) catch |err| return self.diag.fail(.{ .@"io.write_failed" = {} }, .write, .zfi, if (output.err) |cause| cause else err);
        output.interface.writeAll(&index_format.encodeZfiNameFooter(self.names.raw_len)) catch |err| return self.diag.fail(.{ .@"io.write_failed" = {} }, .write, .zfi, if (output.err) |cause| cause else err);
        if (diagnostics.flushOutput(&output, &self.diag.failure.outputs.file)) |cause| return self.diag.fail(.{ .@"io.flush_failed" = {} }, .flush, .zfi, cause);
    }

    fn retainWriteCause(self: *@This(), cause: ?std.Io.File.Writer.Error) void {
        const failure = self.diag.failure;
        if (failure.has_primary and failure.primary_storage.stage == .write and failure.primary_storage.at.source == .zfi) {
            if (cause) |err| failure.primary_storage.cause = .{ .zig = err };
        }
    }
};

const StagedNames = struct {
    raw: CatalogBytes,
    lengths: CatalogBytes,
    length_block: [1024]u16 = undefined,
    length_count: usize = 0,
    compressed: CompressedNames,
    mode: enum { sampling, raw, compressed } = .sampling,
    sample_lengths: [8]u16 = undefined,
    sample_count: usize = 0,
    estimated_bytes: usize = 0,
    raw_len: u64 = 0,
    count: u32 = 0,

    fn deinit(self: *@This()) void {
        self.raw.deinit();
        self.lengths.deinit();
        self.compressed.deinit();
    }

    fn append(self: *@This(), name: []const u8) !void {
        switch (self.mode) {
            .raw => try self.appendRaw(name),
            .compressed => try self.compressed.append(name),
            .sampling => {
                if (self.sample_count == 0) {
                    @memcpy(self.compressed.anchor[0..name.len], name);
                    self.compressed.anchor_len = name.len;
                    self.estimated_bytes = 6 + name.len;
                } else {
                    const anchor = self.compressed.anchor[0..self.compressed.anchor_len];
                    const prefix = fasta.commonPrefix(name, anchor);
                    const suffix = fasta.commonSuffix(name, anchor, prefix);
                    self.estimated_bytes += 6 + name.len - prefix - suffix;
                }
                self.sample_lengths[self.sample_count] = @intCast(name.len);
                self.sample_count += 1;
                try self.appendRaw(name);
                if (self.sample_count == self.sample_lengths.len) {
                    if (self.estimated_bytes * 4 < self.raw.len * 3) {
                        var offset: usize = 0;
                        for (self.sample_lengths) |len| {
                            try self.compressed.append(self.raw.bytes.items[offset..][0..len]);
                            offset += len;
                        }
                        self.raw.deinit();
                        self.raw.bytes = .empty;
                        self.raw.spool = null;
                        self.raw.buffered = 0;
                        self.length_count = 0;
                        self.mode = .compressed;
                    } else {
                        self.mode = .raw;
                    }
                }
            },
        }
        self.raw_len += name.len;
        self.count += 1;
    }

    fn appendRaw(self: *@This(), name: []const u8) !void {
        try self.raw.append(name);
        self.length_block[self.length_count] = @intCast(name.len);
        self.length_count += 1;
        if (self.length_count == self.length_block.len) try self.flushLengths();
    }

    fn flushLengths(self: *@This()) !void {
        try self.lengths.append(std.mem.sliceAsBytes(self.length_block[0..self.length_count]));
        self.length_count = 0;
    }

    fn write(self: *@This(), writer: *std.Io.Writer, table: *index_format.NameTable.Builder, name_buffer: *[MAX_INDEX_NAME_LEN]u8) !void {
        if (self.mode == .compressed) return self.compressed.write(writer, table, name_buffer);
        try self.flushLengths();
        try self.lengths.flush();
        try self.raw.flush();
        const names_buffer = &self.raw.buffer;
        var names_memory = std.Io.Reader.fixed(self.raw.bytes.items);
        var names_file: std.Io.File.Reader = undefined;
        const names = if (self.raw.spool) |spool| blk: {
            names_file = spool.file.reader(self.raw.io, names_buffer);
            break :blk &names_file.interface;
        } else &names_memory;
        const lengths_buffer = self.lengths.buffer[0..8192];
        var lengths_memory = std.Io.Reader.fixed(self.lengths.bytes.items);
        var lengths_file: std.Io.File.Reader = undefined;
        const lengths = if (self.lengths.spool) |spool| blk: {
            lengths_file = spool.file.reader(self.lengths.io, lengths_buffer);
            break :blk &lengths_file.interface;
        } else &lengths_memory;
        var walked: usize = 0;
        var remaining: usize = self.count;
        while (remaining != 0) {
            const n: usize = @min(remaining, lengths_buffer.len / 2);
            const block = try self.lengths.take(lengths, if (self.lengths.spool != null) &lengths_file else null, n * 2);
            for (0..n) |i| {
                const len = std.mem.readInt(u16, block[i * 2 ..][0..2], .native);
                if (names.bufferedLen() - walked < len) {
                    writer.writeAll(names.buffered()[0..walked]) catch |err| return self.raw.diag.fail(.{ .@"io.write_failed" = {} }, .write, .zfi, err);
                    names.toss(walked);
                    walked = 0;
                    _ = try self.raw.peek(names, if (self.raw.spool != null) &names_file else null, len);
                }
                table.insert(names.buffered()[walked..][0..len]);
                walked += len;
            }
            remaining -= n;
        }
        writer.writeAll(names.buffered()[0..walked]) catch |err| return self.raw.diag.fail(.{ .@"io.write_failed" = {} }, .write, .zfi, err);
    }
};

fn checkCollectedIndexAllocations(allocator: std.mem.Allocator) !void {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    errdefer |err| {
        if (err == error.OutOfMemory) {
            std.testing.expectEqual(diagnostics.Code.@"resource.out_of_memory", failure.primary().?.code()) catch @panic("missing collected-index allocation diagnostic");
            std.testing.expectEqual(error.OutOfMemory, failure.primary().?.cause.?.zig) catch @panic("wrong allocation cause");
        }
    }
    const data = ">one\nACGT\nAC\nTTTT\n>two\nA C\n>one\nTT\n";
    var reader = std.Io.Reader.fixed(data);
    var buffer: [7]u8 = undefined;
    var index = try scanZfiReader(allocator, &reader, &buffer, .{ .failure = &failure });
    defer index.deinit(allocator);
    const bytes = try zfiIndexToBytes(allocator, &index, data.len, 0, &failure);
    defer allocator.free(bytes);
    try std.testing.expectEqual(@as(usize, 3), index.records.items.len);
    try std.testing.expect(failure.primary() == null);
}

test "[property] - [fai output]: matches standard formatting at integer boundaries" {
    const cases = [_]IndexRecord{
        .{
            .name_offset = 0,
            .name_len = 0,
            .seq_len = 0,
            .seq_offset = 0,
            .line_bases = 0,
            .line_bytes = 0,
        },
        .{
            .name_offset = 0,
            .name_len = 0,
            .seq_len = std.math.maxInt(u64),
            .seq_offset = std.math.maxInt(u64),
            .line_bases = std.math.maxInt(u32),
            .line_bytes = std.math.maxInt(u32),
        },
        .{
            .name_offset = 0,
            .name_len = 0,
            .seq_len = 0,
            .seq_offset = std.math.maxInt(u64),
            .line_bases = 0,
            .line_bytes = std.math.maxInt(u32),
        },
        .{
            .name_offset = 0,
            .name_len = 0,
            .seq_len = std.math.maxInt(u64),
            .seq_offset = 0,
            .line_bases = std.math.maxInt(u32),
            .line_bytes = 0,
        },
    };

    for (cases) |rec| {
        var actual_buf: [FAI_SUFFIX_BUFFER_BYTES]u8 = undefined;
        const actual = formatFaiSuffix(&actual_buf, rec);
        var expected_buf: [128]u8 = undefined;
        const expected = try std.fmt.bufPrint(
            &expected_buf,
            "\t{d}\t{d}\t{d}\t{d}\n",
            .{ rec.seq_len, rec.seq_offset, rec.line_bases, rec.line_bytes },
        );

        try std.testing.expectEqualStrings(expected, actual);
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
        fn emit(self: *@This(), _: FastaRecordEmit) !void {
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
        .side_table = &.{},
        .nonuniform_reason = .nonuniform_layout,
        .nonuniform_line = null,
    };
    var ctx = Ctx{};
    var count: u32 = std.math.maxInt(u32) - 1;
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    var plain = IndexEmitter(*Ctx, Ctx.emit){ .ctx = &ctx, .record_count = &count, .diag = .{ .failure = &failure } };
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
        var first = tryCreateSpool(std.testing.io, tmp.dir, false, .{ .failure = &failure }, .fai_spool, .current_directory, ".", &attempts) orelse
            return error.TestUnexpectedResult;
        defer first.deinit(std.testing.io);
        var second = tryCreateSpool(std.testing.io, tmp.dir, false, .{ .failure = &failure }, .fai_spool, .current_directory, ".", &attempts) orelse
            return error.TestUnexpectedResult;
        defer second.deinit(std.testing.io);

        try std.testing.expect(!std.mem.eql(
            u8,
            first.name[0..first.name_len],
            second.name[0..second.name_len],
        ));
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

test "[integration] - [name catalog]: spill replay preserves bytes and removes its file" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    const data = try allocator.alloc(u8, CatalogBytes.MEMORY_BYTES + 333);
    defer allocator.free(data);
    for (data, 0..) |*byte, i| byte.* = @truncate(i);
    var spool_dir: ?std.Io.Dir = null;
    defer if (spool_dir) |dir| dir.close(io);
    var spool_name: [FAI_SPOOL_NAME_BUFFER_BYTES]u8 = undefined;
    var spool_name_len: usize = 0;
    {
        var failure: diagnostics.Failure = undefined;
        failure.reset(.index);
        var storage = CatalogBytes{ .allocator = allocator, .io = io, .environ = .empty, .diag = .{ .failure = &failure } };
        defer storage.deinit();
        try storage.append(data[0..CatalogBytes.MEMORY_BYTES]);
        try std.testing.expectEqual(null, storage.spool);
        try storage.append(data[CatalogBytes.MEMORY_BYTES..]);
        const spool = storage.spool.?;
        spool_dir = try spool.dir.openDir(io, ".", .{});
        spool_name_len = spool.name_len;
        @memcpy(spool_name[0..spool_name_len], spool.name[0..spool_name_len]);
        var output = std.Io.Writer.Allocating.init(allocator);
        defer output.deinit();
        try storage.copyTo(&output.writer);
        try std.testing.expectEqualSlices(u8, data, output.written());
    }
    try std.testing.expectError(error.FileNotFound, spool_dir.?.statFile(io, spool_name[0..spool_name_len], .{}));
}

test "[integration] - [name catalog]: spilled raw names replay into the blob and the name table" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    const storage = CatalogBytes{ .allocator = allocator, .io = io, .environ = .empty, .diag = .{ .failure = &failure } };
    var names = StagedNames{ .raw = storage, .lengths = storage, .compressed = .{ .encoded = storage } };
    defer names.deinit();
    const count = CatalogBytes.MEMORY_BYTES / 2 + 4096;
    var expected_blob = std.Io.Writer.Allocating.init(allocator);
    defer expected_blob.deinit();
    var expected = try index_format.NameTable.Builder.init(allocator, count);
    defer expected.deinit(allocator);
    const long = [_]u8{'L'} ** 40_000;
    for (0..count) |i| {
        var buffer: [16]u8 = undefined;
        const name = if (i % 100_000 == 7) long[0 .. 30_000 + i / 100_000] else try std.fmt.bufPrint(&buffer, "n{d}", .{i});
        try names.append(name);
        try expected_blob.writer.writeAll(name);
        expected.insert(name);
    }
    try std.testing.expect(names.mode == .raw and names.raw.spool != null and names.lengths.spool != null);
    var actual = try index_format.NameTable.Builder.init(allocator, count);
    defer actual.deinit(allocator);
    var blob = std.Io.Writer.Allocating.init(allocator);
    defer blob.deinit();
    const name_buffer = try allocator.create([MAX_INDEX_NAME_LEN]u8);
    defer allocator.destroy(name_buffer);
    try names.write(&blob.writer, &actual, name_buffer);
    try std.testing.expectEqualSlices(u8, expected_blob.written(), blob.written());
    try std.testing.expectEqualSlices(u8, expected.bytes(), actual.bytes());
}

test "[failure] - [zfi writer]: parse errors precede record write failures" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var data: std.ArrayList(u8) = .empty;
    defer data.deinit(allocator);
    for (0..3000) |_| try data.appendSlice(allocator, ">name\nACGT\n");
    try data.append(allocator, '>');
    try data.appendNTimes(allocator, 'A', MAX_INDEX_NAME_LEN + 1);
    try data.appendSlice(allocator, "\nACGT\n");
    var temporary = std.testing.tmpDir(.{});
    defer temporary.cleanup();
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    const storage = CatalogBytes{ .allocator = allocator, .io = io, .environ = .empty, .diag = .{ .failure = &failure, .deferred = true } };
    var catalog = StreamedCatalog{
        .io = io,
        .dir = temporary.dir,
        .path = "missing/out.zfi",
        .diag = .{ .failure = &failure, .deferred = true },
        .names = .{ .raw = storage, .lengths = storage, .compressed = .{ .encoded = storage } },
        .sides = storage,
    };
    defer catalog.deinit();
    var reader = std.Io.Reader.fixed(data.items);
    var buffer: [8192]u8 = undefined;
    try std.testing.expectError(error.InvalidIndex, scanFastaReader(allocator, &reader, &buffer, .{ .failure = &failure }, &catalog, StreamedCatalog.emit));
    try std.testing.expect(catalog.write_failed);
    try std.testing.expectEqual(diagnostics.Code.@"index.identifier_too_long", failure.primary().?.code());
    try std.testing.expectError(error.InvalidIndex, catalog.finish(3000, data.items.len, 0));
    try std.testing.expectEqual(diagnostics.Code.@"index.identifier_too_long", failure.primary().?.code());
}

test "[failure] - [index diagnostics]: retains scanner limit operands and source positions" {
    var failure: diagnostics.Failure = undefined;
    var state = RecordScanner{ .allocator = std.testing.allocator, .diag = .{ .failure = &failure } };
    defer state.name.deinit(std.testing.allocator);
    defer state.side_table.deinit(std.testing.allocator);
    const max = std.math.maxInt(u32);
    const Ctx = struct {
        fn emit(_: *@This(), _: FastaRecordEmit) !void {
            unreachable;
        }
    };
    var ctx = Ctx{};
    var count: u32 = max;
    var emitter = IndexEmitter(*Ctx, Ctx.emit){ .ctx = &ctx, .record_count = &count, .diag = state.diag };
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
    for (0..3000) |_| try data.appendSlice(allocator, ">name\nACGT\n");
    try data.append(allocator, '>');
    try data.appendNTimes(allocator, 'A', MAX_INDEX_NAME_LEN + 1);
    var temporary = std.testing.tmpDir(.{});
    defer temporary.cleanup();
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    const diag = Diagnostics{ .failure = &failure, .deferred = true, .at = .{} };
    const storage = CatalogBytes{ .allocator = allocator, .io = io, .environ = .empty, .diag = diag };
    var catalog = StreamedCatalog{ .io = io, .dir = temporary.dir, .path = "missing/out.zfi", .diag = diag, .names = .{ .raw = storage, .lengths = storage, .compressed = .{ .encoded = storage } }, .sides = storage };
    defer catalog.deinit();
    var reader = std.Io.Reader.fixed(data.items);
    var buffer: [8192]u8 = undefined;
    try std.testing.expectError(error.InvalidIndex, scanFastaReader(allocator, &reader, &buffer, .{ .failure = &failure }, &catalog, StreamedCatalog.emit));
    try std.testing.expectEqual(diagnostics.Code.@"index.identifier_too_long", failure.primary().?.code());
    try std.testing.expectEqual(@as(?u64, 3001), failure.primary().?.at.record);
    try std.testing.expectEqual(@as(?u64, 33000), failure.primary().?.at.location.offset);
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
    const data = try allocator.alloc(u8, CatalogBytes.MEMORY_BYTES + 1);
    defer allocator.free(data);
    @memset(data, 'A');
    for (0..4) |i| {
        var failure: diagnostics.Failure = undefined;
        failure.reset(.index);
        var storage = CatalogBytes{ .allocator = allocator, .io = io, .environ = .empty, .diag = .{ .failure = &failure }, .role = .name_spool };
        defer storage.deinit();
        var vtable = io.vtable.*;
        if (i == 0) {
            vtable.fileWritePositional = Fault.write;
            storage.io = .{ .userdata = io.userdata, .vtable = &vtable };
            try std.testing.expectError(error.Io, storage.append(data));
            try std.testing.expectEqual(diagnostics.Code.@"io.write_failed", failure.primary().?.code());
            try std.testing.expectEqual(error.NoSpaceLeft, failure.primary().?.cause.?.zig);
        } else {
            try storage.append(data);
            try storage.flush();
            vtable.fileReadPositional = switch (i) {
                1 => Fault.read,
                2 => Fault.short,
                else => Fault.laterRead,
            };
            storage.io = .{ .userdata = io.userdata, .vtable = &vtable };
            var output = std.Io.Writer.Allocating.init(allocator);
            defer output.deinit();
            try std.testing.expectError(error.Io, storage.copyTo(&output.writer));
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

test "[failure] - [index diagnostics]: collected catalog and serialization clean every OOM" {
    try std.testing.checkAllAllocationFailures(std.testing.allocator, checkCollectedIndexAllocations, .{});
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

test "[edge] - [index diagnostics]: buffer width and ZFI count reject before narrowing" {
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
    try std.testing.expectEqual(@as(u32, 0), try checkedZfiRecordCount(0, .{ .failure = &failure }));
    try std.testing.expectEqual(std.math.maxInt(u32), try checkedZfiRecordCount(std.math.maxInt(u32), .{ .failure = &failure }));
    try std.testing.expect(failure.primary() == null);
    if (comptime @sizeOf(usize) > @sizeOf(u32)) {
        const count: usize = @as(usize, std.math.maxInt(u32)) + 1;
        try std.testing.expectError(error.CapacityExceeded, checkReadBufferSize(count, &failure));
        const capacity = failure.primary().?.details.@"resource.capacity_limit_exceeded";
        try std.testing.expectEqual(diagnostics.CapacityRole.reader_buffer, capacity.capacity_role);
        try std.testing.expectEqual(@as(u128, std.math.maxInt(u32)), capacity.limit);
        try std.testing.expectEqual(@as(u128, count), capacity.required.exact);
        failure.reset(.index);
        try std.testing.expectError(error.InvalidIndex, checkedZfiRecordCount(count, .{ .failure = &failure }));
        const primary = failure.primary().?;
        const limit = primary.details.@"index.record_count_limit_exceeded";
        try std.testing.expectEqual(diagnostics.CountLimitRole.zfi_header, limit.limit_role);
        try std.testing.expectEqual(@as(u128, count), limit.record_count.exact);
        try std.testing.expectEqual(@as(u64, std.math.maxInt(u32)), limit.max_records);
        try std.testing.expectEqual(diagnostics.SourceId.zfi, primary.at.source.?);
        try std.testing.expectEqual(diagnostics.Stage.write, primary.stage);
        try std.testing.expectEqual(@as(?diagnostics.Cause, null), primary.cause);
    }
}

test "[edge] - [index diagnostics]: side-table offsets stop at the encoded limit" {
    var failure: diagnostics.Failure = undefined;
    const diag = Diagnostics{ .failure = &failure };
    for ([_]diagnostics.OffsetRole{ .local, .wire }) |role| {
        failure.reset(.index);
        var record = IndexRecord{ .name_offset = 0, .name_len = 1, .seq_offset = 3, .seq_len = 4, .line_bases = 2, .line_bytes = 3 };
        try diag.markNonUniform(&record, index_format.MAX_SIDE_TABLE_OFFSET, role);
        try std.testing.expectEqual(@as(u64, index_format.MAX_SIDE_TABLE_OFFSET), record.sideTableOffset());
        try std.testing.expect(failure.primary() == null);

        try std.testing.expectError(error.InvalidIndex, diag.markNonUniform(&record, index_format.MAX_SIDE_TABLE_OFFSET + 1, role));
        const primary = failure.primary().?;
        try std.testing.expectEqual(diagnostics.Code.@"index.side_table_offset_limit_exceeded", primary.code());
        try std.testing.expectEqual(diagnostics.SourceId.zfi, primary.at.source);
        const details = primary.details.@"index.side_table_offset_limit_exceeded";
        try std.testing.expectEqual(@as(u64, index_format.MAX_SIDE_TABLE_OFFSET + 1), details.offset);
        try std.testing.expectEqual(@as(u64, index_format.MAX_SIDE_TABLE_OFFSET), details.max_offset);
        try std.testing.expectEqual(role, details.offset_role);
    }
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
