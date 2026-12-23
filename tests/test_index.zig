//! Index tests: scanning across read boundaries, sidecar loading and validation, gates fixtures.

const std = @import("std");
const builtin = @import("builtin");
const main = @import("main");

const support = @import("support.zig");

const diagnostics = main.index_format.diagnostics;

const ZFASTA_BIN = support.ZFASTA_BIN;
const expectCliFailure = support.expectCliFailure;
const expectCliResult = support.expectCliResult;
const expectUnknownOptionRejected = support.expectUnknownOptionRejected;
const uniqueArtifactPath = support.uniqueArtifactPath;
const readTestFile = support.readRequiredFile;
const writeFastaArtifact = support.writeFastaArtifact;
const statMtimeNs = support.statMtimeNs;
const scanFaiData = main.indexer.scanFaiData;
const INDEX_READ_BUFFER_BYTES = main.indexer.INDEX_READ_BUFFER_BYTES;
const NameTable = main.index_format.NameTable;
const LoadMode = main.index_format.LoadMode;
const ScannedRecord = main.fasta.ScannedRecord;
const LetterCounter = main.fasta.LetterCounter;
const NRun = main.fasta.NRun;
const ZfiFile = support.ZfiFile;
const io = std.testing.io;

const load_modes = [_]LoadMode{ .on_access, .{ .requested = &.{"a"} }, .lookup_full_map };

const SPILLING_RECORDS = 132_000;

fn runIndexCommand(allocator: std.mem.Allocator, spool_dir_path: []const u8, args: []const []const u8) !std.process.RunResult {
    var env = try std.testing.environ.createMap(allocator);
    defer env.deinit();
    try env.put("TMPDIR", spool_dir_path);
    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    return std.process.run(allocator, threaded.io(), .{
        .argv = try std.mem.concat(allocator, []const u8, &.{ &.{ ZFASTA_BIN, "index" }, args }),
        .environ_map = &env,
        .stdout_limit = .limited(16 * 1024 * 1024),
        .stderr_limit = .limited(64 * 1024),
    });
}

const Names = struct {
    all: []const []const u8,

    pub fn nameAt(self: @This(), i: usize) []const u8 {
        return self.all[i];
    }
};

fn lookUpForAllocationCheck(allocator: std.mem.Allocator, path: []const u8, mode: LoadMode, names: []const []const u8) !void {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    var index = try main.index_format.loadIndex(allocator, io, path, .automatic, mode, &failure);
    defer index.deinit();
    for (0..index.records.len()) |i| {
        _ = try index.checkedRecord(i, &failure);
        _ = try index.recordName(i, &failure);
    }
    var arena = std.heap.ArenaAllocator.init(allocator);
    defer arena.deinit();
    const owners = try arena.allocator().alloc(u32, names.len);
    const claims = try arena.allocator().alloc(main.index_format.NameClaim, names.len);
    for (owners, claims, 0..) |*owner, *claim, i| {
        owner.* = @intCast(i);
        claim.* = .{};
    }
    var buffer: [8192]u8 = undefined;
    try index.claimNames(arena.allocator(), Names{ .all = names }, owners, claims, &buffer);
    for (names, claims) |name, *claim| {
        _ = try index.findName(name, &failure);
        if (claim.state != .by_hash) continue;
        _ = try index.claimedRecord(claim.*, &failure);
        try index.settleClaim(claim, name, "", 0, &failure);
    }
}

fn loadAndDeinitForAllocationCheck(allocator: std.mem.Allocator, fasta_path: []const u8, mode: LoadMode) !void {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    try readWhole(allocator, fasta_path, mode, &failure);
}

fn writeFastaAndFai(allocator: std.mem.Allocator, stem: []const u8, fasta: []const u8, fai: []const u8) !struct { fasta_path: []u8, fai_path: []u8 } {
    const fasta_path = try writeFastaArtifact(allocator, stem, fasta);
    errdefer allocator.free(fasta_path);
    errdefer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{fasta_path});
    errdefer allocator.free(fai_path);
    errdefer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};

    {
        const fai_file = try std.Io.Dir.cwd().createFile(io, fai_path, .{ .truncate = true });
        defer fai_file.close(io);
        try std.Io.File.writeStreamingAll(fai_file, io, fai);
    }
    return .{ .fasta_path = fasta_path, .fai_path = fai_path };
}

fn uniqueArtifactDirPath(allocator: std.mem.Allocator, stem: []const u8) ![]u8 {
    const path = try uniqueArtifactPath(allocator, stem, "dir");
    errdefer allocator.free(path);
    try std.Io.Dir.cwd().createDirPath(io, path);
    return path;
}

fn expectDirectoryEmpty(path: []const u8) !void {
    var dir = try std.Io.Dir.cwd().openDir(io, path, .{ .iterate = true });
    defer dir.close(io);
    var entries = dir.iterate();
    try std.testing.expectEqual(null, try entries.next(io));
}

fn scanRecordsWith(allocator: std.mem.Allocator, data: []const u8, read_buf: []u8, failure: *diagnostics.Failure, letters: ?*LetterCounter) ![]const ScannedRecord {
    const Sink = struct {
        allocator: std.mem.Allocator,
        records: std.ArrayList(ScannedRecord) = .empty,

        fn emit(sink: *@This(), record: ScannedRecord) !void {
            var copy = record;
            copy.name = try sink.allocator.dupe(u8, record.name);
            copy.side_table = try sink.allocator.dupe(main.index_format.LineRun, record.side_table);
            const reference = try sink.allocator.create(diagnostics.Reference);
            reference.* = record.reference.*;
            copy.reference = reference;
            try sink.records.append(sink.allocator, copy);
        }
    };
    var reader = std.Io.Reader.fixed(data);
    var sink = Sink{ .allocator = allocator };
    failure.reset(.index);
    _ = try main.fasta.scanRecords(allocator, &reader, read_buf, .{ .collect_side_tables = true, .letters = letters, .failure = failure }, &sink, Sink.emit);
    return sink.records.items;
}

fn scanRecords(arena: std.mem.Allocator, data: []const u8) ![]const ScannedRecord {
    var failure: diagnostics.Failure = undefined;
    return scanRecordsWith(arena, data, try arena.alloc(u8, INDEX_READ_BUFFER_BYTES), &failure, null);
}

fn scanForAllocationCheck(allocator: std.mem.Allocator, data: []const u8) !void {
    const Sink = struct {
        fn emit(_: *@This(), _: ScannedRecord) !void {}
    };
    var reader = std.Io.Reader.fixed(data);
    var read_buf: [3]u8 = undefined;
    var sink = Sink{};
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    _ = try main.fasta.scanRecords(allocator, &reader, &read_buf, .{ .collect_side_tables = true, .failure = &failure }, &sink, Sink.emit);
}

fn scanFaiForAllocationCheck(allocator: std.mem.Allocator, data: []const u8) !void {
    var storage: [256]u8 = undefined;
    var output = std.Io.Writer.fixed(&storage);
    _ = try scanFaiData(allocator, data, &output);
}

fn fuzzFastaScanner(_: void, smith: *std.testing.Smith) !void {
    var storage: [512]u8 = undefined;
    const data = storage[0..smith.slice(&storage)];
    const split = smith.valueRangeAtMost(u8, 1, 64);
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    var read_buf: [1024]u8 = undefined;
    var failure: diagnostics.Failure = undefined;
    const records = scanRecordsWith(arena.allocator(), data, &read_buf, &failure, null) catch |err| return support.expectCompressed(data, err);
    try std.testing.expectEqualDeep(records, try scanRecordsWith(arena.allocator(), data, read_buf[0..split], &failure, null));
    for (records) |record| {
        try std.testing.expect(record.seq_offset < data.len);
        try std.testing.expect(record.seq_len <= data.len - record.seq_offset);
        try std.testing.expect(record.line_bases > 0);
        try std.testing.expect(record.line_bytes >= record.line_bases);
        try std.testing.expect(record.header_offset < record.seq_offset);
        try std.testing.expectEqual(@as(u8, '>'), data[@intCast(record.header_offset)]);
        try std.testing.expect(std.mem.startsWith(u8, data[@intCast(record.header_offset + 1)..], record.name));
        try std.testing.expectEqual(record.uses_uniform_formula, record.side_table.len == 0);
    }
}

fn requireFixturePath(path: []const u8) !void {
    std.Io.Dir.cwd().access(io, path, .{}) catch |err| switch (err) {
        error.FileNotFound => {
            std.debug.print("required test fixture missing: {s}\n", .{path});
            return error.RequiredFixtureMissing;
        },
        else => |e| return e,
    };
}

fn scanFaiReaderForTest(
    allocator: std.mem.Allocator,
    reader: *std.Io.Reader,
    read_buf: []u8,
    writer: *std.Io.Writer,
) !u32 {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    return main.indexer.scanFaiReader(allocator, reader, read_buf, writer, .{ .failure = &failure });
}

fn expectReaderMatchesProduction(allocator: std.mem.Allocator, data: []const u8, read_buf: []u8, label: []const u8) !void {
    var failure: diagnostics.Failure = undefined;
    std.testing.expectEqualDeep(try scanRecords(allocator, data), try scanRecordsWith(allocator, data, read_buf, &failure, null)) catch {
        std.debug.print("record mismatch between reader sizes: {s}, buffer={d}\n", .{ label, read_buf.len });
        return error.TestExpectedEqual;
    };

    var baseline_fai = std.Io.Writer.Allocating.init(allocator);
    defer baseline_fai.deinit();
    const baseline_count = scanFaiData(allocator, data, &baseline_fai.writer) catch |baseline_err| {
        var fragmented_fai = std.Io.Writer.Allocating.init(allocator);
        defer fragmented_fai.deinit();
        var fai_reader = std.Io.Reader.fixed(data);
        try std.testing.expectError(
            baseline_err,
            scanFaiReaderForTest(
                allocator,
                &fai_reader,
                read_buf,
                &fragmented_fai.writer,
            ),
        );
        return;
    };

    var fragmented_fai = std.Io.Writer.Allocating.init(allocator);
    defer fragmented_fai.deinit();
    var fai_reader = std.Io.Reader.fixed(data);
    const fragmented_count = try scanFaiReaderForTest(
        allocator,
        &fai_reader,
        read_buf,
        &fragmented_fai.writer,
    );

    try std.testing.expectEqual(baseline_count, fragmented_count);
    std.testing.expectEqualStrings(baseline_fai.written(), fragmented_fai.written()) catch {
        std.debug.print("FAI reader-size mismatch: {s}, buffer={d}\n", .{ label, read_buf.len });
        return error.TestExpectedEqual;
    };
}

fn expectStreamedRows(allocator: std.mem.Allocator, fasta_path: []const u8, index: *const main.index_format.LoadedIndex) !void {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.stats);
    const stream = try allocator.create(main.index_format.EntryStream);
    defer allocator.destroy(stream);
    try stream.open(allocator, io, fasta_path, .automatic, &failure);
    defer stream.close();
    try std.testing.expectEqual(index.source, stream.index.source);
    var rows: usize = 0;
    while (try stream.next()) |entry| : (rows += 1) {
        const record = try recordAt(index, rows);
        try std.testing.expectEqual([4]u64{ record.seq_offset, record.seq_len, record.line_bases, record.line_bytes }, [4]u64{ entry.record.seq_offset, entry.record.seq_len, entry.record.line_bases, entry.record.line_bytes });
        try std.testing.expectEqualStrings(try nameAt(index, rows), entry.name);
    }
    try std.testing.expectEqual(index.records.len(), rows);
}

fn readWhole(allocator: std.mem.Allocator, fasta_path: []const u8, mode: LoadMode, failure: *diagnostics.Failure) !void {
    if (mode != .stream) {
        var index = try main.index_format.loadIndex(allocator, io, fasta_path, .automatic, mode, failure);
        return index.deinit();
    }
    const stream = try allocator.create(main.index_format.EntryStream);
    defer allocator.destroy(stream);
    try stream.open(allocator, io, fasta_path, .automatic, failure);
    defer stream.close();
    while (try stream.next()) |_| {}
}

fn expectFaiLoaderModesAgree(allocator: std.mem.Allocator, fasta_path: []const u8) !void {
    var full = try support.loadIndex(allocator, io, fasta_path, .on_access);
    defer full.deinit();
    const names = try allocator.alloc([]const u8, full.records.len());
    defer allocator.free(names);
    for (names, 0..) |*name, i| name.* = try nameAt(&full, i);
    var requested = try support.loadIndex(allocator, io, fasta_path, .{ .requested = names });
    defer requested.deinit();

    try std.testing.expectEqual(main.index_format.LoadedIndex.IndexSource.fai, full.source);
    try std.testing.expectEqual(full.source, requested.source);
    try std.testing.expectEqual(full.records.len(), requested.records.len());
    try expectStreamedRows(allocator, fasta_path, &full);

    for (0..full.records.len()) |i| {
        const rec = try recordAt(&full, i);
        const streamed = try recordAt(&requested, i);

        try std.testing.expectEqual(rec.seq_offset, streamed.seq_offset);
        try std.testing.expectEqual(rec.seq_len, streamed.seq_len);
        try std.testing.expectEqual(rec.line_bases, streamed.line_bases);
        try std.testing.expectEqual(rec.line_bytes, streamed.line_bytes);

        try std.testing.expectEqualStrings(try nameAt(&full, i), try nameAt(&requested, i));
    }
}

fn expectCorruptFaiFixture(allocator: std.mem.Allocator, stem: []const u8, code: diagnostics.Code) !void {
    const src_fa = try std.fmt.allocPrint(allocator, "{s}.fasta", .{stem});
    const src_fai = try std.fmt.allocPrint(allocator, "{s}.fasta.fai", .{stem});
    const fasta_data = try readTestFile(allocator, src_fa);
    defer allocator.free(fasta_data);
    const fai_data = try readTestFile(allocator, src_fai);
    defer allocator.free(fai_data);

    const paths = try writeFastaAndFai(allocator, "gates-fai", fasta_data, fai_data);
    defer std.Io.Dir.cwd().deleteFile(io, paths.fasta_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};
    try expectLoadFailure(std.testing.allocator, paths.fasta_path, .stream, code);
}

fn recordAt(index: *const main.index_format.LoadedIndex, i: usize) !main.index_format.IndexRecord {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    return index.checkedRecord(i, &failure);
}

fn nameAt(index: *const main.index_format.LoadedIndex, i: usize) ![]const u8 {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    return index.recordName(i, &failure);
}

fn findName(index: *const main.index_format.LoadedIndex, name: []const u8) !?usize {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    return index.findName(name, &failure);
}

fn expectLoadFailure(allocator: std.mem.Allocator, path: []const u8, mode: LoadMode, code: diagnostics.Code) !void {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    try std.testing.expectError(diagnostics.metadata(code).returned_error, readWhole(allocator, path, mode, &failure));
    try std.testing.expectEqual(code, failure.primary().?.code());
}

fn expectRefused(file: *const ZfiFile, ordinal: usize, code: diagnostics.Code) !diagnostics.Failure {
    try file.save();
    var failure: diagnostics.Failure = undefined;
    for (load_modes[0..2]) |mode| {
        var index = try support.loadIndex(std.testing.allocator, io, file.fasta_path, mode);
        defer index.deinit();
        failure.reset(.get);
        try std.testing.expectError(error.InvalidIndex, index.checkedRecord(ordinal, &failure));
        const primary = failure.primary().?;
        try std.testing.expectEqual(code, primary.code());
        try std.testing.expectEqual(diagnostics.SourceId.zfi, primary.at.source.?);
        try std.testing.expectEqual(@as(?u64, ordinal + 1), primary.at.record);
    }
    return failure;
}

fn shiftModifiedTime(path: []const u8, seconds: i64) !void {
    const stat = try std.Io.Dir.cwd().statFile(io, path, .{});
    const shifted = std.Io.Timestamp.fromNanoseconds(stat.mtime.nanoseconds + @as(i96, seconds) * std.time.ns_per_s);
    try std.Io.Dir.cwd().setTimestamps(io, path, .{ .modify_timestamp = .{ .new = shifted } });
}

fn expectIndexLoadCode(allocator: std.mem.Allocator, path: []const u8, mode: LoadMode, code: diagnostics.Code, failure: *diagnostics.Failure) !void {
    failure.reset(.get);
    try std.testing.expectError(diagnostics.metadata(code).returned_error, readWhole(allocator, path, mode, failure));
    try std.testing.expectEqual(code, failure.primary().?.code());
    try std.testing.expect(!failure.complete);
}

const FORMAT_PROBE_BYTES = 2;

fn failRead(_: ?*anyopaque, _: std.Io.File, _: []const []u8, _: u64) std.Io.File.ReadPositionalError!usize {
    return error.InputOutput;
}

fn failIndexRead(userdata: ?*anyopaque, file: std.Io.File, data: []const []u8, offset: u64) std.Io.File.ReadPositionalError!usize {
    if (data[0].len == FORMAT_PROBE_BYTES) return io.vtable.fileReadPositional(userdata, file, data, offset);
    return error.InputOutput;
}

fn shortIndexRead(userdata: ?*anyopaque, file: std.Io.File, data: []const []u8, offset: u64) std.Io.File.ReadPositionalError!usize {
    if (data[0].len == FORMAT_PROBE_BYTES) return io.vtable.fileReadPositional(userdata, file, data, offset);
    return 0;
}

fn failIndexStat(_: ?*anyopaque, _: std.Io.File) std.Io.File.StatError!std.Io.File.Stat {
    return error.AccessDenied;
}

fn failIndexCreate(_: ?*anyopaque, _: std.Io.Dir, _: []const u8, _: std.Io.Dir.CreateFileAtomicOptions) std.Io.Dir.CreateFileAtomicError!std.Io.File.Atomic {
    return error.AccessDenied;
}

const LimitedWrites = struct {
    var left: usize = 0;

    fn write(userdata: ?*anyopaque, file: std.Io.File, header: []const u8, data: []const []const u8, splat: usize, offset: u64) std.Io.File.WritePositionalError!usize {
        if (left == 0) return error.NoSpaceLeft;
        left -= 1;
        return io.vtable.fileWritePositional(userdata, file, header, data, splat, offset);
    }
};

fn failIndexWrite(_: ?*anyopaque, _: std.Io.File, _: []const u8, _: []const []const u8, _: usize, _: u64) std.Io.File.WritePositionalError!usize {
    return error.NoSpaceLeft;
}

fn failIndexPublish(_: ?*anyopaque, _: std.Io.Dir, _: []const u8, _: std.Io.Dir, _: []const u8) std.Io.Dir.RenameError!void {
    return error.AccessDenied;
}

fn disappearIndexSource(_: ?*anyopaque, _: std.Io.Dir, _: []const u8, _: std.Io.Dir.StatFileOptions) std.Io.Dir.StatFileError!std.Io.File.Stat {
    return error.FileNotFound;
}

fn failIndexSpoolCreate(_: ?*anyopaque, _: std.Io.Dir, _: []const u8, _: std.Io.Dir.CreateFileOptions) std.Io.File.OpenError!std.Io.File {
    return error.AccessDenied;
}

fn failIndexCleanup(_: ?*anyopaque, _: std.Io.Dir, _: []const u8) std.Io.Dir.DeleteFileError!void {
    return error.AccessDenied;
}

fn discardIndexStdout(userdata: ?*anyopaque, operation: std.Io.Operation) std.Io.Cancelable!std.Io.Operation.Result {
    switch (operation) {
        .file_write_streaming => |write| {
            var bytes = write.header.len;
            for (write.data, 0..) |part, i| bytes += part.len * (if (i + 1 == write.data.len) write.splat else 1);
            return .{ .file_write_streaming = bytes };
        },
        else => return std.testing.io.vtable.operate(userdata, operation),
    }
}

fn runIndexForAllocationCheck(allocator: std.mem.Allocator, path: []const u8, emit_fai: bool) !void {
    var vtable = io.vtable.*;
    vtable.operate = discardIndexStdout;
    var failure: diagnostics.Failure = undefined;
    _ = main.indexer.runIndex(allocator, .{ .userdata = io.userdata, .vtable = &vtable }, .empty, path, .{ .emit_fai = emit_fai }, &failure) catch |err| {
        if (err == error.OutOfMemory) try std.testing.expectEqual(diagnostics.Code.@"resource.out_of_memory", failure.primary().?.code());
        return err;
    };
}

fn failIndexStdout(userdata: ?*anyopaque, operation: std.Io.Operation) std.Io.Cancelable!std.Io.Operation.Result {
    switch (operation) {
        .file_write_streaming => return .{ .file_write_streaming = error.BrokenPipe },
        else => return std.testing.io.vtable.operate(userdata, operation),
    }
}

fn faiScanCode(allocator: std.mem.Allocator, data: []const u8) !diagnostics.Code {
    var reader = std.Io.Reader.fixed(data);
    var read_buf: [main.indexer.INDEX_READ_BUFFER_BYTES]u8 = undefined;
    var output: std.Io.Writer.Allocating = .init(allocator);
    defer output.deinit();
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    try std.testing.expectError(error.InvalidIndex, main.indexer.scanFaiReader(allocator, &reader, &read_buf, &output.writer, .{ .failure = &failure }));
    try std.testing.expectEqual(@as(usize, 0), output.written().len);
    return failure.primary().?.code();
}

fn zfiScanCode(allocator: std.mem.Allocator, data: []const u8) !diagnostics.Code {
    var failure: diagnostics.Failure = undefined;
    var read_buf: [INDEX_READ_BUFFER_BYTES]u8 = undefined;
    try std.testing.expectError(error.InvalidIndex, scanRecordsWith(allocator, data, &read_buf, &failure, null));
    return failure.primary().?.code();
}

fn expectIndexRunCode(faulty_io: std.Io, path: []const u8, emit_fai: bool, code: diagnostics.Code, failure: *diagnostics.Failure) !void {
    try std.testing.expectError(diagnostics.metadata(code).returned_error, main.indexer.runIndex(std.testing.allocator, faulty_io, .empty, path, .{ .emit_fai = emit_fai }, failure));
    try std.testing.expectEqual(code, failure.primary().?.code());
    try std.testing.expect(!failure.complete);
}

test "[cli] - [index]: rejects unknown options regardless of position" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const fasta = "tests/data/simple.fasta";

    try expectUnknownOptionRejected(allocator, &.{ ZFASTA_BIN, "index", "--not-a-flag", fasta }, "--not-a-flag");
    try expectUnknownOptionRejected(allocator, &.{ ZFASTA_BIN, "index", fasta, "--not-a-flag" }, "--not-a-flag");
    try expectUnknownOptionRejected(allocator, &.{ ZFASTA_BIN, "index", "-z", fasta }, "-z");
    try expectUnknownOptionRejected(allocator, &.{ ZFASTA_BIN, "index", "--low-mem", fasta }, "--low-mem");
}

test "[cli] - [index]: rejects multiple and nonexistent FASTA paths" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    try expectCliFailure(
        allocator,
        &.{ ZFASTA_BIN, "index", "tests/data/simple.fasta", "tests/data/single.fasta" },
        1,
        "error [usage.extra_argument] index: Too many arguments. argument=fasta_path allowed_count=1\nhint: Correct the command arguments; use --help for accepted options.\n",
    );
    try expectCliFailure(
        allocator,
        &.{ ZFASTA_BIN, "index", "tests/data/definitely-missing-cli-failure.fasta" },
        1,
        "error [io.file_not_found] index: \"tests/data/definitely-missing-cli-failure.fasta\": Required file was not found. cause=\"FileNotFound\"\nhint: Check the name and the folder.\n",
    );
    try expectCliFailure(
        allocator,
        &.{ ZFASTA_BIN, "index", "tests/data/simple.fasta/child" },
        1,
        "error [io.open_failed] index: \"tests/data/simple.fasta/child\": Could not open the required input. cause=\"NotDir\"\nhint: Look at the file and the cause named above.\n",
    );
}

test "[cli] - [index]: rejects inputs without indexable records" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const empty_records = try writeFastaArtifact(allocator, "index-empty-records", ">a\n>b\n");
    defer std.Io.Dir.cwd().deleteFile(io, empty_records) catch {};
    const Case = struct { path: []const u8, code: diagnostics.Code };
    for ([_]Case{
        .{ .path = "tests/data/empty.fasta", .code = .@"fasta.no_records" },
        .{ .path = "tests/data/not_fasta.txt", .code = .@"index.initial_header_required" },
        .{ .path = empty_records, .code = .@"index.no_indexable_records" },
    }) |case| {
        for ([_]bool{ false, true }) |fai| {
            const argv: []const []const u8 = if (fai) &.{ ZFASTA_BIN, "index", "--emit-fai", case.path } else &.{ ZFASTA_BIN, "index", case.path };
            try support.expectCliFailureCode(allocator, argv, case.code);
        }
    }
}

test "[cli] - [index]: refuses joined headers and zero bytes, and leaves the old index as it was" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const Case = struct { data: []const u8, code: diagnostics.Code, hint: []const u8 };
    const cases = [_]Case{
        .{ .data = ">a\nACGTACGTAC\nACGT>b two\nGGGGCCCCGG\nGG\n", .code = .@"fasta.sequence_header_marker", .hint = "A header may be joined to the line before it. See where with: z-fasta validate " },
        .{ .data = ">a\nACGTACGTAC\nACGTAC>two\nGGGGCCCCGG\nGG\n", .code = .@"fasta.sequence_header_marker", .hint = "A header may be joined to the line before it. See where with: z-fasta validate " },
        .{ .data = ">a\nACGTACGTAC>b\nGGCC\n", .code = .@"fasta.sequence_header_marker", .hint = "A header may be joined to the line before it. See where with: z-fasta validate " },
        .{ .data = ">a\nACGTACGTAC\nACG\x00ACGTAC\nACG\n", .code = .@"fasta.sequence_control_byte", .hint = "Zero bytes are what an unfinished download or copy leaves behind. Get the file again." },
        .{ .data = ">a one" ++ "\x00" ** 600 ++ "GT\nACGTACGTAC\n", .code = .@"fasta.header_control_byte", .hint = "Zero bytes are what an unfinished download or copy leaves behind. Get the file again." },
    };
    for (cases) |case| {
        errdefer std.debug.print("{s}\n", .{case.data});
        const path = try writeFastaArtifact(allocator, "index-damaged", case.data);
        defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
        const zfi = try std.fmt.allocPrint(allocator, "{s}.zfi", .{path});
        defer std.Io.Dir.cwd().deleteFile(io, zfi) catch {};
        try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = zfi, .data = "the old index" });
        const text = try std.process.run(allocator, io, .{ .argv = &.{ ZFASTA_BIN, "index", path } });
        try std.testing.expectEqual(std.process.Child.Term{ .exited = 1 }, text.term);
        try std.testing.expect(std.mem.find(u8, text.stderr, case.hint) != null);
        try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "index", path }, case.code);
        try std.testing.expectEqualStrings("the old index", try readTestFile(allocator, zfi));
        try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "index", "--emit-fai", path }, case.code);
    }
}

test "[cli] - [index]: warns about symbols that are no codes of the file's alphabet" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const dna = "ACGTACGTACGTACGTACGTRYKMSWBDHVNacgtu\n" ** 4;
    const cases = [_]struct { data: []const u8, warning: []const u8 }{
        .{ .data = ">a\n" ++ dna, .warning = "" },
        .{ .data = ">a\n" ++ dna ++ "AC--GT*\n", .warning = "" },
        .{ .data = ">p\nMKVLLXBZJOU*-\n", .warning = "" },
        .{ .data = ">a\n" ++ dna ++ "chr2 second\n" ++ dna, .warning = "3 symbols are not nucleotide codes" },
        .{ .data = ">a\n" ++ dna ++ "ACE\n", .warning = "1 symbol is not a nucleotide code" },
        .{ .data = ">p\nMKVLL;.\n", .warning = "2 symbols are not protein codes" },
    };
    for (cases) |case| {
        errdefer std.debug.print("{s}\n", .{case.data});
        const path = try writeFastaArtifact(allocator, "index-foreign", case.data);
        defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
        const zfi = try std.fmt.allocPrint(allocator, "{s}.zfi", .{path});
        defer std.Io.Dir.cwd().deleteFile(io, zfi) catch {};
        const warning = if (case.warning.len == 0) "" else try std.fmt.allocPrint(allocator, "warning: {s}. See where with: z-fasta validate {s}\n", .{ case.warning, path });
        try expectCliResult(allocator, &.{ ZFASTA_BIN, "index", path }, 0, "", try std.fmt.allocPrint(allocator, "wrote {s} (1 sequence)\n{s}", .{ zfi, warning }));
        try expectCliResult(allocator, &.{ ZFASTA_BIN, "index", "--error-format=json", path }, 0, "", "");
    }
}

test "[property] - [fasta scanner]: a run of zero bytes is refused where it starts, wherever that is" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const clean = ">a first record\nACGTACGT\nACGTACGT\nACG\n>b\nGG GG\r\nTT\n>c third\n" ++ "ACGTTGCA\n" ** 8 ++ "AC\n";
    var data: [clean.len + 700]u8 = undefined;
    var read_buf: [1024]u8 = undefined;
    for ([_]usize{ 1, 600 }) |zeros| {
        for (1..clean.len) |at| {
            @memcpy(data[0..at], clean[0..at]);
            @memset(data[at..][0..zeros], 0);
            @memcpy(data[at + zeros ..][0 .. clean.len - at], clean[at..]);
            const header = std.mem.findScalarLast(u8, clean[0..at], '>').?;
            const in_header = std.mem.findScalar(u8, clean[header..at], '\n') == null;
            if (in_header and zeros == 1) continue;
            for ([_]usize{ read_buf.len, 1, 7 }) |split| {
                errdefer std.debug.print("{d} zero bytes at {d}, read by {d}\n", .{ zeros, at, split });
                defer _ = arena.reset(.retain_capacity);
                const Sink = struct {
                    fn emit(_: *@This(), _: ScannedRecord) !void {}
                };
                var sink = Sink{};
                var reader = std.Io.Reader.fixed(data[0 .. clean.len + zeros]);
                var failure: diagnostics.Failure = undefined;
                failure.reset(.index);
                try std.testing.expectError(error.InvalidFasta, main.fasta.scanRecords(arena.allocator(), &reader, read_buf[0..split], .{ .refuse_damage = true, .failure = &failure }, &sink, Sink.emit));
                const primary = failure.primary().?;
                try std.testing.expectEqual(if (in_header) diagnostics.Code.@"fasta.header_control_byte" else .@"fasta.sequence_control_byte", primary.code());
                try std.testing.expectEqual(@as(?u64, at), primary.at.location.offset);
            }
        }
    }
}

test "[cli] - [index]: atomically replaces ZFI and keeps duplicate names" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const fasta_path = try writeFastaArtifact(allocator, "index-cli-success", ">dup\nA\n>dup\nCC\n");
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta_path});
    const tmp_path = try std.fmt.allocPrint(allocator, "{s}.tmp", .{zfi_path});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
    defer std.Io.Dir.cwd().deleteTree(io, tmp_path) catch {};
    try std.Io.Dir.cwd().createDir(io, tmp_path, .default_dir);
    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = zfi_path, .data = "previous index" });
    {
        const previous = try std.Io.Dir.cwd().openFile(io, zfi_path, .{});
        defer previous.close(io);
        try previous.setPermissions(io, .fromMode(0o600));
    }
    const all_message = try std.fmt.allocPrint(allocator, "wrote {s} (2 sequences)\n", .{zfi_path});
    try expectCliResult(allocator, &.{ ZFASTA_BIN, "index", fasta_path }, 0, "", all_message);
    {
        var idx = try support.loadIndex(std.testing.allocator, io, fasta_path, .on_access);
        defer idx.deinit();
        try std.testing.expectEqual(@as(usize, 2), idx.records.len());
        try std.testing.expectEqual(@as(u64, 1), (try recordAt(&idx, 0)).seq_len);
        try std.testing.expectEqual(@as(u64, 2), (try recordAt(&idx, 1)).seq_len);
    }
    try std.Io.Dir.cwd().access(io, tmp_path, .{});
    try std.testing.expectEqual(@as(std.posix.mode_t, 0o600), (try std.Io.Dir.cwd().statFile(io, zfi_path, .{})).permissions.toMode() & 0o777);
    for ([_][]const u8{ "--dedup", "--no-dedup" }) |option| {
        try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "index", option, fasta_path }, .@"usage.unknown_option");
    }
}

test "[cli] - [index]: large catalogs preserve both formats and duplicate names" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const spool_dir_path = try uniqueArtifactDirPath(allocator, "index-large-spool");
    defer std.Io.Dir.cwd().deleteTree(io, spool_dir_path) catch {};
    for ([_]bool{ false, true }) |non_uniform| {
        const distinct = SPILLING_RECORDS / 2;
        var data = std.Io.Writer.Allocating.init(allocator);
        var expected_fai = std.Io.Writer.Allocating.init(allocator);
        for (0..SPILLING_RECORDS) |i| {
            try data.writer.print(">name-{d}\n", .{i % distinct});
            try expected_fai.writer.print("name-{d}\t6\t{d}\t4\t5\n", .{ i % distinct, data.written().len });
            try data.writer.writeAll(if (i < distinct) "ACGT\nAC\n" else "TTTT\nTT\n");
            if (non_uniform and i % 4 == 3) try data.writer.writeAll("GGGG\n");
        }
        const fasta_path = try writeFastaArtifact(allocator, "index-large-catalog", data.written());
        defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
        const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta_path});
        defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
        const zfi = try runIndexCommand(allocator, spool_dir_path, &.{fasta_path});
        try std.testing.expectEqual(std.process.Child.Term{ .exited = 0 }, zfi.term);
        try std.testing.expectEqualStrings("", zfi.stdout);
        try std.testing.expectEqualStrings(try std.fmt.allocPrint(allocator, "wrote {s} ({d} sequences)\n", .{ zfi_path, SPILLING_RECORDS }), zfi.stderr);
        try expectDirectoryEmpty(spool_dir_path);

        var index = try support.loadIndex(std.testing.allocator, io, fasta_path, .on_access);
        defer index.deinit();
        try std.testing.expectEqual(@as(usize, SPILLING_RECORDS), index.records.len());
        var rows = std.mem.splitScalar(u8, expected_fai.written(), '\n');
        for (0..SPILLING_RECORDS) |i| {
            var fields = std.mem.splitScalar(u8, rows.next().?, '\t');
            const name = fields.next().?;
            try std.testing.expectEqualStrings(name, try nameAt(&index, i));
            if (i % 11 == 0) try std.testing.expectEqual(@as(?usize, i % distinct), try findName(&index, name));
            const record = try recordAt(&index, i);
            const ragged = non_uniform and i % 4 == 3;
            try std.testing.expectEqual(@as(u64, if (ragged) 10 else 6), record.seq_len);
            _ = fields.next();
            const seq_offset = try std.fmt.parseInt(u64, fields.next().?, 10);
            try std.testing.expectEqual(seq_offset, record.seq_offset);
            if (ragged) try std.testing.expectEqualSlices(main.index_format.LineRun, &.{
                .{ .base_start = 0, .byte_offset = seq_offset, .line_bytes = 5, .line_bases = 4 },
                .{ .base_start = 4, .byte_offset = seq_offset + 5, .line_bytes = 3, .line_bases = 2 },
                .{ .base_start = 6, .byte_offset = seq_offset + 8, .line_bytes = 5, .line_bases = 4 },
            }, record.side_table);
        }

        const fai = try runIndexCommand(allocator, spool_dir_path, &.{ "--emit-fai", "--error-format=json", fasta_path });
        if (non_uniform) {
            try std.testing.expectEqual(std.process.Child.Term{ .exited = 1 }, fai.term);
            try std.testing.expectEqualStrings("", fai.stdout);
            try support.expectDiagnostic(allocator, fai.stderr, .@"index.nonuniform_fai");
        } else {
            try std.testing.expectEqual(std.process.Child.Term{ .exited = 0 }, fai.term);
            try std.testing.expectEqualStrings(expected_fai.written(), fai.stdout);
        }
        try expectDirectoryEmpty(spool_dir_path);
    }
}

test "[cli] - [index]: large late failures preserve the prior index and remove temporary files" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const source_dir_path = try uniqueArtifactDirPath(allocator, "index-large-failure");
    defer std.Io.Dir.cwd().deleteTree(io, source_dir_path) catch {};
    const spool_dir_path = try uniqueArtifactDirPath(allocator, "index-large-spool");
    defer std.Io.Dir.cwd().deleteTree(io, spool_dir_path) catch {};
    const fasta_path = try std.fmt.allocPrint(allocator, "{s}/source.fa", .{source_dir_path});
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta_path});
    var data = std.Io.Writer.Allocating.init(allocator);
    for (0..SPILLING_RECORDS) |i| try data.writer.print(">name-{d}\n{s}\n", .{ i, if (i % 10 == 0) "ACG\nT\nAC" else "ACGTAC" });
    try data.writer.writeByte('>');
    try data.writer.splatByteAll('A', main.indexer.MAX_INDEX_NAME_LEN + 1);
    try data.writer.writeAll("\nACGT\n");
    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = fasta_path, .data = data.written() });
    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = zfi_path, .data = "previous index" });
    for ([_][]const []const u8{ &.{ "--error-format=json", fasta_path }, &.{ "--error-format=json", "--emit-fai", fasta_path } }, [_]diagnostics.Code{ .@"index.identifier_too_long", .@"index.nonuniform_fai" }) |args, code| {
        const result = try runIndexCommand(allocator, spool_dir_path, args);
        try std.testing.expectEqual(std.process.Child.Term{ .exited = 1 }, result.term);
        try std.testing.expectEqualStrings("", result.stdout);
        try support.expectDiagnostic(allocator, result.stderr, code);
        try std.testing.expectEqualStrings("previous index", try readTestFile(allocator, zfi_path));
        try expectDirectoryEmpty(spool_dir_path);
        var source_dir = try std.Io.Dir.cwd().openDir(io, source_dir_path, .{ .iterate = true });
        defer source_dir.close(io);
        var entries = source_dir.iterate();
        var count: usize = 0;
        while (try entries.next(io)) |entry| {
            try std.testing.expect(std.mem.eql(u8, entry.name, "source.fa") or
                std.mem.eql(u8, entry.name, "source.fa.zfi"));
            count += 1;
        }
        try std.testing.expectEqual(@as(usize, 2), count);
    }
}

test "[unit] - [fasta scanner]: records names and fixed-width geometry" {
    const data = ">seq1\nACGT\n>seq2\nGGGG\n";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();

    const records = try scanRecords(arena.allocator(), data);
    try std.testing.expectEqual(@as(usize, 2), records.len);

    try std.testing.expectEqualStrings("seq1", records[0].name);
    try std.testing.expectEqualStrings("seq2", records[1].name);
    try std.testing.expectEqual(@as(u64, 4), records[0].seq_len);
    try std.testing.expectEqual(@as(u64, 6), records[0].seq_offset);
    try std.testing.expectEqual(@as(u64, 17), records[1].seq_offset);
    try std.testing.expectEqual(@as(u32, 4), records[0].line_bases);
    try std.testing.expectEqual(@as(u32, 5), records[0].line_bytes);
}

test "[unit] - [fasta scanner]: retains identifiers and discards descriptions" {
    const data = ">myseq some description here\nACGT\n>sp|P12345|PROT_NAME OS=Human\nACGT\n";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();

    const records = try scanRecords(arena.allocator(), data);
    try std.testing.expectEqual(@as(usize, 2), records.len);
    try std.testing.expectEqualStrings("myseq", records[0].name);
    try std.testing.expectEqualStrings("sp|P12345|PROT_NAME", records[1].name);
}

test "[property] - [fasta scanner]: preserves counts and geometry across line layouts" {
    const Case = struct {
        data: []const u8,
        seq_len: u64,
        line_bases: ?u32 = null,
        line_bytes: ?u32 = null,
    };
    const cases = [_]Case{
        .{ .data = ">seq1\nAAAA\nBBBB\nCCCC\n", .seq_len = 12, .line_bases = 4, .line_bytes = 5 },
        .{ .data = ">chrSynthetic\nAAAAAAAA\nCCCCCCCC\nGGGG\n", .seq_len = 20, .line_bases = 8, .line_bytes = 9 },
        .{ .data = ">seq1\nACGTACGT  \nACGT\n", .seq_len = 12 },
        .{ .data = ">a\nAAAA\n>next\n", .seq_len = 4 },
        .{ .data = ">seq\nACGT    \nACGTACGT\n", .seq_len = 12 },
        .{ .data = ">seq1\r\nACGT\r\n", .seq_len = 4, .line_bases = 4, .line_bytes = 6 },
    };
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();

    for (cases) |case| {
        const records = try scanRecords(arena.allocator(), case.data);
        try std.testing.expectEqual(@as(usize, 1), records.len);
        try std.testing.expectEqual(case.seq_len, records[0].seq_len);
        if (case.line_bases) |expected| {
            try std.testing.expectEqual(expected, records[0].line_bases);
        }
        if (case.line_bytes) |expected| {
            try std.testing.expectEqual(expected, records[0].line_bytes);
        }
    }
}

test "[edge] - [fasta scanner]: skips empty sequences" {
    const data = ">empty\n>next\nACGT\n";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();

    const records = try scanRecords(arena.allocator(), data);
    try std.testing.expectEqual(@as(usize, 1), records.len);
    try std.testing.expectEqualStrings("next", records[0].name);
}

test "[edge] - [fasta scanner]: keeps every duplicate name" {
    const data = ">dup\nAAAA\n>other\nCCCC\n>dup\nGGGG\n";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();

    const records = try scanRecords(arena.allocator(), data);
    try std.testing.expectEqual(@as(usize, 3), records.len);
    try std.testing.expectEqualStrings("dup", records[0].name);
    try std.testing.expectEqualStrings("other", records[1].name);
    try std.testing.expectEqualStrings("dup", records[2].name);
    try std.testing.expectEqual(@as(u64, 27), records[2].seq_offset);
}

test "[edge] - [fai scanner]: keeps duplicate and distinct names in order" {
    const data = ">dup\nAAAA\n>other\nCCCC\n>dup\nGGGG\n>also\nTTTT\n";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    var fai = std.Io.Writer.Allocating.init(allocator);
    defer fai.deinit();
    const count = try scanFaiData(allocator, data, &fai.writer);

    try std.testing.expectEqual(@as(u32, 4), count);
    try std.testing.expectEqualStrings(
        "dup\t4\t5\t4\t5\nother\t4\t17\t4\t5\ndup\t4\t27\t4\t5\nalso\t4\t38\t4\t5\n",
        fai.written(),
    );
}

test "[failure] - [fasta scanner]: every allocation failure releases partial scans in both formats" {
    const data = ">alpha\nAAAA\n>beta\nCCCC\n>alpha\nGGGG\n";
    const mixed = ">alpha\nAAA\nA\nAA\n>beta\nCC\nCCC\n";

    try std.testing.checkAllAllocationFailures(
        std.testing.allocator,
        scanForAllocationCheck,
        .{mixed},
    );
    try std.testing.checkAllAllocationFailures(
        std.testing.allocator,
        scanFaiForAllocationCheck,
        .{data},
    );
}

test "[unit] - [fasta scanner]: a fuzz seed arrives as it was written" {
    var smith = std.testing.Smith{ .in = support.fuzzSeed(">a\nACGT\n", &.{ 7, 64 }) };
    var storage: [32]u8 = undefined;
    try std.testing.expectEqualStrings(">a\nACGT\n", storage[0..smith.slice(&storage)]);
    for ([_]u8{ 7, 64, 1 }) |choice| try std.testing.expectEqual(choice, smith.valueRangeAtMost(u8, 1, 80));
}

test "[fuzz] - [fasta scanner]: returns bounded records for arbitrary bytes" {
    try std.testing.fuzz({}, fuzzFastaScanner, .{ .corpus = &.{
        support.fuzzSeed(">a\nA\n", &.{1}),
        support.fuzzSeed(">a description\r\nAC\r\nGT", &.{3}),
        support.fuzzSeed(">a\nAAA\nCC\nGGGG\n", &.{4}),
        support.fuzzSeed(">bad\xffname\nA\x00C\n", &.{64}),
        support.fuzzSeed("\x1f\x8b\x08", &.{1}),
    } });
}

test "[integration] - [zfi writer]: the bytes of an index follow the documented layout" {
    const allocator = std.testing.allocator;
    var file = try ZfiFile.create(allocator, "zfi-layout", ">seq one\nACGN\nac\n>odd\nAAA\nAAA\nCCCC\nNN\n");
    defer file.remove();
    const bytes = file.bytes;
    const word = struct {
        fn at(data: []const u8, offset: usize) u64 {
            return std.mem.readInt(u64, data[offset..][0..8], .little);
        }
    }.at;
    try std.testing.expectEqual(@as(usize, 352), bytes.len);
    try std.testing.expectEqualStrings("ZFI\x03", bytes[0..4]);
    try std.testing.expectEqual(@as(u32, 2), std.mem.readInt(u32, bytes[4..8], .little));
    try std.testing.expectEqual(@as(u64, 38), word(bytes, 8));
    try std.testing.expectEqual(try statMtimeNs(file.fasta_path), word(bytes, 16));
    try std.testing.expectEqual(@as(u64, 5), word(bytes, 24));
    for ([_]struct { *const [8]u8, u64 }{ .{ "RECS\x00\x00\x00\x00", 32 }, .{ "SIDE\x00\x00\x00\x00", 88 }, .{ "NAME\x00\x00\x00\x00", 20 }, .{ "LETT\x00\x00\x00\x00", 48 }, .{ "NRUN\x00\x00\x00\x00", 40 } }, 0..) |section, i| {
        const tag, const length = section;
        try std.testing.expectEqualStrings(tag, bytes[32 + 16 * i ..][0..8]);
        try std.testing.expectEqual(length, word(bytes, 40 + 16 * i));
    }
    try std.testing.expectEqual(std.hash.XxHash3.hash(0, bytes[0..112]), word(bytes, 112));

    for ([_]u64{ 0x4000_9000_0000_0000, 0x7300_0000_0000_0006, 0x11, 0x3880_0000_0000_000C }, 0..) |record, i| {
        try std.testing.expectEqual(record, word(bytes, 120 + 8 * i));
    }

    try std.testing.expectEqual(std.hash.XxHash3.hash(3, bytes[168..240]), word(bytes, 152));
    try std.testing.expectEqual(@as(u64, 3), word(bytes, 160));
    for ([_][4]u64{ .{ 0, 22, 4, 3 }, .{ 6, 30, 5, 4 }, .{ 10, 35, 3, 2 } }, 0..) |run, i| {
        const entry = bytes[168 + i * 24 ..][0..24];
        try std.testing.expectEqual(run, [4]u64{ word(entry, 0), word(entry, 8), std.mem.readInt(u32, entry[16..20], .little), std.mem.readInt(u32, entry[20..24], .little) });
    }

    try std.testing.expectEqual(std.hash.XxHash3.hash(0, bytes[248..260]), word(bytes, 240));
    var slots = [_]u32{0} ** 3;
    for ([_][]const u8{ "seq", "odd" }, 1..) |name, ordinal| {
        const name_hash = std.hash.XxHash3.hash(0, name);
        var slot: usize = @intCast((@as(u128, name_hash) * slots.len) >> 64);
        while (slots[slot] != 0) slot = (slot + 1) % slots.len;
        slots[slot] = @intCast((name_hash & 0x3FFF_FFFF) << 2 | ordinal);
    }
    for (slots, 0..) |slot, i| try std.testing.expectEqual(slot, std.mem.readInt(u32, bytes[248 + i * 4 ..][0..4], .little));
    try std.testing.expectEqualStrings("\x00\x00\x00\x00", bytes[260..264]);

    try std.testing.expectEqual(std.hash.XxHash3.hash(0, bytes[272..312]), word(bytes, 264));
    for ([_]u64{ 2, 'A' << 56 | 8, 'C' << 56 | 6, 'G' << 56 | 1, 'N' << 56 | 3 }, 0..) |letters, i| {
        try std.testing.expectEqual(letters, word(bytes, 272 + 8 * i));
    }

    try std.testing.expectEqual(std.hash.XxHash3.hash(0, bytes[320..352]), word(bytes, 312));
    for ([_][2]u64{ .{ 3, 1 << 32 | 0 }, .{ 10, 2 << 32 | 1 } }, 0..) |run, i| {
        try std.testing.expectEqual(run, [2]u64{ word(bytes, 320 + 16 * i), word(bytes, 328 + 16 * i) });
    }
}

test "[edge] - [zfi writer]: a uniform record whose header or lines are too wide for its entry gets a side table" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const gap = main.index_format.ZfiRecord.MAX_GAP;
    const width = main.index_format.ZfiRecord.MAX_LINE_BASES;
    const Case = struct { header: usize = 2, end: []const u8 = "\n", line: usize = 4, lines: usize = 2, last: []const u8 = "", rest: []const u8 = "", side_table: bool };
    for ([_]Case{
        .{ .header = gap - 1, .last = "AC\n", .rest = ">b\nGG\n", .side_table = false },
        .{ .header = gap, .last = "AC\n", .rest = ">b\nGG\n", .side_table = true },
        .{ .header = gap - 2, .end = "\r\n", .side_table = false },
        .{ .header = gap - 1, .end = "\r\n", .rest = ">b\nGG\n", .side_table = true },
        .{ .header = gap, .last = "ACG", .side_table = true },
        .{ .header = gap, .lines = 0, .last = "ACG", .side_table = true },
        .{ .line = width, .last = "ACG\n", .side_table = false },
        .{ .line = width + 1, .last = "ACG\n", .rest = ">b\nGG\n", .side_table = true },
        .{ .line = width + 1, .lines = 1, .side_table = false },
    }) |case| {
        var data = std.Io.Writer.Allocating.init(allocator);
        try data.writer.writeAll(">a");
        try data.writer.splatByteAll(' ', case.header - 2);
        try data.writer.writeAll(case.end);
        for (0..case.lines) |i| {
            try data.writer.splatByteAll("GT"[i % 2], case.line);
            try data.writer.writeAll(case.end);
        }
        const start = data.written().len;
        try data.writer.print("{s}{s}", .{ case.last, case.rest });
        var file = try ZfiFile.create(allocator, "zfi-wide", data.written());
        defer file.remove();
        try std.testing.expectEqual(case.side_table, file.section("SIDE").?.len != 0);
        const length = case.line * case.lines + std.mem.trimEnd(u8, case.last, "\n").len;
        for (load_modes[0..2]) |mode| {
            var index = try support.loadIndex(allocator, io, file.fasta_path, mode);
            defer index.deinit();
            var failure: diagnostics.Failure = undefined;
            var symbols: [3]u8 = undefined;
            var buffer: [16]u8 = undefined;
            for ([_]u64{ 0, case.line - 2, length - 3 }) |from| {
                if (from + 3 > length) continue;
                for (try main.getter.fetchSymbols(&index, 0, from, from + 3, &symbols, &buffer, &failure), from..) |got, base| {
                    const want = if (base < case.line * case.lines) "GT"[base / case.line % 2] else data.written()[start + base - case.line * case.lines];
                    try std.testing.expectEqual(want, got);
                }
            }
            try std.testing.expectEqual(length, (try recordAt(&index, 0)).seq_len);
            if (case.rest.len != 0) try std.testing.expectEqualStrings("GG", try main.getter.fetchSymbols(&index, 1, 0, 2, &symbols, &buffer, &failure));
        }
        const result = try std.process.run(allocator, io, .{ .argv = &.{ ZFASTA_BIN, "validate", "--index", "--max-header-len", "100000", file.fasta_path } });
        try std.testing.expect(std.mem.endsWith(u8, result.stdout, if (case.rest.len != 0) "zfi index: 2 of 2 entries matched\n" else "zfi index: 1 of 1 entry matched\n"));
    }
}

test "[unit] - [zfi format]: every check is XXH3-64" {
    try std.testing.expectEqual(@as(u64, 0x2D06_8005_38D3_94C2), NameTable.hash(""));
    try std.testing.expectEqual(@as(u64, 0xE6C6_32B6_1E96_4E1F), NameTable.hash("a"));
    try std.testing.expectEqual(@as(u64, 0x78AF_5F94_892F_3950), NameTable.hash("abc"));
}

test "[property] - [zfi format]: a record keeps every field, and one changed byte spoils it" {
    const ZfiRecord = main.index_format.ZfiRecord;
    var prng = std.Random.DefaultPrng.init(std.testing.random_seed);
    const random = prng.random();
    for (0..2000) |_| {
        const facts = ZfiRecord.Facts{
            .header_offset = random.uintAtMost(u64, main.index_format.MAX_ZFI_SOURCE_BYTES),
            .seq_len = random.intRangeAtMost(u64, ZfiRecord.MAX_LINE_BASES + 1, ZfiRecord.MAX_SEQUENCE_LENGTH),
            .shape = if (random.boolean())
                .{ .side_table = random.uintAtMost(u64, ZfiRecord.MAX_SIDE_TABLE_OFFSET / 8) * 8 }
            else
                .{ .lines = .{ .gap = random.uintAtMost(u64, ZfiRecord.MAX_GAP), .line_bases = random.intRangeAtMost(u64, 1, ZfiRecord.MAX_LINE_BASES), .crlf = random.boolean() } },
        };
        const record = ZfiRecord.encode(facts).?;
        try std.testing.expectEqualDeep(facts, record.decode().?);
        for (0..@sizeOf(ZfiRecord)) |i| {
            var bytes = std.mem.toBytes(record);
            bytes[i] ^= random.intRangeAtMost(u8, 1, 255);
            try std.testing.expectEqual(null, std.mem.bytesToValue(ZfiRecord, &bytes).decode());
        }
    }
    try std.testing.expectEqual(null, (ZfiRecord{ .words = .{ 0, 0 } }).decode());
}

test "[edge] - [zfi format]: a record fits up to each limit and not past it" {
    const ZfiRecord = main.index_format.ZfiRecord;
    const plain = ZfiRecord.Facts{ .header_offset = 0, .seq_len = 1000, .shape = .{ .lines = .{ .gap = 2, .line_bases = 60, .crlf = false } } };
    const Case = struct { header_offset: u64 = 0, seq_len: u64 = ZfiRecord.MAX_SEQUENCE_LENGTH, gap: u64 = 2, line_bases: u64 = 60, side_table: ?u64 = null };
    for ([_]struct { Case, bool }{
        .{ .{ .header_offset = main.index_format.MAX_ZFI_SOURCE_BYTES }, true },
        .{ .{ .header_offset = main.index_format.MAX_ZFI_SOURCE_BYTES + 1 }, false },
        .{ .{ .seq_len = ZfiRecord.MAX_SEQUENCE_LENGTH + 1 }, false },
        .{ .{ .gap = ZfiRecord.MAX_GAP }, true },
        .{ .{ .gap = ZfiRecord.MAX_GAP + 1 }, false },
        .{ .{ .line_bases = ZfiRecord.MAX_LINE_BASES }, true },
        .{ .{ .line_bases = ZfiRecord.MAX_LINE_BASES + 1 }, false },
        .{ .{ .line_bases = ZfiRecord.MAX_LINE_BASES + 1, .seq_len = ZfiRecord.MAX_LINE_BASES + 1 }, true },
        .{ .{ .side_table = ZfiRecord.MAX_SIDE_TABLE_OFFSET }, true },
        .{ .{ .side_table = ZfiRecord.MAX_SIDE_TABLE_OFFSET + 8 }, false },
    }) |entry| {
        const case, const fits = entry;
        var facts = plain;
        facts.header_offset = case.header_offset;
        facts.seq_len = case.seq_len;
        facts.shape = if (case.side_table) |offset| .{ .side_table = offset } else .{ .lines = .{ .gap = case.gap, .line_bases = case.line_bases, .crlf = true } };
        const record = ZfiRecord.encode(facts);
        try std.testing.expectEqual(fits, record != null);
        if (record) |wire| try std.testing.expectEqualDeep(facts, wire.decode().?);
    }
}

test "[failure] - [zfi format]: rejects a pre-epoch timestamp" {
    try std.testing.expectEqual(
        @as(u64, 0),
        try main.index_format.timestampToNs(std.Io.Timestamp.fromNanoseconds(0)),
    );
    try std.testing.expectError(
        error.TimestampOutOfRange,
        main.index_format.timestampToNs(std.Io.Timestamp.fromNanoseconds(-1)),
    );
}

test "[edge] - [fasta scanner]: a sequence line longer than the read buffer keeps its geometry" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    var fasta: std.ArrayList(u8) = .empty;
    defer fasta.deinit(allocator);
    try fasta.appendSlice(allocator, ">seq1\n");
    try fasta.appendNTimes(allocator, 'A', INDEX_READ_BUFFER_BYTES + 10);
    try fasta.appendSlice(allocator, "\n>seq2\nACGT\n");

    var output = std.Io.Writer.Allocating.init(allocator);
    defer output.deinit();
    const count = try scanFaiData(allocator, fasta.items, &output.writer);
    const expected_fai = try std.fmt.allocPrint(
        allocator,
        "seq1\t{d}\t6\t{d}\t{d}\nseq2\t4\t{d}\t4\t5\n",
        .{
            INDEX_READ_BUFFER_BYTES + 10,
            INDEX_READ_BUFFER_BYTES + 10,
            INDEX_READ_BUFFER_BYTES + 11,
            INDEX_READ_BUFFER_BYTES + 23,
        },
    );

    try std.testing.expectEqual(@as(u32, 2), count);
    try std.testing.expectEqualStrings(expected_fai, output.written());

    const records = try scanRecords(allocator, fasta.items);
    try std.testing.expectEqual(@as(usize, 2), records.len);
    try std.testing.expectEqual(@as(u64, INDEX_READ_BUFFER_BYTES + 10), records[0].seq_len);
    try std.testing.expectEqual(@as(u64, 6), records[0].seq_offset);
    try std.testing.expectEqual(@as(u32, INDEX_READ_BUFFER_BYTES + 10), records[0].line_bases);
    try std.testing.expectEqual(@as(u32, INDEX_READ_BUFFER_BYTES + 11), records[0].line_bytes);
    try std.testing.expectEqual(@as(u64, 4), records[1].seq_len);
    try std.testing.expectEqual(@as(u64, INDEX_READ_BUFFER_BYTES + 23), records[1].seq_offset);
    try std.testing.expectEqualStrings("seq2", records[1].name);
}

test "[edge] - [fasta scanner]: preserves a header split at the read boundary" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const chunk = INDEX_READ_BUFFER_BYTES;
    var fasta: std.ArrayList(u8) = .empty;
    defer fasta.deinit(allocator);
    try fasta.appendSlice(allocator, ">seq1\n");
    try fasta.appendNTimes(allocator, 'A', chunk - 8);
    try fasta.appendSlice(allocator, "\n>seq2\nACGT\n");

    var output = std.Io.Writer.Allocating.init(allocator);
    defer output.deinit();
    const count = try scanFaiData(allocator, fasta.items, &output.writer);
    const expected_fai = try std.fmt.allocPrint(
        allocator,
        "seq1\t{d}\t6\t{d}\t{d}\nseq2\t4\t{d}\t4\t5\n",
        .{ chunk - 8, chunk - 8, chunk - 7, chunk + 5 },
    );

    try std.testing.expectEqual(@as(u32, 2), count);
    try std.testing.expectEqualStrings(expected_fai, output.written());

    const records = try scanRecords(allocator, fasta.items);
    try std.testing.expectEqual(@as(usize, 2), records.len);
    try std.testing.expectEqual(@as(u64, chunk - 8), records[0].seq_len);
    try std.testing.expectEqual(@as(u64, chunk + 5), records[1].seq_offset);
}

test "[property] - [fasta scanner]: reader sizes preserve both formats across token boundaries" {
    const data = ">alpha\tlong description\r\nACGT\r\nAC\r\n>beta other text\nTTAA";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const vector_len = std.simd.suggestVectorLength(u8) orelse 1;
    const line_bytes = 6;
    const read_sizes = [_]usize{
        1,
        2,
        if (vector_len > 1) vector_len - 1 else 1,
        vector_len,
        vector_len + 1,
        line_bytes - 1,
        line_bytes,
        line_bytes + 1,
        INDEX_READ_BUFFER_BYTES,
    };
    const read_storage = try allocator.alloc(u8, INDEX_READ_BUFFER_BYTES);
    {
        for (read_sizes) |read_size| {
            try expectReaderMatchesProduction(
                allocator,
                data,
                read_storage[0..read_size],
                "token-boundary-read-sizes",
            );
        }
    }
}

test "[property] - [fasta scanner]: records taken whole equal records read byte by byte" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var prng = std.Random.DefaultPrng.init(std.testing.random_seed);
    const random = prng.random();
    const letters = [_]u8{'A'} ** 6000;
    for (0..400) |case| {
        _ = arena.reset(.retain_capacity);
        var data = std.Io.Writer.Allocating.init(allocator);
        const writer = &data.writer;
        const defects = random.uintLessThan(u8, 3) == 0;
        for (0..random.intRangeAtMost(usize, 1, 9)) |record| {
            const line_end = if (defects and random.uintLessThan(u8, 6) == 0) "\r\n" else "\n";
            try writer.print(">{s}{s}{s}", .{ ([_][]const u8{ "", "r", "a|b", "sixteen_letters_" })[random.uintLessThan(usize, 4)], ([_][]const u8{ "", " text", "\t>x" })[random.uintLessThan(usize, 3)], line_end });
            const width = ([_]usize{ 1, 2, 7, 31, 60, 80, 5000 })[random.uintLessThan(usize, 7)];
            const lines = random.uintLessThan(usize, 6);
            for (0..lines) |line| {
                const last = line + 1 == lines;
                const len = if (last or (defects and random.uintLessThan(u8, 8) == 0)) random.intRangeAtMost(usize, 0, width + 1) else width;
                try writer.writeAll(letters[0..len]);
                if (defects) try writer.writeAll(([_][]const u8{ "", "", "", " ", "\t", " C", ">", "\r", "\n" })[random.uintLessThan(usize, 9)]);
                try writer.writeAll(line_end);
            }
            for (0..random.uintLessThan(usize, 3) / 2) |_| try writer.writeAll("\n");
            if (record == 8 and random.boolean()) data.shrinkRetainingCapacity(data.written().len - 1);
        }
        var failure: diagnostics.Failure = undefined;
        var one_byte: [1]u8 = undefined;
        const bytewise = try scanRecordsWith(allocator, data.written(), &one_byte, &failure, null);
        std.testing.expectEqualDeep(bytewise, try scanRecords(allocator, data.written())) catch |err| {
            std.debug.print("seed={d} case={d}\n", .{ std.testing.random_seed, case });
            return err;
        };
    }
}

const Walked = struct {
    letters: main.fasta.Letters = .{},
    n_runs: ?std.ArrayList(NRun) = .empty,

    fn of(arena: std.mem.Allocator, data: []const u8) !Walked {
        var walked = Walked{};
        var record: u32 = 0;
        var bases: ?u64 = null;
        var lines = std.mem.splitScalar(u8, data, '\n');
        while (lines.next()) |line| {
            if (line.len != 0 and line[0] == '>') {
                if (bases orelse 0 != 0) record += 1;
                bases = 0;
                continue;
            }
            const at = if (bases) |*count| count else continue;
            for (line) |byte| {
                if (byte <= ' ') continue;
                const symbol = std.ascii.toUpper(byte);
                walked.letters.counts[symbol] += 1;
                walked.letters.lowercase += @intFromBool(std.ascii.isLower(byte));
                if (std.mem.indexOfScalar(u8, "ACGTUNRYWSMKHBVD-*", symbol) == null) walked.n_runs = null;
                if (symbol == 'N') if (walked.n_runs) |*runs| {
                    const last: ?*NRun = if (runs.items.len == 0) null else &runs.items[runs.items.len - 1];
                    if (last != null and last.?.record == record and last.?.start + last.?.length == at.*) last.?.length += 1 else try runs.append(arena, .{ .start = at.*, .record = record, .length = 1 });
                };
                at.* += 1;
            }
        }
        return walked;
    }
};

fn writeMixedFasta(writer: *std.Io.Writer, random: std.Random) !void {
    const alphabets = [_][]const u8{ "ACGT", "ACGT", "ACGTN", "ACGTacgtNn", "ACGU", "acguACGUn", "ACGTU", "ACGTURYKMSWBDHVN-*", "ACDEFGHIKLMNPQRSTVWY", "ACDEFGHIKLMNPQRSTVWYXBZUOJ*-acnk", "N", "-", "!~@[`{}\x7f\x80\xff" };
    const file_alphabet = alphabets[random.uintLessThan(usize, alphabets.len)];
    const line_end = if (random.uintLessThan(u8, 5) == 0) "\r\n" else "\n";
    const messy = random.uintLessThan(u8, 3) == 0;
    for (0..random.intRangeAtMost(usize, 1, 6)) |record| {
        try writer.print(">r{d}{s}{s}", .{ record, ([_][]const u8{ "", " NNN ACGT" })[random.uintLessThan(usize, 2)], line_end });
        const alphabet = if (random.uintLessThan(u8, 6) == 0) alphabets[random.uintLessThan(usize, alphabets.len)] else file_alphabet;
        const bases = ([_]usize{ 0, 1, 60, 500, 1100, 3000, 9000, 20_000 })[random.uintLessThan(usize, 8)] + random.uintLessThan(usize, 3);
        const width = ([_]usize{ 1, 7, 60, 60, 61, 80, 1000, 50_000 })[random.uintLessThan(usize, 8)];
        const n_start = random.uintLessThan(usize, 2 * bases + 1);
        const n_end = n_start + ([_]usize{ 0, 1, 70, 5000 })[random.uintLessThan(usize, 4)];
        const odd_line = if (messy) random.uintLessThan(usize, 200) else bases + 1;
        var line_bases: usize = 0;
        var line: usize = 0;
        for (0..bases) |i| {
            try writer.writeByte(if (i >= n_start and i < n_end) 'N' else alphabet[random.uintLessThan(usize, alphabet.len)]);
            line_bases += 1;
            const wanted = if (line == odd_line and width > 1) width - 1 else if (line == odd_line + 1) width + 1 else width;
            if (line_bases < wanted and i + 1 < bases) continue;
            if (messy and random.uintLessThan(u8, 150) == 0) try writer.writeByte(' ');
            try writer.writeAll(line_end);
            line_bases = 0;
            line += 1;
        }
    }
}

test "[property] - [letters]: counts and runs of N equal a walk over every byte, whatever the reads" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var prng = std.Random.DefaultPrng.init(std.testing.random_seed);
    const random = prng.random();
    for (0..200) |case| {
        _ = arena.reset(.retain_capacity);
        errdefer std.debug.print("seed={d} case={d}\n", .{ std.testing.random_seed, case });
        var data = std.Io.Writer.Allocating.init(allocator);
        try writeMixedFasta(&data.writer, random);
        for (0..random.uintLessThan(usize, 4)) |_| {
            const bytes = data.written();
            const line_end = std.mem.findAnyPos(u8, bytes, random.uintLessThan(usize, bytes.len), "\r\n") orelse continue;
            std.mem.swap(u8, &bytes[line_end - 1], &bytes[line_end]);
        }
        const walked = try Walked.of(allocator, data.written());
        const read_bytes = ([_]usize{ 1, 100, 1500, 8192, INDEX_READ_BUFFER_BYTES })[random.uintLessThan(usize, 5)];
        var counter = LetterCounter{ .allocator = std.testing.allocator, .n_runs = .empty };
        defer counter.deinit();
        var failure: diagnostics.Failure = undefined;
        const counted = try scanRecordsWith(allocator, data.written(), try allocator.alloc(u8, read_bytes), &failure, &counter);
        const letters = counter.finish();
        try std.testing.expectEqualSlices(u64, &walked.letters.counts, &letters.counts);
        try std.testing.expectEqual(walked.letters.lowercase, letters.lowercase);
        try std.testing.expectEqual(walked.n_runs == null, counter.n_runs == null);
        if (walked.n_runs) |runs| try std.testing.expectEqualSlices(NRun, runs.items, counter.n_runs.?.items);
        try std.testing.expectEqualDeep(try scanRecords(allocator, data.written()), counted);
    }
}

test "[edge] - [letters]: runs of N are left out past their limit and for proteins" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    for ([_]usize{ LetterCounter.N_RUNS_LIMIT, LetterCounter.N_RUNS_LIMIT + 1 }) |runs| {
        var data = std.Io.Writer.Allocating.init(allocator);
        try data.writer.writeAll(">a\n");
        try data.writer.splatBytesAll("AN", runs);
        try data.writer.writeAll("\n");
        var file = try ZfiFile.create(allocator, "zfi-n-runs", data.written());
        defer file.remove();
        try std.testing.expectEqual(@as(?usize, if (runs > LetterCounter.N_RUNS_LIMIT) null else 8 + 16 * runs), if (file.section("NRUN")) |bytes| bytes.len else null);
        try std.testing.expectEqual(@as(u64, 'N' << 56) | runs, std.mem.readInt(u64, file.section("LETT").?[24..32], .little));
        const result = try std.process.run(allocator, io, .{ .argv = &.{ ZFASTA_BIN, "validate", "--index", file.fasta_path } });
        try std.testing.expect(std.mem.endsWith(u8, result.stdout, "zfi index: 1 of 1 entry matched\n"));
        try std.testing.expectEqual(std.process.Child.Term{ .exited = 0 }, result.term);
    }
    var protein = try ZfiFile.create(allocator, "zfi-protein-n", ">p\nMKNNLV\n");
    defer protein.remove();
    try std.testing.expect(protein.section("NRUN") == null);
}

test "[property] - [fasta scanner]: enforces the header limit across read fragments" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    var fasta: std.ArrayList(u8) = .empty;
    defer fasta.deinit(allocator);
    try fasta.append(allocator, '>');
    try fasta.appendNTimes(allocator, 'A', main.indexer.MAX_INDEX_NAME_LEN);
    try fasta.appendSlice(allocator, "\nACGT\n");

    var read_storage: [31]u8 = undefined;
    {
        try expectReaderMatchesProduction(
            allocator,
            fasta.items,
            &read_storage,
            "maximum-fragmented-header",
        );
    }

    try fasta.insert(allocator, main.indexer.MAX_INDEX_NAME_LEN + 1, 'A');
    {
        var failure: diagnostics.Failure = undefined;
        try std.testing.expectError(error.InvalidIndex, scanRecordsWith(allocator, fasta.items, &read_storage, &failure, null));
        try std.testing.expectEqual(diagnostics.Code.@"index.identifier_too_long", failure.primary().?.code());

        var fai = std.Io.Writer.Allocating.init(allocator);
        defer fai.deinit();
        var fai_reader = std.Io.Reader.fixed(fasta.items);
        try std.testing.expectError(
            error.InvalidIndex,
            scanFaiReaderForTest(
                allocator,
                &fai_reader,
                &read_storage,
                &fai.writer,
            ),
        );
    }
}

test "[edge] - [fasta scanner]: preserves sequence data split at the read boundary" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    var fasta: std.ArrayList(u8) = .empty;
    defer fasta.deinit(allocator);
    try fasta.appendSlice(allocator, ">seq1\n");
    try fasta.appendNTimes(allocator, 'A', INDEX_READ_BUFFER_BYTES);
    try fasta.appendSlice(allocator, "ACGT\n");

    var output = std.Io.Writer.Allocating.init(allocator);
    defer output.deinit();
    const count = try scanFaiData(allocator, fasta.items, &output.writer);
    const expected = try std.fmt.allocPrint(
        allocator,
        "seq1\t{d}\t6\t{d}\t{d}\n",
        .{ INDEX_READ_BUFFER_BYTES + 4, INDEX_READ_BUFFER_BYTES + 4, INDEX_READ_BUFFER_BYTES + 5 },
    );

    try std.testing.expectEqual(@as(u32, 1), count);
    try std.testing.expectEqualStrings(expected, output.written());

    const records = try scanRecords(allocator, fasta.items);
    try std.testing.expectEqual(@as(usize, 1), records.len);
    try std.testing.expectEqual(@as(u64, INDEX_READ_BUFFER_BYTES + 4), records[0].seq_len);
    try std.testing.expectEqual(@as(u32, INDEX_READ_BUFFER_BYTES + 4), records[0].line_bases);
    try std.testing.expectEqual(@as(u32, INDEX_READ_BUFFER_BYTES + 5), records[0].line_bytes);
}

test "[edge] - [fai scanner]: counts a wrapped short final line with newline" {
    const data = ">chrSynthetic\nAAAAAAAA\nCCCCCCCC\nGGGG\n";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    var out = std.Io.Writer.Allocating.init(allocator);
    defer out.deinit();
    const record_count = try scanFaiData(allocator, data, &out.writer);

    try std.testing.expectEqual(@as(u32, 1), record_count);
    try std.testing.expectEqualStrings("chrSynthetic\t20\t14\t8\t9\n", out.written());
}

test "[failure] - [fasta scanner]: rejects names above the u16 limit" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    var fasta: std.ArrayList(u8) = .empty;
    defer fasta.deinit(allocator);
    try fasta.append(allocator, '>');
    try fasta.appendNTimes(allocator, 'A', main.indexer.MAX_INDEX_NAME_LEN + 1);
    try fasta.appendSlice(allocator, "\nACGT\n");

    try std.testing.expectEqual(diagnostics.Code.@"index.identifier_too_long", try faiScanCode(allocator, fasta.items));
    try std.testing.expectEqual(diagnostics.Code.@"index.identifier_too_long", try zfiScanCode(allocator, fasta.items));
}

test "[edge] - [fasta scanner]: starts the sequence at the first base-bearing line after a blank" {
    const data = ">seq\n\nACGT\n";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    var output = std.Io.Writer.Allocating.init(allocator);
    defer output.deinit();
    _ = try scanFaiData(allocator, data, &output.writer);
    try std.testing.expectEqualStrings("seq\t4\t6\t4\t5\n", output.written());

    const records = try scanRecords(allocator, data);
    try std.testing.expectEqual(@as(usize, 1), records.len);
    try std.testing.expectEqual(@as(u64, 6), records[0].seq_offset);
    try std.testing.expectEqual(@as(u32, 4), records[0].line_bases);
    try std.testing.expectEqual(@as(u32, 5), records[0].line_bytes);
}

test "[edge] - [fai scanner]: accepts a short final line without terminal newline" {
    const data = ">seq\nAAAA\nBB";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    var output = std.Io.Writer.Allocating.init(allocator);
    defer output.deinit();
    _ = try scanFaiData(allocator, data, &output.writer);
    try std.testing.expectEqualStrings("seq\t6\t5\t4\t5\n", output.written());
}

test "[failure] - [fasta scanner]: rejects trailing space as non-uniform for FAI" {
    const data = ">s\nAAAA \n";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const records = try scanRecords(allocator, data);
    try std.testing.expectEqual(@as(usize, 1), records.len);
    try std.testing.expect(!records[0].uses_uniform_formula);

    var fai = std.Io.Writer.Allocating.init(allocator);
    defer fai.deinit();
    try std.testing.expectError(
        error.InvalidIndex,
        scanFaiData(allocator, data, &fai.writer),
    );
}

test "[failure] - [fai scanner]: rejects a trailing tab as non-uniform" {
    const data = ">s\nAAAA\t\n";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    var stream_fai = std.Io.Writer.Allocating.init(allocator);
    defer stream_fai.deinit();
    try std.testing.expectError(
        error.InvalidIndex,
        scanFaiData(allocator, data, &stream_fai.writer),
    );
}

test "[integration] - [fasta scanner]: preserves whitespace before the next header" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const cases = [_][]const u8{
        ">a\nAAAA\nAAAA\nAA A\n>b x\nTTTT\n",
        ">a\r\nAAAA\r\nAAAA\r\nAA A\r\n>b x\r\nTTTT\r\n",
        ">a\nAAAA\nAAAA\nAAA \n>b x\nTTTT\n",
    };
    for (cases) |data| {
        const records = try scanRecords(allocator, data);
        try std.testing.expectEqual(@as(u64, 11), records[0].seq_len);
        try std.testing.expect(!records[0].uses_uniform_formula);
        var file = try ZfiFile.create(allocator, "stride-whitespace", data);
        defer file.remove();
        try std.testing.expectEqualStrings(">a:9-11\nAAA\n", try support.captureExtractRegion(allocator, file.fasta_path, "a:9-11"));
        try std.testing.expectEqual(diagnostics.Code.@"index.nonuniform_fai", try faiScanCode(allocator, data));
    }
}

test "[edge] - [fasta scanner]: accepts a final CRLF after a uniform LF body" {
    const data = ">seq\nAAAA\nAAAA\r\n";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const records = try scanRecords(allocator, data);
    try std.testing.expect(records[0].uses_uniform_formula);
    try std.testing.expectEqual(@as(usize, 0), records[0].side_table.len);

    var fai = std.Io.Writer.Allocating.init(allocator);
    defer fai.deinit();
    _ = try scanFaiData(allocator, data, &fai.writer);
    try std.testing.expectEqualStrings("seq\t8\t5\t4\t5\n", fai.written());
}

test "[failure] - [fasta scanner]: rejects mixed interior LF and CRLF as non-uniform for FAI" {
    const data = ">seq\nAAAA\nAAAA\r\nAAAA\n";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const records = try scanRecords(allocator, data);
    try std.testing.expect(!records[0].uses_uniform_formula);

    var fai = std.Io.Writer.Allocating.init(allocator);
    defer fai.deinit();
    try std.testing.expectError(
        error.InvalidIndex,
        scanFaiData(allocator, data, &fai.writer),
    );
}

test "[edge] - [fai scanner]: skips empty records" {
    const data = ">empty\n>next\nACGT\n";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    var output = std.Io.Writer.Allocating.init(allocator);
    defer output.deinit();
    _ = try scanFaiData(allocator, data, &output.writer);
    try std.testing.expectEqualStrings("next\t4\t13\t4\t5\n", output.written());
}

test "[integration] - [index loader]: resolves an empty sequence name in both formats" {
    const data = ">\nACGT\n";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    var fai = std.Io.Writer.Allocating.init(allocator);
    defer fai.deinit();
    _ = try scanFaiData(allocator, data, &fai.writer);
    try std.testing.expectEqualStrings("\t4\t2\t4\t5\n", fai.written());

    var file = try ZfiFile.create(allocator, "empty-name-zfi", data);
    defer file.remove();
    var idx = try support.loadIndex(std.testing.allocator, io, file.fasta_path, .on_access);
    defer idx.deinit();
    try std.testing.expectEqual(@as(usize, 1), idx.records.len());
    try std.testing.expectEqualStrings("", try nameAt(&idx, 0));
    try std.testing.expectEqual(@as(?usize, 0), try findName(&idx, ""));
}

test "[edge] - [fasta scanner]: keeps every empty sequence name" {
    const data = ">\nACGT\n>\nTTAA\n";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    var fai = std.Io.Writer.Allocating.init(allocator);
    defer fai.deinit();
    _ = try scanFaiData(allocator, data, &fai.writer);
    try std.testing.expectEqualStrings("\t4\t2\t4\t5\n\t4\t9\t4\t5\n", fai.written());

    const records = try scanRecords(allocator, data);
    try std.testing.expectEqual(@as(usize, 2), records.len);
    try std.testing.expectEqual(@as(u64, 4), records[1].seq_len);
}

test "[integration] - [fai loader]: resolves an empty sequence name" {
    const data = ">\nACGT\n";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const paths = try writeFastaAndFai(allocator, "empty-name-fai", data, "\t4\t2\t4\t5\n");
    const fasta_path = paths.fasta_path;
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};

    var idx = try support.loadIndex(std.testing.allocator, io, fasta_path, .on_access);
    defer idx.deinit();
    try std.testing.expectEqual(@as(usize, 1), idx.records.len());
    try std.testing.expectEqualStrings("", try nameAt(&idx, 0));
    try std.testing.expectEqual(@as(?usize, 0), idx.lookupName(""));
}

test "[edge] - [fai scanner]: accepts long names within the limit" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    var fasta: std.ArrayList(u8) = .empty;
    defer fasta.deinit(allocator);
    try fasta.append(allocator, '>');
    try fasta.appendNTimes(allocator, 'A', 10_000);
    try fasta.appendSlice(allocator, " description\nACGT\n");

    var output = std.Io.Writer.Allocating.init(allocator);
    defer output.deinit();
    const count = try scanFaiData(allocator, fasta.items, &output.writer);
    try std.testing.expectEqual(@as(u32, 1), count);
    const suffix = "\t4\t10014\t4\t5\n";
    try std.testing.expectEqual(@as(usize, 10_000 + suffix.len), output.written().len);
    try std.testing.expectEqualSlices(u8, fasta.items[1..10_001], output.written()[0..10_000]);
    try std.testing.expectEqualStrings(suffix, output.written()[10_000..]);
}

test "[failure] - [index loader]: every allocation failure releases a partial load" {
    try std.testing.checkAllAllocationFailures(
        std.testing.allocator,
        loadAndDeinitForAllocationCheck,
        .{ "tests/data/simple.fasta", LoadMode.lookup_full_map },
    );

    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var fasta = std.Io.Writer.Allocating.init(allocator);
    defer fasta.deinit();
    var fai = std.Io.Writer.Allocating.init(allocator);
    defer fai.deinit();
    var last_offset: usize = 0;
    for (0..64) |i| {
        try fasta.writer.print(">r{d}\n", .{i});
        last_offset = fasta.written().len;
        try fasta.writer.writeAll("ACGT\n");
        try fai.writer.print("r{d}\t4\t{d}\t4\t5\n", .{ i, last_offset });
    }
    const paths = try writeFastaAndFai(allocator, "fai-allocation-failures", fasta.written(), fai.written());
    defer std.Io.Dir.cwd().deleteFile(io, paths.fasta_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};

    try std.testing.checkAllAllocationFailures(
        std.testing.allocator,
        loadAndDeinitForAllocationCheck,
        .{ paths.fasta_path, LoadMode.stream },
    );
    var idx = try support.loadIndex(std.testing.allocator, io, paths.fasta_path, .lookup_full_map);
    defer idx.deinit();
    try expectStreamedRows(std.testing.allocator, paths.fasta_path, &idx);
    try std.testing.expectEqual(@as(usize, 64), idx.records.len());
    try std.testing.expectEqual(@as(u64, last_offset), (try recordAt(&idx, 63)).seq_offset);
    try std.testing.expectEqual(@as(u64, 4), (try recordAt(&idx, 63)).seq_len);
    try std.testing.expectEqual(@as(usize, 2), (try recordAt(&idx, 0)).name_len);
}

test "[failure] - [zfi loader]: a file cut short at any byte is truncated in every mode" {
    var file = try ZfiFile.create(std.testing.allocator, "zfi-cut", ">a\nACGT\nAC\n>odd\nAAA\nCCCC\nGG\n>c\nT\n");
    defer file.remove();
    const whole = file.bytes;
    defer file.bytes = whole;
    for (0..whole.len) |len| {
        file.bytes = whole[0..len];
        try file.save();
        var first: ?diagnostics.Diagnostic = null;
        for (load_modes) |mode| {
            var failure: diagnostics.Failure = undefined;
            try expectIndexLoadCode(std.testing.allocator, file.fasta_path, mode, .@"index.truncated", &failure);
            const primary = failure.primary().?;
            const facts = primary.details.@"index.truncated";
            try std.testing.expectEqual(@as(u64, len), facts.available_end);
            try std.testing.expect(facts.required_end > len and facts.required_end <= whole.len);
            try std.testing.expectEqual(diagnostics.SourceId.zfi, primary.at.source.?);
            if (first) |expected| try std.testing.expectEqualDeep(expected, primary.*) else first = primary.*;
        }
    }
}

test "[property] - [zfi loader]: a changed byte never changes an answer" {
    const allocator = std.testing.allocator;
    const names = [_][]const u8{ "a", "odd", "dup", "c", "absent", "" };
    var file = try ZfiFile.create(allocator, "zfi-changed", ">a one\nACGT\nAC\n>odd\nAAA\nCCCC\nCCCC\nGG\n>dup\nTTTT\n>c\nT\n>dup\nGGGGGG\n");
    defer file.remove();
    const Answer = struct { text: [64]u8 = undefined, len: ?usize = null };
    const Answers = struct {
        fn read(path: []const u8, mode: LoadMode) ![names.len]Answer {
            var answers: [names.len]Answer = @splat(.{});
            var index = support.loadIndex(allocator, io, path, mode) catch return answers;
            defer index.deinit();
            for (names, &answers) |name, *answer| {
                var failure: diagnostics.Failure = undefined;
                failure.reset(.get);
                var writer = std.Io.Writer.fixed(&answer.text);
                const ordinal = index.findName(name, &failure) catch continue orelse {
                    answer.len = 0;
                    continue;
                };
                main.getter.extractRegion(&index, name, &writer, &failure) catch continue;
                try writer.print("{d}", .{ordinal});
                answer.len = writer.end;
            }
            return answers;
        }
    };
    const truth = try Answers.read(file.fasta_path, .on_access);
    for (truth) |answer| try std.testing.expect(answer.len != null);
    try std.testing.expectEqualStrings(">dup\nTTTT\n2", truth[2].text[0..truth[2].len.?]);
    var refused: usize = 0;
    for (0..file.bytes.len) |at| for ([_]u8{ 0x01, 0x80, 0xFF }) |flip| {
        file.bytes[at] ^= flip;
        defer file.bytes[at] ^= flip;
        try file.save();
        for ([_]LoadMode{ .on_access, .{ .requested = &names } }) |mode| {
            for (try Answers.read(file.fasta_path, mode), truth) |answer, expected| {
                const len = answer.len orelse {
                    refused += 1;
                    continue;
                };
                try std.testing.expectEqualStrings(expected.text[0..expected.len.?], answer.text[0..len]);
            }
        }
    };
    try std.testing.expect(refused > 0);
}

test "[failure] - [zfi loader]: a header names what is wrong with the file" {
    const allocator = std.testing.allocator;
    var file = try ZfiFile.create(allocator, "zfi-header", ">a\nACGT\n");
    defer file.remove();
    const original = try allocator.dupe(u8, file.bytes);
    defer allocator.free(original);
    const Case = struct { offset: usize, value: u64, bytes: u8 = 8, sealed: bool = true, code: diagnostics.Code, details: ?diagnostics.Details = null };
    const mtime = try statMtimeNs(file.fasta_path);
    for ([_]Case{
        .{ .offset = 0, .bytes = 1, .value = 'X', .code = .@"index.invalid_magic" },
        .{ .offset = 3, .bytes = 1, .value = 2, .code = .@"index.unsupported_version", .details = .{ .@"index.unsupported_version" = .{ .found_version = 2, .supported_version = 3 } } },
        .{ .offset = 3, .bytes = 1, .value = 4, .code = .@"index.unsupported_version", .details = .{ .@"index.unsupported_version" = .{ .found_version = 4, .supported_version = 3 } } },
        .{ .offset = 4, .bytes = 4, .value = 0, .code = .@"index.no_records", .details = .{ .@"index.no_records" = .{ .format = .zfi } } },
        .{ .offset = 4, .bytes = 4, .value = std.math.maxInt(u32), .code = .@"index.truncated", .details = .{ .@"index.truncated" = .{ .section = .records, .required_end = 120 + 16 * @as(u128, std.math.maxInt(u32)), .available_end = 136 } } },
        .{ .offset = 8, .value = 999, .code = .@"index.source_size_mismatch", .details = .{ .@"index.source_size_mismatch" = .{ .stored_bytes = 999, .actual_bytes = 8 } } },
        .{ .offset = 16, .value = mtime + 1, .code = .@"index.source_mtime_mismatch", .details = .{ .@"index.source_mtime_mismatch" = .{ .stored_mtime_ns = mtime + 1, .actual_mtime_ns = mtime } } },
        .{ .offset = 8, .value = 999, .sealed = false, .code = .@"index.checksum_mismatch", .details = .{ .@"index.checksum_mismatch" = .{ .section = .header } } },
        .{ .offset = 24, .bytes = 4, .value = 65, .code = .@"index.checksum_mismatch", .details = .{ .@"index.checksum_mismatch" = .{ .section = .header } } },
        .{ .offset = 40, .value = 8, .code = .@"index.truncated", .details = .{ .@"index.truncated" = .{ .section = .records, .required_end = 136, .available_end = 128 } } },
        .{ .offset = 72, .value = 0, .code = .@"index.truncated", .details = .{ .@"index.truncated" = .{ .section = .name_table, .required_end = 152, .available_end = 136 } } },
        .{ .offset = 72, .value = std.math.maxInt(u64), .code = .@"index.truncated", .details = .{ .@"index.truncated" = .{ .section = .name_table, .required_end = std.math.maxInt(u64), .available_end = 208 } } },
        .{ .offset = 88, .value = 16, .code = .@"index.truncated", .details = .{ .@"index.truncated" = .{ .section = .letters, .required_end = 176, .available_end = 168 } } },
    }) |case| {
        @memcpy(file.bytes, original);
        switch (case.bytes) {
            1 => file.bytes[case.offset] = @intCast(case.value),
            4 => std.mem.writeInt(u32, file.bytes[case.offset..][0..4], @intCast(case.value), .little),
            else => std.mem.writeInt(u64, file.bytes[case.offset..][0..8], case.value, .little),
        }
        if (case.sealed and case.value != 65) file.sealFront();
        try file.save();
        var first: ?diagnostics.Diagnostic = null;
        for (load_modes) |mode| {
            var failure: diagnostics.Failure = undefined;
            try expectIndexLoadCode(allocator, file.fasta_path, mode, case.code, &failure);
            const primary = failure.primary().?;
            try std.testing.expectEqual(diagnostics.SourceId.zfi, primary.at.source.?);
            try std.testing.expect(primary.cause == null);
            if (case.details) |details| try std.testing.expectEqualDeep(details, primary.details);
            if (case.code == .@"index.invalid_magic") try std.testing.expectEqualStrings("XFI\x03", failure.preview(primary.details.@"index.invalid_magic".actual.?));
            if (first) |expected| try std.testing.expectEqualDeep(expected.at, primary.at) else first = primary.*;
        }
    }
}

test "[failure] - [zfi loader]: an intact entry that cannot fit the FASTA is refused where it is used" {
    const allocator = std.testing.allocator;
    const fasta = ">a\nACGT\n>odd\nAAA\nCCCC\nGG\n>c\nT\n";
    var file = try ZfiFile.create(allocator, "zfi-impossible", fasta);
    defer file.remove();
    const original = try allocator.dupe(u8, file.bytes);
    defer allocator.free(original);
    const ZfiRecord = main.index_format.ZfiRecord;
    const lines = ZfiRecord.Lines{ .gap = 3, .line_bases = 60, .crlf = false };
    const records = [_]struct { ZfiRecord.Facts, diagnostics.Code }{
        .{ .{ .header_offset = 0, .seq_len = 0, .shape = .{ .lines = lines } }, .@"index.zero_sequence_length" },
        .{ .{ .header_offset = fasta.len, .seq_len = 1, .shape = .{ .lines = lines } }, .@"index.sequence_offset_out_of_bounds" },
        .{ .{ .header_offset = 0, .seq_len = fasta.len, .shape = .{ .lines = lines } }, .@"index.sequence_span_out_of_bounds" },
        .{ .{ .header_offset = 0, .seq_len = ZfiRecord.MAX_SEQUENCE_LENGTH, .shape = .{ .lines = .{ .gap = 3, .line_bases = 1, .crlf = true } } }, .@"index.sequence_span_out_of_bounds" },
        .{ .{ .header_offset = 0, .seq_len = ZfiRecord.MAX_SEQUENCE_LENGTH, .shape = .{ .lines = .{ .gap = 3, .line_bases = ZfiRecord.MAX_SEQUENCE_LENGTH, .crlf = false } } }, .@"index.sequence_span_out_of_bounds" },
        .{ .{ .header_offset = 0, .seq_len = 4, .shape = .{ .side_table = 0 } }, .@"index.side_table_invalid" },
        .{ .{ .header_offset = 0, .seq_len = 9, .shape = .{ .side_table = 80 } }, .@"index.truncated" },
        .{ .{ .header_offset = 0, .seq_len = 9, .shape = .{ .side_table = ZfiRecord.MAX_SIDE_TABLE_OFFSET } }, .@"index.truncated" },
    };
    for (records) |entry| {
        const facts, const code = entry;
        @memcpy(file.bytes, original);
        file.section("RECS").?[0..16].* = std.mem.toBytes(ZfiRecord.encode(facts).?);
        _ = try expectRefused(&file, 0, code);
    }

    const side = @intFromPtr(file.section("SIDE").?.ptr) - @intFromPtr(file.bytes.ptr);
    const Run = struct { run: usize, field: usize, bytes: u8 = 8, value: u64, entry: u64 = 1 };
    for ([_]Run{
        .{ .run = 0, .field = 0, .value = 1 },
        .{ .run = 0, .field = 16, .bytes = 4, .value = 2 },
        .{ .run = 0, .field = 20, .bytes = 4, .value = 0 },
        .{ .run = 0, .field = 20, .bytes = 4, .value = 2 },
        .{ .run = 0, .field = 8, .value = 17 },
        .{ .run = 0, .field = 8, .value = std.math.maxInt(u64) },
        .{ .run = 1, .field = 0, .value = 0 },
        .{ .run = 1, .field = 0, .value = 9 },
        .{ .run = 2, .field = 0, .value = 3, .entry = 2 },
        .{ .run = 1, .field = 8, .value = 16 },
        .{ .run = 2, .field = 16, .bytes = 4, .value = 100, .entry = 3 },
        .{ .run = 2, .field = 8, .value = fasta.len, .entry = 3 },
    }) |case| {
        @memcpy(file.bytes, original);
        const field = file.bytes[side + 16 + case.run * 24 + case.field ..];
        if (case.bytes == 4) std.mem.writeInt(u32, field[0..4], @intCast(case.value), .little) else std.mem.writeInt(u64, field[0..8], case.value, .little);
        _ = try expectRefused(&file, 1, .@"index.checksum_mismatch");
        file.sealSideTable(0);
        const failure = try expectRefused(&file, 1, .@"index.side_table_invalid");
        try std.testing.expectEqual(case.entry, failure.primary().?.details.@"index.side_table_invalid".entry);
        try std.testing.expectEqual(@as(?u64, side), failure.primary().?.at.location.offset);
    }
    for ([_]struct { u64, diagnostics.Code }{ .{ 0, .@"index.side_table_invalid" }, .{ 4, .@"index.truncated" }, .{ std.math.maxInt(u64), .@"index.truncated" } }) |entry| {
        const count, const code = entry;
        @memcpy(file.bytes, original);
        std.mem.writeInt(u64, file.bytes[side + 8 ..][0..8], count, .little);
        if (count == 0) file.sealSideTable(0);
        const failure = try expectRefused(&file, 1, code);
        if (code == .@"index.truncated") try std.testing.expectEqual(diagnostics.Section.side_tables, failure.primary().?.details.@"index.truncated".section);
    }
}

test "[edge] - [zfi loader]: sections it does not know are skipped" {
    const allocator = std.testing.allocator;
    var file = try ZfiFile.create(allocator, "zfi-sections", ">a\nACGT\n>odd\nAAA\nCCCC\nGG\n>c\nT\n");
    defer file.remove();
    const plain = file.bytes;
    defer allocator.free(plain);
    const sections = [_]struct { *const [4]u8, []const u8 }{
        .{ "XTRA", "thirteen byte" },
        .{ "RECS", file.section("RECS").? },
        .{ "\x00\x00\x00\x00", "" },
        .{ "LETT", file.section("LETT").? },
        .{ "SIDE", file.section("SIDE").? },
        .{ "NAME", file.section("NAME").? },
        .{ "LAST", "end" },
    };
    var bytes: std.ArrayList(u8) = .empty;
    try bytes.appendSlice(allocator, plain[0..32]);
    std.mem.writeInt(u32, bytes.items[24..28], sections.len, .little);
    for (sections) |section| {
        const tag, const content = section;
        try bytes.appendSlice(allocator, tag);
        try bytes.appendNTimes(allocator, 0, 4);
        try bytes.appendSlice(allocator, &std.mem.toBytes(@as(u64, content.len)));
    }
    try bytes.appendNTimes(allocator, 0, 8);
    for (sections) |section| {
        try bytes.appendNTimes(allocator, 0, std.mem.alignForward(usize, bytes.items.len, 8) - bytes.items.len);
        try bytes.appendSlice(allocator, section[1]);
    }
    file.bytes = try bytes.toOwnedSlice(allocator);
    file.sealFront();
    try file.save();
    for ([_][]const u8{ "a", "odd", "c" }, [_][]const u8{ ">a\nACGT\n", ">odd\nAAACCCCGG\n", ">c\nT\n" }) |name, expected| {
        const got = try support.captureExtractRegion(allocator, file.fasta_path, name);
        defer allocator.free(got);
        try std.testing.expectEqualStrings(expected, got);
    }
    for (load_modes) |mode| {
        var index = try support.loadIndex(allocator, io, file.fasta_path, mode);
        defer index.deinit();
        var failure: diagnostics.Failure = undefined;
        failure.reset(.stats);
        var letters: main.fasta.Letters = undefined;
        try std.testing.expect(try index.readLetters(&letters, &failure));
        try std.testing.expectEqual(@as(u64, 14), letters.total());
    }
}

test "[failure] - [zfi loader]: a FASTA whose records moved is noticed, not read past" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const path = try writeFastaArtifact(allocator, "zfi-moved", ">gamma\nCCCC\n>alpha\nAAAA\n");
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{path});
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
    try support.writeZfi(allocator, path, ">alpha\nAAAA\n>gamma\nCCCC\n");
    for (load_modes[0..2]) |mode| {
        var index = try support.loadIndex(std.testing.allocator, io, path, mode);
        defer index.deinit();
        for ([_][]const u8{ "alpha", "gamma" }, 0..) |name, ordinal| {
            var failure: diagnostics.Failure = undefined;
            failure.reset(.get);
            try std.testing.expectError(error.InvalidIndex, index.findName(name, &failure));
            const primary = failure.primary().?;
            try std.testing.expectEqual(diagnostics.Code.@"pair.header_mismatch", primary.code());
            try std.testing.expectEqualDeep(diagnostics.Reference{ .source = .fasta, .location = .{ .offset = ordinal * 12 }, .record = ordinal + 1 }, primary.at);
        }
    }
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "get", path, "alpha" }, .@"pair.header_mismatch");
    try support.writeZfi(allocator, path, "\n>alpha\nAAAA\n>gamma\nCCC\n");
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "get", path, "alpha" }, .@"pair.header_mismatch");
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "stats", path }, .@"pair.header_mismatch");
}

test "[property] - [zfi loader]: modes select the first duplicate" {
    var file = try ZfiFile.create(std.testing.allocator, "duplicate-zfi", ">dup\nAAAA\n>dup\nCCCCCC\n");
    defer file.remove();
    for (load_modes) |mode| {
        var index = try support.loadIndex(std.testing.allocator, io, file.fasta_path, mode);
        defer index.deinit();
        try std.testing.expectEqual(@as(?usize, 0), try findName(&index, "dup"));
        try std.testing.expectEqualStrings("dup", try nameAt(&index, 1));
        try std.testing.expectEqual(@as(u64, 6), (try recordAt(&index, 1)).seq_len);
    }
}

test "[integration] - [index loader]: gives a present ZFI authority over FAI" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const fasta_data = ">seq1\nACGTACGT\n>seq2\nGGGG\n";
    const fasta_path = try writeFastaArtifact(allocator, "stale-zfi", fasta_data);
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta_path});
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{fasta_path});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};

    try support.writeZfi(allocator, fasta_path, fasta_data);

    const fai_file = try std.Io.Dir.cwd().createFile(io, fai_path, .{ .truncate = true });
    defer fai_file.close(io);
    var fai_buf: [65536]u8 = undefined;
    var fai_fw = fai_file.writer(io, &fai_buf);
    _ = try scanFaiData(allocator, fasta_data, &fai_fw.interface);
    try fai_fw.flush();

    {
        var idx = try support.loadIndex(std.testing.allocator, io, fasta_path, .on_access);
        defer idx.deinit();
        try std.testing.expectEqual(main.index_format.LoadedIndex.IndexSource.zfi, idx.source);
    }

    try shiftModifiedTime(fasta_path, -3600);
    try expectLoadFailure(std.testing.allocator, fasta_path, .on_access, .@"index.source_mtime_mismatch");
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "get", fasta_path, "seq1" }, .@"index.source_mtime_mismatch");

    try std.Io.Dir.cwd().deleteFile(io, zfi_path);
    try support.expectCliSuccess(allocator, &.{ ZFASTA_BIN, "get", fasta_path, "seq2" }, ">seq2\nGGGG\n");
}

test "[regression] - [index loader]: a FASTA dated ahead of the clock loads through ZFI and not through FAI" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const fasta_path = try writeFastaArtifact(allocator, "future-fasta", ">seq1\nACGTACGT\n");
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta_path});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{fasta_path});
    defer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};
    try shiftModifiedTime(fasta_path, 10 * 365 * 24 * 3600);
    try support.writeZfi(allocator, fasta_path, ">seq1\nACGTACGT\n");
    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = fai_path, .data = "seq1\t8\t6\t8\t9\n" });

    for ([_]LoadMode{ .lookup_full_map, .stream, .on_access }) |mode| {
        var index = try support.loadIndex(std.testing.allocator, io, fasta_path, mode);
        index.deinit();
    }
    try support.expectCliSuccess(allocator, &.{ ZFASTA_BIN, "get", fasta_path, "seq1:3-6" }, ">seq1:3-6\nGTAC\n");

    try std.Io.Dir.cwd().deleteFile(io, zfi_path);
    try expectLoadFailure(std.testing.allocator, fasta_path, .on_access, .@"index.source_mtime_in_future");
    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    const refused = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ ZFASTA_BIN, "get", fasta_path, "seq1" } });
    const start = try std.fmt.allocPrint(allocator, "error [index.source_mtime_in_future] get: {s}: FASTA is dated in the future, so every new FAI counts as older than it. source_mtime_ns=", .{try support.textLabel(allocator, fasta_path)});
    try std.testing.expect(std.mem.startsWith(u8, refused.stderr, start));
    try std.testing.expect(std.mem.endsWith(u8, refused.stderr, try std.fmt.allocPrint(allocator, "\nhint: Use a .zfi, which works with any date: z-fasta index {s}\n", .{fasta_path})));

    try shiftModifiedTime(fasta_path, -10 * 365 * 24 * 3600);
    try shiftModifiedTime(fai_path, -3600);
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "get", fasta_path, "seq1" }, .@"index.older_than_source");
}

test "[failure] - [index loader]: rejects an invalid present ZFI despite valid FAI" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const fasta_path = try writeFastaArtifact(allocator, "invalid-zfi-authority", ">seq\nACGT\n");
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta_path});
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{fasta_path});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};

    {
        const fai_file = try std.Io.Dir.cwd().createFile(io, fai_path, .{});
        defer fai_file.close(io);
        try std.Io.File.writeStreamingAll(fai_file, io, "seq\t4\t5\t4\t5\n");
    }

    const invalid_indexes = [_]struct { []const u8, diagnostics.Code }{
        .{ "", .@"index.truncated" },
        .{ "ZFI", .@"index.truncated" },
        .{ "ZFI\x02 incompatible", .@"index.unsupported_version" },
        .{ "not a zfi index", .@"index.invalid_magic" },
    };
    for (invalid_indexes) |entry| {
        const bytes, const code = entry;
        {
            const zfi_file = try std.Io.Dir.cwd().createFile(io, zfi_path, .{ .truncate = true });
            defer zfi_file.close(io);
            try std.Io.File.writeStreamingAll(zfi_file, io, bytes);
        }
        try expectLoadFailure(std.testing.allocator, fasta_path, .on_access, code);
    }
}

test "[failure] - [index loader]: reports an inaccessible selected sidecar" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const fasta_path = try writeFastaArtifact(allocator, "inaccessible-sidecar", ">seq\nACGT\n");
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta_path});
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{fasta_path});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};

    {
        const zfi_file = try std.Io.Dir.cwd().createFile(io, zfi_path, .{});
        defer zfi_file.close(io);
        try std.Io.File.writeStreamingAll(zfi_file, io, "not a zfi index");
    }
    {
        const fai_file = try std.Io.Dir.cwd().createFile(io, fai_path, .{});
        defer fai_file.close(io);
        try std.Io.File.writeStreamingAll(fai_file, io, "seq\t4\t5\t4\t5\n");
    }

    const no_permissions: std.Io.File.Permissions = @enumFromInt(0);
    {
        const zfi_file = try std.Io.Dir.cwd().openFile(io, zfi_path, .{});
        defer zfi_file.close(io);
        const permissions = (try zfi_file.stat(io)).permissions;
        try zfi_file.setPermissions(io, no_permissions);
        defer zfi_file.setPermissions(io, permissions) catch {};
        try expectLoadFailure(std.testing.allocator, fasta_path, .on_access, .@"io.access_denied");
        try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "get", fasta_path, "seq" }, .@"io.access_denied");
    }

    try std.Io.Dir.cwd().deleteFile(io, zfi_path);
    {
        const fai_file = try std.Io.Dir.cwd().openFile(io, fai_path, .{});
        defer fai_file.close(io);
        const permissions = (try fai_file.stat(io)).permissions;
        try fai_file.setPermissions(io, no_permissions);
        defer fai_file.setPermissions(io, permissions) catch {};
        try expectLoadFailure(std.testing.allocator, fasta_path, .on_access, .@"io.access_denied");
    }
}

test "[property] - [fai loader]: modes select the first duplicate" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const fasta_data = ">dup\nAAAA\n>dup\nCCCCCC\n";
    const paths = try writeFastaAndFai(allocator, "duplicate-fai", fasta_data, "dup\t4\t5\t4\t5\ndup\t6\t15\t6\t7\n");
    const fasta_path = paths.fasta_path;
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};

    var full_map_idx = try support.loadIndex(std.testing.allocator, io, fasta_path, .on_access);
    defer full_map_idx.deinit();
    const requested = [_][]const u8{"dup"};
    var positional_idx = try support.loadIndex(std.testing.allocator, io, fasta_path, .{ .requested = &requested });
    defer positional_idx.deinit();

    try std.testing.expectEqual(main.index_format.LoadedIndex.IndexSource.fai, positional_idx.source);
    try std.testing.expectEqual(@as(usize, 1), positional_idx.records.len());
    try std.testing.expectEqualStrings("dup", try nameAt(&positional_idx, 0));
    try std.testing.expectEqual(full_map_idx.lookupName("dup"), positional_idx.lookupName("dup"));
    try std.testing.expectEqual(@as(?usize, 0), positional_idx.lookupName("dup"));
}

test "[integration] - [fai loader]: requested names retain first matches and check only the lines they keep" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const fasta_path = try writeFastaArtifact(
        allocator,
        "positional-fai",
        ">wanted\nAAAA\n>wanted\nCCCCCC\n>colon:name\nGGGG\n>\nTT\n>other\nAC\n",
    );
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{fasta_path});
    defer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};

    {
        const fai_file = try std.Io.Dir.cwd().createFile(io, fai_path, .{ .truncate = true });
        defer fai_file.close(io);
        try std.Io.File.writeStreamingAll(
            fai_file,
            io,
            "wanted\t4\t8\t4\t5\nwanted\t6\t21\t6\t7\ncolon:name\t4\t40\t4\t5\n\t2\t47\t2\t3\nother\t2\t57\t2\t3\n",
        );
    }

    const requested = [_][]const u8{ "wanted", "missing", "colon:name", "" };
    {
        var idx = try support.loadIndex(
            std.testing.allocator,
            io,
            fasta_path,
            .{ .requested = requested[0..] },
        );
        defer idx.deinit();

        try std.testing.expectEqual(main.index_format.LoadedIndex.IndexSource.fai, idx.source);
        try std.testing.expectEqual(requested.len, idx.records.len());
        for (requested, [_]?usize{ 0, null, 2, 3 }) |name, ordinal| try std.testing.expectEqual(ordinal, idx.lookupName(name));
        try std.testing.expectEqual(@as(?usize, null), idx.lookupName("other"));
        try std.testing.expectEqual(@as(u64, 4), (try recordAt(&idx, 0)).seq_len);
        try std.testing.expectEqualStrings("wanted", try nameAt(&idx, 0));
    }

    {
        const fai_file = try std.Io.Dir.cwd().createFile(io, fai_path, .{ .truncate = true });
        defer fai_file.close(io);
        try std.Io.File.writeStreamingAll(
            fai_file,
            io,
            "wanted\t4\t8\t4\t5\nwanted\t6\t21\t6\t7\ncolon:name\t4\t40\t4\t5\n\t2\t47\t2\t3\nother\t2\t57\t2\t1\n",
        );
    }
    {
        var idx = try support.loadIndex(std.testing.allocator, io, fasta_path, .{ .requested = requested[0..] });
        defer idx.deinit();
        try std.testing.expectEqual(@as(?usize, 3), idx.lookupName(""));
    }

    {
        const fai_file = try std.Io.Dir.cwd().createFile(io, fai_path, .{ .truncate = true });
        defer fai_file.close(io);
        try std.Io.File.writeStreamingAll(
            fai_file,
            io,
            "wanted\t4\t8\t4\t5\nwanted\t6\t21\t6\t7\ncolon:name\t4\t40\t4\t1\n\t2\t47\t2\t3\nother\t2\t57\t2\t3\n",
        );
    }
    try expectLoadFailure(std.testing.allocator, fasta_path, .{ .requested = requested[0..] }, .@"index.invalid_line_geometry");
}

test "[failure] - [fai loader]: any-name lookups check only the lines they use" {
    const allocator = std.testing.allocator;
    const paths = try writeFastaAndFai(allocator, "fai-lazy", ">a\nACGT\n>b\nGG\n>a\nT\n", "a\t4\t3\t4\t5\n\nb\t2\t11\t2\t1\na\t1\t16\t1\t2");
    defer allocator.free(paths.fasta_path);
    defer allocator.free(paths.fai_path);
    defer std.Io.Dir.cwd().deleteFile(io, paths.fasta_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};
    var idx = try support.loadIndex(allocator, io, paths.fasta_path, .lookup_full_map);
    defer idx.deinit();
    try std.testing.expectEqual(@as(usize, 3), idx.records.len());
    try std.testing.expectEqual(@as(?usize, 0), idx.lookupName("a"));
    try std.testing.expectEqual(@as(?usize, 1), idx.lookupName("b"));
    try std.testing.expectEqualStrings("a", try nameAt(&idx, 2));
    try std.testing.expectEqual(@as(u64, 4), (try recordAt(&idx, 0)).seq_len);
    try std.testing.expectEqual(@as(u64, 1), (try recordAt(&idx, 2)).seq_len);
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    try std.testing.expectError(error.InvalidIndex, idx.checkedRecord(1, &failure));
    const primary = failure.primary().?;
    try std.testing.expectEqual(@as(u64, 3), primary.at.location.line.?);
    try std.testing.expectEqual(@as(u64, 2), primary.at.record.?);
}

test "[unit] - [fai loader]: full lookup borrows mapped names" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const paths = try writeFastaAndFai(allocator, "borrowed-fai-name", ">seq\nACGT\n", "seq\t4\t5\t4\t5\n");
    const fasta_path = paths.fasta_path;
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};

    var idx = try support.loadIndex(std.testing.allocator, io, fasta_path, .on_access);
    defer idx.deinit();
    try std.testing.expectEqual(null, idx.requested);
    try std.testing.expectEqual(idx.fai_map.?.memory.ptr, (try nameAt(&idx, 0)).ptr);
}

test "[integration] - [fai loader]: a requested-names load keeps the FASTA descriptor" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const paths = try writeFastaAndFai(allocator, "fai-source-descriptor", ">seq\nACGT\n", "seq\t4\t5\t4\t5\n");
    const fasta_path = paths.fasta_path;
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};

    const requested = [_][]const u8{"seq"};
    var idx = try support.loadIndex(std.testing.allocator, io, fasta_path, .{ .requested = &requested });
    defer idx.deinit();

    var first_byte: [1]u8 = undefined;
    try std.testing.expectEqual(
        @as(usize, 1),
        try std.Io.File.readPositionalAll(idx.fasta_file, io, &first_byte, 0),
    );
    try std.testing.expectEqual(@as(u8, '>'), first_byte[0]);
}

test "[integration] - [index loader]: keeps FASTA readable without mapping it" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const paths = try writeFastaAndFai(allocator, "fai-get-source", ">seq\nACGT\n", "seq\t4\t5\t4\t5\n");
    const fasta_path = paths.fasta_path;
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};

    var fai_idx = try support.loadIndex(std.testing.allocator, io, fasta_path, .on_access);
    defer fai_idx.deinit();

    try std.testing.expectEqual(main.index_format.LoadedIndex.IndexSource.fai, fai_idx.source);

    var zfi_idx = try support.loadIndex(std.testing.allocator, io, "tests/data/simple.fasta", .on_access);
    defer zfi_idx.deinit();
    try std.testing.expectEqual(main.index_format.LoadedIndex.IndexSource.zfi, zfi_idx.source);
    try std.testing.expectEqualStrings("seq1", try nameAt(&zfi_idx, 0));

    for ([_]std.Io.File{ zfi_idx.fasta_file, fai_idx.fasta_file }) |file| {
        var first_byte: [1]u8 = undefined;
        try std.testing.expectEqual(@as(usize, 1), try std.Io.File.readPositionalAll(file, io, &first_byte, 0));
        try std.testing.expectEqual(@as(u8, '>'), first_byte[0]);
    }
}

test "[failure] - [fai loader]: rejects malformed numeric fields and impossible geometry" {
    const Case = struct {
        stem: []const u8,
        fai: []const u8,
        code: diagnostics.Code,
    };
    const cases = [_]Case{
        .{ .stem = "bad-fai-zero-length", .fai = "seq1\t0\t6\t4\t5\n", .code = .@"index.zero_sequence_length" },
        .{ .stem = "bad-fai-zero-bases", .fai = "seq1\t4\t6\t0\t5\n", .code = .@"index.invalid_line_geometry" },
        .{ .stem = "bad-fai-zero-bytes", .fai = "seq1\t4\t6\t4\t0\n", .code = .@"index.invalid_line_geometry" },
        .{ .stem = "bad-fai-line-bytes", .fai = "seq1\t4\t6\t5\t4\n", .code = .@"index.invalid_line_geometry" },
        .{ .stem = "bad-fai-offset", .fai = "seq1\t4\t11\t4\t5\n", .code = .@"index.sequence_offset_out_of_bounds" },
        .{ .stem = "bad-fai-span", .fai = "seq1\t100\t6\t4\t5\n", .code = .@"index.sequence_span_out_of_bounds" },
        .{ .stem = "bad-fai-max-length", .fai = "seq1\t18446744073709551615\t6\t4\t5\n", .code = .@"index.sequence_span_out_of_bounds" },
        .{ .stem = "bad-fai-u64-overflow", .fai = "seq1\t99999999999999999999\t6\t4\t5\n", .code = .@"index.fai.integer_out_of_range" },
        .{ .stem = "bad-fai-u32-overflow", .fai = "seq1\t4\t6\t4294967296\t5\n", .code = .@"index.fai.integer_out_of_range" },
    };
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    for (cases) |case| {
        const paths = try writeFastaAndFai(allocator, case.stem, ">seq1\nACGT\n", case.fai);
        defer std.Io.Dir.cwd().deleteFile(io, paths.fasta_path) catch {};
        defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};
        try expectLoadFailure(std.testing.allocator, paths.fasta_path, .stream, case.code);
    }
}

test "[property] - [fai loader]: rejects malformed fields in every mode" {
    const Case = struct {
        stem: []const u8,
        fai: []const u8,
        code: diagnostics.Code,
    };
    const cases = [_]Case{
        .{ .stem = "empty-fai", .fai = "", .code = .@"index.no_records" },
        .{ .stem = "blank-fai", .fai = "\n\n", .code = .@"index.no_records" },
        .{ .stem = "missing-fields", .fai = "seq1\t4\t6\t4\n", .code = .@"index.fai.field_missing" },
        .{ .stem = "empty-field", .fai = "seq1\t\t6\t4\t5\n", .code = .@"index.fai.field_missing" },
        .{ .stem = "non-decimal-field", .fai = "seq1\t4x\t6\t4\t5\n", .code = .@"index.fai.invalid_integer" },
        .{ .stem = "signed-field", .fai = "seq1\t-4\t6\t4\t5\n", .code = .@"index.fai.invalid_integer" },
    };
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    for (cases) |case| {
        const paths = try writeFastaAndFai(allocator, case.stem, ">seq1\nACGT\n", case.fai);
        defer std.Io.Dir.cwd().deleteFile(io, paths.fasta_path) catch {};
        defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};
        for ([_]LoadMode{ .{ .requested = &.{"seq1"} }, .stream }) |mode| {
            try expectLoadFailure(std.testing.allocator, paths.fasta_path, mode, case.code);
        }
    }
}

test "[failure] - [fai loader]: a requested-names load rejects impossible geometry" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const paths = try writeFastaAndFai(allocator, "bad-fai-positional", ">seq1\nACGT\n", "seq1\t4\t6\t0\t5\n");
    const fasta_path = paths.fasta_path;
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};

    try expectLoadFailure(std.testing.allocator, fasta_path, .{ .requested = &.{"seq1"} }, .@"index.invalid_line_geometry");
}

test "[failure] - [fai loader]: a streamed row rejects impossible geometry" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const paths = try writeFastaAndFai(allocator, "bad-fai-stats-scan", ">seq1\nACGT\n", "seq1\t4\t6\t4\t3\n");
    const fasta_path = paths.fasta_path;
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};

    try expectLoadFailure(std.testing.allocator, fasta_path, .stream, .@"index.invalid_line_geometry");
}

test "[failure] - [fai loader]: rejects names above the u16 limit" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    var fai_buf: std.ArrayList(u8) = .empty;
    defer fai_buf.deinit(allocator);
    try fai_buf.appendNTimes(allocator, 'N', 65_600);
    try fai_buf.appendSlice(allocator, "\t4\t6\t4\t5\n");
    const paths = try writeFastaAndFai(allocator, "bad-fai-long-name", ">seq1\nACGT\n", fai_buf.items);
    const fasta_path = paths.fasta_path;
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};

    for ([_]LoadMode{ .{ .requested = &.{"seq1"} }, .stream }) |mode| {
        try expectLoadFailure(std.testing.allocator, fasta_path, mode, .@"index.identifier_too_long");
    }
}

test "[edge] - [fai loader]: streamed modes accept the maximum sequence name" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const fasta_path = try uniqueArtifactPath(allocator, "fai-max-name", "fa");
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{fasta_path});
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};

    const name = try allocator.alloc(u8, std.math.maxInt(u16));
    @memset(name, 'n');

    {
        const fasta_file = try std.Io.Dir.cwd().createFile(io, fasta_path, .{});
        defer fasta_file.close(io);
        try std.Io.File.writeStreamingAll(fasta_file, io, ">");
        try std.Io.File.writeStreamingAll(fasta_file, io, name);
        try std.Io.File.writeStreamingAll(fasta_file, io, "\nA\n");
    }
    {
        const fai_file = try std.Io.Dir.cwd().createFile(io, fai_path, .{ .truncate = true });
        defer fai_file.close(io);
        try std.Io.File.writeStreamingAll(fai_file, io, name);
        try std.Io.File.writeStreamingAll(fai_file, io, "\t1\t65537\t1\t2\n");
    }

    {
        var idx = try support.loadIndex(
            std.testing.allocator,
            io,
            fasta_path,
            .{ .requested = &.{name} },
        );
        defer idx.deinit();

        try std.testing.expectEqual(@as(usize, 1), idx.records.len());
        try std.testing.expectEqualStrings(name, try nameAt(&idx, 0));
    }
    {
        var idx = try support.loadIndex(std.testing.allocator, io, fasta_path, .lookup_full_map);
        defer idx.deinit();
        try expectStreamedRows(std.testing.allocator, fasta_path, &idx);

        try std.testing.expectEqual(@as(usize, 1), idx.records.len());
        try std.testing.expectEqual(name.len, (try recordAt(&idx, 0)).name_len);
    }
}

test "[property] - [fai loader]: modes agree when FASTA or index omits the terminal newline" {
    const Case = struct {
        stem: []const u8,
        fasta: []const u8,
        fai: []const u8,
    };
    const cases = [_]Case{
        .{
            .stem = "fai-no-term-nl",
            .fasta = ">s1\nACGT\n>s2\nGGGGGG\n>s3\nCCCCC\n",
            .fai = "s1\t4\t4\t4\t5\ns2\t6\t13\t6\t7\ns3\t5\t24\t5\t6",
        },
        .{
            .stem = "fasta-no-term-nl",
            .fasta = ">seq1\nACGT",
            .fai = "seq1\t4\t6\t4\t5\n",
        },
        .{
            .stem = "both-no-term-nl",
            .fasta = ">seq1\nAAAA\nBBBB",
            .fai = "seq1\t8\t6\t4\t5",
        },
    };
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    for (cases) |case| {
        const paths = try writeFastaAndFai(allocator, case.stem, case.fasta, case.fai);
        defer std.Io.Dir.cwd().deleteFile(io, paths.fasta_path) catch {};
        defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};
        try expectFaiLoaderModesAgree(allocator, paths.fasta_path);
    }
}

test "[edge] - [zfi loader]: accepts FASTA without a terminal newline" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const fasta_data = ">seq1\nACGT";
    const fasta_path = try writeFastaArtifact(allocator, "zfi-fasta-no-term-nl", fasta_data);
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta_path});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};

    try support.writeZfi(allocator, fasta_path, fasta_data);

    var idx = try support.loadIndex(std.testing.allocator, io, fasta_path, .on_access);
    defer idx.deinit();
    try std.testing.expectEqual(main.index_format.LoadedIndex.IndexSource.zfi, idx.source);
    try std.testing.expectEqual(@as(u64, 4), (try recordAt(&idx, 0)).seq_len);
}

test "[failure] - [fai scanner]: rejects non-uniform sequence layout without output" {
    const data =
        \\>mixed
        \\AAAA
        \\BBBBBB
        \\CC
        \\
    ;
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    var out = std.Io.Writer.Allocating.init(allocator);
    defer out.deinit();
    try std.testing.expectError(
        error.InvalidIndex,
        scanFaiData(allocator, data, &out.writer),
    );
    try std.testing.expectEqual(@as(usize, 0), out.written().len);
}

test "[integration] - [fai output]: uses a separate spool and cleans it after success" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const source_dir_path = try uniqueArtifactDirPath(allocator, "fai-read-only-source");
    defer std.Io.Dir.cwd().deleteTree(io, source_dir_path) catch {};
    const spool_dir_path = try uniqueArtifactDirPath(allocator, "fai-spool-success");
    defer std.Io.Dir.cwd().deleteTree(io, spool_dir_path) catch {};
    const fasta_path = try std.fmt.allocPrint(allocator, "{s}/records.fa", .{source_dir_path});

    var expected = std.Io.Writer.Allocating.init(allocator);
    defer expected.deinit();
    {
        const fasta_file = try std.Io.Dir.cwd().createFile(io, fasta_path, .{});
        defer fasta_file.close(io);
        var file_buf: [4096]u8 = undefined;
        var fasta_writer = fasta_file.writer(io, &file_buf);
        for (0..2048) |record_index| {
            const offset = fasta_writer.logicalPos();
            try fasta_writer.interface.print(">r{d}\nA\n", .{record_index});
            try expected.writer.print("r{d}\t1\t{d}\t1\t2\n", .{
                record_index,
                offset + 3 + std.fmt.count("{d}", .{record_index}),
            });
        }
        try fasta_writer.interface.flush();
    }

    var source_dir = try std.Io.Dir.cwd().openDir(io, source_dir_path, .{ .iterate = true });
    defer source_dir.close(io);
    const source_permissions = (try source_dir.stat(io)).permissions;
    try source_dir.setPermissions(io, source_permissions.setReadOnly(true));
    defer source_dir.setPermissions(io, source_permissions) catch {};

    var env = try std.testing.environ.createMap(allocator);
    defer env.deinit();
    try env.put("TMPDIR", spool_dir_path);
    const missing_fallback = try std.fmt.allocPrint(allocator, "{s}/missing", .{spool_dir_path});
    try env.put("TEMP", missing_fallback);
    try env.put("TMP", missing_fallback);

    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    const result = try std.process.run(allocator, threaded.io(), .{
        .argv = &.{ ZFASTA_BIN, "index", "--emit-fai", fasta_path },
        .environ_map = &env,
        .stdout_limit = .limited(1024 * 1024),
        .stderr_limit = .limited(64 * 1024),
    });
    defer allocator.free(result.stdout);
    defer allocator.free(result.stderr);

    switch (result.term) {
        .exited => |code| if (code != 0) {
            std.debug.print("emit-fai subprocess exited {d}: {s}\n", .{ code, result.stderr });
            return error.ChildProcessFailed;
        },
        else => return error.ChildProcessFailed,
    }
    try std.testing.expectEqualSlices(u8, expected.written(), result.stdout);
    try std.testing.expect(result.stdout.len > (try std.Io.Dir.cwd().statFile(io, fasta_path, .{})).size);
    try std.testing.expectEqual(@as(usize, 0), result.stderr.len);
    try expectDirectoryEmpty(spool_dir_path);

    var sibling_buf: [4096]u8 = undefined;
    const sibling = try std.fmt.bufPrint(&sibling_buf, "{s}.fai.stdout.tmp", .{fasta_path});
    try std.testing.expectError(error.FileNotFound, std.Io.Dir.cwd().access(io, sibling, .{}));
}

test "[failure] - [fai output]: leaves output and spool empty" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const fasta_path = try writeFastaArtifact(
        allocator,
        "fai-nonuniform-spool",
        ">mixed\nAAAA\nBBBBBB\nCC\n",
    );
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    const spool_dir_path = try uniqueArtifactDirPath(allocator, "fai-spool-failure");
    defer std.Io.Dir.cwd().deleteTree(io, spool_dir_path) catch {};
    var env = try std.testing.environ.createMap(allocator);
    defer env.deinit();
    try env.put("TMPDIR", "zig-cache/test-artifacts/definitely-missing-spool");
    try env.put("TEMP", spool_dir_path);
    try env.put("TMP", "");

    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    const result = try std.process.run(allocator, threaded.io(), .{
        .argv = &.{ ZFASTA_BIN, "index", "--error-format=json", "--emit-fai", fasta_path },
        .environ_map = &env,
        .stdout_limit = .limited(64 * 1024),
        .stderr_limit = .limited(64 * 1024),
    });
    defer allocator.free(result.stdout);
    defer allocator.free(result.stderr);

    switch (result.term) {
        .exited => |code| try std.testing.expectEqual(@as(u8, 1), code),
        else => return error.ChildProcessFailed,
    }
    try std.testing.expectEqual(@as(usize, 0), result.stdout.len);
    try support.expectDiagnostic(allocator, result.stderr, .@"index.nonuniform_fai");
    try expectDirectoryEmpty(spool_dir_path);
}

test "[failure] - [zfi loader]: rejects a source size change" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const fasta_data = ">seq1\nACGT\n";
    const fasta_path = try writeFastaArtifact(allocator, "stale-size", fasta_data);
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta_path});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};

    try support.writeZfi(allocator, fasta_path, fasta_data);

    {
        const fasta_file = try std.Io.Dir.cwd().createFile(io, fasta_path, .{ .truncate = true });
        defer fasta_file.close(io);
        try std.Io.File.writeStreamingAll(fasta_file, io, ">seq1\nACGTT\n");
    }

    try expectLoadFailure(std.testing.allocator, fasta_path, .on_access, .@"index.source_size_mismatch");
}

test "[failure] - [zfi loader]: rejects a same-size source replacement" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const fasta_a = ">seq1\nACGT\n";
    const fasta_b = ">seq1\nTTTT\n";
    const fasta_path = try writeFastaArtifact(allocator, "stale-same-size", fasta_a);
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta_path});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};

    try std.testing.expectEqual(fasta_a.len, fasta_b.len);
    const mtime_a = try statMtimeNs(fasta_path);
    try support.writeZfi(allocator, fasta_path, fasta_a);

    {
        const fasta_file = try std.Io.Dir.cwd().createFile(io, fasta_path, .{ .truncate = true });
        defer fasta_file.close(io);
        try std.Io.File.writeStreamingAll(fasta_file, io, fasta_b);
        const bumped = std.Io.Timestamp.fromNanoseconds(@as(i96, @intCast(mtime_a + std.time.ns_per_s)));
        try fasta_file.setTimestamps(io, .{
            .modify_timestamp = .{ .new = bumped },
        });
    }

    try expectLoadFailure(std.testing.allocator, fasta_path, .on_access, .@"index.source_mtime_mismatch");
}

test "[edge] - [zfi scanner]: keeps a trailing-blank record uniform" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const records = try scanRecords(allocator, ">seq\nACGT\n\n");
    try std.testing.expectEqual(@as(usize, 1), records.len);
    try std.testing.expect(records[0].uses_uniform_formula);
    try std.testing.expectEqual(@as(usize, 0), records[0].side_table.len);
}

test "[edge] - [fasta scanner]: ignores a trailing blank before the next header" {
    const data = ">a\nAAAA\n\n>b\nCCCC\n";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const records = try scanRecords(allocator, data);

    try std.testing.expectEqual(@as(usize, 2), records.len);
    try std.testing.expect(records[0].uses_uniform_formula);
    try std.testing.expect(records[1].uses_uniform_formula);
    try std.testing.expectEqualStrings("b", records[1].name);

    var fai = std.Io.Writer.Allocating.init(allocator);
    defer fai.deinit();
    const count = try scanFaiData(allocator, data, &fai.writer);
    try std.testing.expectEqual(@as(u32, 2), count);
    try std.testing.expectEqualStrings("a\t4\t3\t4\t5\nb\t4\t12\t4\t5\n", fai.written());
}

test "[edge] - [zfi scanner]: marks an interior blank non-uniform" {
    const data = ">seq\nAAAA\n\nCCCC\n";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const records = try scanRecords(allocator, data);
    try std.testing.expect(!records[0].uses_uniform_formula);
    try std.testing.expectEqualSlices(main.index_format.LineRun, &.{
        .{ .base_start = 0, .byte_offset = 5, .line_bytes = 5, .line_bases = 4 },
        .{ .base_start = 4, .byte_offset = 11, .line_bytes = 5, .line_bases = 4 },
    }, records[0].side_table);
}

test "[edge] - [fasta scanner]: rejects an interior blank after a uniform stride prefix" {
    const data = ">seq\nAAAA\nAAAA\nAAAA\n\nAAAA\n";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const records = try scanRecords(allocator, data);

    try std.testing.expectEqual(@as(usize, 1), records.len);
    try std.testing.expect(!records[0].uses_uniform_formula);
    try std.testing.expectEqualSlices(main.index_format.LineRun, &.{
        .{ .base_start = 0, .byte_offset = 5, .line_bytes = 5, .line_bases = 4 },
        .{ .base_start = 12, .byte_offset = 21, .line_bytes = 5, .line_bases = 4 },
    }, records[0].side_table);

    var fai = std.Io.Writer.Allocating.init(allocator);
    defer fai.deinit();
    try std.testing.expectError(
        error.InvalidIndex,
        scanFaiData(allocator, data, &fai.writer),
    );
}

test "[edge] - [zfi scanner]: keeps many full lines and a short final line uniform" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    var fasta: std.ArrayList(u8) = .empty;
    defer fasta.deinit(allocator);
    try fasta.appendSlice(allocator, ">chrom\n");
    var line: [61]u8 = undefined;
    @memset(line[0..60], 'A');
    line[60] = '\n';
    var i: usize = 0;
    while (i < 4000) : (i += 1) {
        try fasta.appendSlice(allocator, line[0..]);
    }
    try fasta.appendSlice(allocator, "ACGT\n");

    const records = try scanRecords(allocator, fasta.items);
    try std.testing.expectEqual(@as(usize, 1), records.len);
    try std.testing.expect(records[0].uses_uniform_formula);
    try std.testing.expectEqual(@as(usize, 0), records[0].side_table.len);
    try std.testing.expectEqual(@as(u64, 4000 * 60 + 4), records[0].seq_len);
}

test "[edge] - [zfi scanner]: equal adjoining lines share one side-table entry" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const Run = main.index_format.LineRun;
    for ([_]struct { []const u8, []const Run }{
        .{ ">seq\nAAAA\nAAAA\nAA\nAAAA\n", &.{
            .{ .base_start = 0, .byte_offset = 5, .line_bytes = 5, .line_bases = 4 },
            .{ .base_start = 8, .byte_offset = 15, .line_bytes = 3, .line_bases = 2 },
            .{ .base_start = 10, .byte_offset = 18, .line_bytes = 5, .line_bases = 4 },
        } },
        .{ ">seq\nAAAA\nAAAA\r\nAAAA\r\nAAAA\r\nAAAA\nAAAA\nAA", &.{
            .{ .base_start = 0, .byte_offset = 5, .line_bytes = 5, .line_bases = 4 },
            .{ .base_start = 4, .byte_offset = 10, .line_bytes = 6, .line_bases = 4 },
            .{ .base_start = 16, .byte_offset = 28, .line_bytes = 5, .line_bases = 4 },
            .{ .base_start = 24, .byte_offset = 38, .line_bytes = 2, .line_bases = 2 },
        } },
    }) |case| {
        const data, const want = case;
        const records = try scanRecords(arena.allocator(), data);
        try std.testing.expect(!records[0].uses_uniform_formula);
        try std.testing.expectEqualSlices(Run, want, records[0].side_table);
    }
}

test "[edge] - [zfi scanner]: marks a long final line non-uniform" {
    const data = ">seq\nAAAA\nAAAA\nAAAAAA\n";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const records = try scanRecords(allocator, data);
    try std.testing.expect(!records[0].uses_uniform_formula);
    try std.testing.expectEqual(@as(usize, 2), records[0].side_table.len);
}

test "[edge] - [zfi scanner]: keeps a short final line without newline uniform" {
    const data = ">seq\nAAAA\nAAAA\nAC";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const records = try scanRecords(allocator, data);
    try std.testing.expect(records[0].uses_uniform_formula);
    try std.testing.expectEqual(@as(usize, 0), records[0].side_table.len);
}

test "[edge] - [zfi scanner]: keeps a short final line across the read boundary uniform" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    var fasta: std.ArrayList(u8) = .empty;
    defer fasta.deinit(allocator);
    try fasta.appendSlice(allocator, ">seq\n");
    const full_line = "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n";
    while (fasta.items.len + full_line.len < INDEX_READ_BUFFER_BYTES + 200) {
        try fasta.appendSlice(allocator, full_line);
    }
    try fasta.appendSlice(allocator, "ACGT\n");

    const records = try scanRecords(allocator, fasta.items);
    try std.testing.expect(records[0].uses_uniform_formula);
    try std.testing.expectEqual(@as(usize, 0), records[0].side_table.len);
}

test "[edge] - [zfi scanner]: keeps a CRLF body with a short final line uniform" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    var fasta: std.ArrayList(u8) = .empty;
    defer fasta.deinit(allocator);
    try fasta.appendSlice(allocator, ">chrom\r\n");
    var line: [62]u8 = undefined;
    @memset(line[0..60], 'A');
    line[60] = '\r';
    line[61] = '\n';
    var i: usize = 0;
    while (i < 200) : (i += 1) {
        try fasta.appendSlice(allocator, line[0..]);
    }
    try fasta.appendSlice(allocator, "ACGT\r\n");

    const records = try scanRecords(allocator, fasta.items);
    try std.testing.expect(records[0].uses_uniform_formula);
    try std.testing.expectEqual(@as(usize, 0), records[0].side_table.len);
    try std.testing.expectEqual(@as(u32, 62), records[0].line_bytes);
}

test "[property] - [fasta scanner]: stride blocks fall back at validation boundaries" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const full_line = "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n";
    var read_storage: [64 * 1024]u8 = undefined;
    for ([_]usize{ 255, 256, 257 }) |break_line| {
        var fasta: std.ArrayList(u8) = .empty;
        defer fasta.deinit(allocator);
        try fasta.appendSlice(allocator, ">seq\n");
        for (0..520) |line_index| {
            try fasta.appendSlice(
                allocator,
                if (line_index == break_line) "AAAA\n" else full_line,
            );
        }

        {
            try expectReaderMatchesProduction(
                allocator,
                fasta.items,
                &read_storage,
                "stride-block-boundary",
            );
        }
    }
}

test "[property] - [fasta scanner]: CRLF stride blocks preserve both formats" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    var fasta: std.ArrayList(u8) = .empty;
    defer fasta.deinit(allocator);
    try fasta.appendSlice(allocator, ">seq\r\n");
    const full_line = "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\r\n";
    for (0..600) |_| {
        try fasta.appendSlice(allocator, full_line);
    }
    try fasta.appendSlice(allocator, "ACGT\r\n");

    var read_storage: [64 * 1024]u8 = undefined;
    {
        try expectReaderMatchesProduction(
            allocator,
            fasta.items,
            &read_storage,
            "crlf-stride-blocks",
        );
    }
}

test "[property] - [zfi scanner]: keeps multiple uniform bodies uniform" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    var fasta: std.ArrayList(u8) = .empty;
    defer fasta.deinit(allocator);
    const full = "AAAA\n";
    var r: usize = 0;
    while (r < 3) : (r += 1) {
        var hdr_buf: [16]u8 = undefined;
        const hdr = try std.fmt.bufPrint(&hdr_buf, ">r{d}\n", .{r});
        try fasta.appendSlice(allocator, hdr);
        var i: usize = 0;
        while (i < 50) : (i += 1) {
            try fasta.appendSlice(allocator, full);
        }
        try fasta.appendSlice(allocator, "AC\n");
    }

    const records = try scanRecords(allocator, fasta.items);
    try std.testing.expectEqual(@as(usize, 3), records.len);
    for (records) |record| try std.testing.expect(record.uses_uniform_formula);
}

test "[regression] - [zfi scanner]: preserves a header spanning the prior stride width" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    var fasta: std.ArrayList(u8) = .empty;
    defer fasta.deinit(allocator);
    try fasta.appendSlice(allocator, ">a\n");
    const full = "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n";
    var i: usize = 0;
    while (i < 5) : (i += 1) {
        try fasta.appendSlice(allocator, full);
    }
    try fasta.appendSlice(allocator, "NN\n");
    const hdr = ">b xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx\n";
    try std.testing.expectEqual(@as(usize, 58), hdr.len);
    try fasta.appendSlice(allocator, hdr);
    try fasta.appendSlice(allocator, full);
    try fasta.appendSlice(allocator, "AC\n");

    const records = try scanRecords(allocator, fasta.items);
    try std.testing.expectEqual(@as(usize, 2), records.len);
    try std.testing.expectEqualStrings("a", records[0].name);
    try std.testing.expectEqualStrings("b", records[1].name);
}

test "[integration] - [fasta scanner]: duplicate names keep every occurrence" {
    try requireFixturePath("tests/data/gates/duplicates.fasta");
    const data = try readTestFile(std.testing.allocator, "tests/data/gates/duplicates.fasta");
    defer std.testing.allocator.free(data);

    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const records = try scanRecords(allocator, data);
    try std.testing.expectEqual(@as(usize, 3), records.len);
    for (records, [_][]const u8{ "dup", "other", "dup" }) |record, name| {
        try std.testing.expectEqualStrings(name, record.name);
        try std.testing.expectEqual(@as(u64, 4), record.seq_len);
    }
}

test "[integration] - [fasta scanner]: enforces the header length boundary on the gate fixtures" {
    try requireFixturePath("tests/data/gates/long_header.fasta");
    try requireFixturePath("tests/data/gates/long_header_reject.fasta");

    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const ok_data = try readTestFile(allocator, "tests/data/gates/long_header.fasta");
    defer allocator.free(ok_data);
    const records = try scanRecords(allocator, ok_data);
    try std.testing.expectEqual(@as(usize, 1), records.len);
    try std.testing.expectEqual(@as(usize, 1025), records[0].name.len);

    const reject_data = try readTestFile(allocator, "tests/data/gates/long_header_reject.fasta");
    defer allocator.free(reject_data);
    try std.testing.expectEqual(@as(u8, '>'), reject_data[0]);
    try std.testing.expectEqual(null, std.mem.findScalar(u8, reject_data, '\r'));
    try std.testing.expectEqual(main.indexer.MAX_INDEX_NAME_LEN + 1, std.mem.findScalar(u8, reject_data, '\n').? - 1);
    try std.testing.expectEqual(diagnostics.Code.@"index.identifier_too_long", try zfiScanCode(allocator, reject_data));
}

test "[integration] - [fasta scanner]: preserves invalid UTF-8 header bytes" {
    try requireFixturePath("tests/data/gates/invalid_utf8_header.fasta");
    const data = try readTestFile(std.testing.allocator, "tests/data/gates/invalid_utf8_header.fasta");
    defer std.testing.allocator.free(data);

    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const records = try scanRecords(allocator, data);
    try std.testing.expectEqual(@as(usize, 2), records.len);
    for (records) |record| try std.testing.expectEqualSlices(u8, "bad\xffname", record.name);
}

test "[integration] - [fai loader]: rejects the invalid-geometry gate fixtures" {
    try requireFixturePath("tests/data/gates/seq1_zero_geometry.fasta");
    try requireFixturePath("tests/data/gates/seq1_zero_geometry.fasta.fai");
    try requireFixturePath("tests/data/gates/seq1_large_offset.fasta");
    try requireFixturePath("tests/data/gates/seq1_large_offset.fasta.fai");

    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    try expectCorruptFaiFixture(allocator, "tests/data/gates/seq1_zero_geometry", .@"index.invalid_line_geometry");
    try expectCorruptFaiFixture(allocator, "tests/data/gates/seq1_large_offset", .@"index.sequence_offset_out_of_bounds");
}

test "[failure] - [index loader]: a directory sidecar fails as a directory path in every mode, empty or not" {
    const allocator = std.testing.allocator;
    const fasta_path = try writeFastaArtifact(allocator, "directory-sidecar", ">a\nACGT\n");
    defer allocator.free(fasta_path);
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    for ([_][]const u8{ ".zfi", ".fai" }) |suffix| {
        const index_path = try std.fmt.allocPrint(allocator, "{s}{s}", .{ fasta_path, suffix });
        defer allocator.free(index_path);
        try std.Io.Dir.cwd().createDirPath(io, index_path);
        defer std.Io.Dir.cwd().deleteDir(io, index_path) catch {};
        const child_path = try std.fmt.allocPrint(allocator, "{s}/entry", .{index_path});
        defer allocator.free(child_path);
        for ([_]bool{ false, true }) |non_empty| {
            if (non_empty) {
                const child = try std.Io.Dir.cwd().createFile(io, child_path, .{});
                child.close(io);
            }
            defer if (non_empty) std.Io.Dir.cwd().deleteFile(io, child_path) catch {};
            for ([_]LoadMode{ .lookup_full_map, .stream, .{ .requested = &.{"a"} }, .{ .requested = &.{ "a", "b" } }, .on_access }) |mode| {
                var failure: diagnostics.Failure = undefined;
                failure.reset(.get);
                try std.testing.expectError(error.Io, main.index_format.loadIndex(allocator, io, fasta_path, .automatic, mode, &failure));
                try std.testing.expectEqual(diagnostics.Code.@"io.invalid_path", failure.primary().?.code());
                try std.testing.expectEqual(diagnostics.PathReason.directory, failure.primary().?.details.@"io.invalid_path".reason);
                try std.testing.expectEqual(diagnostics.Stage.open, failure.primary().?.stage);
                try std.testing.expectEqual(null, failure.primary().?.cause);
            }
        }
    }
}

test "[integration] - [fai loader]: rows ending in CRLF load in every mode" {
    const allocator = std.testing.allocator;
    const fasta_path = try writeFastaArtifact(allocator, "fai-crlf", ">chr1\nACGTACGTAC\nACGT\n>chr2\nACGTACGT\n");
    defer allocator.free(fasta_path);
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{fasta_path});
    defer allocator.free(fai_path);
    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = fai_path, .data = "chr1\t14\t6\t10\t11\r\nchr2\t8\t28\t8\t9\r\n" });
    defer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};
    for ([_]LoadMode{ .lookup_full_map, .{ .requested = &.{"chr2"} }, .{ .requested = &.{ "chr1", "chr2" } }, .on_access }) |mode| {
        var failure: diagnostics.Failure = undefined;
        failure.reset(.get);
        var index = try main.index_format.loadIndex(allocator, io, fasta_path, .automatic, mode, &failure);
        defer index.deinit();
        try std.testing.expectEqual(main.index_format.LoadedIndex.IndexSource.fai, index.source);
        const ordinal = (try index.findName("chr2", &failure)).?;
        const record = try index.checkedRecord(ordinal, &failure);
        try std.testing.expectEqual(@as(u64, 8), record.seq_len);
        try std.testing.expectEqual(@as(u32, 9), record.line_bytes);
    }
}

test "[edge] - [index]: a file of blank and comment lines has no records" {
    const allocator = std.testing.allocator;
    for ([_][]const u8{ "\n\n", " \t\r\n", ";", "\n;~ >a\r\n" }) |data| {
        var reader = std.Io.Reader.fixed(data);
        var read_buf: [main.indexer.INDEX_READ_BUFFER_BYTES]u8 = undefined;
        var output: std.Io.Writer.Allocating = .init(allocator);
        defer output.deinit();
        var failure: diagnostics.Failure = undefined;
        failure.reset(.index);
        try std.testing.expectError(error.InvalidFasta, main.indexer.scanFaiReader(allocator, &reader, &read_buf, &output.writer, .{ .require_initial_header = true, .failure = &failure }));
        try std.testing.expectEqual(diagnostics.Code.@"fasta.no_records", failure.primary().?.code());
    }
}

test "[edge] - [index]: blank and comment lines before the first header are skipped" {
    const allocator = std.testing.allocator;
    const Case = struct { data: []const u8, fai: ?[]const u8, byte: u8 = 0, required_offset: u64 = 0 };
    for ([_]Case{
        .{ .data = "\n>a\nACGT\n", .fai = "a\t4\t4\t4\t5\n" },
        .{ .data = " \t\r\n\n>a\nACGT\n", .fai = "a\t4\t8\t4\t5\n" },
        .{ .data = ";~ made by x\n;\n>a\nACGT\n", .fai = "a\t4\t18\t4\t5\n" },
        .{ .data = "\n;a >b\r\n \r\n>a\r\nACGT\r\n", .fai = "a\t4\t15\t4\t6\n" },
        .{ .data = " ;x\n>a\nAC\n", .fai = null, .byte = ';', .required_offset = 0 },
        .{ .data = ";x\njunk\n>a\nAC\n", .fai = null, .byte = 'j', .required_offset = 3 },
        .{ .data = "x\n>a\nAC\n", .fai = null, .byte = 'x', .required_offset = 0 },
        .{ .data = "  >a\nAC\n", .fai = null, .byte = '>', .required_offset = 0 },
        .{ .data = "\n\njunk\n>a\nAC\n", .fai = null, .byte = 'j', .required_offset = 2 },
    }) |case| {
        for ([_]usize{ 1, 3, 64 }) |chunk| {
            var reader = std.Io.Reader.fixed(case.data);
            var read_buf: [64]u8 = undefined;
            var output: std.Io.Writer.Allocating = .init(allocator);
            defer output.deinit();
            var failure: diagnostics.Failure = undefined;
            failure.reset(.index);
            const result = main.indexer.scanFaiReader(allocator, &reader, read_buf[0..chunk], &output.writer, .{ .require_initial_header = true, .failure = &failure });
            if (case.fai) |fai| {
                _ = try result;
                try std.testing.expectEqualStrings(fai, output.written());
            } else {
                try std.testing.expectError(error.InvalidIndex, result);
                const facts = failure.primary().?.details.@"index.initial_header_required";
                try std.testing.expectEqual(case.byte, facts.byte);
                try std.testing.expectEqual(case.required_offset, facts.required_offset);
            }
        }
        var source = std.Io.Reader.fixed(case.data);
        var storage: [64]u8 = undefined;
        var record_failure: diagnostics.Failure = undefined;
        var records = main.fasta.RecordReader.init(&source, &storage, &record_failure);
        if (case.fai != null) {
            try std.testing.expectEqualStrings("a", (try records.next()).?.id);
        } else {
            try std.testing.expectError(error.InvalidFasta, records.next());
            try std.testing.expectEqual(diagnostics.Code.@"fasta.content_before_header", record_failure.primary().?.code());
        }
    }
}

test "[failure] - [index]: a directory at the .zfi path fails before the scan" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const fasta_path = try writeFastaArtifact(allocator, "directory-zfi-output", ">a\nACGT\n");
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta_path});
    try std.Io.Dir.cwd().createDirPath(io, zfi_path);
    defer std.Io.Dir.cwd().deleteDir(io, zfi_path) catch {};
    var failure: diagnostics.Failure = undefined;
    try expectIndexRunCode(io, fasta_path, false, .@"io.invalid_path", &failure);
    const primary = failure.primary().?;
    try std.testing.expectEqual(diagnostics.PathReason.directory, primary.details.@"io.invalid_path".reason);
    try std.testing.expectEqual(diagnostics.SourceId.zfi, primary.at.source);
    try std.testing.expectEqual(.not_started, failure.outputs.file.state);
}

test "[failure] - [index loader]: a dangling .zfi link blocks .fai fallback in every mode" {
    const allocator = std.testing.allocator;
    const fasta_path = try writeFastaArtifact(allocator, "dangling-zfi", ">a\nACGT\n");
    defer allocator.free(fasta_path);
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{fasta_path});
    defer allocator.free(fai_path);
    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = fai_path, .data = "a\t4\t3\t4\t5\n" });
    defer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta_path});
    defer allocator.free(zfi_path);
    try std.Io.Dir.cwd().symLink(io, "missing-target.zfi", zfi_path, .{});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
    for ([_]LoadMode{ .lookup_full_map, .stream, .{ .requested = &.{"a"} }, .on_access }) |mode| {
        var failure: diagnostics.Failure = undefined;
        failure.reset(.get);
        try std.testing.expectError(error.Io, main.index_format.loadIndex(allocator, io, fasta_path, .automatic, mode, &failure));
        try std.testing.expectEqual(diagnostics.Code.@"io.file_not_found", failure.primary().?.code());
        try std.testing.expectEqual(diagnostics.SourceId.zfi, failure.primary().?.at.source);
    }
    try std.Io.Dir.cwd().deleteFile(io, zfi_path);
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    var index = try main.index_format.loadIndex(allocator, io, fasta_path, .automatic, .lookup_full_map, &failure);
    index.deinit();
}

test "[integration] - [zfi loader]: lookups find first matches through the name table" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const long = "n" ** 5000;
    const data = ">other text\nAC\nGTA\n>wanted\nAAA\nCCCC\nGG\n>wanted\nTTTT\n>uniform\nACTG\n>" ++ long ++ "\nA\n";
    var file = try ZfiFile.create(std.testing.allocator, "matched-zfi", data);
    defer file.remove();
    const scanned = try scanRecords(arena.allocator(), data);
    for (load_modes ++ [_]LoadMode{ .{ .requested = &.{} }, .{ .requested = &.{ "uniform", "wanted", "missing" } } }) |mode| {
        var loaded = try support.loadIndex(std.testing.allocator, io, file.fasta_path, mode);
        defer loaded.deinit();
        try std.testing.expectEqual(scanned.len, loaded.records.len());
        for ([_][]const u8{ "other", "wanted", "uniform", long, "missing", "", long[1..] }, [_]?usize{ 0, 1, 3, 4, null, null, null }) |name, expected| {
            try std.testing.expectEqual(expected, try findName(&loaded, name));
        }
        for (scanned, 0..) |want, i| {
            const record = try recordAt(&loaded, i);
            try std.testing.expectEqualStrings(want.name, try nameAt(&loaded, i));
            try std.testing.expectEqual(want.seq_offset, record.seq_offset);
            try std.testing.expectEqual(want.seq_len, record.seq_len);
            try std.testing.expectEqualSlices(main.index_format.LineRun, want.side_table, record.side_table);
            if (want.uses_uniform_formula) try std.testing.expectEqual([2]u32{ want.line_bases, want.line_bytes }, [2]u32{ record.line_bases, record.line_bytes });
        }
        try std.testing.checkAllAllocationFailures(std.testing.allocator, lookUpForAllocationCheck, .{ file.fasta_path, mode, @as([]const []const u8, &.{ "wanted", long, "other", "absent" }) });
    }
}

test "[edge] - [fai loader]: accepts long decimal fields and ignored extra columns" {
    const allocator = std.testing.allocator;
    var text = std.Io.Writer.Allocating.init(allocator);
    defer text.deinit();
    try text.writer.writeAll("a\t");
    try text.writer.splatByteAll('0', 70_000);
    try text.writer.writeAll("4\t3\t4\t5\t");
    try text.writer.splatByteAll('x', 70_000);
    try text.writer.writeAll("\nb\t2\t11\t2\t3\n");
    const paths = try writeFastaAndFai(allocator, "matched-long-fai", ">a\nACGT\n>b\nTT\n", text.written());
    defer allocator.free(paths.fasta_path);
    defer allocator.free(paths.fai_path);
    defer std.Io.Dir.cwd().deleteFile(io, paths.fasta_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};

    var full = try support.loadIndex(allocator, io, paths.fasta_path, .on_access);
    defer full.deinit();
    var selected = try support.loadIndex(allocator, io, paths.fasta_path, .{ .requested = &.{ "a", "b", "missing" } });
    defer selected.deinit();
    try std.testing.expectEqual(null, selected.lookupName("missing"));
    try std.testing.expectEqualStrings("a", try nameAt(&selected, 0));
    try std.testing.expectEqualStrings("b", try nameAt(&selected, 1));
    for (0..full.records.len()) |i| {
        const actual = try recordAt(&selected, i);
        const expected = try recordAt(&full, i);
        try std.testing.expectEqual(expected.seq_offset, actual.seq_offset);
        try std.testing.expectEqual(expected.seq_len, actual.seq_len);
    }
    try std.testing.checkAllAllocationFailures(allocator, loadAndDeinitForAllocationCheck, .{ paths.fasta_path, LoadMode{ .requested = &.{ "a", "b" } } });
    try expectStreamedRows(allocator, paths.fasta_path, &full);
    var single = try support.loadIndex(allocator, io, paths.fasta_path, .{ .requested = &.{"a"} });
    defer single.deinit();
    try std.testing.expectEqual(@as(usize, 1), single.records.len());
    try std.testing.expectEqual((try recordAt(&full, 0)).seq_len, (try recordAt(&single, 0)).seq_len);
}

test "[regression] - [fai loader]: empty numeric columns never shift later values" {
    const allocator = std.testing.allocator;
    const rows = [_][]const u8{
        "seq1\t\t4\t6\t4\t5",
        "seq1\t4\t\t6\t4\t5",
        "seq1\t4\t6\t\t4\t5",
        "seq1\t4\t6\t4\t\t5",
    };
    const modes = [_]LoadMode{
        .{ .requested = &.{"seq1"} },
        .stream,
    };
    for (rows) |row| {
        for ([_][]const u8{ "", "\n" }) |ending| {
            const fai = try std.mem.concat(allocator, u8, &.{ row, ending });
            defer allocator.free(fai);
            const paths = try writeFastaAndFai(allocator, "empty-fai-column", ">seq1\nACGT\n", fai);
            defer allocator.free(paths.fasta_path);
            defer allocator.free(paths.fai_path);
            defer std.Io.Dir.cwd().deleteFile(io, paths.fasta_path) catch {};
            defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};
            for (modes) |mode| {
                try expectLoadFailure(allocator, paths.fasta_path, mode, .@"index.fai.field_missing");
            }
        }
    }
}

test "[regression] - [fai loader]: long rows preserve empty numeric columns" {
    const allocator = std.testing.allocator;
    const rows = [_][]const u8{
        "a\t\t4\t3\t4\t5\t",
        "a\t4\t\t3\t4\t5\t",
        "a\t4\t3\t\t4\t5\t",
        "a\t4\t3\t4\t\t5\t",
    };
    for (rows) |row| {
        for ([_][]const u8{ "", "\n" }) |ending| {
            var text = std.Io.Writer.Allocating.init(allocator);
            defer text.deinit();
            try text.writer.writeAll(row);
            try text.writer.splatByteAll('x', 70_000);
            try text.writer.writeAll(ending);
            const paths = try writeFastaAndFai(allocator, "empty-long-fai-column", ">a\nACGT\n", text.written());
            defer allocator.free(paths.fasta_path);
            defer allocator.free(paths.fai_path);
            defer std.Io.Dir.cwd().deleteFile(io, paths.fasta_path) catch {};
            defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};
            for ([_]LoadMode{ .{ .requested = &.{"a"} }, .{ .requested = &.{"missing"} } }) |mode| {
                try expectLoadFailure(allocator, paths.fasta_path, mode, .@"index.fai.field_missing");
            }
        }
    }
}

test "[regression] - [fai loader]: valid column positions retain decimal and trailing-column acceptance" {
    const allocator = std.testing.allocator;
    const cases = .{
        .{ ">seq1\nACGT\n", "seq1", "seq1\t0004\t0006\t0004\t0005\tignored\t", @as(u64, 4), @as(u64, 6), @as(u32, 4), @as(u32, 5) },
        .{ ">\nACGT\n", "", "\t4\t2\t4\t5\n", @as(u64, 4), @as(u64, 2), @as(u32, 4), @as(u32, 5) },
        .{ ">s\nA\n", "s", "s\t1\t3\t4294967295\t4294967295\n", @as(u64, 1), @as(u64, 3), std.math.maxInt(u32), std.math.maxInt(u32) },
    };
    inline for (cases) |case| {
        const paths = try writeFastaAndFai(allocator, "valid-fai-columns", case[0], case[2]);
        defer allocator.free(paths.fasta_path);
        defer allocator.free(paths.fai_path);
        defer std.Io.Dir.cwd().deleteFile(io, paths.fasta_path) catch {};
        defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};
        const names = [_][]const u8{case[1]};
        for ([_]LoadMode{ .lookup_full_map, .{ .requested = &names } }) |mode| {
            var index = try support.loadIndex(allocator, io, paths.fasta_path, mode);
            defer index.deinit();
            try std.testing.expectEqual(@as(usize, 1), index.records.len());
            if (mode == .lookup_full_map) try expectStreamedRows(allocator, paths.fasta_path, &index);
            try std.testing.expectEqualStrings(case[1], try nameAt(&index, 0));
            try std.testing.expectEqual(case[1].len, (try recordAt(&index, 0)).name_len);
            try std.testing.expectEqual(case[3], (try recordAt(&index, 0)).seq_len);
            try std.testing.expectEqual(case[4], (try recordAt(&index, 0)).seq_offset);
            try std.testing.expectEqual(case[5], (try recordAt(&index, 0)).line_bases);
            try std.testing.expectEqual(case[6], (try recordAt(&index, 0)).line_bytes);
        }
    }
}

test "[regression] - [fai loader]: get rejects shifted empty columns" {
    const allocator = std.testing.allocator;
    const paths = try writeFastaAndFai(allocator, "shifted-fai-cli", ">seq1\nACGT\n", "seq1\t\t4\t6\t4\t5\n");
    defer allocator.free(paths.fasta_path);
    defer allocator.free(paths.fai_path);
    defer std.Io.Dir.cwd().deleteFile(io, paths.fasta_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};
    const names = try writeFastaArtifact(allocator, "shifted-fai-names", "seq1\n");
    defer allocator.free(names);
    defer std.Io.Dir.cwd().deleteFile(io, names) catch {};
    const bed = try writeFastaArtifact(allocator, "shifted-fai-bed", "seq1\t0\t4\n");
    defer allocator.free(bed);
    defer std.Io.Dir.cwd().deleteFile(io, bed) catch {};
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "get", paths.fasta_path, "seq1" }, .@"index.fai.field_missing");
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "get", paths.fasta_path, "--names", names }, .@"index.fai.field_missing");
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "get", paths.fasta_path, "--bed", bed }, .@"index.fai.field_missing");
}

test "[failure] - [index diagnostics]: FAI fields retain original rows and byte columns" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const Case = struct { row: []const u8, code: diagnostics.Code, field: diagnostics.FaiField, column: u64, value: ?[]const u8 = null };
    const cases = [_]Case{
        .{ .row = "seq1", .code = .@"index.fai.field_missing", .field = .length, .column = 5 },
        .{ .row = "seq1\t\t4\t6\t4\t5", .code = .@"index.fai.field_missing", .field = .length, .column = 6 },
        .{ .row = "seq1\t4\t\t6\t4\t5", .code = .@"index.fai.field_missing", .field = .offset, .column = 8 },
        .{ .row = "seq1\t4\t6\t\t4\t5", .code = .@"index.fai.field_missing", .field = .line_bases, .column = 10 },
        .{ .row = "seq1\t4\t6\t4\t\t5", .code = .@"index.fai.field_missing", .field = .line_bytes, .column = 12 },
        .{ .row = "seq1\t4\t6\t4", .code = .@"index.fai.field_missing", .field = .line_bytes, .column = 11 },
        .{ .row = "seq1\t18446744073709551616\t6\t4\t5", .code = .@"index.fai.integer_out_of_range", .field = .length, .column = 6, .value = "18446744073709551616" },
        .{ .row = "seq1\t4\t18446744073709551616\t4\t5", .code = .@"index.fai.integer_out_of_range", .field = .offset, .column = 8, .value = "18446744073709551616" },
        .{ .row = "seq1\t4\t6\t4294967296\t5", .code = .@"index.fai.integer_out_of_range", .field = .line_bases, .column = 10, .value = "4294967296" },
        .{ .row = "seq1\t4\t6\t4\t4294967296", .code = .@"index.fai.integer_out_of_range", .field = .line_bytes, .column = 12, .value = "4294967296" },
        .{ .row = "seq1\t18446744073709551616x\t6\t4\t5", .code = .@"index.fai.invalid_integer", .field = .length, .column = 6, .value = "18446744073709551616x" },
        .{ .row = "seq1\t4\t-6\t4\t5", .code = .@"index.fai.invalid_integer", .field = .offset, .column = 8, .value = "-6" },
    };
    const prefix = "\nseq1\t4\t6\t4\t5\n\n";
    for (cases) |case| {
        const text = try std.mem.concat(allocator, u8, &.{ prefix, case.row });
        const paths = try writeFastaAndFai(allocator, "fai-diagnostic-fields", ">seq1\nACGT\n", text);
        defer std.Io.Dir.cwd().deleteFile(io, paths.fasta_path) catch {};
        defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};
        for ([_]LoadMode{.stream}) |mode| {
            var failure: diagnostics.Failure = undefined;
            try expectIndexLoadCode(allocator, paths.fasta_path, mode, case.code, &failure);
            const primary = failure.primary().?;
            try std.testing.expectEqual(diagnostics.SourceId.fai, primary.at.source.?);
            try std.testing.expectEqual(@as(u64, 4), primary.at.location.line.?);
            try std.testing.expectEqual(@as(u64, 2), primary.at.record.?);
            try std.testing.expectEqual(case.column, primary.at.location.column.?);
            try std.testing.expectEqual(prefix.len + case.column - 1, primary.at.location.offset.?);
            switch (primary.details) {
                .@"index.fai.field_missing" => |facts| {
                    try std.testing.expectEqual(case.field, facts.field);
                    try std.testing.expectEqual(@intFromEnum(case.field) + 1, facts.column_number);
                },
                .@"index.fai.invalid_integer" => |facts| {
                    try std.testing.expectEqual(case.field, facts.field);
                    try std.testing.expectEqualStrings(case.value.?, failure.preview(facts.value.?));
                },
                .@"index.fai.integer_out_of_range" => |facts| {
                    try std.testing.expectEqual(case.field, facts.field);
                    try std.testing.expectEqualStrings(case.value.?, failure.preview(facts.value.?));
                    try std.testing.expectEqual(if (case.field == .length or case.field == .offset) @as(u64, std.math.maxInt(u64)) else @as(u64, std.math.maxInt(u32)), facts.max_value);
                },
                else => unreachable,
            }
            try std.testing.expectEqualStrings(paths.fasta_path, failure.sourceLabel(.fai).?);
            try std.testing.expectEqual(diagnostics.Suffix.fai, failure.sources.get(.fai).?.suffix);
        }
    }
}

test "[failure] - [index diagnostics]: FAI sequence extents retain wide products and remainders" {
    const allocator = std.testing.allocator;
    const cases = [_]struct { row: []const u8, required_end: u128 }{
        .{ .row = "a\t18446744073709551615\t3\t1\t4294967295\n", .required_end = 79228162495817593511244464134 },
        .{ .row = "a\t18446744073709551615\t3\t4\t5\n", .required_end = 23058430092136939521 },
        .{ .row = "a\t8\t3\t4\t5\n", .required_end = 12 },
    };
    for (cases) |case| {
        const paths = try writeFastaAndFai(allocator, "fai-wide-extent", ">a\nACGT\n", case.row);
        defer allocator.free(paths.fasta_path);
        defer allocator.free(paths.fai_path);
        defer std.Io.Dir.cwd().deleteFile(io, paths.fasta_path) catch {};
        defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};
        for ([_]LoadMode{ .{ .requested = &.{"a"} }, .stream }) |mode| {
            var failure: diagnostics.Failure = undefined;
            try expectIndexLoadCode(allocator, paths.fasta_path, mode, .@"index.sequence_span_out_of_bounds", &failure);
            const facts = failure.primary().?.details.@"index.sequence_span_out_of_bounds";
            try std.testing.expectEqual(case.required_end, facts.required_end);
            try std.testing.expectEqual(@as(u64, 8), facts.source_bytes);
            try std.testing.expectEqual(@as(u64, 1), failure.primary().?.at.record.?);
        }
    }
}

test "[failure] - [index diagnostics]: long FAI fields retain original lengths and lexical priority" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    for ([_]bool{ false, true }) |invalid_byte| {
        var text = std.Io.Writer.Allocating.init(allocator);
        defer text.deinit();
        try text.writer.writeAll("a\t4\t3\t");
        try text.writer.splatByteAll('9', 70_000);
        if (invalid_byte) try text.writer.writeByte('x');
        try text.writer.writeAll("\t5\textra\n");
        const paths = try writeFastaAndFai(allocator, "long-fai-diagnostic", ">a\nACGT\n", text.written());
        defer std.Io.Dir.cwd().deleteFile(io, paths.fasta_path) catch {};
        defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};
        const code: diagnostics.Code = if (invalid_byte) .@"index.fai.invalid_integer" else .@"index.fai.integer_out_of_range";
        for ([_]LoadMode{ .stream, .{ .requested = &.{"missing"} }, .{ .requested = &.{"a"} } }) |mode| {
            var failure: diagnostics.Failure = undefined;
            try expectIndexLoadCode(allocator, paths.fasta_path, mode, code, &failure);
            const primary = failure.primary().?;
            const value = if (invalid_byte) primary.details.@"index.fai.invalid_integer".value.? else primary.details.@"index.fai.integer_out_of_range".value.?;
            try std.testing.expectEqual(@as(u64, 70_000) + @intFromBool(invalid_byte), value.original_bytes);
            try std.testing.expectEqual(@as(u16, 32), value.len);
            try std.testing.expect(value.truncated);
            try std.testing.expectEqual(@as(u64, 6), primary.at.location.offset.?);
            try std.testing.expectEqual(@as(u64, 7), primary.at.location.column.?);
        }
    }
}

test "[failure] - [index diagnostics]: required reads and stats retain causes" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var file = try ZfiFile.create(allocator, "zfi-read-diagnostic", ">a\nACGT\n");
    defer file.remove();
    for ([_]bool{ false, true }) |short_read| {
        var vtable = io.vtable.*;
        vtable.fileReadPositional = if (short_read) shortIndexRead else failIndexRead;
        const faulty_io = std.Io{ .userdata = io.userdata, .vtable = &vtable };
        var failure: diagnostics.Failure = undefined;
        failure.reset(.get);
        var stream: main.index_format.EntryStream = undefined;
        try std.testing.expectError(error.Io, stream.open(allocator, faulty_io, file.fasta_path, .automatic, &failure));
        const primary = failure.primary().?;
        try std.testing.expectEqual(diagnostics.SourceId.zfi, primary.at.source.?);
        try std.testing.expectEqual(diagnostics.Stage.read, primary.stage);
        if (short_read) {
            const facts = primary.details.@"io.unexpected_eof".exact;
            try std.testing.expectEqual(@as(u64, file.bytes.len), facts.requested_bytes);
            try std.testing.expectEqual(@as(u64, 0), facts.received_bytes);
            try std.testing.expectEqual(@as(u64, 0), primary.at.location.offset.?);
        } else {
            try std.testing.expectEqual(diagnostics.Code.@"io.read_failed", primary.code());
            try std.testing.expectEqual(@as(anyerror, error.InputOutput), primary.cause.?.zig);
        }
    }
    var vtable = io.vtable.*;
    const faulty_io = std.Io{ .userdata = io.userdata, .vtable = &vtable };
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    vtable.fileReadPositional = failRead;
    try std.testing.expectError(error.Io, main.index_format.loadIndex(allocator, faulty_io, file.fasta_path, .automatic, .lookup_full_map, &failure));
    try std.testing.expectEqual(diagnostics.Code.@"io.read_failed", failure.primary().?.code());
    try std.testing.expectEqual(diagnostics.SourceId.fasta, failure.primary().?.at.source.?);
    vtable = io.vtable.*;
    vtable.fileStat = failIndexStat;
    failure.reset(.get);
    try std.testing.expectError(error.Io, main.index_format.loadIndex(allocator, faulty_io, file.fasta_path, .automatic, .lookup_full_map, &failure));
    try std.testing.expectEqual(diagnostics.Code.@"io.stat_failed", failure.primary().?.code());
    try std.testing.expectEqual(diagnostics.SourceId.fasta, failure.primary().?.at.source.?);
    try std.testing.expectEqual(@as(anyerror, error.AccessDenied), failure.primary().?.cause.?.zig);
    failure.reset(.stats);
    var loaded = try main.index_format.loadIndex(allocator, io, file.fasta_path, .automatic, .on_access, &failure);
    defer loaded.deinit();
    try std.testing.expectEqual(diagnostics.Operation.stats, failure.operation);
    try std.testing.expectEqual(null, failure.primary());
}

test "[failure] - [index diagnostics]: discovery and allocation failures remain recoverable" {
    const allocator = std.testing.allocator;
    const fasta_path = try writeFastaArtifact(allocator, "index-diagnostic-discovery", ">a\nACGT\n");
    defer allocator.free(fasta_path);
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    var failure: diagnostics.Failure = undefined;
    try expectIndexLoadCode(allocator, fasta_path, .lookup_full_map, .@"index.not_found", &failure);
    try std.testing.expectEqual(diagnostics.Stage.open, failure.primary().?.stage);
    try std.testing.expectEqual(@as(usize, 0), failure.secondaryItems().len);
    try std.testing.expectEqual(diagnostics.SourceId.zfi, failure.primary().?.details.@"index.not_found".zfi_source);
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{fasta_path});
    defer allocator.free(fai_path);
    defer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};
    const file = try std.Io.Dir.cwd().createFile(io, fai_path, .{});
    try std.Io.File.writeStreamingAll(file, io, "a\t4\t3\t4\t5\n");
    file.close(io);
    for ([_]LoadMode{ .lookup_full_map, .{ .requested = &.{"a"} } }) |mode| {
        var failing = std.testing.FailingAllocator.init(allocator, .{ .fail_index = 0 });
        try expectIndexLoadCode(failing.allocator(), fasta_path, mode, .@"resource.out_of_memory", &failure);
        try std.testing.expectEqual(diagnostics.Stage.allocate, failure.primary().?.stage);
        try std.testing.expectEqual(@as(anyerror, error.OutOfMemory), failure.primary().?.cause.?.zig);
        try std.testing.expectEqual(failing.allocated_bytes, failing.freed_bytes);
    }
    try expectIndexLoadCode(allocator, "zig-cache/test-artifacts/missing-index-diagnostic.fa", .lookup_full_map, .@"io.file_not_found", &failure);
    try std.testing.expectEqual(diagnostics.SourceId.fasta, failure.primary().?.at.source.?);
    try std.testing.expectEqual(diagnostics.Stage.open, failure.primary().?.stage);
}

test "[failure] - [index diagnostics]: retains source, write, publish and comparison causes" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const path = try writeFastaArtifact(allocator, "index-diagnostics", ">seq\nACGT\n");
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{path});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
    const Case = struct { code: diagnostics.Code, stage: diagnostics.Stage, cause: anyerror, output: @FieldType(diagnostics.OutputState, "state") = .aborted, writes: usize = 0 };
    const cases = [_]Case{
        .{ .code = .@"io.stat_failed", .stage = .stat, .cause = error.AccessDenied, .output = .not_started },
        .{ .code = .@"io.read_failed", .stage = .read, .cause = error.InputOutput, .output = .not_started },
        .{ .code = .@"io.create_failed", .stage = .create, .cause = error.AccessDenied, .output = .not_started },
        .{ .code = .@"io.write_failed", .stage = .write, .cause = error.NoSpaceLeft },
        .{ .code = .@"io.flush_failed", .stage = .flush, .cause = error.NoSpaceLeft, .writes = 1 },
        .{ .code = .@"io.write_failed", .stage = .write, .cause = error.NoSpaceLeft, .writes = 2 },
        .{ .code = .@"io.publish_failed", .stage = .publish, .cause = error.AccessDenied, .output = .unknown },
        .{ .code = .@"input.changed", .stage = .compare_source, .cause = error.FileNotFound },
    };
    for (cases) |case| {
        try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = zfi_path, .data = "previous index" });
        var vtable = io.vtable.*;
        switch (case.stage) {
            .stat => vtable.fileStat = failIndexStat,
            .read => vtable.fileReadPositional = failIndexRead,
            .create => vtable.dirCreateFileAtomic = failIndexCreate,
            .write, .flush => vtable.fileWritePositional = LimitedWrites.write,
            .publish => vtable.dirRename = failIndexPublish,
            .compare_source => vtable.dirStatFile = disappearIndexSource,
            else => unreachable,
        }
        LimitedWrites.left = case.writes;
        var failure: diagnostics.Failure = undefined;
        try expectIndexRunCode(.{ .userdata = io.userdata, .vtable = &vtable }, path, false, case.code, &failure);
        const primary = failure.primary().?;
        try std.testing.expectEqual(case.stage, primary.stage);
        try std.testing.expectEqual(case.cause, primary.cause.?.zig);
        try std.testing.expectEqual(case.output, failure.outputs.file.state);
        try std.testing.expectEqualStrings("previous index", try readTestFile(allocator, zfi_path));
        try std.testing.expectEqualStrings(path, failure.sourceLabel(.zfi).?);
        if (case.stage == .compare_source) {
            const changed = primary.details.@"input.changed";
            try std.testing.expect(changed.disappeared);
            try std.testing.expectEqual(@as(?u64, 10), changed.before.bytes);
            try std.testing.expectEqual(@as(?diagnostics.FileSnapshot, null), changed.after);
        }
    }
}

test "[failure] - [index]: every allocation failure is reported and released" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    for ([_][]const u8{ ">a\nACGT\nAC\n>b\nGG\nG\nGG\n", ">a\nACGT\nAC\n>b\nGGG\n" }, [_]bool{ false, true }) |data, emit_fai| {
        const path = try writeFastaArtifact(allocator, "index-allocation", data);
        defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
        const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{path});
        defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
        try std.testing.checkAllAllocationFailures(std.testing.allocator, runIndexForAllocationCheck, .{ path, emit_fai });
    }
}

test "[failure] - [index diagnostics]: looks for temporary space on disk before the folder that may be in memory" {
    const Folders = struct {
        var asked: [4][]const u8 = undefined;
        var count: usize = 0;
        fn open(_: ?*anyopaque, _: std.Io.Dir, path: []const u8, _: std.Io.Dir.OpenOptions) std.Io.Dir.OpenError!std.Io.Dir {
            asked[count] = path;
            count += 1;
            return error.AccessDenied;
        }
    };
    const path = try writeFastaArtifact(std.testing.allocator, "temporary-folders", ">seq\nACGT\n");
    defer std.testing.allocator.free(path);
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    var vtable = io.vtable.*;
    vtable.operate = discardIndexStdout;
    vtable.dirOpenDir = Folders.open;
    vtable.dirCreateFile = failIndexSpoolCreate;
    var failure: diagnostics.Failure = undefined;
    try expectIndexRunCode(.{ .userdata = io.userdata, .vtable = &vtable }, path, true, .@"io.temp_unavailable", &failure);
    try std.testing.expectEqual(@as(usize, 2), Folders.count);
    try std.testing.expectEqualStrings("/var/tmp", Folders.asked[0]);
    try std.testing.expectEqualStrings("/tmp", Folders.asked[1]);
}

test "[failure] - [index diagnostics]: stages complete output and retains cleanup secondaries" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const path = try writeFastaArtifact(allocator, "fai-diagnostics", ">seq\nACGT\n");
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    for (0..5) |i| {
        var vtable = io.vtable.*;
        vtable.operate = discardIndexStdout;
        switch (i) {
            0 => vtable.dirCreateFile = failIndexSpoolCreate,
            1 => vtable.fileWritePositional = failIndexWrite,
            2 => vtable.operate = failIndexStdout,
            3 => vtable.dirDeleteFile = failIndexCleanup,
            4 => {
                vtable.fileWritePositional = failIndexWrite;
                vtable.dirDeleteFile = failIndexCleanup;
            },
            else => unreachable,
        }
        const code: diagnostics.Code = switch (i) {
            0 => .@"io.temp_unavailable",
            3 => .@"io.cleanup_failed",
            else => .@"io.flush_failed",
        };
        var failure: diagnostics.Failure = undefined;
        try expectIndexRunCode(.{ .userdata = io.userdata, .vtable = &vtable }, path, true, code, &failure);
        const primary = failure.primary().?;
        if (i == 0) {
            try std.testing.expectEqual(diagnostics.TemporaryPurpose.fai, primary.details.@"io.temp_unavailable".purpose);
            try std.testing.expect(primary.details.@"io.temp_unavailable".attempts.len > 0);
        } else if (i == 2) {
            try std.testing.expectEqual(diagnostics.SourceId.stdout, primary.at.source.?);
            try std.testing.expectEqual(error.BrokenPipe, primary.cause.?.zig);
            try std.testing.expect(failure.outputs.stdout.may_be_partial);
            try std.testing.expectEqual(.failed, failure.outputs.stdout.final_flush);
        } else {
            try std.testing.expectEqual(diagnostics.SourceId.fai_spool, primary.at.source.?);
            if (i == 3) {
                try std.testing.expect(failure.work_complete);
                try std.testing.expectEqual(.succeeded, failure.outputs.stdout.final_flush);
                try std.testing.expectEqual(@as(?u64, 1), failure.outputs.stdout.records);
            } else {
                try std.testing.expectEqual(error.NoSpaceLeft, primary.cause.?.zig);
                try std.testing.expectEqual(.not_started, failure.outputs.stdout.state);
            }
            if (i == 3 or i == 4) {
                defer std.Io.Dir.cwd().deleteFile(io, failure.sourceLabel(.fai_spool).?) catch {};
                if (i == 4) {
                    try std.testing.expectEqual(@as(usize, 1), failure.secondaryItems().len);
                    try std.testing.expectEqual(diagnostics.Code.@"io.cleanup_failed", failure.secondaryItems()[0].code());
                    try std.testing.expectEqual(error.AccessDenied, failure.secondaryItems()[0].cause.?.zig);
                }
            }
        }
    }
}

test "[failure] - [index diagnostics]: retains original record for nonuniform FAI rejection" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const path = try writeFastaArtifact(allocator, "nonuniform-diagnostic", ">empty\n>ragged\nACGT\nAC\nTT\n");
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    var failure: diagnostics.Failure = undefined;
    try expectIndexRunCode(io, path, true, .@"index.nonuniform_fai", &failure);
    const primary = failure.primary().?;
    try std.testing.expectEqual(@as(?u64, 2), primary.at.record);
    try std.testing.expectEqual(@as(?u64, 7), primary.at.location.offset);
    try std.testing.expectEqual(diagnostics.NonuniformReason.interior_short_line, primary.details.@"index.nonuniform_fai".reason);
    try std.testing.expectEqual(.not_started, failure.outputs.stdout.state);
}

test "[failure] - [index diagnostics]: nonuniform FAI rejection reports the first offending line" {
    const Case = struct {
        fasta: []const u8,
        reason: diagnostics.NonuniformReason,
        expected: ?diagnostics.Geometry,
        observed: diagnostics.Geometry,
    };
    const cases = [_]Case{
        .{ .fasta = ">s\nACGTACGT\nACGT\nACGTACGT\n", .reason = .interior_short_line, .expected = .{ .line_bases = 8, .line_bytes = 9 }, .observed = .{ .line_bases = 4, .line_bytes = 5 } },
        .{ .fasta = ">s\nACGT\nACGTACGT\nACGT\n", .reason = .wider_line, .expected = .{ .line_bases = 4, .line_bytes = 5 }, .observed = .{ .line_bases = 8, .line_bytes = 9 } },
        .{ .fasta = ">s\nACGT\r\nACGT\nACGT\n", .reason = .mixed_line_endings, .expected = .{ .line_bases = 4, .line_bytes = 6 }, .observed = .{ .line_bases = 4, .line_bytes = 5 } },
        .{ .fasta = ">s\nACGT\nAC\n\nACGT\n", .reason = .interior_short_line, .expected = .{ .line_bases = 4, .line_bytes = 5 }, .observed = .{ .line_bases = 2, .line_bytes = 3 } },
        .{ .fasta = ">s\nACGT\n\nACGT\n", .reason = .interior_blank_line, .expected = .{ .line_bases = 4, .line_bytes = 5 }, .observed = .{ .line_bases = 0, .line_bytes = 1 } },
        .{ .fasta = ">s\nACGT\nAC GT\nACGT\n", .reason = .sequence_whitespace, .expected = .{ .line_bases = 4, .line_bytes = 5 }, .observed = .{ .line_bases = 4, .line_bytes = 6 } },
        .{ .fasta = ">s\nACGT\nACGT\nACGTAC", .reason = .wider_line, .expected = .{ .line_bases = 4, .line_bytes = 5 }, .observed = .{ .line_bases = 6, .line_bytes = 7 } },
        .{ .fasta = ">s\nAC GT\nACGT\n", .reason = .sequence_whitespace, .expected = null, .observed = .{ .line_bases = 4, .line_bytes = 6 } },
    };
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    for (cases) |case| {
        const path = try writeFastaArtifact(allocator, "nonuniform-offending-line", case.fasta);
        defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
        var failure: diagnostics.Failure = undefined;
        try expectIndexRunCode(io, path, true, .@"index.nonuniform_fai", &failure);
        const facts = failure.primary().?.details.@"index.nonuniform_fai";
        try std.testing.expectEqual(case.reason, facts.reason);
        try std.testing.expectEqual(case.expected, facts.expected);
        try std.testing.expectEqual(@as(?diagnostics.Geometry, case.observed), facts.observed);
    }
}

test "[integration] - [index diagnostics]: completes ZFI publication before returning success" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const path = try writeFastaArtifact(allocator, "index-result", ">empty\n>seq\nACGT\n>seq\nTT\n");
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{path});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
    var failure: diagnostics.Failure = undefined;
    const result = try main.indexer.runIndex(std.testing.allocator, io, .empty, path, .{}, &failure);
    try std.testing.expectEqual(@as(u32, 2), result.record_count);
    try std.testing.expectEqual(@as(?*const diagnostics.Diagnostic, null), failure.primary());
    try std.testing.expect(failure.complete and failure.work_complete);
    try std.testing.expectEqual(.published, failure.outputs.file.state);
    try std.testing.expectEqual(.succeeded, failure.outputs.file.final_flush);
    failure.reset(.get);
    var loaded = try main.index_format.loadIndex(allocator, io, path, .automatic, .on_access, &failure);
    defer loaded.deinit();
    try std.testing.expectEqual(@as(usize, 2), loaded.records.len());
    try std.testing.expectEqualStrings("seq", try nameAt(&loaded, 0));
    try std.testing.expectEqual(@as(?usize, 0), try findName(&loaded, "seq"));
}

test "[regression] - [fasta scanner]: empty buffers reject before reading or allocating" {
    const Context = struct {
        fn emit(_: *@This(), _: ScannedRecord) !void {
            return error.UnexpectedEmit;
        }
    };
    var context = Context{};
    var buffer: [0]u8 = .{};
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    var reader = std.Io.Reader.fixed(">name\nACGT\n");
    var failing = std.testing.FailingAllocator.init(std.testing.allocator, .{ .fail_index = 0 });

    try std.testing.expectError(error.InvalidArgument, main.fasta.scanRecords(failing.allocator(), &reader, &buffer, .{ .failure = &failure }, &context, Context.emit));
    try std.testing.expectEqual(diagnostics.Code.@"usage.invalid_option_value", failure.primary().?.code());
    try std.testing.expectEqual(diagnostics.Argument.read_buffer, failure.primary().?.details.@"usage.invalid_option_value".option);
    try std.testing.expectEqual(diagnostics.Expected.nonempty_buffer, failure.primary().?.details.@"usage.invalid_option_value".expected);
    try std.testing.expectEqual(@as(usize, 0), reader.seek);
    try std.testing.expectEqual(@as(usize, 0), failing.allocations);
    var writer: std.Io.Writer = .failing;
    try std.testing.expectError(error.InvalidArgument, main.indexer.scanFaiReader(failing.allocator(), &reader, &buffer, &writer, .{ .failure = &failure }));
}

test "[edge] - [index diagnostics]: rejects a FASTA modified before 1970" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const fasta_path = try writeFastaArtifact(allocator, "index-pre-epoch", ">a\nAC\n");
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta_path});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
    try std.Io.Dir.cwd().setTimestamps(io, fasta_path, .{ .modify_timestamp = .{ .new = .fromNanoseconds(-std.time.ns_per_s) } });

    var failure: diagnostics.Failure = undefined;
    try std.testing.expectError(error.InvalidIndex, main.indexer.runIndex(std.testing.allocator, io, .empty, fasta_path, .{}, &failure));
    const primary = failure.primary().?;
    try std.testing.expectEqual(diagnostics.Code.@"index.source_timestamp_out_of_range", primary.code());
    const details = primary.details.@"index.source_timestamp_out_of_range";
    try std.testing.expectEqual(@as(i128, -std.time.ns_per_s), details.timestamp_ns);
    try std.testing.expectEqual(@as(i128, 0), details.min_ns);
    try std.testing.expectEqual(@as(i128, std.math.maxInt(u64)), details.max_ns);
    try std.testing.expectError(error.FileNotFound, std.Io.Dir.cwd().statFile(io, zfi_path, .{}));
}

test "[failure] - [index loader]: a FIFO in place of a sidecar fails without waiting for a writer" {
    if (comptime builtin.os.tag != .linux) return error.SkipZigTest;
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const fasta_path = try writeFastaArtifact(allocator, "fifo-sidecar", ">a\nACGT\n");
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};

    const Case = struct { suffix: []const u8, code: diagnostics.Code };
    for ([_]Case{
        .{ .suffix = "zfi", .code = .@"io.invalid_path" },
        .{ .suffix = "fai", .code = .@"io.invalid_path" },
    }) |case| {
        const sidecar = try std.fmt.allocPrintSentinel(allocator, "{s}.{s}", .{ fasta_path, case.suffix }, 0);
        try std.testing.expectEqual(std.os.linux.E.SUCCESS, std.os.linux.errno(std.os.linux.mknodat(std.os.linux.AT.FDCWD, sidecar, std.os.linux.S.IFIFO | 0o600, 0)));
        defer std.Io.Dir.cwd().deleteFile(io, sidecar) catch {};
        for ([_]LoadMode{ .lookup_full_map, .stream, .on_access }) |mode| {
            try expectLoadFailure(std.testing.allocator, fasta_path, mode, case.code);
        }
        try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "validate", "--index", fasta_path }, case.code);
    }
}

test "[failure] - [index]: a FIFO or a directory as the FASTA names its kind in each command that needs a file" {
    if (comptime builtin.os.tag != .linux) return error.SkipZigTest;
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const fifo = try support.uniqueArtifactPath(allocator, "fifo-fasta", "fa");
    const fifo_z = try allocator.dupeZ(u8, fifo);
    try std.testing.expectEqual(std.os.linux.E.SUCCESS, std.os.linux.errno(std.os.linux.mknodat(std.os.linux.AT.FDCWD, fifo_z, std.os.linux.S.IFIFO | 0o600, 0)));
    defer std.Io.Dir.cwd().deleteFile(io, fifo) catch {};
    const directory = try support.uniqueArtifactPath(allocator, "directory-fasta", "fa");
    try std.Io.Dir.cwd().createDirPath(io, directory);
    defer std.Io.Dir.cwd().deleteDir(io, directory) catch {};
    const Case = struct { path: []const u8, reason: diagnostics.PathReason };
    for ([_]Case{ .{ .path = fifo, .reason = .not_regular_file }, .{ .path = directory, .reason = .directory } }) |case| {
        for ([_][]const []const u8{
            &.{ ZFASTA_BIN, "index", case.path },
            &.{ ZFASTA_BIN, "index", "--emit-fai", case.path },
            &.{ ZFASTA_BIN, "get", case.path, "a" },
            &.{ ZFASTA_BIN, "validate", "--index", case.path },
        }) |argv| try support.expectCliFailureCode(allocator, argv, .@"io.invalid_path");
        var failure: diagnostics.Failure = undefined;
        failure.reset(.get);
        try std.testing.expectError(error.Io, main.index_format.loadIndex(allocator, io, case.path, .automatic, .lookup_full_map, &failure));
        try std.testing.expectEqual(case.reason, failure.primary().?.details.@"io.invalid_path".reason);
    }
    for ([_][]const []const u8{
        &.{ ZFASTA_BIN, "validate", directory },
        &.{ ZFASTA_BIN, "stats", directory },
        &.{ ZFASTA_BIN, "stats", "--assembly", directory },
    }) |argv| try support.expectCliFailureCode(allocator, argv, .@"io.invalid_path");
}

test "[failure] - [index]: every command refuses gzip input, with or without an index beside it" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const data = "\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\x03ACGTACGTACGT";
    const path = try support.writeFastaArtifact(allocator, "gzip-input", data);
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{path});
    defer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};
    const output = try support.uniqueArtifactPath(allocator, "gzip-output", "fa");
    const report = try std.fmt.allocPrint(allocator, "INTERRUPTED {s}: no findings\ninterrupted: examined 0 bytes, 0 lines, 0 records, 0 symbols; nucleotide alphabet chosen from 0 symbols\n", .{path});
    for ([_]bool{ false, true }) |indexed| {
        if (indexed) try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = fai_path, .data = "a\t8\t10\t8\t9\n" });
        for ([_][]const []const u8{
            &.{ ZFASTA_BIN, "index", path },
            &.{ ZFASTA_BIN, "index", "--emit-fai", path },
            &.{ ZFASTA_BIN, "get", path, "a:1-4" },
            &.{ ZFASTA_BIN, "stats", path },
            &.{ ZFASTA_BIN, "validate", "--index", path },
        }) |argv| try support.expectCliFailureCode(allocator, argv, .@"input.unsupported_format");
        for ([_][]const []const u8{
            &.{ ZFASTA_BIN, "validate", path },
            &.{ ZFASTA_BIN, "validate", "--fix", "-o", output, path },
        }) |argv| try support.expectCliCodeResult(allocator, argv, 1, report, .@"input.unsupported_format");
        try std.testing.expectError(error.FileNotFound, std.Io.Dir.cwd().statFile(io, output, .{}));
    }
    try support.expectCliStdinResult(
        allocator,
        &.{ ZFASTA_BIN, "validate", "-" },
        data,
        1,
        "INTERRUPTED stdin: no findings\ninterrupted: examined 0 bytes, 0 lines, 0 records, 0 symbols; nucleotide alphabet chosen from 0 symbols\n",
        "error [input.unsupported_format] validate: \"stdin\" offset=0: Input uses a compressed format that is not accepted here. detected=gzip\nhint: Decompress it first, for example with gunzip.\n",
    );
}

fn expectStreamMatchesMapped(allocator: std.mem.Allocator, fasta_path: []const u8, selection: main.index_format.IndexSelection, scanned: []const ScannedRecord) !void {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.validate);
    var mapped = try main.index_format.loadIndex(allocator, io, fasta_path, selection, .on_access, &failure);
    defer mapped.deinit();
    const stream = try allocator.create(main.index_format.EntryStream);
    defer allocator.destroy(stream);
    try stream.open(allocator, io, fasta_path, selection, &failure);
    defer stream.close();
    try std.testing.expectEqual(scanned.len, mapped.records.len());
    for (scanned, 0..) |want, i| {
        const record = try recordAt(&mapped, i);
        try std.testing.expectEqual(want.seq_offset, record.seq_offset);
        try std.testing.expectEqual(want.seq_len, record.seq_len);
        try std.testing.expectEqualSlices(main.index_format.LineRun, want.side_table, record.side_table);
        try std.testing.expectEqualStrings(want.name, try nameAt(&mapped, i));
        const entry = (try stream.next()).?;
        try std.testing.expectEqual(@as(u64, i + 1), entry.ordinal);
        try std.testing.expectEqualDeep(record, entry.record);
        try std.testing.expectEqualStrings(if (selection == .fai) want.name else "", entry.name);
    }
    try std.testing.expectEqual(@as(?*const main.index_format.EntryStream.Entry, null), try stream.next());
}

test "[property] - [index loader]: an entry stream yields the mapped entries in order" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var prng = std.Random.DefaultPrng.init(0x1d5e_57ea);
    const random = prng.random();
    for (0..40) |_| {
        var data: std.ArrayList(u8) = .empty;
        const uniform = random.boolean();
        for (0..random.intRangeAtMost(usize, 1, 8)) |_| {
            try data.print(allocator, ">{s} d\n", .{([_][]const u8{ "a", "b", "chr1", "x" ** 65_000 })[random.uintLessThan(usize, if (random.uintLessThan(u8, 20) == 0) 4 else 3)]});
            const width = random.intRangeAtMost(usize, 1, 9);
            for (0..random.intRangeAtMost(usize, 1, 6)) |_| {
                const n = if (uniform) width else random.intRangeAtMost(usize, 1, 9);
                try data.appendNTimes(allocator, 'A', n);
                try data.appendSlice(allocator, if (random.uintLessThan(u8, 8) == 0 and !uniform) "\r\n" else "\n");
            }
        }
        const path = try writeFastaArtifact(allocator, "entry-stream", data.items);
        defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
        const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{path});
        defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
        try support.writeZfi(allocator, path, data.items);
        const scanned = try scanRecords(allocator, data.items);
        try expectStreamMatchesMapped(allocator, path, .{ .zfi = zfi_path }, scanned);
        var fai: std.Io.Writer.Allocating = .init(allocator);
        _ = scanFaiData(allocator, data.items, &fai.writer) catch |err| {
            try std.testing.expect(!uniform);
            try std.testing.expectEqual(error.InvalidIndex, err);
            try std.testing.expectEqual(diagnostics.Code.@"index.nonuniform_fai", try faiScanCode(allocator, data.items));
            continue;
        };
        const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{path});
        defer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};
        {
            const file = try std.Io.Dir.cwd().createFile(io, fai_path, .{});
            defer file.close(io);
            try std.Io.File.writeStreamingAll(file, io, fai.written());
        }
        try expectStreamMatchesMapped(allocator, path, .{ .fai = fai_path }, scanned);
    }
}

test "[edge] - [entry stream]: side tables are read in blocks, one longer than a block included" {
    const Counted = struct {
        var reads: usize = 0;
        fn read(userdata: ?*anyopaque, file: std.Io.File, data: []const []u8, offset: u64) std.Io.File.ReadPositionalError!usize {
            reads += 1;
            return io.vtable.fileReadPositional(userdata, file, data, offset);
        }
    };
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const data = ">odd\nACGT\n\nACGT\nAC\n" ** 2000 ++ ">long\n" ++ "ACGT\n\n" ** 4000 ++ ">odd\nACGT\n\nACGT\n" ** 2000;
    const fasta_path = try writeFastaArtifact(allocator, "stream-side-tables", data);
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta_path});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
    try support.writeZfi(allocator, fasta_path, data);
    try expectStreamMatchesMapped(allocator, fasta_path, .automatic, try scanRecords(allocator, data));

    var vtable = io.vtable.*;
    vtable.fileReadPositional = Counted.read;
    var failure: diagnostics.Failure = undefined;
    failure.reset(.validate);
    const stream = try allocator.create(main.index_format.EntryStream);
    try stream.open(allocator, .{ .userdata = io.userdata, .vtable = &vtable }, fasta_path, .automatic, &failure);
    defer stream.close();
    while (try stream.next()) |_| {}
    try std.testing.expect(Counted.reads < 40);
}

test "[integration] - [entry stream]: a .fai row longer than the read buffer streams like the mapped file" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const name = "n" ** main.indexer.MAX_INDEX_NAME_LEN;
    const data = ">" ++ name ++ "\nACGT\n>b\nAC\n";
    const fasta_path = try writeFastaArtifact(allocator, "fai-long-row", data);
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{fasta_path});
    const padding = "0" ** 200;
    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = fai_path, .data = name ++ "\t" ++ padding ++ "4\t65537\t4\t5\r\nb\t2\t65545\t2\t3\n" });
    defer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};
    try expectStreamMatchesMapped(allocator, fasta_path, .{ .fai = fai_path }, try scanRecords(allocator, data));
}

test "[property] - [fai loader]: a lookup returns the first row with that name, and an error its place" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var prng = std.Random.DefaultPrng.init(std.testing.random_seed);
    const random = prng.random();
    for ([_]usize{ 1, 2, 3, 7, 8, 9, 64, 65, 3000 }) |count| {
        errdefer std.debug.print("seed={d} rows={d}\n", .{ std.testing.random_seed, count });
        const fasta_path = try writeFastaArtifact(allocator, "fai-names", ">a\nACGT\n");
        defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
        const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{fasta_path});
        defer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};
        const bad = random.uintLessThan(usize, count);
        var rows: std.ArrayList(u8) = .empty;
        var names: std.ArrayList([]const u8) = .empty;
        var bad_place: diagnostics.Location = undefined;
        for (0..count) |i| {
            if (random.uintLessThan(u8, 5) == 0) try rows.appendNTimes(allocator, '\n', random.uintLessThan(usize, 3));
            const name = switch (random.uintLessThan(u8, 5)) {
                0 => "",
                1, 2 => try std.fmt.allocPrint(allocator, "dup{d}", .{random.uintLessThan(u8, 9)}),
                else => try std.fmt.allocPrint(allocator, "row {d}", .{i}),
            };
            if (i == bad) bad_place = .{ .offset = rows.items.len + name.len + 1, .line = std.mem.count(u8, rows.items, "\n") + 1, .column = name.len + 2 };
            try names.append(allocator, name);
            try rows.print(allocator, "{s}\t{s}\t3\t4\t5{s}", .{ name, if (i == bad) "x" else "4", if (i + 1 == count and random.boolean()) "" else "\n" });
        }
        try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = fai_path, .data = rows.items });
        var index = try support.loadIndex(std.testing.allocator, io, fasta_path, .on_access);
        defer index.deinit();
        try std.testing.expectEqual(count, index.records.len());
        var failure: diagnostics.Failure = undefined;
        for (names.items, 0..) |name, i| {
            const first = for (names.items, 0..) |candidate, at| {
                if (std.mem.eql(u8, candidate, name)) break at;
            } else unreachable;
            failure.reset(.get);
            try std.testing.expectEqual(first, (try index.findName(name, &failure)).?);
            try std.testing.expectEqualStrings(name, try index.recordName(i, &failure));
        }
        try std.testing.expectEqual(null, try index.findName("row", &failure));
        failure.reset(.get);
        try std.testing.expectError(error.InvalidIndex, index.checkedRecord(bad, &failure));
        const at = failure.primary().?.at;
        try std.testing.expectEqual(@as(?u64, bad + 1), at.record);
        try std.testing.expectEqual(bad_place, at.location);
    }
}

test "[edge] - [fai loader]: a name with the slot and the fingerprint of another is not taken for it" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const rows = 4000;
    const fingerprint_bits = 32 - 12;
    const slots = NameTable.slotCount(rows + 1);
    var seen: std.AutoHashMapUnmanaged(u64, u32) = .empty;
    var number: u32 = 0;
    const twin = while (true) : (number += 1) {
        var name: [16]u8 = undefined;
        const hash = NameTable.hash(try std.fmt.bufPrint(&name, "{d}", .{number}));
        const slot: u64 = @intCast((@as(u128, hash) * slots) >> 64);
        const entry = try seen.getOrPut(allocator, (slot << fingerprint_bits) | (hash & ((1 << fingerprint_bits) - 1)));
        if (entry.found_existing) break entry.value_ptr.*;
        entry.value_ptr.* = number;
    };
    const fasta_path = try writeFastaArtifact(allocator, "fai-twins", ">a\nACGT\n");
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{fasta_path});
    defer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};
    var text: std.ArrayList(u8) = .empty;
    try text.print(allocator, "{d}\t4\t3\t4\t5\n", .{twin});
    for (1..rows) |i| try text.print(allocator, "row{d}\t4\t3\t4\t5\n", .{i});
    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = fai_path, .data = text.items });
    var index = try support.loadIndex(std.testing.allocator, io, fasta_path, .on_access);
    defer index.deinit();
    var failure: diagnostics.Failure = undefined;
    try std.testing.expectEqual(0, try index.findName(try std.fmt.allocPrint(allocator, "{d}", .{twin}), &failure));
    try std.testing.expectEqual(null, try index.findName(try std.fmt.allocPrint(allocator, "{d}", .{number}), &failure));
}

test "[property] - [zfi name table]: every lookup returns the first record with that name" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var prng = std.Random.DefaultPrng.init(0x5a46_4954);
    const random = prng.random();
    for ([_]usize{ 1, 2, 3, 4, 7, 8, 9, 63, 64, 65, 1000 }) |count| {
        var fasta: std.ArrayList(u8) = .empty;
        var first: std.StringHashMapUnmanaged(usize) = .empty;
        for (0..count) |i| {
            var buffer: [32]u8 = undefined;
            const name = switch (random.uintLessThan(u8, 4)) {
                0 => "",
                1 => try std.fmt.bufPrint(&buffer, "dup{d}", .{random.uintLessThan(u8, 5)}),
                else => try std.fmt.bufPrint(&buffer, "name-{d}", .{i}),
            };
            const owned = try allocator.dupe(u8, name);
            const entry = try first.getOrPut(allocator, owned);
            if (!entry.found_existing) entry.value_ptr.* = i;
            try fasta.print(allocator, ">{s}\nACGT\n", .{owned});
        }
        var file = try ZfiFile.create(allocator, "zfi-name-table", fasta.items);
        defer file.remove();
        var taken: usize = 0;
        var blocks = std.mem.window(u8, file.section("NAME").?, 512, 512);
        while (blocks.next()) |block| for (std.mem.bytesAsSlice(u32, block[8..])) |slot| {
            taken += @intFromBool(slot != 0);
        };
        try std.testing.expectEqual(first.count(), taken);
        for (load_modes[0..2]) |mode| {
            var loaded = try support.loadIndex(std.testing.allocator, io, file.fasta_path, mode);
            defer loaded.deinit();
            var failure: diagnostics.Failure = undefined;
            failure.reset(.get);
            var names = first.iterator();
            while (names.next()) |entry| {
                try std.testing.expectEqual(@as(?usize, entry.value_ptr.*), try loaded.findName(entry.key_ptr.*, &failure));
            }
            try std.testing.expectEqual(@as(?usize, null), try loaded.findName("absent", &failure));
        }
    }
}

test "[failure] - [zfi loader]: a failed read names the file, the place and the cause" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var data = std.Io.Writer.Allocating.init(allocator);
    for (0..3000) |i| try data.writer.print(">name-{d}\nACG\nT\nAC\n", .{i});
    var file = try ZfiFile.create(allocator, "zfi-failed-reads", data.written());
    defer file.remove();
    const Fault = struct {
        var broken: ?std.Io.File.Handle = null;
        var short = false;

        fn read(userdata: ?*anyopaque, source: std.Io.File, buffers: []const []u8, offset: u64) std.Io.File.ReadPositionalError!usize {
            if (broken == source.handle) return if (short) 0 else error.InputOutput;
            return std.testing.io.vtable.fileReadPositional(userdata, source, buffers, offset);
        }
    };
    var vtable = io.vtable.*;
    vtable.fileReadPositional = Fault.read;
    const faulty_io = std.Io{ .userdata = io.userdata, .vtable = &vtable };
    const name = "name-2900";
    const records = 120 + 16 * 2900;
    const names = @intFromPtr(file.section("NAME").?.ptr) - @intFromPtr(file.bytes.ptr);
    const slots = NameTable.slotCount(3000);
    const block: u64 = @intCast(((@as(u128, NameTable.hash(name)) * slots) >> 64) / 126);
    for ([_]bool{ false, true }) |short| {
        for ([_]struct { lookup: enum { find, record, name }, source: diagnostics.SourceId, offset: u64 }{
            .{ .lookup = .find, .source = .zfi, .offset = names + 512 * block },
            .{ .lookup = .record, .source = .zfi, .offset = records },
            .{ .lookup = .name, .source = .fasta, .offset = (try scanRecords(allocator, data.written()))[2900].header_offset },
        }) |case| {
            Fault.broken = null;
            Fault.short = short;
            var failure: diagnostics.Failure = undefined;
            failure.reset(.get);
            var index = try main.index_format.loadIndex(std.testing.allocator, faulty_io, file.fasta_path, .automatic, .{ .requested = &.{name} }, &failure);
            defer index.deinit();
            Fault.broken = if (case.source == .zfi) index.zfi.?.file.handle else index.fasta_file.handle;
            if (case.lookup == .name) _ = try index.checkedRecord(2900, &failure);
            try std.testing.expectError(error.Io, switch (case.lookup) {
                .find => if (index.findName(name, &failure)) |_| {} else |err| err,
                .record => if (index.checkedRecord(2900, &failure)) |_| {} else |err| err,
                .name => if (index.recordName(2900, &failure)) |_| {} else |err| err,
            });
            const primary = failure.primary().?;
            try std.testing.expectEqual(diagnostics.Stage.read, primary.stage);
            try std.testing.expectEqual(case.source, primary.at.source.?);
            try std.testing.expectEqual(@as(?u64, case.offset), primary.at.location.offset);
            try std.testing.expectEqual(if (short) diagnostics.Code.@"io.unexpected_eof" else .@"io.read_failed", primary.code());
            if (!short) try std.testing.expectEqual(@as(anyerror, error.InputOutput), primary.cause.?.zig);
        }
    }
}

test "[property] - [zfi name table]: claims agree with one lookup at a time" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var prng = std.Random.DefaultPrng.init(0x7072_6566);
    const random = prng.random();
    var fasta: std.ArrayList(u8) = .empty;
    var requests: std.ArrayList([]const u8) = .empty;
    for (0..3000) |i| {
        var buffer: [32]u8 = undefined;
        const name = try allocator.dupe(u8, switch (random.uintLessThan(u8, 5)) {
            0 => "",
            1 => try std.fmt.bufPrint(&buffer, "dup{d}", .{random.uintLessThan(u8, 40)}),
            else => try std.fmt.bufPrint(&buffer, "name-{d}", .{i}),
        });
        try fasta.print(allocator, ">{s}\n{s}", .{ name, if (i % 5 == 0) "ACG\nTACGT\nA\n" else "ACGT\nACGT\nA\n" });
        if (random.boolean()) try requests.append(allocator, name);
    }
    for (0..200) |i| try requests.append(allocator, try std.fmt.allocPrint(allocator, "absent-{d}", .{i}));
    random.shuffle([]const u8, requests.items);
    var file = try ZfiFile.create(allocator, "zfi-claims", fasta.items);
    defer file.remove();

    var full = try support.loadIndex(std.testing.allocator, io, file.fasta_path, .on_access);
    defer full.deinit();
    const owners = try allocator.alloc(u32, requests.items.len);
    const claims = try allocator.alloc(main.index_format.NameClaim, requests.items.len);
    var buffer: [64 * 1024]u8 = undefined;
    for ([_]usize{ 8192, buffer.len }) |window| {
        var lazy = try support.loadIndex(std.testing.allocator, io, file.fasta_path, .{ .requested = &.{} });
        defer lazy.deinit();
        for (owners, 0..) |*owner, i| owner.* = @intCast(i);
        @memset(claims, .{});
        try lazy.claimNames(allocator, Names{ .all = requests.items }, owners, claims, buffer[0..window]);
        for (requests.items, owners) |name, owner| {
            try std.testing.expectEqualStrings(name, requests.items[owner]);
            const expected = try findName(&full, name);
            var claim = claims[owner];
            try std.testing.expect(claim.state == .by_hash or claim.state == .missing);
            if (claim.state == .by_hash) {
                var failure: diagnostics.Failure = undefined;
                failure.reset(.get);
                try std.testing.expectEqualDeep(try recordAt(&full, claim.ordinal), try lazy.claimedRecord(claim, &failure));
                try lazy.settleClaim(&claim, name, "", 0, &failure);
            }
            try std.testing.expectEqual(expected, if (claim.state == .missing) null else @as(usize, claim.ordinal));
        }

        var hashes: std.ArrayList(u64) = .empty;
        for (requests.items, claims, owners) |name, _, owner| {
            if (claims[owner].state == .by_hash) try hashes.append(allocator, NameTable.hash(name));
        }
        const starts = try allocator.alloc(u64, hashes.items.len);
        const keys = try allocator.alloc(u64, 2 * starts.len);
        for ([_]u64{ 1, 9 }) |start| {
            @memset(starts, start);
            try std.testing.expect(lazy.reaches(hashes.items, starts, keys[0..starts.len], keys[starts.len..], buffer[0..window]));
            const at = random.uintLessThan(usize, starts.len);
            starts[at] = 10;
            try std.testing.expect(!lazy.reaches(hashes.items, starts, keys[0..starts.len], keys[starts.len..], buffer[0..window]));
            starts[at] = start;
            const kept = hashes.items[at];
            hashes.items[at] = NameTable.hash("absent-0");
            try std.testing.expect(!lazy.reaches(hashes.items, starts, keys[0..starts.len], keys[starts.len..], buffer[0..window]));
            hashes.items[at] = kept;
        }
    }
}

test "[edge] - [zfi name table]: names that share every bit the table keeps, or their whole hash, are told apart by their headers" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    inline for (.{ .{ "n27665", "n143839" }, .{ "XDB0Y33", "ES1RJMDY" } }, .{ false, true }) |names, same_hash| {
        const twins = [_][]const u8{ names[0], names[1] };
        const kept = [_]u64{ NameTable.hash(twins[0]), NameTable.hash(twins[1]) };
        try std.testing.expect((kept[0] == kept[1]) == same_hash and kept[0] >> 62 == kept[1] >> 62 and kept[0] << 34 == kept[1] << 34);
        const eight = ">" ++ names[0] ++ "\nAAAAAAAA\n";
        const four = ">" ++ names[1] ++ "\nCCCC\n";
        for ([_][]const u8{ eight ++ four ++ ">z\nGG\n", four ++ eight ++ ">z\nGG\n" }, [_][2]u32{ .{ 0, 1 }, .{ 1, 0 } }) |data, ordinals| {
            var file = try ZfiFile.create(allocator, "zfi-twins", data);
            defer file.remove();
            for (load_modes[0..2]) |mode| {
                var index = try support.loadIndex(std.testing.allocator, io, file.fasta_path, mode);
                defer index.deinit();
                for (twins, ordinals) |name, ordinal| try std.testing.expectEqual(@as(?usize, ordinal), try findName(&index, name));
                var owners: [2]u32 = .{ 0, 1 };
                var claims: [2]main.index_format.NameClaim = @splat(.{});
                var buffer: [8192]u8 = undefined;
                try index.claimNames(allocator, Names{ .all = &twins }, &owners, &claims, &buffer);
                for (twins, &claims, ordinals) |name, *claim, ordinal| {
                    try std.testing.expectEqual(.by_hash, claim.state);
                    try std.testing.expectEqual(@as(u32, 0), claim.ordinal);
                    var failure: diagnostics.Failure = undefined;
                    failure.reset(.get);
                    try index.settleClaim(claim, name, "", 0, &failure);
                    try std.testing.expectEqual(.proven, claim.state);
                    try std.testing.expectEqual(ordinal, claim.ordinal);
                }
                var keys: [2]u64 = undefined;
                var scratch: [2]u64 = undefined;
                try std.testing.expectEqual(!same_hash or ordinals[0] == 0, index.reaches(&kept, &.{ 8, 4 }, &keys, &scratch, &buffer));
                try std.testing.expect(!index.reaches(&kept, &.{ 9, 4 }, &keys, &scratch, &buffer));
            }

            const rows = (names[1] ++ "\t0\t2\n") ** 20 ++ (names[0] ++ "\t5\t8\n") ** 20 ++ (names[1] ++ "\t2\t4\n") ** 3;
            const bed = try std.fmt.allocPrint(allocator, "{s}.bed", .{file.fasta_path});
            defer std.Io.Dir.cwd().deleteFile(io, bed) catch {};
            try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = bed, .data = rows });
            try support.expectCliSuccess(allocator, &.{ ZFASTA_BIN, "get", file.fasta_path, "--bed", bed }, (">" ++ names[1] ++ ":1-2\nCC\n") ** 20 ++ (">" ++ names[0] ++ ":6-8\nAAA\n") ** 20 ++ (">" ++ names[1] ++ ":3-4\nCC\n") ** 3);
            try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = bed, .data = "z\t0\t1\n" ** 2 ++ names[1] ++ "\t5\t7\n" ++ rows ++ "absent\t0\t1\n" });
            try support.expectCliFailure(allocator, &.{ ZFASTA_BIN, "get", file.fasta_path, "--bed", bed }, 1, try std.fmt.allocPrint(allocator, "error [request.start_after_sequence] get: {s}:3 request=3: Request start exceeds the indexed sequence length. start=6 sequence_length=4\nhint: Choose a start inside the record.\n", .{try support.textLabel(allocator, bed)}));
        }

        var alone = try ZfiFile.create(allocator, "zfi-one-twin", eight);
        defer alone.remove();
        var index = try support.loadIndex(std.testing.allocator, io, alone.fasta_path, .on_access);
        defer index.deinit();
        try std.testing.expectEqual(null, try findName(&index, twins[1]));
    }
}

test "[failure] - [zfi name table]: an intact slot that names no record is damage" {
    const allocator = std.testing.allocator;
    var file = try ZfiFile.create(allocator, "zfi-slot", ">a\nACGT\n>b\nGG\n>c\nT\n");
    defer file.remove();
    const slots = file.section("NAME").?[8..];
    for (0..slots.len / 4) |slot| {
        const value = std.mem.readInt(u32, slots[slot * 4 ..][0..4], .little);
        if (value != 0) std.mem.writeInt(u32, slots[slot * 4 ..][0..4], value & ~@as(u32, 0b11), .little);
    }
    file.sealNameBlock(0);
    try file.save();
    for (load_modes[0..2]) |mode| {
        var index = try support.loadIndex(allocator, io, file.fasta_path, mode);
        defer index.deinit();
        var claims: [1]main.index_format.NameClaim = @splat(.{});
        var owners: [1]u32 = .{0};
        var buffer: [8192]u8 = undefined;
        var arena = std.heap.ArenaAllocator.init(allocator);
        defer arena.deinit();
        try index.claimNames(arena.allocator(), Names{ .all = &.{"a"} }, &owners, &claims, &buffer);
        try std.testing.expectEqual(.unknown, claims[0].state);
        var keys: [2]u64 = undefined;
        try std.testing.expect(!index.reaches(&.{NameTable.hash("a")}, &.{1}, keys[0..1], keys[1..], &buffer));
        var failure: diagnostics.Failure = undefined;
        failure.reset(.get);
        try std.testing.expectError(error.InvalidIndex, index.findName("a", &failure));
        try std.testing.expectEqual(diagnostics.Section.name_table, failure.primary().?.details.@"index.checksum_mismatch".section);
        try std.testing.expectEqual(@as(?u64, 120 + 48), failure.primary().?.at.location.offset);
    }
}

test "[failure] - [zfi name table]: claims leave damage to the lookup that reaches it" {
    const allocator = std.testing.allocator;
    var file = try ZfiFile.create(allocator, "zfi-claims-damage", ">a\nACG\nTACGT\nA\n>b\nGG\nGGG\nG\n>c\nT\n");
    defer file.remove();
    const original = try allocator.dupe(u8, file.bytes);
    defer allocator.free(original);
    const names = [_][]const u8{ "a", "b", "c", "absent" };
    for ([_]struct { damage: enum { record, side_table, side_table_offset }, code: diagnostics.Code, section: diagnostics.Section }{
        .{ .damage = .record, .code = .@"index.checksum_mismatch", .section = .records },
        .{ .damage = .side_table, .code = .@"index.checksum_mismatch", .section = .side_tables },
        .{ .damage = .side_table_offset, .code = .@"index.truncated", .section = .side_tables },
    }) |case| {
        @memcpy(file.bytes, original);
        const record = file.section("RECS").?[16..32];
        switch (case.damage) {
            .record => record[0] ^= 1,
            .side_table => file.section("SIDE").?[88 + 16] ^= 1,
            .side_table_offset => record[0..16].* = std.mem.toBytes(main.index_format.ZfiRecord.encode(.{ .header_offset = 16, .seq_len = 6, .shape = .{ .side_table = 1 << 32 } }).?),
        }
        try file.save();
        var lazy = try support.loadIndex(allocator, io, file.fasta_path, .{ .requested = &.{} });
        defer lazy.deinit();
        var arena = std.heap.ArenaAllocator.init(allocator);
        defer arena.deinit();
        var owners: [names.len]u32 = .{ 0, 1, 2, 3 };
        var claims: [names.len]main.index_format.NameClaim = @splat(.{});
        var buffer: [8192]u8 = undefined;
        try lazy.claimNames(arena.allocator(), Names{ .all = &names }, &owners, &claims, &buffer);
        var failure: diagnostics.Failure = undefined;
        failure.reset(.get);
        try std.testing.expectEqual(.missing, claims[3].state);
        try std.testing.expectEqual(@as(u64, 9), (try lazy.claimedRecord(claims[0], &failure)).seq_len);
        try std.testing.expectEqual(@as(u64, 1), (try lazy.claimedRecord(claims[2], &failure)).seq_len);
        var keys: [2]u64 = undefined;
        try std.testing.expectEqual(case.damage != .record, lazy.reaches(&.{NameTable.hash("b")}, &.{2}, keys[0..1], keys[1..], &buffer));
        if (case.damage == .record) {
            try std.testing.expectEqual(.unknown, claims[1].state);
            try std.testing.expectError(error.InvalidIndex, lazy.findName("b", &failure));
        } else {
            try std.testing.expectEqual(.by_hash, claims[1].state);
            try std.testing.expectError(error.InvalidIndex, lazy.claimedRecord(claims[1], &failure));
        }
        const primary = failure.primary().?;
        try std.testing.expectEqual(case.code, primary.code());
        try std.testing.expectEqual(@as(?u64, 2), primary.at.record);
        try std.testing.expectEqual(case.section, switch (primary.details) {
            .@"index.checksum_mismatch" => |facts| facts.section,
            .@"index.truncated" => |facts| facts.section,
            else => return error.UnexpectedDiagnostic,
        });
    }
}

test "[edge] - [zfi name table]: lookups compare names longer than one read" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const long = try allocator.alloc(u8, main.indexer.MAX_INDEX_NAME_LEN);
    @memset(long, 'n');
    const near = try allocator.dupe(u8, long);
    near[near.len - 1] = 'm';
    var file = try ZfiFile.create(allocator, "zfi-long-lookup", try std.fmt.allocPrint(allocator, ">{s}\nACGT\n>{s} text\nGG\n", .{ near, long }));
    defer file.remove();
    for (load_modes[0..2]) |mode| {
        var index = try support.loadIndex(std.testing.allocator, io, file.fasta_path, mode);
        defer index.deinit();
        try std.testing.expectEqual(@as(?usize, 1), try findName(&index, long));
        try std.testing.expectEqual(@as(?usize, 0), try findName(&index, near));
        try std.testing.expectEqual(@as(?usize, null), try findName(&index, long[1..]));
        try std.testing.expectEqualStrings(long, try nameAt(&index, 1));
    }
}
