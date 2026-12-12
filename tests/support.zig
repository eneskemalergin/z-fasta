//! Shared test mechanics for command suites.

const std = @import("std");
const builtin = @import("builtin");
const main = @import("main");
const diagnostics = main.index_format.diagnostics;

const test_options = @import("test_options");
pub const ZFASTA_BIN = if (std.fs.path.isAbsolute(test_options.binary_path)) test_options.binary_path else test_options.build_root ++ std.fs.path.sep_str ++ test_options.binary_path;

pub fn loadIndex(allocator: std.mem.Allocator, io: std.Io, fasta_path: []const u8, mode: main.index_format.LoadMode) diagnostics.Error!main.index_format.LoadedIndex {
    var failure: diagnostics.Failure = undefined;
    failure.reset(if (mode == .stats_scan) .stats else .get);
    return main.index_format.loadIndex(allocator, io, fasta_path, .automatic, mode, &failure);
}

pub fn expectCliResult(
    allocator: std.mem.Allocator,
    argv: []const []const u8,
    exit_code: u8,
    expected_stdout: []const u8,
    expected_stderr: []const u8,
) !void {
    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    const result = try std.process.run(allocator, threaded.io(), .{
        .argv = argv,
        .stdout_limit = .limited(128 * 1024),
        .stderr_limit = .limited(64 * 1024),
    });
    defer allocator.free(result.stdout);
    defer allocator.free(result.stderr);

    switch (result.term) {
        .exited => |code| try std.testing.expectEqual(exit_code, code),
        else => return error.ChildProcessFailed,
    }
    try std.testing.expectEqualStrings(expected_stdout, result.stdout);
    try std.testing.expectEqualStrings(expected_stderr, result.stderr);
}

pub fn expectCliStdinResult(
    allocator: std.mem.Allocator,
    argv: []const []const u8,
    stdin: []const u8,
    exit_code: u8,
    expected_stdout: []const u8,
    expected_stderr: []const u8,
) !void {
    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    const io = threaded.io();
    var child = try std.process.spawn(io, .{ .argv = argv, .stdin = .pipe, .stdout = .pipe, .stderr = .pipe });
    defer child.kill(io);
    const Feeder = struct {
        fn run(feed_io: std.Io, file: std.Io.File, bytes: []const u8) void {
            file.writeStreamingAll(feed_io, bytes) catch {};
            file.close(feed_io);
        }
    };
    const feeder = try std.Thread.spawn(.{}, Feeder.run, .{ io, child.stdin.?, stdin });
    child.stdin = null;
    var multi_reader_buffer: std.Io.File.MultiReader.Buffer(2) = undefined;
    var multi_reader: std.Io.File.MultiReader = undefined;
    multi_reader.init(allocator, io, multi_reader_buffer.toStreams(), &.{ child.stdout.?, child.stderr.? });
    defer multi_reader.deinit();
    try multi_reader.fillRemaining(.none);
    feeder.join();
    try multi_reader.checkAnyError();
    try std.testing.expectEqual(std.process.Child.Term{ .exited = exit_code }, try child.wait(io));
    const stdout = try multi_reader.toOwnedSlice(0);
    defer allocator.free(stdout);
    const stderr = try multi_reader.toOwnedSlice(1);
    defer allocator.free(stderr);
    try std.testing.expectEqualStrings(expected_stdout, stdout);
    try std.testing.expectEqualStrings(expected_stderr, stderr);
}

pub fn expectCliFailure(
    allocator: std.mem.Allocator,
    argv: []const []const u8,
    exit_code: u8,
    expected_stderr: []const u8,
) !void {
    try expectCliResult(allocator, argv, exit_code, "", expected_stderr);
}

pub fn expectDiagnostic(allocator: std.mem.Allocator, bytes: []const u8, code: main.index_format.diagnostics.Code) !void {
    const parsed = try std.json.parseFromSlice(std.json.Value, allocator, bytes, .{});
    defer parsed.deinit();
    const object = parsed.value.object;
    try std.testing.expectEqualStrings("0.5.0-1", object.get("catalog_revision").?.string);
    try std.testing.expectEqualStrings("failure", object.get("kind").?.string);
    try std.testing.expect(!object.get("accepted").?.bool);
    try std.testing.expect(!object.get("operation").?.object.get("complete").?.bool);
    const primary = object.get("failure").?.object.get("primary").?.object;
    try std.testing.expectEqualStrings(@tagName(code), primary.get("code").?.string);
    try std.testing.expectEqualStrings("error", primary.get("severity").?.string);
    try std.testing.expectEqualStrings(@tagName(main.index_format.diagnostics.metadata(code).category), primary.get("category").?.string);
}

pub fn expectCliCodeResult(allocator: std.mem.Allocator, argv: []const []const u8, exit_code: u8, stdout: []const u8, code: main.index_format.diagnostics.Code) !void {
    const args = try allocator.alloc([]const u8, argv.len + 1);
    defer allocator.free(args);
    @memcpy(args[0..argv.len], argv);
    args[argv.len] = "--error-format=json";
    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    const result = try std.process.run(allocator, threaded.io(), .{ .argv = args, .stdout_limit = .limited(128 * 1024), .stderr_limit = .limited(64 * 1024) });
    defer allocator.free(result.stdout);
    defer allocator.free(result.stderr);
    switch (result.term) {
        .exited => |status| try std.testing.expectEqual(exit_code, status),
        else => return error.ChildProcessFailed,
    }
    try std.testing.expectEqualStrings(stdout, result.stdout);
    try expectDiagnostic(allocator, result.stderr, code);
}

pub fn expectCliFailureCode(allocator: std.mem.Allocator, argv: []const []const u8, code: main.index_format.diagnostics.Code) !void {
    try expectCliCodeResult(allocator, argv, 1, "", code);
}

pub fn expectCliSuccess(
    allocator: std.mem.Allocator,
    argv: []const []const u8,
    expected_stdout: []const u8,
) !void {
    try expectCliResult(allocator, argv, 0, expected_stdout, "");
}

pub fn expectUnknownOptionRejected(
    allocator: std.mem.Allocator,
    argv: []const []const u8,
    unknown: []const u8,
) !void {
    const expected = try std.fmt.allocPrint(allocator, "error [usage.unknown_option] {s}: Unknown option. option=\"{s}\"\nhint: Correct the command arguments; use --help for accepted options.\n", .{ argv[1], unknown });
    defer allocator.free(expected);
    try expectCliFailure(allocator, argv, 1, expected);
}

pub fn textLabel(allocator: std.mem.Allocator, path: []const u8) ![]u8 {
    if (path.len <= 48) return std.fmt.allocPrint(allocator, "\"{s}\"", .{path});
    return std.fmt.allocPrint(allocator, "...\"{s}\" ({d} bytes)", .{ path[path.len - 48 ..], path.len });
}

pub fn uniqueArtifactPath(allocator: std.mem.Allocator, stem: []const u8, ext: []const u8) ![]u8 {
    const io = std.testing.io;
    try std.Io.Dir.cwd().createDirPath(io, "zig-cache/test-artifacts");
    var nonce_bytes: [16]u8 = undefined;
    io.random(&nonce_bytes);
    const nonce = std.mem.readInt(u128, &nonce_bytes, .little);
    return std.fmt.allocPrint(allocator, "zig-cache/test-artifacts/{s}-{x}.{s}", .{ stem, nonce, ext });
}

pub fn writeFastaArtifact(allocator: std.mem.Allocator, stem: []const u8, data: []const u8) ![]u8 {
    const io = std.testing.io;
    const path = try uniqueArtifactPath(allocator, stem, "fa");
    errdefer allocator.free(path);
    errdefer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    const file = try std.Io.Dir.cwd().createFile(io, path, .{});
    defer file.close(io);
    try std.Io.File.writeStreamingAll(file, io, data);
    return path;
}

pub fn writeZfi(allocator: std.mem.Allocator, fasta_path: []const u8, data: []const u8) !void {
    var file = try ZfiFile.create(allocator, "indexed-copy", data);
    defer file.remove();
    std.mem.writeInt(u64, file.bytes[16..24], try statMtimeNs(fasta_path), .little);
    file.sealFront();
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta_path});
    defer allocator.free(zfi_path);
    try std.Io.Dir.cwd().writeFile(std.testing.io, .{ .sub_path = zfi_path, .data = file.bytes });
}

pub const ZfiFile = struct {
    allocator: std.mem.Allocator,
    fasta_path: []u8,
    zfi_path: []u8,
    bytes: []u8,

    pub fn create(allocator: std.mem.Allocator, stem: []const u8, data: []const u8) !ZfiFile {
        const io = std.testing.io;
        const fasta_path = try writeFastaArtifact(allocator, stem, data);
        errdefer allocator.free(fasta_path);
        errdefer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
        const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta_path});
        errdefer allocator.free(zfi_path);
        errdefer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
        var failure: diagnostics.Failure = undefined;
        _ = try main.indexer.runIndex(allocator, io, .empty, fasta_path, .{}, &failure);
        return .{ .allocator = allocator, .fasta_path = fasta_path, .zfi_path = zfi_path, .bytes = try readRequiredFile(allocator, zfi_path) };
    }

    pub fn remove(self: *ZfiFile) void {
        const cwd = std.Io.Dir.cwd();
        cwd.deleteFile(std.testing.io, self.fasta_path) catch {};
        cwd.deleteFile(std.testing.io, self.zfi_path) catch {};
        self.allocator.free(self.fasta_path);
        self.allocator.free(self.zfi_path);
        self.allocator.free(self.bytes);
    }

    pub fn save(self: *const ZfiFile) !void {
        try std.Io.Dir.cwd().writeFile(std.testing.io, .{ .sub_path = self.zfi_path, .data = self.bytes });
    }

    fn checkOffset(self: *const ZfiFile) usize {
        return 32 + 16 * std.mem.readInt(u32, self.bytes[24..28], .little);
    }

    pub fn section(self: *const ZfiFile, tag: *const [4]u8) ?[]u8 {
        var start: u64 = self.checkOffset() + 8;
        var entry: usize = 32;
        while (entry < self.checkOffset()) : (entry += 16) {
            const len = std.mem.readInt(u64, self.bytes[entry + 8 ..][0..8], .little);
            if (std.mem.eql(u8, self.bytes[entry..][0..4], tag)) return self.bytes[@intCast(start)..][0..@intCast(len)];
            start = std.mem.alignForward(u64, start + len, 8);
        }
        return null;
    }

    fn seal(bytes: []u8, seed: u64, start: usize, end: usize, at: usize) void {
        std.mem.writeInt(u64, bytes[at..][0..8], std.hash.XxHash3.hash(seed, bytes[start..end]), .little);
    }

    pub fn sealFront(self: *ZfiFile) void {
        seal(self.bytes, 0, 0, self.checkOffset(), self.checkOffset());
    }

    pub fn sealSideTable(self: *ZfiFile, offset: usize) void {
        const table = self.section("SIDE").?[offset..];
        const runs = std.mem.readInt(u64, table[8..16], .little);
        seal(table, runs, 16, @intCast(16 + 24 * runs), 0);
    }

    pub fn sealSection(self: *ZfiFile, tag: *const [4]u8) void {
        const bytes = self.section(tag).?;
        seal(bytes, 0, 8, bytes.len, 0);
    }

    pub fn sealNameBlock(self: *ZfiFile, block: usize) void {
        const table = self.section("NAME").?[block * 512 ..];
        seal(table, block, 8, @min(512, table.len), 0);
    }
};

pub fn captureExtractRegion(
    allocator: std.mem.Allocator,
    fasta_path: []const u8,
    region: []const u8,
) ![]u8 {
    var index = try loadIndex(allocator, std.testing.io, fasta_path, .lookup_full_map);
    defer index.deinit();

    var output = std.Io.Writer.Allocating.init(allocator);
    errdefer output.deinit();
    var failure: main.index_format.diagnostics.Failure = undefined;
    try main.getter.extractRegion(&index, region, &output.writer, &failure);
    return output.toOwnedSlice();
}

pub fn statMtimeNs(path: []const u8) !u64 {
    const io = std.testing.io;
    const file = try std.Io.Dir.cwd().openFile(io, path, .{});
    defer file.close(io);
    return main.index_format.timestampToNs((try file.stat(io)).mtime);
}

pub fn readRequiredFile(allocator: std.mem.Allocator, path: []const u8) ![]u8 {
    const io = std.testing.io;
    const file = std.Io.Dir.cwd().openFile(io, path, .{}) catch |err| switch (err) {
        error.FileNotFound => {
            std.debug.print("required test fixture missing: {s}\n", .{path});
            return error.RequiredFixtureMissing;
        },
        else => |e| return e,
    };
    defer file.close(io);
    const stat = try file.stat(io);
    const size = std.math.cast(usize, stat.size) orelse return error.FileTooBig;
    const data = try allocator.alloc(u8, size);
    errdefer allocator.free(data);
    const bytes_read = try file.readPositionalAll(io, data, 0);
    if (bytes_read != data.len) return error.UnexpectedEndOfFile;
    return data;
}

pub fn fuzzSeed(comptime data: []const u8, comptime choices: []const u64) []const u8 {
    return comptime seed: {
        var bytes: []const u8 = std.mem.asBytes(&std.mem.nativeToLittle(u32, data.len)) ++ data;
        for (choices) |choice| bytes = bytes ++ std.mem.asBytes(&std.mem.nativeToLittle(u64, choice));
        break :seed bytes;
    };
}

pub fn expectCompressed(data: []const u8, err: anyerror) !void {
    try std.testing.expectEqual(error.InvalidFasta, err);
    try std.testing.expect(diagnostics.compressedInput(data) != null);
}
