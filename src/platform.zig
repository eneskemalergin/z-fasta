//! Read-only file mapping, opening an input without waiting on a FIFO, and temporary files: the
//! POSIX calls the commands share. A descriptor opened without waiting then blocks as `openFile`'s
//! does. A temporary file is made in the first of TMPDIR, TEMP, TMP, /var/tmp, /tmp, and the
//! working directory that takes it, for its owner alone, and loses its name at once, so a killed
//! run leaves nothing behind.

const std = @import("std");
const builtin = @import("builtin");

const diagnostics = @import("diagnostics");

comptime {
    if (builtin.os.tag == .windows) @compileError("z-fasta supports Linux and macOS; on Windows, run the Linux build through WSL");
}

pub const MappedBytes = []align(std.heap.page_size_min) const u8;

pub fn mapFileReadOnly(io: std.Io, file: std.Io.File, len: usize) std.Io.File.MemoryMap.CreateError!std.Io.File.MemoryMap {
    return file.createMemoryMap(io, .{
        .len = len,
        .protection = .{ .read = true, .write = false },
        .populate = false,
    });
}

pub const OpenWithoutWaitingError = std.posix.OpenError || std.posix.UnexpectedError;

pub fn openWithoutWaiting(io: std.Io, path: []const u8) OpenWithoutWaitingError!std.Io.File {
    const handle = try std.posix.openat(std.posix.AT.FDCWD, path, .{ .ACCMODE = .RDONLY, .NONBLOCK = true, .CLOEXEC = true }, 0);
    const file = std.Io.File{ .handle = handle, .flags = .{ .nonblocking = false } };
    errdefer file.close(io);
    const status = std.posix.system.fcntl(handle, std.posix.F.GETFL, @as(usize, 0));
    switch (std.posix.errno(status)) {
        .SUCCESS => {},
        else => |err| return std.posix.unexpectedErrno(err),
    }
    const blocking = @as(usize, @intCast(status)) & ~@as(usize, 1 << @bitOffsetOf(std.posix.O, "NONBLOCK"));
    switch (std.posix.errno(std.posix.system.fcntl(handle, std.posix.F.SETFL, blocking))) {
        .SUCCESS => {},
        else => |err| return std.posix.unexpectedErrno(err),
    }
    return file;
}

const TEMPORARY_NAME_BYTES = 64;
const TEMPORARY_ATTEMPTS = 16;

pub const TemporaryFile = struct {
    failure: *diagnostics.Failure,
    role: diagnostics.SourceId,
    dir: std.Io.Dir,
    close_dir: bool,
    file: std.Io.File,
    directory: []const u8,
    name: [TEMPORARY_NAME_BYTES]u8,
    name_len: usize,
    is_unlinked: bool,

    pub fn deinit(self: *TemporaryFile, io: std.Io) void {
        self.file.close(io);
        if (!self.is_unlinked) self.dir.deleteFile(io, self.name[0..self.name_len]) catch |err| {
            if (err != error.FileNotFound) {
                switch (self.failure.fail(.{ .details = .{ .@"io.cleanup_failed" = .{ .resource_role = self.role } }, .stage = .cleanup, .at = .{ .source = self.role }, .cause = .{ .zig = err } })) {
                    else => {},
                }
            }
        };
        if (self.close_dir) self.dir.close(io);
    }
};

const TEMPORARY_PERMISSIONS: std.Io.File.Permissions = .fromMode(0o600);

fn tryCreateTemporary(io: std.Io, dir: std.Io.Dir, close_dir: bool, failure: *diagnostics.Failure, role: diagnostics.SourceId, place: diagnostics.TemporaryPlace, directory: []const u8, attempts: *diagnostics.TempAttempts) ?TemporaryFile {
    for (0..TEMPORARY_ATTEMPTS) |_| {
        var nonce: u128 = undefined;
        std.Io.randomSecure(io, std.mem.asBytes(&nonce)) catch |err| {
            attempts.append(.{ .place = place, .stage = .create, .reason = .randomness, .cause = .{ .zig = err } });
            return null;
        };

        var name_buf: [TEMPORARY_NAME_BYTES]u8 = undefined;
        const name = std.fmt.bufPrint(&name_buf, "z-fasta-{x}.fai.tmp", .{nonce}) catch unreachable;
        const file = dir.createFile(io, name, .{ .read = true, .exclusive = true, .permissions = TEMPORARY_PERMISSIONS }) catch |err| switch (err) {
            error.PathAlreadyExists => continue,
            else => {
                attempts.append(.{ .place = place, .stage = .create, .reason = .creation, .cause = .{ .zig = err } });
                return null;
            },
        };

        const is_unlinked = if (dir.deleteFile(io, name)) true else |_| false;
        var spool = TemporaryFile{
            .failure = failure,
            .role = role,
            .dir = dir,
            .close_dir = close_dir,
            .file = file,
            .directory = directory,
            .name = undefined,
            .name_len = name.len,
            .is_unlinked = is_unlinked,
        };
        @memcpy(spool.name[0..name.len], name);
        return spool;
    }
    attempts.append(.{ .place = place, .stage = .create, .reason = .collisions, .cause = .{ .zig = error.PathAlreadyExists } });
    return null;
}

fn tryTemporaryDir(io: std.Io, path: []const u8, failure: *diagnostics.Failure, role: diagnostics.SourceId, place: diagnostics.TemporaryPlace, attempts: *diagnostics.TempAttempts) ?TemporaryFile {
    const dir = std.Io.Dir.cwd().openDir(io, path, .{}) catch |err| {
        attempts.append(.{ .place = place, .stage = .open, .reason = .directory_open, .cause = .{ .zig = err } });
        return null;
    };
    return tryCreateTemporary(io, dir, true, failure, role, place, path, attempts) orelse {
        dir.close(io);
        return null;
    };
}

pub fn openTemporaryFile(io: std.Io, environ: std.process.Environ, failure: *diagnostics.Failure, role: diagnostics.SourceId, attempts: *diagnostics.TempAttempts) ?TemporaryFile {
    const env_names = [_][]const u8{ "TMPDIR", "TEMP", "TMP" };
    for (env_names) |env_name| {
        const path = std.process.Environ.getPosix(environ, env_name) orelse continue;
        if (path.len == 0) continue;
        if (tryTemporaryDir(io, path, failure, role, .environment, attempts)) |spool| return spool;
    }
    for ([_][]const u8{ "/var/tmp", "/tmp" }) |path| if (tryTemporaryDir(io, path, failure, role, .system, attempts)) |spool| return spool;
    return tryCreateTemporary(io, .cwd(), false, failure, role, .current_directory, ".", attempts);
}

test "[integration] - [temporary file]: only its owner can read it, and it has no name" {
    var tmp = std.testing.tmpDir(.{ .iterate = true });
    defer tmp.cleanup();

    {
        var attempts: diagnostics.TempAttempts = .{};
        var failure: diagnostics.Failure = undefined;
        failure.reset(.index);
        var first = tryCreateTemporary(std.testing.io, tmp.dir, false, &failure, .fai_spool, .current_directory, ".", &attempts) orelse
            return error.TestUnexpectedResult;
        defer first.deinit(std.testing.io);
        var second = tryCreateTemporary(std.testing.io, tmp.dir, false, &failure, .fai_spool, .current_directory, ".", &attempts) orelse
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
