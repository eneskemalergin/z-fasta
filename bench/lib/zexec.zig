//! Runs one measured program with its own stdout, link, and per-run paths.
//!
//!     zexec [-o FILE] [-r FILE] [-l TARGET=LINK] [-u FILE]... -- PROGRAM [ARG...]
//!
//! `-o` is a new stdout file, `-l` a symlink made before PROGRAM starts, and `-u` a file
//! removed after it ends. "@RUN@" in a path or ARG becomes zexec's process id, so runs never share files.
//! With `-r`, PROGRAM runs as a child and FILE gains one tab-separated line:
//! `maxrss_kib user_us system_us minor_faults status wall_us`, from the child's own `wait4` usage.
//! zexec is static and holds a few KiB, so that peak RSS is PROGRAM's and not the runner's.
//! zexec ends as PROGRAM ended; a failed setup or exec prints one line and exits 127.
const std = @import("std");
const linux = std.os.linux;

const token = "@RUN@";
const max_args = 4096;

var argv_out: [max_args:null]?[*:0]const u8 = undefined;
var pool: [1 << 18]u8 = undefined;
var pool_used: usize = 0;
var pid_buf: [20]u8 = undefined;
var pid: []const u8 = undefined;
var unlink_paths: [8][*:0]const u8 = undefined;
var unlink_count: usize = 0;

pub fn main(init: std.process.Init.Minimal) noreturn {
    const argv = init.args.vector;
    pid = std.fmt.bufPrint(&pid_buf, "{d}", .{linux.getpid()}) catch unreachable;

    var stdout_path: ?[*:0]const u8 = null;
    var report_path: ?[*:0]const u8 = null;
    var i: usize = 1;
    while (true) : (i += 2) {
        if (i >= argv.len) die("usage:", "zexec [-o FILE] [-r FILE] [-l TARGET=LINK] [-u FILE] -- PROGRAM [ARG...]", null);
        const arg = std.mem.span(argv[i]);
        if (std.mem.eql(u8, arg, "--")) break;
        if (i + 1 >= argv.len) die("missing value for", arg, null);
        const value = argv[i + 1];
        if (std.mem.eql(u8, arg, "-o")) {
            stdout_path = expand(value);
        } else if (std.mem.eql(u8, arg, "-r")) {
            report_path = expand(value);
        } else if (std.mem.eql(u8, arg, "-l")) {
            link(std.mem.span(value));
        } else if (std.mem.eql(u8, arg, "-u")) {
            unlinkLater(expand(value));
        } else die("unknown option", arg, null);
    }
    i += 1;
    if (i >= argv.len) die("missing", "PROGRAM", null);
    if (argv.len - i > max_args) die("too many arguments for", "PROGRAM", null);
    const program = std.mem.span(argv[i]);
    if (std.mem.indexOfScalar(u8, program, '/') == null) die("PROGRAM needs a path with '/':", program, null);
    if (unlink_count > 0 and report_path == null) die("-l and -u need", "-r", null);

    var n: usize = 0;
    while (i < argv.len) : ({
        i += 1;
        n += 1;
    }) argv_out[n] = expand(argv[i]);
    argv_out[n] = null;

    const envp: [*:null]const ?[*:0]const u8 = @ptrCast(init.environ.block.slice.ptr);
    const report = report_path orelse run(program, stdout_path, envp);

    const fd = linux.open(report, .{ .ACCMODE = .WRONLY, .CREAT = true, .APPEND = true, .CLOEXEC = true }, 0o644);
    if (linux.errno(fd) != .SUCCESS) die("open", std.mem.span(report), linux.errno(fd));
    var start: linux.timespec = undefined;
    _ = linux.clock_gettime(.MONOTONIC, &start);
    const forked = linux.fork();
    if (linux.errno(forked) != .SUCCESS) die("fork", program, linux.errno(forked));
    if (forked == 0) {
        _ = linux.prctl(@intFromEnum(linux.PR.SET_PDEATHSIG), @intFromEnum(linux.SIG.KILL), 0, 0, 0);
        run(program, stdout_path, envp);
    }

    var status: u32 = 0;
    var usage: linux.rusage = undefined;
    while (true) {
        const waited = linux.wait4(@intCast(forked), &status, 0, &usage);
        if (linux.errno(waited) == .SUCCESS) break;
        if (linux.errno(waited) != .INTR) die("wait", program, linux.errno(waited));
    }
    var end: linux.timespec = undefined;
    _ = linux.clock_gettime(.MONOTONIC, &end);
    const wall_ns = (@as(i64, end.sec) - @as(i64, start.sec)) * 1_000_000_000 + (@as(i64, end.nsec) - @as(i64, start.nsec));
    var line: [160]u8 = undefined;
    const text = std.fmt.bufPrint(&line, "{d}\t{d}\t{d}\t{d}\t{d}\t{d}\n", .{
        usage.maxrss,
        micros(usage.utime),
        micros(usage.stime),
        usage.minflt,
        status,
        @divTrunc(wall_ns, 1000),
    }) catch unreachable;
    if (linux.write(@intCast(fd), text.ptr, text.len) != text.len) die("write", std.mem.span(report), null);
    for (unlink_paths[0..unlink_count]) |path| _ = linux.unlinkat(linux.AT.FDCWD, path, 0);

    if (linux.W.IFSIGNALED(status)) {
        const sig = linux.W.TERMSIG(status);
        _ = linux.kill(linux.getpid(), sig);
        linux.exit_group(128 + @as(i32, @intCast(@intFromEnum(sig))));
    }
    linux.exit_group(linux.W.EXITSTATUS(status));
}

fn run(program: []const u8, stdout_path: ?[*:0]const u8, envp: [*:null]const ?[*:0]const u8) noreturn {
    if (stdout_path) |path| redirect(path);
    const rc = linux.execve(argv_out[0].?, &argv_out, envp);
    die("exec", program, linux.errno(rc));
}

fn link(spec: []const u8) void {
    const equals = std.mem.indexOfScalar(u8, spec, '=') orelse die("-l needs TARGET=LINK, got", spec, null);
    const target = copy(spec[0..equals]);
    const path = expand(copy(spec[equals + 1 ..]));
    const rc = linux.symlinkat(target, linux.AT.FDCWD, path);
    if (linux.errno(rc) != .SUCCESS) die("symlink", std.mem.span(path), linux.errno(rc));
    unlinkLater(path);
}

fn unlinkLater(path: [*:0]const u8) void {
    if (unlink_count == unlink_paths.len) die("too many", "-l and -u files", null);
    unlink_paths[unlink_count] = path;
    unlink_count += 1;
}

fn micros(t: linux.timeval) i64 {
    return @as(i64, t.sec) * 1_000_000 + t.usec;
}

fn copy(text: []const u8) [*:0]const u8 {
    if (pool.len - pool_used < text.len + 1) die("arguments too long:", text, null);
    const out = pool[pool_used..][0 .. text.len + 1];
    @memcpy(out[0..text.len], text);
    out[text.len] = 0;
    pool_used += text.len + 1;
    return out[0..text.len :0].ptr;
}

fn expand(arg: [*:0]const u8) [*:0]const u8 {
    const text = std.mem.span(arg);
    if (std.mem.indexOf(u8, text, token) == null) return arg;
    const len = std.mem.replacementSize(u8, text, token, pid);
    if (pool.len - pool_used < len + 1) die("arguments too long:", text, null);
    const out = pool[pool_used..][0 .. len + 1];
    _ = std.mem.replace(u8, text, token, pid, out[0..len]);
    out[len] = 0;
    pool_used += len + 1;
    return out[0..len :0].ptr;
}

fn redirect(path: [*:0]const u8) void {
    const rc = linux.open(path, .{ .ACCMODE = .WRONLY, .CREAT = true, .TRUNC = true, .CLOEXEC = true }, 0o644);
    if (linux.errno(rc) != .SUCCESS) die("open", std.mem.span(path), linux.errno(rc));
    const dup = linux.dup2(@intCast(rc), 1);
    if (linux.errno(dup) != .SUCCESS) die("dup2", std.mem.span(path), linux.errno(dup));
}

fn die(step: []const u8, detail: []const u8, err: ?linux.E) noreturn {
    var buf: [1024]u8 = undefined;
    const shown = detail[0..@min(detail.len, 800)];
    const msg = if (err) |e|
        std.fmt.bufPrint(&buf, "zexec: {s} {s}: {s}\n", .{ step, shown, @tagName(e) }) catch "zexec: error\n"
    else
        std.fmt.bufPrint(&buf, "zexec: {s} {s}\n", .{ step, shown }) catch "zexec: error\n";
    _ = linux.write(2, msg.ptr, msg.len);
    linux.exit_group(127);
}
