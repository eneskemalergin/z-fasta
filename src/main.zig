//! CLI entry and subcommand dispatcher for `index`, `get`, `stats`, and `validate`.
//! A closed stdout ends the run with status 141 and no message, as SIGPIPE would; a Debug build
//! exits 3 on a leak. `validate -o -` is refused, since `-` names standard input.

const std = @import("std");
const builtin = @import("builtin");

pub const index_format = @import("index_format.zig");
pub const indexer = @import("indexer.zig");
pub const getter = @import("getter.zig");
pub const bed_parser = @import("bed_parser.zig");
pub const fasta = @import("fasta.zig");
pub const stats = @import("stats.zig");
pub const validator = @import("validator.zig");

const diagnostics = @import("diagnostics");
pub const reporting = @import("reporting.zig");

pub const std_options: std.Options = .{
    .signal_stack_size = if (std.debug.default_enable_segfault_handler) 1 << 18 else null,
};

var debug_allocator: std.heap.DebugAllocator(.{}) = .init;
const command_allocator = if (builtin.mode == .Debug) debug_allocator.allocator() else std.heap.page_allocator;
const LEAK_STATUS = 3;
const BROKEN_PIPE_STATUS = 141;

pub fn main(init: std.process.Init.Minimal) void {
    const status = runCli(init);
    if (builtin.mode == .Debug and debug_allocator.deinit() == .leak) std.process.exit(LEAK_STATUS);
    if (status != 0) std.process.exit(status);
}

const VERSION = @import("build_options").version;
const STRAND_AWARE_FLAG = "--strand-aware";
const STRAND_AWARE_ALIAS = "--honor-strand";
const RC_FLAG = "--rc";
const COMPLEMENT_ONLY_FLAG = "--complement-only";
const REVERSE_ONLY_FLAG = "--reverse-only";
const ANNOTATE_RC_FLAG = "--annotate-rc";
const MAX_POSITIONAL_REGIONS = 1024;

const OVERVIEW =
    \\usage: z-fasta <command> [options]
    \\
    \\Commands:
    \\  index    Build a FASTA index (.zfi binary or .fai text)
    \\  get      Extract a sequence or region from a FASTA file
    \\  stats    Show statistics for a FASTA file
    \\  validate Check FASTA structure, alphabets, headers, and fix safe format issues
    \\
;

const GENERAL_OPTIONS =
    \\General options:
    \\  -h, --help     Show this help, or that of one command: z-fasta get --help
    \\  -V, --version  Print version
    \\  --error-format=text|json  Select stderr diagnostics (default: text)
    \\
;

const COMMAND_OPTIONS =
    \\Options of every command:
    \\  -h, --help                Show this help
    \\  --error-format=text|json  Select stderr diagnostics (default: text)
    \\
;

const INDEX_USAGE =
    \\Index usage:
    \\  z-fasta index [options] <file.fasta>
    \\  --emit-fai   Output FAI to stdout when every record has fixed line geometry;
    \\               otherwise fails and directs you to default .zfi indexing
    \\  Every record with bases is indexed, duplicate names included; get resolves
    \\  a duplicate name to its first record.
    \\
;

const INDEX_EXAMPLES =
    \\  z-fasta index genome.fa                  Create .zfi binary index
    \\  z-fasta index --emit-fai genome.fa       Output FAI to stdout
    \\
;

const GET_USAGE =
    \\Get usage:
    \\  z-fasta get <file.fasta> [options] <region> [region ...]
    \\  z-fasta get <file.fasta> [options] --names file.txt|-
    \\  z-fasta get <file.fasta> [options] --bed file.bed|- [--strand-aware]
    \\  Choose exactly one request source: positional regions, --names, or --bed.
    \\  Region formats: NAME, NAME:START-END, NAME:START, NAME:START-, NAME:-END
    \\  --strand-aware  With --bed, respect column 6; '-' emits reverse-complement output
    \\                  (alias: --honor-strand)
    \\  --rc            Reverse-complement extracted sequence output
    \\  --complement-only  Complement extracted sequence output without reversing
    \\  --reverse-only  Reverse extracted sequence output without complementing
    \\  --annotate-rc   Annotate the final output orientation when it is transformed
    \\  --summary       Print region count, total bases, and elapsed time to stderr
    \\  Positional regions: max 1024 per invocation. Names and BED input stream.
    \\
;

const GET_EXAMPLES =
    \\  z-fasta get genome.fa chr1:1000-2000     Extract region
    \\  z-fasta get genome.fa chr1               Extract full sequence
    \\  z-fasta get genome.fa chr1:1000-2000 --rc
    \\  z-fasta get genome.fa --bed regions.bed  Extract BED regions
    \\  z-fasta get genome.fa --names ids.txt    Extract whole sequences from a file
    \\  z-fasta get genome.fa --bed regions.bed --strand-aware --summary
    \\
;

const STATS_USAGE =
    \\Stats usage:
    \\  z-fasta stats [options] <file.fasta|->...
    \\  --table          One tab-separated row for each file, under a header line
    \\  --json           One JSON object for each file, on a line of its own
    \\  --genome-size N  Add NG50, LG50, NG90, LG90, and auNG for a genome of N bases
    \\  --assembly       Add gaps, runs of 10 or more N, and the contigs between them
    \\  Reads the index beside a file, .zfi first, or the whole FASTA when there is none.
    \\  A file that fails is reported, and the others are still answered.
    \\
;

const STATS_EXAMPLES =
    \\  z-fasta stats genome.fa                  Show stats with composition
    \\  zcat genome.fa.gz | z-fasta stats -      Show them for a compressed file
    \\  z-fasta stats --table *.fa               Compare several files
    \\
;

const VALIDATE_USAGE =
    \\Validate usage:
    \\  z-fasta validate [options] <file.fasta|->
    \\  --strict                 Treat warnings as errors
    \\  --json                   Emit one JSON report instead of text
    \\  --fix -o <file.fasta>    Write a repaired FASTA to a separate output path
    \\  --width N                With --fix, wrap sequence lines at N symbols (default: 60)
    \\  --schema NAME            Header schema: uniprot or refseq
    \\  --type NAME              Alphabet: auto, dna, rna, protein, or any (default: auto)
    \\  --custom-alphabet CHARS  Check against exactly these bytes instead
    \\  --max-header-len N       Warn on headers longer than N bytes (default: 1024)
    \\  --max-name-memory BYTES  Stop the duplicate check past BYTES; the report is incomplete
    \\  --index[=PATH]           Compare with PATH (.zfi or .fai), or the index get would load
    \\  Counts every finding exactly and reports each code's first occurrence.
    \\
;

const VALIDATE_EXAMPLES =
    \\  z-fasta validate genome.fa               Check FASTA validity
    \\  z-fasta validate --json genome.fa
    \\
;

const HELP = OVERVIEW ++ "\n" ++ GENERAL_OPTIONS ++ "\n" ++ INDEX_USAGE ++ "\n" ++ GET_USAGE ++ "\n" ++ STATS_USAGE ++ "\n" ++ VALIDATE_USAGE ++
    "\nExamples:\n" ++ INDEX_EXAMPLES ++ GET_EXAMPLES ++ STATS_EXAMPLES ++ VALIDATE_EXAMPLES;

fn commandHelp(comptime usage: []const u8, comptime examples: []const u8) []const u8 {
    return comptime usage ++ "\nExamples:\n" ++ examples ++ "\n" ++ COMMAND_OPTIONS;
}

const ParseTransformFlagsError = error{ConflictingTransformFlags};

const ParsedTransformFlags = struct {
    orientation: getter.Orientation,
    annotate_transform: bool,
};

fn parseTransformFlags(
    rc: bool,
    complement_only: bool,
    reverse_only: bool,
    annotate_transform: bool,
) ParseTransformFlagsError!ParsedTransformFlags {
    var selected: usize = 0;
    if (rc) selected += 1;
    if (complement_only) selected += 1;
    if (reverse_only) selected += 1;
    if (selected > 1) return error.ConflictingTransformFlags;

    const orientation = if (rc)
        getter.Orientation.reverseComplement()
    else if (complement_only)
        getter.Orientation.complementOnly()
    else if (reverse_only)
        getter.Orientation.reverseOnly()
    else
        getter.Orientation{};

    return .{
        .orientation = orientation,
        .annotate_transform = annotate_transform,
    };
}

const ErrorFormat = enum { text, json };

fn selectErrorFormat(args: std.process.Args.Iterator, operation: diagnostics.Operation, initial: ErrorFormat) error{InvalidFormat}!ErrorFormat {
    var probe = args;
    var format = initial;
    while (probe.next()) |arg| {
        if (std.mem.eql(u8, arg, "--help") or std.mem.eql(u8, arg, "-h") or (operation == .index and (std.mem.eql(u8, arg, "--version") or std.mem.eql(u8, arg, "-V")))) break;
        if ((std.mem.eql(u8, arg, "--error-format") or std.mem.startsWith(u8, arg, "--error-format="))) {
            format = try parseErrorFormat(arg);
        } else if (takesValue(operation, arg)) {
            _ = probe.next();
        }
    }
    return format;
}

fn takesValue(operation: diagnostics.Operation, arg: []const u8) bool {
    return switch (operation) {
        .get => std.mem.eql(u8, arg, "--bed") or std.mem.eql(u8, arg, "--names"),
        .stats => std.mem.eql(u8, arg, "--genome-size"),
        .validate => std.mem.eql(u8, arg, "-o") or std.mem.eql(u8, arg, "--schema") or std.mem.eql(u8, arg, "--custom-alphabet") or std.mem.eql(u8, arg, "--max-header-len") or std.mem.eql(u8, arg, "--width") or std.mem.eql(u8, arg, "--type") or std.mem.eql(u8, arg, "--max-name-memory"),
        else => false,
    };
}

fn parseErrorFormat(arg: []const u8) error{InvalidFormat}!ErrorFormat {
    if (std.mem.eql(u8, arg, "--error-format=text")) return .text;
    if (std.mem.eql(u8, arg, "--error-format=json")) return .json;
    return error.InvalidFormat;
}

const Cli = struct {
    io: std.Io,
    args: *std.process.Args.Iterator,
    format: ErrorFormat,
    failure: *diagnostics.Failure,

    fn next(self: *Cli) ?[]const u8 {
        while (self.args.next()) |arg| {
            if (std.mem.startsWith(u8, arg, "--error-format=")) continue;
            return arg;
        }
        return null;
    }

    fn fail(self: *Cli, details: diagnostics.Details) diagnostics.Error {
        @branchHint(.cold);
        return self.failure.fail(.{ .details = details, .stage = .arguments });
    }

    fn value(self: *Cli, option: diagnostics.Argument, expected: diagnostics.Expected) diagnostics.Error![]const u8 {
        return self.args.next() orelse self.fail(.{ .@"usage.missing_option_value" = .{ .option = option, .expected = expected } });
    }

    fn positional(self: *Cli, arg: []const u8) diagnostics.Error!void {
        if (arg.len != 0 and arg[0] == '-') return self.fail(.{ .@"usage.unknown_option" = .{ .option = self.failure.retain(arg, 32) } });
    }

    fn stdout(self: *Cli, bytes: []const u8) diagnostics.Error!u8 {
        self.failure.sources.set(.stdout, .{ .label = .{ .borrowed = "stdout" }, .kind = .stream });
        self.failure.outputs.stdout.state = .streaming;
        self.failure.outputs.stdout.may_be_partial = true;
        std.Io.File.writeStreamingAll(.stdout(), self.io, bytes) catch |err| return self.failure.fail(.{ .details = .{ .@"io.write_failed" = {} }, .stage = .write, .at = .{ .source = .stdout }, .cause = .{ .zig = err } });
        self.failure.succeed();
        return 0;
    }
};

fn reportFailure(io: std.Io, format: ErrorFormat, failure: *diagnostics.Failure) u8 {
    var buffer: [4096]u8 = undefined;
    var fw = std.Io.File.Writer.initStreaming(.stderr(), io, &buffer);
    if (failure.sources.get(.stderr) == null) failure.sources.set(.stderr, .{ .label = .{ .borrowed = "stderr" }, .kind = .stream });
    failure.outputs.stderr.state = .streaming;
    failure.outputs.stderr.may_be_partial = true;
    const rendered = switch (format) {
        .text => reporting.writeText(&fw.interface, failure),
        .json => reporting.writeJson(&fw.interface, failure, .{ .version = VERSION }),
    };
    rendered catch |err| {
        fw.interface.end = 0;
        switch (failure.fail(.{ .details = .{ .@"io.write_failed" = {} }, .stage = .report, .at = .{ .source = .stderr }, .cause = .{ .zig = fw.err orelse err } })) {
            else => {},
        }
        return 1;
    };
    if (diagnostics.flushOutput(&fw, &failure.outputs.stderr)) |cause| {
        fw.interface.end = 0;
        switch (failure.fail(.{ .details = .{ .@"io.flush_failed" = {} }, .stage = .flush, .at = .{ .source = .stderr }, .cause = .{ .zig = cause } })) {
            else => {},
        }
        return 1;
    }
    return 1;
}

fn bootstrap(reason: reporting.Bootstrap) u8 {
    var threaded = std.Io.Threaded.init(std.heap.page_allocator, .{});
    defer threaded.deinit();
    var buffer: [512]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    reporting.writeBootstrap(&writer, reason) catch return 1;
    std.Io.File.writeStreamingAll(.stderr(), threaded.io(), writer.buffered()) catch {};
    return 1;
}

const DirectWriteFailure = struct { cause: ?diagnostics.Cause };

fn writeStdoutDirect(bytes: []const u8) ?DirectWriteFailure {
    if (comptime builtin.os.tag != .linux) {
        var threaded = std.Io.Threaded.init(std.heap.page_allocator, .{});
        defer threaded.deinit();
        std.Io.File.writeStreamingAll(.stdout(), threaded.io(), bytes) catch |err| return .{ .cause = .{ .zig = err } };
        return null;
    }
    var written: usize = 0;
    while (written < bytes.len) {
        const result = std.os.linux.write(1, bytes[written..].ptr, bytes.len - written);
        const err = std.os.linux.errno(result);
        switch (err) {
            .SUCCESS => if (result == 0) return .{ .cause = null },
            .INTR => continue,
            else => return .{ .cause = .{ .native = .{ .domain = .posix_errno, .number = @intFromEnum(err) } } },
        }
        written += result;
    }
    return null;
}

fn runCli(init: std.process.Init.Minimal) u8 {
    var args = std.process.Args.Iterator.initAllocator(init.args, std.heap.page_allocator) catch return bootstrap(.argv_oom);
    defer args.deinit();
    _ = args.skip();
    var format: ErrorFormat = .text;
    var command = args.next();
    while (command) |arg| {
        if (!(std.mem.eql(u8, arg, "--error-format") or std.mem.startsWith(u8, arg, "--error-format="))) break;
        format = parseErrorFormat(arg) catch return bootstrap(.invalid_format);
        command = args.next();
    }
    const terminal_command = if (command) |cmd| std.mem.eql(u8, cmd, "--help") or std.mem.eql(u8, cmd, "-h") or std.mem.eql(u8, cmd, "--version") or std.mem.eql(u8, cmd, "-V") else false;
    if (command) |cmd| {
        if (format == .text and terminal_command) {
            const bytes = if (std.mem.eql(u8, cmd, "--help") or std.mem.eql(u8, cmd, "-h")) HELP else "z-fasta " ++ VERSION ++ "\n";
            const write_failure = writeStdoutDirect(bytes) orelse return 0;
            if (brokenPipe(write_failure.cause)) return BROKEN_PIPE_STATUS;
            var threaded = std.Io.Threaded.init(std.heap.page_allocator, .{});
            defer threaded.deinit();
            var failure: diagnostics.Failure = undefined;
            failure.reset(.cli);
            failure.sources.set(.stdout, .{ .label = .{ .borrowed = "stdout" }, .kind = .stream });
            failure.outputs.stdout.state = .streaming;
            failure.outputs.stdout.may_be_partial = true;
            switch (failure.fail(.{ .details = .{ .@"io.write_failed" = {} }, .stage = .write, .at = .{ .source = .stdout }, .cause = write_failure.cause })) {
                else => {},
            }
            return reportFailure(threaded.io(), .text, &failure);
        }
    }
    const operation: diagnostics.Operation = if (command) |cmd| std.meta.stringToEnum(diagnostics.Operation, cmd) orelse .cli else .cli;
    if (!terminal_command) format = selectErrorFormat(args, operation, format) catch return bootstrap(.invalid_format);
    var threaded = std.Io.Threaded.init(std.heap.page_allocator, .{});
    defer threaded.deinit();
    const io = threaded.io();
    var failure: diagnostics.Failure = undefined;
    failure.reset(operation);
    var cli = Cli{ .io = io, .args = &args, .format = format, .failure = &failure };
    const status = dispatch(&cli, init.environ, command) catch {
        const primary = failure.primary().?;
        if (primary.at.source == .stderr) return 1;
        if (primary.at.source == .stdout and brokenPipe(primary.cause)) return BROKEN_PIPE_STATUS;
        return reportFailure(io, format, &failure);
    };
    return status;
}

fn brokenPipe(cause: ?diagnostics.Cause) bool {
    return switch (cause orelse return false) {
        .zig => |err| err == error.BrokenPipe,
        .native => |native| native.domain == .posix_errno and native.number == @intFromEnum(std.posix.E.PIPE),
    };
}

fn dispatch(cli: *Cli, environ: std.process.Environ, command: ?[]const u8) diagnostics.Error!u8 {
    const cmd = command orelse return cli.fail(.{ .@"usage.command_required" = {} });
    if (std.mem.eql(u8, cmd, "--help") or std.mem.eql(u8, cmd, "-h")) return cli.stdout(HELP);
    if (std.mem.eql(u8, cmd, "--version") or std.mem.eql(u8, cmd, "-V")) return cli.stdout("z-fasta " ++ VERSION ++ "\n");
    return switch (cli.failure.operation) {
        .index => runIndex(cli, environ),
        .get => runGetCmd(cli),
        .stats => runStatsCmd(cli),
        .validate => runValidateCmd(cli, environ),
        .cli => cli.fail(.{ .@"usage.unknown_command" = .{ .command = cli.failure.retain(cmd, 32) } }),
    };
}

fn runIndex(cli: *Cli, environ: std.process.Environ) diagnostics.Error!u8 {
    var emit_fai = false;
    var path: ?[]const u8 = null;
    while (cli.next()) |arg| {
        if (std.mem.eql(u8, arg, "--help") or std.mem.eql(u8, arg, "-h")) return cli.stdout(commandHelp(INDEX_USAGE, INDEX_EXAMPLES));
        if (std.mem.eql(u8, arg, "--version") or std.mem.eql(u8, arg, "-V")) return cli.stdout("z-fasta " ++ VERSION ++ "\n");
        if (std.mem.eql(u8, arg, "--emit-fai")) emit_fai = true else {
            try cli.positional(arg);
            if (path != null) return cli.fail(.{ .@"usage.extra_argument" = .{ .argument = .fasta_path, .allowed_count = 1 } });
            path = arg;
        }
    }
    const fasta_path = path orelse return cli.fail(.{ .@"usage.missing_argument" = .{ .argument = .fasta_path } });
    const result = try indexer.runIndex(command_allocator, cli.io, environ, fasta_path, .{ .emit_fai = emit_fai }, cli.failure);
    if (!emit_fai and cli.format == .text) try writeNotice(cli, .{ .index = .{ .path = fasta_path, .count = result.record_count, .foreign = result.foreign } });
    return 0;
}

fn runGetCmd(cli: *Cli) diagnostics.Error!u8 {
    var fasta_path: ?[]const u8 = null;
    var bed_path: ?[]const u8 = null;
    var names_path: ?[]const u8 = null;
    var honor_strand = false;
    var summary = false;
    var rc = false;
    var complement_only = false;
    var reverse_only = false;
    var annotate_transform = false;
    var regions: std.ArrayList([]const u8) = .empty;
    defer regions.deinit(command_allocator);
    while (cli.next()) |arg| {
        if (std.mem.eql(u8, arg, "--help") or std.mem.eql(u8, arg, "-h")) return cli.stdout(commandHelp(GET_USAGE, GET_EXAMPLES));
        if (std.mem.eql(u8, arg, "--bed")) {
            if (bed_path != null) return cli.fail(.{ .@"usage.repeated_option" = .{ .option = .bed } });
            bed_path = try cli.value(.bed, .path);
        } else if (std.mem.eql(u8, arg, "--names")) {
            if (names_path != null) return cli.fail(.{ .@"usage.repeated_option" = .{ .option = .names } });
            names_path = try cli.value(.names, .path);
        } else if (std.mem.eql(u8, arg, STRAND_AWARE_FLAG) or std.mem.eql(u8, arg, STRAND_AWARE_ALIAS)) honor_strand = true else if (std.mem.eql(u8, arg, "--summary")) summary = true else if (std.mem.eql(u8, arg, RC_FLAG)) rc = true else if (std.mem.eql(u8, arg, COMPLEMENT_ONLY_FLAG)) complement_only = true else if (std.mem.eql(u8, arg, REVERSE_ONLY_FLAG)) reverse_only = true else if (std.mem.eql(u8, arg, ANNOTATE_RC_FLAG)) annotate_transform = true else {
            try cli.positional(arg);
            if (fasta_path == null) fasta_path = arg else {
                if (regions.items.len == MAX_POSITIONAL_REGIONS) return cli.fail(.{ .@"resource.capacity_limit_exceeded" = .{ .capacity_role = .positional_requests, .limit = MAX_POSITIONAL_REGIONS, .required = .{ .exact = regions.items.len + 1 } } });
                regions.append(command_allocator, arg) catch return cli.fail(.{ .@"resource.out_of_memory" = .{ .allocation_role = .requests } });
            }
        }
    }
    const path = fasta_path orelse return cli.fail(.{ .@"usage.missing_argument" = .{ .argument = .fasta_path } });
    const source_count = @as(usize, @intFromBool(regions.items.len != 0)) + @as(usize, @intFromBool(bed_path != null)) + @as(usize, @intFromBool(names_path != null));
    if (source_count == 0) return cli.fail(.{ .@"usage.missing_argument" = .{ .argument = .request_source } });
    if (source_count > 1) {
        var arguments = diagnostics.Arguments.initEmpty();
        if (regions.items.len != 0) arguments.insert(.positional);
        if (bed_path != null) arguments.insert(.bed);
        if (names_path != null) arguments.insert(.names);
        return cli.fail(.{ .@"usage.conflicting_options" = .{ .arguments = arguments } });
    }
    if (honor_strand and bed_path == null) return cli.fail(.{ .@"usage.option_requires" = .{ .option = .strand_aware, .required = .bed } });
    const transform = parseTransformFlags(rc, complement_only, reverse_only, annotate_transform) catch {
        var arguments = diagnostics.Arguments.initEmpty();
        if (rc) arguments.insert(.rc);
        if (complement_only) arguments.insert(.complement_only);
        if (reverse_only) arguments.insert(.reverse_only);
        return cli.fail(.{ .@"usage.conflicting_options" = .{ .arguments = arguments } });
    };
    if (transform.annotate_transform and transform.orientation.isIdentity() and !honor_strand) return cli.fail(.{ .@"usage.option_requires" = .{ .option = .annotate_rc, .required = .transform_or_strand } });
    const source: getter.RequestSource = if (bed_path) |bed| .{ .bed = bed } else if (names_path) |names| .{ .names = names } else .{ .positional = regions.items };
    const result = try getter.runGet(command_allocator, cli.io, path, .{ .source = source, .honor_strand = honor_strand, .measure_elapsed = summary, .orientation = transform.orientation, .annotate_transform = transform.annotate_transform }, cli.failure);
    if (summary) try writeNotice(cli, .{ .get = result });
    return 0;
}

fn runStatsCmd(cli: *Cli) diagnostics.Error!u8 {
    var on_stack = std.heap.stackFallback(1024, command_allocator);
    const allocator = on_stack.get();
    var paths: std.ArrayList([]const u8) = .empty;
    defer paths.deinit(allocator);
    var options = stats.Options{ .producer_version = VERSION };
    while (cli.next()) |arg| {
        if (std.mem.eql(u8, arg, "--help") or std.mem.eql(u8, arg, "-h")) return cli.stdout(commandHelp(STATS_USAGE, STATS_EXAMPLES));
        if (std.mem.eql(u8, arg, "--genome-size")) {
            options.genome_size = try positiveValue(cli, .genome_size);
            continue;
        }
        if (std.mem.eql(u8, arg, "--assembly")) {
            options.assembly = true;
            continue;
        }
        const format: ?stats.Format = if (std.mem.eql(u8, arg, "--table")) .table else if (std.mem.eql(u8, arg, "--json")) .json else null;
        if (format) |chosen| {
            if (options.format != .text and options.format != chosen) return cli.fail(.{ .@"usage.conflicting_options" = .{ .arguments = .initMany(&.{ .table, .json }) } });
            options.format = chosen;
            continue;
        }
        if (!std.mem.eql(u8, arg, "-")) try cli.positional(arg);
        paths.append(allocator, arg) catch return cli.fail(.{ .@"resource.out_of_memory" = .{ .allocation_role = .requests } });
    }
    if (paths.items.len == 0) return cli.fail(.{ .@"usage.missing_argument" = .{ .argument = .fasta_path } });
    var status: u8 = 0;
    for (paths.items) |fasta_path| {
        if (stats.runStats(command_allocator, cli.io, fasta_path, options, cli.failure)) {
            options.follows_output = true;
        } else |err| {
            if (paths.items.len == 1 or cli.failure.primary().?.at.source == .stdout) return err;
            status = reportFailure(cli.io, cli.format, cli.failure);
        }
    }
    return status;
}

fn runValidateCmd(cli: *Cli, environ: std.process.Environ) diagnostics.Error!u8 {
    var path: ?[]const u8 = null;
    var options = validator.Options{ .producer_version = VERSION };
    var saw_width = false;
    while (cli.next()) |arg| {
        if (std.mem.eql(u8, arg, "--help") or std.mem.eql(u8, arg, "-h")) return cli.stdout(commandHelp(VALIDATE_USAGE, VALIDATE_EXAMPLES));
        if (std.mem.eql(u8, arg, "--strict")) options.strict = true else if (std.mem.eql(u8, arg, "--json")) options.json = true else if (std.mem.eql(u8, arg, "--fix")) options.fix = true else if (std.mem.eql(u8, arg, "--index") or std.mem.startsWith(u8, arg, "--index=")) {
            if (options.index != null) return cli.fail(.{ .@"usage.repeated_option" = .{ .option = .index } });
            options.index = try indexSelection(cli, arg);
        } else if (std.mem.eql(u8, arg, "-o")) {
            const output = try cli.value(.output, .path);
            if (std.mem.eql(u8, output, "-")) return cli.fail(.{ .@"usage.invalid_option_value" = .{ .option = .output, .expected = .path, .value = cli.failure.retain(output, 32) } });
            options.output_path = output;
        } else if (std.mem.eql(u8, arg, "--custom-alphabet")) options.rules.custom_alphabet = try cli.value(.custom_alphabet, .alphabet) else if (std.mem.eql(u8, arg, "--schema")) {
            const raw = try cli.value(.schema, .schema);
            options.rules.schema = if (std.mem.eql(u8, raw, "uniprot")) .uniprot else if (std.mem.eql(u8, raw, "refseq")) .refseq else return cli.fail(.{ .@"usage.invalid_option_value" = .{ .option = .schema, .expected = .schema, .value = cli.failure.retain(raw, 32) } });
        } else if (std.mem.eql(u8, arg, "--type")) {
            const raw = try cli.value(.sequence_type, .sequence_type);
            options.rules.alphabet = std.meta.stringToEnum(validator.Alphabet, raw) orelse return cli.fail(.{ .@"usage.invalid_option_value" = .{ .option = .sequence_type, .expected = .sequence_type, .value = cli.failure.retain(raw, 32) } });
        } else if (std.mem.eql(u8, arg, "--max-header-len")) {
            options.rules.max_header_bytes = try positiveValue(cli, .max_header_len);
        } else if (std.mem.eql(u8, arg, "--max-name-memory")) {
            options.rules.max_name_bytes = try positiveValue(cli, .max_name_memory);
        } else if (std.mem.eql(u8, arg, "--width")) {
            saw_width = true;
            options.width = try positiveValue(cli, .width);
        } else {
            if (!std.mem.eql(u8, arg, "-")) try cli.positional(arg);
            if (path != null) return cli.fail(.{ .@"usage.extra_argument" = .{ .argument = .fasta_path, .allowed_count = 1 } });
            path = arg;
        }
    }
    if (options.output_path != null and !options.fix) return cli.fail(.{ .@"usage.option_requires" = .{ .option = .output, .required = .fix } });
    if (saw_width and !options.fix) return cli.fail(.{ .@"usage.option_requires" = .{ .option = .width, .required = .fix } });
    if (options.rules.custom_alphabet != null and options.rules.alphabet != .auto) {
        var arguments = diagnostics.Arguments.initEmpty();
        arguments.insert(.custom_alphabet);
        arguments.insert(.sequence_type);
        return cli.fail(.{ .@"usage.conflicting_options" = .{ .arguments = arguments } });
    }
    const fasta_path = path orelse return cli.fail(.{ .@"usage.missing_argument" = .{ .argument = .fasta_path } });
    if (options.index != null and std.mem.eql(u8, fasta_path, "-")) return cli.fail(.{ .@"usage.option_requires" = .{ .option = .index, .required = .fasta_file } });
    const result = try validator.runValidate(command_allocator, cli.io, environ, fasta_path, options, cli.failure);
    return result.status;
}

fn indexSelection(cli: *Cli, arg: []const u8) diagnostics.Error!index_format.IndexSelection {
    if (arg.len == "--index".len) return .automatic;
    const path = arg["--index=".len..];
    if (std.mem.endsWith(u8, path, ".zfi") and path.len > ".zfi".len) return .{ .zfi = path };
    if (std.mem.endsWith(u8, path, ".fai") and path.len > ".fai".len) return .{ .fai = path };
    return cli.fail(.{ .@"usage.invalid_option_value" = .{ .option = .index, .expected = .index_path, .value = cli.failure.retain(path, 32) } });
}

fn positiveValue(cli: *Cli, option: diagnostics.Argument) diagnostics.Error!u64 {
    const raw = try cli.value(option, .positive_usize);
    const value = switch (bed_parser.parseCoordinate(raw)) {
        .value => |parsed| parsed,
        .invalid, .out_of_range => 0,
    };
    if (value == 0) return cli.fail(.{ .@"usage.invalid_option_value" = .{ .option = option, .expected = .positive_usize, .value = cli.failure.retain(raw, 32) } });
    return value;
}

const Notice = union(enum) { index: struct { path: []const u8, count: u64, foreign: ?fasta.Foreign = null }, get: getter.Result };

fn writeNotice(cli: *Cli, notice: Notice) diagnostics.Error!void {
    const failure = cli.failure;
    if (failure.sources.get(.stderr) == null) failure.sources.set(.stderr, .{ .label = .{ .borrowed = "stderr" }, .kind = .stream });
    failure.outputs.stderr.state = .streaming;
    failure.outputs.stderr.may_be_partial = true;
    var buffer: [4096]u8 = undefined;
    var fw = std.Io.File.Writer.initStreaming(.stderr(), cli.io, &buffer);
    errdefer fw.interface.end = 0;
    writeNoticeBytes(&fw.interface, cli.format, failure, notice) catch |err| return failure.fail(.{ .details = .{ .@"io.write_failed" = {} }, .stage = .report, .at = .{ .source = .stderr }, .cause = .{ .zig = fw.err orelse err } });
    if (diagnostics.flushOutput(&fw, &failure.outputs.stderr)) |cause| return failure.fail(.{ .details = .{ .@"io.flush_failed" = {} }, .stage = .flush, .at = .{ .source = .stderr }, .cause = .{ .zig = cause } });
}

fn writeNoticeBytes(writer: *std.Io.Writer, format: ErrorFormat, failure: *const diagnostics.Failure, notice: Notice) std.Io.Writer.Error!void {
    switch (notice) {
        .index => |value| {
            try writer.writeAll("wrote ");
            try reporting.writeEscapedBytes(writer, value.path);
            try writer.print(".zfi ({d} sequence{s})\n", .{ value.count, if (value.count == 1) "" else "s" });
            const foreign = value.foreign orelse return;
            if (foreign.symbols == 0) return;
            const one = foreign.symbols == 1;
            try writer.print("warning: {d} symbol{s} {s} code{s}. See where with: z-fasta validate ", .{ foreign.symbols, if (one) " is not a" else "s are not", @tagName(foreign.kind), if (one) "" else "s" });
            try reporting.writeCommandPath(writer, value.path);
            try writer.writeByte('\n');
        },
        .get => |value| if (format == .json) try reporting.writeJson(writer, failure, .{ .version = VERSION, .accepted = true, .metrics = .{ .region_count = value.region_count, .total_bases = value.total_bases, .elapsed_ns = value.elapsed_ns } }) else try writeGetSummary(writer, value),
    }
}

fn writeGetSummary(writer: *std.Io.Writer, result: getter.Result) std.Io.Writer.Error!void {
    const seconds = if (result.elapsed_ns == 0) 0.0 else @as(f64, @floatFromInt(result.elapsed_ns)) / @as(f64, @floatFromInt(std.time.ns_per_s));
    const regions_per_second = if (seconds == 0.0) 0.0 else @as(f64, @floatFromInt(result.region_count)) / seconds;
    try writer.print("summary: regions={d} total_bases={d} elapsed_s={d:.6} regions_per_s={d:.1}\n", .{ result.region_count, result.total_bases, seconds, regions_per_second });
}

test "[unit] - [get orientation]: selects the requested orientation" {
    const rc = try parseTransformFlags(true, false, false, false);
    const complement_only = try parseTransformFlags(false, true, false, true);
    const reverse_only = try parseTransformFlags(false, false, true, false);

    try std.testing.expect(rc.orientation.reverse);
    try std.testing.expect(rc.orientation.complement);
    try std.testing.expect(!complement_only.orientation.reverse);
    try std.testing.expect(complement_only.orientation.complement);
    try std.testing.expect(complement_only.annotate_transform);
    try std.testing.expect(reverse_only.orientation.reverse);
    try std.testing.expect(!reverse_only.orientation.complement);
}

test "[failure] - [get orientation]: rejects conflicting modes" {
    const conflicts = [_][3]bool{
        .{ true, true, false },
        .{ true, false, true },
        .{ false, true, true },
        .{ true, true, true },
    };

    for (conflicts) |flags| {
        try std.testing.expectError(
            error.ConflictingTransformFlags,
            parseTransformFlags(flags[0], flags[1], flags[2], false),
        );
    }
}

test "[failure] - [dispatch]: propagates a full destination" {
    var buffer: [1]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try std.testing.expectError(error.WriteFailed, writeGetSummary(&writer, .{ .region_count = 1, .total_bases = 1, .elapsed_ns = 1 }));
}

test "[failure] - [dispatch]: retains primary after failed stderr and observes stdout failures" {
    const Fault = struct {
        fn operate(userdata: ?*anyopaque, operation: std.Io.Operation) std.Io.Cancelable!std.Io.Operation.Result {
            return switch (operation) {
                .file_write_streaming => .{ .file_write_streaming = error.BrokenPipe },
                else => std.testing.io.vtable.operate(userdata, operation),
            };
        }
    };
    var vtable = std.testing.io.vtable.*;
    vtable.operate = Fault.operate;
    const fault_io = std.Io{ .userdata = std.testing.io.userdata, .vtable = &vtable };
    var failure: diagnostics.Failure = undefined;
    failure.reset(.cli);
    switch (failure.fail(.{ .details = .{ .@"usage.command_required" = {} }, .stage = .arguments })) {
        else => {},
    }
    try std.testing.expectEqual(@as(u8, 1), reportFailure(fault_io, .json, &failure));
    try std.testing.expectEqual(diagnostics.Code.@"usage.command_required", failure.primary().?.code());
    try std.testing.expectEqual(@as(u8, 1), failure.secondary_len);
    try std.testing.expectEqual(diagnostics.Code.@"io.flush_failed", failure.secondary[0].code());
    try std.testing.expectEqual(error.BrokenPipe, failure.secondary[0].cause.?.zig);
    try std.testing.expectEqual(.failed, failure.outputs.stderr.final_flush);
    failure.reset(.cli);
    var cli = Cli{ .io = fault_io, .args = undefined, .format = .json, .failure = &failure };
    try std.testing.expectError(error.Io, cli.stdout("help\n"));
    try std.testing.expectEqual(diagnostics.Code.@"io.write_failed", failure.primary().?.code());
    try std.testing.expectEqual(error.BrokenPipe, failure.primary().?.cause.?.zig);
    failure.reset(.index);
    failure.succeed();
    try std.testing.expectError(error.Io, writeNotice(&cli, .{ .index = .{ .path = "input.fa", .count = 1 } }));
    try std.testing.expectEqual(diagnostics.Code.@"io.flush_failed", failure.primary().?.code());
    try std.testing.expect(failure.work_complete and !failure.complete);
}
