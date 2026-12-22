//! GET tests: region parsing, extraction through both sidecars, and CLI failures.

const std = @import("std");
const builtin = @import("builtin");
const main = @import("main");
const support = @import("support.zig");

const parseRegion = main.getter.parseRegion;
fn resolveRegion(idx: *const main.index_format.LoadedIndex, input: []const u8) !main.getter.ResolvedRegion {
    var failure: main.index_format.diagnostics.Failure = undefined;
    return main.getter.resolveRegion(idx, input, &failure);
}
const io = std.testing.io;

const ZFASTA_BIN = support.ZFASTA_BIN;
const expectCliFailure = support.expectCliFailure;
const expectCliSuccess = support.expectCliSuccess;
const expectUnknownOptionRejected = support.expectUnknownOptionRejected;
const uniqueArtifactPath = support.uniqueArtifactPath;
const writeFastaArtifact = support.writeFastaArtifact;
const writeZfi = support.writeZfi;
const captureExtractRegion = support.captureExtractRegion;

const GET_USAGE_STDERR = "error [usage.missing_argument] get: A required argument is missing. argument=request_source\nhint: Say what to get: names or regions, --names FILE, or --bed FILE.\n";

fn checkGetOperationAllocations(allocator: std.mem.Allocator, fasta_path: []const u8, source: main.getter.RequestSource) !void {
    const diagnostics = main.index_format.diagnostics;
    var failure: diagnostics.Failure = undefined;
    _ = main.getter.runGet(allocator, io, fasta_path, .{ .source = source }, &failure) catch |err| {
        if (err == error.OutOfMemory) {
            try std.testing.expectEqual(diagnostics.Code.@"resource.out_of_memory", failure.primary().?.code());
            return err;
        }
        try std.testing.expectEqual(error.InvalidRequest, err);
        try std.testing.expectEqual(diagnostics.Code.@"request.sequence_not_found", failure.primary().?.code());
        return;
    };
    return error.UnexpectedSuccess;
}

test "[unit] - [region parser]: distinguishes literal names and rightmost coordinate suffixes" {
    const Case = struct {
        input: []const u8,
        name: []const u8,
        start: u64 = 1,
        end: ?u64 = null,
        is_full: bool = true,
    };
    const max = std.math.maxInt(u64);
    const cases = [_]Case{
        .{ .input = "seq1", .name = "seq1" },
        .{ .input = "seq1:3-8", .name = "seq1", .start = 3, .end = 8, .is_full = false },
        .{ .input = "seq1:3-", .name = "seq1", .start = 3, .is_full = false },
        .{ .input = ":1-2", .name = "", .end = 2, .is_full = false },
        .{
            .input = "chromosome:GRCh38:1:1:248956422:1",
            .name = "chromosome:GRCh38:1:1:248956422:1",
        },
        .{
            .input = "chromosome:GRCh38:1:1:248956422:1:100-200",
            .name = "chromosome:GRCh38:1:1:248956422:1",
            .start = 100,
            .end = 200,
            .is_full = false,
        },
        .{ .input = "name:1-2:bad", .name = "name:1-2:bad" },
        .{ .input = "name:18446744073709551616-1", .name = "name:18446744073709551616-1" },
        .{ .input = "name:1-18446744073709551616", .name = "name:1-18446744073709551616" },
        .{
            .input = "name:18446744073709551615-18446744073709551615",
            .name = "name",
            .start = max,
            .end = max,
            .is_full = false,
        },
    };

    for (cases) |case| {
        const region = parseRegion(case.input);
        try std.testing.expectEqualStrings(case.name, region.name);
        try std.testing.expectEqual(case.start, region.start);
        try std.testing.expectEqual(case.end, region.end);
        try std.testing.expectEqual(case.is_full, region.is_full);
    }
}

test "[unit] - [get orientation]: composes independent reverse and complement operations" {
    const reverse_complement = main.getter.Orientation.reverseComplement();
    const reverse = main.getter.Orientation.reverseOnly();
    const complement = main.getter.Orientation.complementOnly();

    try std.testing.expect(reverse_complement.compose(reverse_complement).isIdentity());
    try std.testing.expectEqual(complement, reverse_complement.compose(reverse));
    try std.testing.expectEqual(reverse, reverse_complement.compose(complement));
}

test "[integration] - [region resolution]: preserves indexed coordinate geometry" {
    var idx = try support.loadIndex(std.testing.allocator, io, "tests/data/simple.fasta", .on_access);
    defer idx.deinit();

    const Case = struct {
        request: []const u8,
        start: u64,
        display_end: u64,
        num_bases: u64,
        is_full: bool = false,
    };
    const cases = [_]Case{
        .{ .request = "seq1", .start = 1, .display_end = 24, .num_bases = 24, .is_full = true },
        .{ .request = "seq1:1-12", .start = 1, .display_end = 12, .num_bases = 12 },
        .{ .request = "seq1:1-9999", .start = 1, .display_end = 9999, .num_bases = 24 },
        .{ .request = "seq1:1-1", .start = 1, .display_end = 1, .num_bases = 1 },
        .{ .request = "seq1:13-", .start = 13, .display_end = 24, .num_bases = 12 },
        .{ .request = "seq1:24-24", .start = 24, .display_end = 24, .num_bases = 1 },
        .{ .request = "seq1:1-24", .start = 1, .display_end = 24, .num_bases = 24 },
    };

    for (cases) |case| {
        const resolved = try resolveRegion(&idx, case.request);

        try std.testing.expectEqualStrings("seq1", resolved.name);
        try std.testing.expectEqual(case.start, resolved.start);
        try std.testing.expectEqual(case.display_end, resolved.display_end);
        try std.testing.expectEqual(case.num_bases, resolved.num_bases);
        try std.testing.expectEqual(case.is_full, resolved.is_full);
        try std.testing.expectEqual(@as(u64, 20), resolved.seq_offset);
    }
}

test "[cli] - [get]: NAME:START and NAME:-END are regions unless a record has that name" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const diagnostics = main.index_format.diagnostics;
    const ensembl = "chromosome:GRCh38:1:1:12:1";
    const path = try writeFastaArtifact(allocator, "get-open-regions", ">chr1 one\nACGTACGT\nAC\n>chr1:5\nTTTT\n>" ++ ensembl ++ " dna\nGGGGCCCC\n>x:-3\nCCCC\n>x\nAACCGGTT\n");
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{path});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{path});
    defer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};
    const answers = [_]struct { []const u8, []const u8 }{
        .{ "chr1:4", ">chr1:4-10\nTACGTAC\n" },
        .{ "chr1:-3", ">chr1:1-3\nACG\n" },
        .{ "chr1:10", ">chr1:10-10\nC\n" },
        .{ "chr1:007", ">chr1:7-10\nGTAC\n" },
        .{ "chr1:-99", ">chr1:1-99\nACGTACGTAC\n" },
        .{ "chr1:5", ">chr1:5\nTTTT\n" },
        .{ "chr1:5-", ">chr1:5-10\nACGTAC\n" },
        .{ "chr1:5:3", ">chr1:5:3-4\nTT\n" },
        .{ ensembl, ">" ++ ensembl ++ "\nGGGGCCCC\n" },
        .{ ensembl ++ ":6", ">" ++ ensembl ++ ":6-8\nCCC\n" },
        .{ "x:-3", ">x:-3\nCCCC\n" },
        .{ "x:-4", ">x:1-4\nAACC\n" },
    };
    const refusals = [_]struct { []const u8, diagnostics.Code }{
        .{ "chr1:0", .@"request.start_before_one" },
        .{ "chr1:-0", .@"request.end_before_start" },
        .{ "chr1:11", .@"request.start_after_sequence" },
        .{ "chr1:", .@"request.sequence_not_found" },
        .{ "chr1:-", .@"request.sequence_not_found" },
        .{ "chr1:+4", .@"request.sequence_not_found" },
        .{ "chr1:4x", .@"request.sequence_not_found" },
        .{ "chr1:18446744073709551616", .@"request.sequence_not_found" },
    };
    var asked: std.ArrayList([]const u8) = .empty;
    var printed: std.ArrayList(u8) = .empty;
    try asked.appendSlice(allocator, &.{ ZFASTA_BIN, "get", path });
    for (0..3) |_| for (answers) |answer| {
        try asked.append(allocator, answer[0]);
        try printed.appendSlice(allocator, answer[1]);
    };
    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    const rows = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ ZFASTA_BIN, "index", "--emit-fai", path } });
    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = fai_path, .data = rows.stdout });
    const indexed = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ ZFASTA_BIN, "index", path } });
    try std.testing.expectEqual(std.process.Child.Term{ .exited = 0 }, indexed.term);
    for ([_][]const u8{ "zfi", "fai" }) |source| {
        errdefer std.debug.print("index {s}\n", .{source});
        for (answers) |answer| {
            try expectCliSuccess(allocator, &.{ ZFASTA_BIN, "get", path, answer[0] }, answer[1]);
            try std.testing.expectEqualStrings(answer[1], try support.captureExtractRegion(allocator, path, answer[0]));
        }
        try expectCliSuccess(allocator, asked.items, printed.items);
        for (refusals) |refusal| try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "get", path, refusal[0] }, refusal[1]);
        const missing = try std.fmt.allocPrint(allocator, "error [request.sequence_not_found] get: \"positional requests\" request=1: Sequence was not found in the selected lookup. lookup_scope=complete_catalog index_source={s} identifier=\"chr9:5\"\nhint: Names are compared exactly, up to the first space. See some with: grep -m 3 '^>' {s}\n", .{ source, path });
        try expectCliFailure(allocator, &.{ ZFASTA_BIN, "get", path, "chr9:5" }, 1, missing);
        std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
    }
}

test "[cli] - [get diagnostics]: a failed request names its cause and what to type" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const path = try writeFastaArtifact(allocator, "get-hints", ">chr1\nACGTACGTAC\n");
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{path});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
    const bed = try writeFastaArtifact(allocator, "get-hints-bed", "# spaces\nchr1 0 4\n");
    defer std.Io.Dir.cwd().deleteFile(io, bed) catch {};

    const make_one = try std.fmt.allocPrint(allocator, "No index was found for the FASTA input. zfi_source=zfi fai_source=fai\nhint: Make one with: z-fasta index {s}\n", .{path});
    const fai_label = try support.textLabel(allocator, try std.fmt.allocPrint(allocator, "{s}.fai", .{path}));
    try expectCliFailure(allocator, &.{ ZFASTA_BIN, "get", path, "chr1" }, 1, try std.fmt.allocPrint(allocator, "error [index.not_found] get: {s}: {s}", .{ fai_label, make_one }));
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "get", path, "chr1" }, .@"index.not_found");

    try support.writeZfi(allocator, path, ">chr1\nACGTACGTAC\n");
    for ([_][]const u8{ "chr1:1,0-1,2", "chr1:1,0-", "chr1:1,0", "chr1:-1,0" }) |region| {
        const text = try std.fmt.allocPrint(allocator, "error [request.commas_in_region] get: \"positional requests\" request=1: Region has commas in its numbers. region=\"{s}\"\nhint: Write the numbers without commas, as in chr1:1000-2000.\n", .{region});
        try expectCliFailure(allocator, &.{ ZFASTA_BIN, "get", path, region }, 1, text);
        try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "get", path, region }, .@"request.commas_in_region");
    }
    for ([_][]const u8{ "chr1,2", "chr1:1,x", "chr1:,", "chr1:1,0-2,0-3", "chr1:" ++ "1," ** 70 ++ "1" }) |name| {
        try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "get", path, name }, .@"request.sequence_not_found");
    }

    const listed = try writeFastaArtifact(allocator, "get-hints-names", "chr1:1,0-1,2\n");
    defer std.Io.Dir.cwd().deleteFile(io, listed) catch {};
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "get", path, "--names", listed }, .@"request.sequence_not_found");

    const bed_text = try std.fmt.allocPrint(allocator, "error [request.bed.not_tab_separated] get: {s}:2 column=5 offset=13 request=1: BED row has spaces where it needs tabs.\nhint: Separate the fields of each row with one tab.\n", .{try support.textLabel(allocator, bed)});
    try expectCliFailure(allocator, &.{ ZFASTA_BIN, "get", path, "--bed", bed }, 1, bed_text);
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "get", path, "--bed", bed }, .@"request.bed.not_tab_separated");
}

test "[integration] - [region resolution]: accepts a pipe-delimited protein identifier" {
    var idx = try support.loadIndex(std.testing.allocator, io, "tests/data/proteome.fasta", .on_access);
    defer idx.deinit();

    const r = try resolveRegion(&idx, "sp|P12345|PROT_HUMAN:1-10");

    try std.testing.expectEqualStrings("sp|P12345|PROT_HUMAN", r.name);
    try std.testing.expectEqual(@as(u64, 10), r.num_bases);
}

test "[integration] - [region resolution]: accepts a 200-byte identifier" {
    var idx = try support.loadIndex(std.testing.allocator, io, "tests/data/edge_cases.fasta", .on_access);
    defer idx.deinit();

    const long_name = "A" ** 200;
    const r = try resolveRegion(&idx, long_name);

    try std.testing.expectEqualStrings(long_name, r.name);
    try std.testing.expect(r.is_full);
    try std.testing.expectEqual(@as(u64, 8), r.num_bases);
}

test "[property] - [get extraction]: zfi and fai match across uniform FASTA lines" {
    const data = @embedFile("data/simple.fasta");
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const path = try writeFastaArtifact(allocator, "get-sam", data);
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{path});
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{path});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};

    try writeZfi(allocator, path, data);

    const zfi_output = try captureExtractRegion(allocator, path, "seq1:10-15");
    const expected =
        \\>seq1:10-15
        \\CGTACG
        \\
    ;
    try std.testing.expectEqualStrings(expected, zfi_output);

    try std.Io.Dir.cwd().deleteFile(io, zfi_path);
    {
        const fai_file = try std.Io.Dir.cwd().createFile(io, fai_path, .{});
        defer fai_file.close(io);
        try std.Io.File.writeStreamingAll(
            fai_file,
            io,
            "seq1\t24\t20\t12\t13\nseq2\t12\t69\t12\t13\n",
        );
    }
    const fai_output = try captureExtractRegion(allocator, path, "seq1:10-15");

    try std.testing.expectEqualStrings(expected, fai_output);
    try std.testing.expectEqualStrings(zfi_output, fai_output);
}

test "[integration] - [get extraction]: preserves lowercase and nonstandard bytes" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const lowercase = try captureExtractRegion(allocator, "tests/data/edge_cases.fasta", "lowercase");
    const nonstandard = try captureExtractRegion(allocator, "tests/data/edge_cases.fasta", "nonstandard");

    try std.testing.expectEqualStrings(">lowercase\nacgtACGTacgt\n", lowercase);
    try std.testing.expectEqualStrings(">nonstandard\nACG*-NACGT\n", nonstandard);
}

test "[integration] - [get extraction]: extracts across non-uniform FASTA lines" {
    const data =
        \\>mixed_widths internal line widths vary
        \\AAAACCCCGGGG
        \\TTTTAA
        \\AACCCCGGGGTT
        \\TT
        \\
    ;
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const path = try writeFastaArtifact(allocator, "get-messy", data);
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{path});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};

    try writeZfi(allocator, path, data);

    const region = "mixed_widths:3-24";
    const output = try captureExtractRegion(allocator, path, region);

    const expected =
        \\>mixed_widths:3-24
        \\AACCCCGGGGTTTTAAAACCCC
        \\
    ;
    try std.testing.expectEqualStrings(expected, output);
}

test "[cli] - [get]: selects the first empty identifier through zfi and fai" {
    const data = ">\nAAAA\n>\nCCCCCC\n";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const fasta_path = try writeFastaArtifact(allocator, "get-empty-name", data);
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta_path});
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{fasta_path});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};

    try writeZfi(allocator, fasta_path, data);
    try expectCliSuccess(allocator, &.{ ZFASTA_BIN, "get", fasta_path, "" }, ">\nAAAA\n");

    try std.Io.Dir.cwd().deleteFile(io, zfi_path);
    {
        const fai_file = try std.Io.Dir.cwd().createFile(io, fai_path, .{});
        defer fai_file.close(io);
        try std.Io.File.writeStreamingAll(fai_file, io, "\t4\t2\t4\t5\n\t6\t9\t6\t7\n");
    }
    try expectCliSuccess(allocator, &.{ ZFASTA_BIN, "get", fasta_path, "" }, ">\nAAAA\n");
}

test "[cli] - [get]: rejects unknown options regardless of position" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const fasta = "tests/data/simple.fasta";
    const unknown = "--not-a-flag";

    try expectUnknownOptionRejected(allocator, &.{ ZFASTA_BIN, "get", unknown, fasta, "seq1" }, unknown);
    try expectUnknownOptionRejected(allocator, &.{ ZFASTA_BIN, "get", fasta, unknown, "seq1" }, unknown);
    try expectUnknownOptionRejected(allocator, &.{ ZFASTA_BIN, "get", fasta, "seq1", unknown }, unknown);
    try expectUnknownOptionRejected(allocator, &.{ ZFASTA_BIN, "get", fasta, "--chunk-size", "1", "seq1" }, "--chunk-size");
    try expectUnknownOptionRejected(allocator, &.{ ZFASTA_BIN, "get", fasta, "--bed", "tests/data/simple.bed", "--chunk-size=-1" }, "--chunk-size=-1");
}

test "[cli] - [get]: rejects repeated request source flags" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const fasta = "tests/data/simple.fasta";

    try expectCliFailure(
        allocator,
        &.{ ZFASTA_BIN, "get", fasta, "--bed", "first.bed", "--bed", "second.bed" },
        1,
        "error [usage.repeated_option] get: This option cannot be repeated. option=bed\nhint: Correct the command arguments; use --help for accepted options.\n",
    );
    try expectCliFailure(
        allocator,
        &.{ ZFASTA_BIN, "get", fasta, "--names", "first.txt", "--names", "second.txt" },
        1,
        "error [usage.repeated_option] get: This option cannot be repeated. option=names\nhint: Correct the command arguments; use --help for accepted options.\n",
    );
}

test "[cli] - [get]: rejects mixed request source families" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const fasta = "tests/data/simple.fasta";
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "get", fasta, "seq1", "--names", "ids.txt" }, .@"usage.conflicting_options");
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "get", fasta, "seq1", "--bed", "regions.bed" }, .@"usage.conflicting_options");
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "get", fasta, "--names", "ids.txt", "--bed", "regions.bed" }, .@"usage.conflicting_options");
}

test "[cli] - [get]: rejects strand handling outside BED input" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const fasta = "tests/data/simple.fasta";
    const expected = "error [usage.option_requires] get: An option prerequisite is missing. option=strand_aware required=bed\nhint: Correct the command arguments; use --help for accepted options.\n";

    try expectCliFailure(allocator, &.{ ZFASTA_BIN, "get", fasta, "seq1", "--strand-aware" }, 1, expected);
    try expectCliFailure(allocator, &.{ ZFASTA_BIN, "get", fasta, "--names", "ids.txt", "--honor-strand" }, 1, expected);
}

test "[cli] - [get]: takes 1,024 regions on the command line and refuses one more" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const argv = [_][]const u8{ ZFASTA_BIN, "get", "tests/data/simple.fasta" } ++ [_][]const u8{"seq1:1-4"} ** 1025;

    try expectCliSuccess(allocator, argv[0 .. argv.len - 1], ">seq1:1-4\nACGT\n" ** 1024);
    try expectCliFailure(allocator, &argv, 1, "error [resource.capacity_limit_exceeded] get: Requested storage exceeds supported capacity. capacity_role=positional_requests limit=1024 required=1025\nhint: For more, use a list: --names FILE or --bed FILE.\n");
}

test "[cli] - [get names]: accepts the index name-length boundary in both formats" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const name = try allocator.alloc(u8, main.indexer.MAX_INDEX_NAME_LEN);
    @memset(name, 'A');
    var fasta = std.ArrayList(u8).empty;
    try fasta.ensureTotalCapacity(allocator, name.len + 4);
    try fasta.append(allocator, '>');
    try fasta.appendSlice(allocator, name);
    try fasta.appendSlice(allocator, "\nA\n");
    const names_path = try uniqueArtifactPath(allocator, "names-max", "txt");
    defer std.Io.Dir.cwd().deleteFile(io, names_path) catch {};
    {
        const names_file = try std.Io.Dir.cwd().createFile(io, names_path, .{});
        defer names_file.close(io);
        try std.Io.File.writeStreamingAll(names_file, io, name);
        try std.Io.File.writeStreamingAll(names_file, io, "\r\n");
    }
    var expected = std.ArrayList(u8).empty;
    try expected.ensureTotalCapacity(allocator, name.len + 5);
    try expected.append(allocator, '>');
    try expected.appendSlice(allocator, name);
    try expected.appendSlice(allocator, "\nA\n");

    const zfi_fasta = try writeFastaArtifact(allocator, "names-max-zfi", fasta.items);
    defer std.Io.Dir.cwd().deleteFile(io, zfi_fasta) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{zfi_fasta});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
    try writeZfi(allocator, zfi_fasta, fasta.items);

    const fai_fasta = try writeFastaArtifact(allocator, "names-max-fai", fasta.items);
    defer std.Io.Dir.cwd().deleteFile(io, fai_fasta) catch {};
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{fai_fasta});
    defer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};
    {
        const fai_file = try std.Io.Dir.cwd().createFile(io, fai_path, .{});
        defer fai_file.close(io);
        var buf: [128]u8 = undefined;
        const fields = try std.fmt.bufPrint(&buf, "\t1\t{d}\t1\t2\n", .{name.len + 2});
        try std.Io.File.writeStreamingAll(fai_file, io, name);
        try std.Io.File.writeStreamingAll(fai_file, io, fields);
    }

    try expectCliSuccess(allocator, &.{ ZFASTA_BIN, "get", zfi_fasta, "--names", names_path }, expected.items);
    try expectCliSuccess(allocator, &.{ ZFASTA_BIN, "get", fai_fasta, "--names", names_path }, expected.items);
}

test "[cli] - [get names]: rejects a request name above the index limit" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const names_path = try uniqueArtifactPath(allocator, "names-too-long", "txt");
    defer std.Io.Dir.cwd().deleteFile(io, names_path) catch {};
    const name = try allocator.alloc(u8, main.indexer.MAX_INDEX_NAME_LEN + 1);
    @memset(name, 'A');
    {
        const names_file = try std.Io.Dir.cwd().createFile(io, names_path, .{});
        defer names_file.close(io);
        try std.Io.File.writeStreamingAll(names_file, io, name);
    }

    const expected_delivery = try std.fmt.allocPrint(allocator, "error [request.identifier_too_long] get: {s}:1 column=1 offset=0 request=1: Request identifier exceeds its byte limit. identifier_bytes=65536 limit_bytes=65535\nhint: Correct the request named above.\n", .{try support.textLabel(allocator, names_path)});
    defer allocator.free(expected_delivery);
    try expectCliFailure(
        allocator,
        &.{ ZFASTA_BIN, "get", "tests/data/simple.fasta", "--names", names_path },
        1,
        expected_delivery,
    );
}

test "[cli] - [get]: missing FASTA path returns an exact error" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const missing = "tests/data/definitely-missing-cli-failure.fasta";
    const expected = "error [io.file_not_found] get: \"tests/data/definitely-missing-cli-failure.fasta\": Required file was not found. cause=\"FileNotFound\"\nhint: Check the name and the folder.\n";

    try expectCliFailure(allocator, &.{ ZFASTA_BIN, "get", missing, "seq1" }, 1, expected);
    try expectCliFailure(allocator, &.{ ZFASTA_BIN, "get", "tests/data/simple.fasta/child", "seq1" }, 1, "error [io.open_failed] get: \"tests/data/simple.fasta/child\": Could not open the required input. cause=\"NotDir\"\nhint: Look at the file and the cause named above.\n");
}

test "[cli] - [get]: validates FASTA and sidecar before request input" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    try expectCliFailure(
        allocator,
        &.{ ZFASTA_BIN, "get", "tests/data/definitely-missing-source-order.fasta", "--names", "also-missing.txt" },
        1,
        "error [io.file_not_found] get: \"tests/data/definitely-missing-source-order.fasta\": Required file was not found. cause=\"FileNotFound\"\nhint: Check the name and the folder.\n",
    );
    try expectCliFailure(
        allocator,
        &.{ ZFASTA_BIN, "get", "tests/data/simple.fasta", "--names", "tests/data/also-missing.txt" },
        1,
        "error [io.file_not_found] get: \"tests/data/also-missing.txt\": Required file was not found. cause=\"FileNotFound\"\nhint: Check the name and the folder.\n",
    );
    try expectCliFailure(
        allocator,
        &.{ ZFASTA_BIN, "get", "tests/data/simple.fasta", "--names", "tests/data/simple.fasta/child" },
        1,
        "error [io.open_failed] get: \"tests/data/simple.fasta/child\": Could not open the required input. cause=\"NotDir\"\nhint: Look at the file and the cause named above.\n",
    );
}

test "[cli] - [get]: invalid zfi blocks a valid fai" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const fasta = try writeFastaArtifact(allocator, "invalid-zfi-cli", ">seq\nACGT\n");
    defer std.Io.Dir.cwd().deleteFile(io, fasta) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta});
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{fasta});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};

    {
        const fai_file = try std.Io.Dir.cwd().createFile(io, fai_path, .{});
        defer fai_file.close(io);
        try std.Io.File.writeStreamingAll(fai_file, io, "seq\t4\t5\t4\t5\n");
    }
    {
        const zfi_file = try std.Io.Dir.cwd().createFile(io, zfi_path, .{});
        defer zfi_file.close(io);
        try std.Io.File.writeStreamingAll(zfi_file, io, "not a zfi index");
    }

    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "get", fasta, "seq" }, .@"index.invalid_magic");
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "get", fasta, "--names", "missing.txt" }, .@"index.invalid_magic");
}

test "[cli] - [get requests]: a wrong request anywhere in a file is found before any output" {
    const diagnostics = main.index_format.diagnostics;
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const fasta = ">seq1\nACGTACGT\n>n143839\nCCCC\n>n27665\nAAAAAAAA\n>XDB0Y33\nGG\n>ES1RJMDY\nTTTT\n";
    const with_zfi = try writeFastaArtifact(allocator, "list-checks-zfi", fasta);
    defer std.Io.Dir.cwd().deleteFile(io, with_zfi) catch {};
    try support.writeZfi(allocator, with_zfi, fasta);
    defer std.Io.Dir.cwd().deleteFile(io, std.fmt.allocPrint(allocator, "{s}.zfi", .{with_zfi}) catch unreachable) catch {};
    const with_fai = try writeFastaArtifact(allocator, "list-checks-fai", fasta);
    defer std.Io.Dir.cwd().deleteFile(io, with_fai) catch {};
    const fai = try std.fmt.allocPrint(allocator, "{s}.fai", .{with_fai});
    defer std.Io.Dir.cwd().deleteFile(io, fai) catch {};
    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = fai, .data = "seq1\t8\t6\t8\t9\nn143839\t4\t24\t4\t5\nn27665\t8\t37\t8\t9\nXDB0Y33\t2\t55\t2\t3\nES1RJMDY\t4\t68\t4\t5\n" });
    const list = try uniqueArtifactPath(allocator, "list-checks", "txt");
    defer std.Io.Dir.cwd().deleteFile(io, list) catch {};

    for ([_][]const u8{ with_zfi, with_fai }) |path| {
        for ([_]struct { option: []const u8, row: []const u8, before: usize, last: []const u8, after: usize, code: diagnostics.Code, extra: []const []const u8 = &.{} }{
            .{ .option = "--names", .row = "seq1\n", .before = 1, .last = "missing\n", .after = 1, .code = .@"request.sequence_not_found" },
            .{ .option = "--names", .row = "seq1\n", .before = 65_600, .last = "missing\n", .after = 0, .code = .@"request.sequence_not_found" },
            .{ .option = "--names", .row = "seq1\n", .before = 200_000, .last = "missing\n", .after = 70_000, .code = .@"request.sequence_not_found" },
            .{ .option = "--names", .row = "seq1\n", .before = 65_600, .last = "x" ** 65_536 ++ "\n", .after = 1, .code = .@"request.identifier_too_long" },
            .{ .option = "--names", .row = "seq1\n", .before = 65_600, .last = "x" ** 70_000 ++ "\n", .after = 1, .code = .@"resource.line_buffer_exceeded" },
            .{ .option = "--bed", .row = "seq1\t0\t1\n", .before = 9_000, .last = "missing\t0\t1\n", .after = 0, .code = .@"request.sequence_not_found" },
            .{ .option = "--bed", .row = "seq1\t0\t1\nn27665\t0\t1\n", .before = 4_000, .last = "missing\t0\t1\n", .after = 8_000, .code = .@"request.sequence_not_found" },
            .{ .option = "--bed", .row = "seq1\t7\t8\n", .before = 9_000, .last = "seq1\t8\t9\n", .after = 9_000, .code = .@"request.start_after_sequence" },
            .{ .option = "--bed", .row = "n27665\t7\t8\n", .before = 9_000, .last = "n27665\t8\t9\n", .after = 9_000, .code = .@"request.start_after_sequence" },
            .{ .option = "--bed", .row = "seq1\t0\t1\n", .before = 30_000, .last = "seq1\t0\n", .after = 1, .code = .@"request.bed.field_missing" },
            .{ .option = "--bed", .row = "seq1\t0\t1\t.\t0\t-\n", .before = 9_000, .last = "seq1\t0\t1\t.\t0\t?\n", .after = 1, .code = .@"request.bed.invalid_strand", .extra = &.{"--strand-aware"} },
        }) |case| {
            var rows: std.ArrayList(u8) = .empty;
            for (0..case.before) |_| try rows.appendSlice(allocator, case.row);
            try rows.appendSlice(allocator, case.last);
            for (0..case.after) |_| try rows.appendSlice(allocator, case.row);
            try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = list, .data = rows.items });
            try support.expectCliFailureCode(allocator, try std.mem.concat(allocator, []const u8, &.{ &.{ ZFASTA_BIN, "get", path, case.option, list }, case.extra }), case.code);
        }

        const rows = "seq1\t7\t9\n" ** 4_000;
        const records = ">seq1:8-9\nT\n" ** 4_000;
        for ([_][2][]const u8{
            .{ rows ++ "n27665\t4\t8\nn143839\t3\t4\n", records ++ ">n27665:5-8\nAAAA\n>n143839:4-4\nC\n" },
            .{ rows ++ "ES1RJMDY\t2\t4\nXDB0Y33\t1\t2\n", records ++ ">ES1RJMDY:3-4\nTT\n>XDB0Y33:2-2\nG\n" },
        }) |right| {
            const twice = try std.mem.concat(allocator, u8, &.{ right[0], right[0] });
            const expected = try std.mem.concat(allocator, u8, &.{ right[1], right[1] });
            try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = list, .data = twice });
            try expectCliSuccess(allocator, &.{ ZFASTA_BIN, "get", path, "--bed", list }, expected);
            try support.expectCliStdinResult(allocator, &.{ ZFASTA_BIN, "get", path, "--bed", "-" }, twice, 0, expected, "");
        }
    }
}

test "[cli] - [get]: a reader that closes stdout ends the run quietly with 141" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    var data: std.ArrayList(u8) = .empty;
    try data.appendSlice(allocator, ">long\n");
    for (0..16 * 1024) |_| try data.appendSlice(allocator, "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n");
    const fasta = try writeFastaArtifact(allocator, "get-closed-stdout", data.items);
    defer std.Io.Dir.cwd().deleteFile(io, fasta) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};

    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    const spawn_io = threaded.io();
    const indexed = try std.process.run(allocator, spawn_io, .{ .argv = &.{ ZFASTA_BIN, "index", fasta } });
    try std.testing.expectEqual(std.process.Child.Term{ .exited = 0 }, indexed.term);
    var child = try std.process.spawn(spawn_io, .{ .argv = &.{ ZFASTA_BIN, "get", fasta, "long" }, .stdout = .pipe, .stderr = .pipe });
    child.stdout.?.close(spawn_io);
    child.stdout = null;
    var stderr_buffer: [1024]u8 = undefined;
    var stderr_reader = child.stderr.?.readerStreaming(spawn_io, &stderr_buffer);
    const stderr = try stderr_reader.interface.allocRemaining(allocator, .limited(64 * 1024));
    switch (try child.wait(spawn_io)) {
        .exited => |code| try std.testing.expectEqual(@as(u8, 141), code),
        else => return error.ChildProcessFailed,
    }
    try std.testing.expectEqualStrings("", stderr);
}

test "[cli] - [get]: rejects invalid requests, missing names, and transform conflicts" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const fasta = try writeFastaArtifact(allocator, "get-cli-errors", @embedFile("data/simple.fasta"));
    defer std.Io.Dir.cwd().deleteFile(io, fasta) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};

    {
        var threaded = std.Io.Threaded.init(allocator, .{});
        defer threaded.deinit();
        const spawn_io = threaded.io();
        const indexed = try std.process.run(allocator, spawn_io, .{
            .argv = &.{ ZFASTA_BIN, "index", fasta },
            .stdout_limit = .limited(64 * 1024),
            .stderr_limit = .limited(64 * 1024),
        });
        defer allocator.free(indexed.stdout);
        defer allocator.free(indexed.stderr);
        switch (indexed.term) {
            .exited => |code| try std.testing.expectEqual(@as(u8, 0), code),
            else => return error.ChildProcessFailed,
        }
    }

    try expectCliFailure(allocator, &.{ ZFASTA_BIN, "get", fasta }, 1, GET_USAGE_STDERR);
    try expectCliFailure(
        allocator,
        &.{ ZFASTA_BIN, "get", fasta, "missing" },
        1,
        try std.fmt.allocPrint(allocator, "error [request.sequence_not_found] get: \"positional requests\" request=1: Sequence was not found in the selected lookup. lookup_scope=complete_catalog index_source=zfi identifier=\"missing\"\nhint: Names are compared exactly, up to the first space. See some with: grep -m 3 '^>' {s}\n", .{fasta}),
    );
    try expectCliFailure(
        allocator,
        &.{ ZFASTA_BIN, "get", fasta, "seq1:0-1" },
        1,
        "error [request.start_before_one] get: \"positional requests\" request=1: Inclusive request start must be at least one. start=0 coordinate_system=one_based_inclusive\nhint: Positions count from 1. Only a BED file counts from 0.\n",
    );
    try expectCliFailure(
        allocator,
        &.{ ZFASTA_BIN, "get", fasta, "seq1:25-25" },
        1,
        "error [request.start_after_sequence] get: \"positional requests\" request=1: Request start exceeds the indexed sequence length. start=25 sequence_length=24\nhint: Choose a start inside the record.\n",
    );
    try expectCliFailure(
        allocator,
        &.{ ZFASTA_BIN, "get", fasta, "seq1:10-9" },
        1,
        "error [request.end_before_start] get: \"positional requests\" request=1: Request end is before its start. start=10 end=9\nhint: Give the smaller number first.\n",
    );
    try expectCliFailure(
        allocator,
        &.{ ZFASTA_BIN, "get", fasta, "seq1", "--annotate-rc" },
        1,
        "error [usage.option_requires] get: An option prerequisite is missing. option=annotate_rc required=transform_or_strand\nhint: Correct the command arguments; use --help for accepted options.\n",
    );
    try expectCliFailure(
        allocator,
        &.{ ZFASTA_BIN, "get", fasta, "--rc", "--complement-only", "seq1" },
        1,
        "error [usage.conflicting_options] get: Selected options conflict. arguments=rc,complement_only\nhint: Correct the command arguments; use --help for accepted options.\n",
    );
    const empty_names = try writeFastaArtifact(allocator, "get-empty-names", "");
    defer std.Io.Dir.cwd().deleteFile(io, empty_names) catch {};
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "get", fasta, "--names", empty_names }, .@"request.no_regions");
}

test "[cli] - [get]: a record named like a region is found when no record has the name before the colon" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const path = try writeFastaArtifact(allocator, "get-named-like-a-region", ">chr1:3-6\nGTAC\n>x:2-3\nTT\n>x\nACGTA\n>y:4-\nCC\n");
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    const indexes = [_][]const u8{ try std.fmt.allocPrint(allocator, "{s}.zfi", .{path}), try std.fmt.allocPrint(allocator, "{s}.fai", .{path}) };
    defer for (indexes) |index| std.Io.Dir.cwd().deleteFile(io, index) catch {};
    const fai = try std.process.run(allocator, io, .{ .argv = &.{ ZFASTA_BIN, "index", "--emit-fai", path } });
    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = indexes[1], .data = fai.stdout });
    _ = try std.process.run(allocator, io, .{ .argv = &.{ ZFASTA_BIN, "index", path } });
    for (indexes) |index| {
        errdefer std.debug.print("{s}\n", .{index});
        try expectCliSuccess(allocator, &.{ ZFASTA_BIN, "get", path, "chr1:3-6" }, ">chr1:3-6\nGTAC\n");
        try expectCliSuccess(allocator, &.{ ZFASTA_BIN, "get", path, "x:2-3", "chr1:3-6", "y:4-", "x" }, ">x:2-3\nCG\n>chr1:3-6\nGTAC\n>y:4-\nCC\n>x\nACGTA\n");
        try expectCliSuccess(allocator, &.{ ZFASTA_BIN, "get", "--rc", path, "chr1:3-6" }, ">chr1:3-6\nGTAC\n");
        for ([_][]const u8{ "nope:1-2", "chr1:3-7", "chr1:3-6:1-2" }, [_][]const u8{ "nope", "chr1", "" }) |request, missing| {
            const result = try std.process.run(allocator, io, .{ .argv = &.{ ZFASTA_BIN, "get", path, "chr1:3-6", request } });
            if (missing.len == 0) {
                try std.testing.expectEqualStrings(">chr1:3-6\nGTAC\n>chr1:3-6:1-2\nGT\n", result.stdout);
                continue;
            }
            try std.testing.expectEqualStrings("", result.stdout);
            try std.testing.expect(std.mem.find(u8, result.stderr, try std.fmt.allocPrint(allocator, "request=2: Sequence was not found in the selected lookup. lookup_scope=complete_catalog index_source={s} identifier=\"{s}\"", .{ index[index.len - 3 ..], missing })) != null);
        }
        std.Io.Dir.cwd().deleteFile(io, index) catch {};
    }
}

test "[cli] - [get]: reads names and BED requests from standard input" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const fasta = "tests/data/simple.fasta";
    try support.expectCliStdinResult(allocator, &.{ ZFASTA_BIN, "get", fasta, "--names", "-" }, "seq2\nseq1\n", 0, ">seq2\nGGGGCCCCAAAA\n>seq1\nACGTACGTACGTACGTACGTACGT\n", "");
    try support.expectCliStdinResult(allocator, &.{ ZFASTA_BIN, "get", fasta, "--bed", "-", "--strand-aware" }, "seq1\t0\t4\nseq2\t8\t12\tr\t0\t-\n", 0, ">seq1:1-4\nACGT\n>seq2:9-12\nTTTT\n", "");
    try support.expectCliStdinResult(allocator, &.{ ZFASTA_BIN, "get", fasta, "--names", "-" }, "seq2\nmissing\n", 1, "", "error [request.sequence_not_found] get: \"stdin\":2 request=2: Sequence was not found in the selected lookup. lookup_scope=complete_catalog index_source=zfi identifier=\"missing\"\nhint: Names are compared exactly, up to the first space. See some with: grep -m 3 '^>' tests/data/simple.fasta\n");
    try support.expectCliStdinResult(allocator, &.{ ZFASTA_BIN, "get", fasta, "--bed", "-" }, "seq1\t4\t2\n", 1, "", "error [request.bed.invalid_interval] get: \"stdin\":1 column=6 offset=5 request=1: BED end must be greater than start. start=4 end=2 coordinate_system=zero_based_half_open\nhint: A BED interval stops before its end, so the end has to be the larger number.\n");
}

test "[cli] - [get requests]: a pipe is matched against the .fai like a file, with the same line limit" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const line_limit = 69631;
    const pipe_buffer_bytes = 2 * line_limit;
    const fai_bytes = 16 * pipe_buffer_bytes;
    const fasta = try writeFastaArtifact(allocator, "piped-requests", ">seq1\nACGTACGT\n>seq2\nGGGG\n");
    defer std.Io.Dir.cwd().deleteFile(io, fasta) catch {};
    const fai = try std.fmt.allocPrint(allocator, "{s}.fai", .{fasta});
    defer std.Io.Dir.cwd().deleteFile(io, fai) catch {};
    const rows = "seq1\t8\t6\t8\t9\nseq2\t4\t21\t4\t5\n";
    {
        const file = try std.Io.Dir.cwd().createFile(io, fai, .{});
        defer file.close(io);
        try std.Io.File.writeStreamingAll(file, io, rows);
        try file.setLength(io, fai_bytes);
    }
    const by_name = [_][]const u8{ ZFASTA_BIN, "get", fasta, "--names", "-" };
    const by_bed = [_][]const u8{ ZFASTA_BIN, "get", fasta, "--bed", "-" };

    const list = try writeFastaArtifact(allocator, "piped-requests-list", "seq2\nnope\n");
    defer std.Io.Dir.cwd().deleteFile(io, list) catch {};
    const hole_at_the_end = try std.fmt.allocPrint(allocator, "error [index.fai.field_missing] get: {s}:3 column={d} offset={d} record=3: A required FAI field is missing or empty. field=length column_number=2\nhint: If this is the right FASTA, make its index again with: z-fasta index {s}\n", .{ try support.textLabel(allocator, fai), fai_bytes - rows.len + 1, fai_bytes, fasta });
    try expectCliFailure(allocator, &.{ ZFASTA_BIN, "get", fasta, "--names", list }, 1, hole_at_the_end);
    try support.expectCliStdinResult(allocator, &by_name, "seq2\nnope\n", 1, "", hole_at_the_end);

    const most = pipe_buffer_bytes / 5 + 1;
    for ([_]usize{ 0, most - 2, most }) |repeats| {
        const names = try std.mem.concat(allocator, u8, &.{ ("seq1\n" ** most)[0 .. 5 * repeats], "seq2" });
        const records = try std.mem.concat(allocator, u8, &.{ (">seq1\nACGTACGT\n" ** most)[0 .. 15 * repeats], ">seq2\nGGGG\n" });
        try support.expectCliStdinResult(allocator, &by_name, names, 0, records, "");

        const row = "seq2\t1\t3\t";
        const comments = ("# no\n" ** most)[0 .. 5 * repeats];
        const longest = try std.mem.concat(allocator, u8, &.{ comments, row, "x" ** (line_limit - row.len - 1), "\n" });
        try support.expectCliStdinResult(allocator, &by_bed, longest, 0, ">seq2:2-3\nGG\n", "");
        const too_long = try std.mem.concat(allocator, u8, &.{ comments, row, "x" ** (line_limit - row.len), "\n" });
        const refused = try std.fmt.allocPrint(allocator, "error [resource.line_buffer_exceeded] get: \"stdin\":{d} column=1 offset={d} request=1: Input line exceeds the reader limit. buffer_bytes=69631 observed_bytes=at least 69631\nhint: Reduce the requested size or use a host with sufficient capacity.\n", .{ repeats + 1, comments.len });
        try support.expectCliStdinResult(allocator, &by_bed, too_long, 1, "", refused);
    }
}

test "[cli] - [get requests]: reads a FIFO once, and only after an index was found" {
    if (comptime builtin.os.tag != .linux) return error.SkipZigTest;
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const fasta = try writeFastaArtifact(allocator, "fifo-requests", ">seq1\nACGTACGT\n>seq2\nGGGG\n");
    defer std.Io.Dir.cwd().deleteFile(io, fasta) catch {};
    const fifo = try uniqueArtifactPath(allocator, "fifo-requests", "txt");
    defer std.Io.Dir.cwd().deleteFile(io, fifo) catch {};
    const linux = std.os.linux;
    try std.testing.expectEqual(linux.E.SUCCESS, linux.errno(linux.mknodat(linux.AT.FDCWD, try allocator.dupeZ(u8, fifo), linux.S.IFIFO | 0o600, 0)));
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "get", fasta, "--names", fifo }, .@"index.not_found");

    const fai = try std.fmt.allocPrint(allocator, "{s}.fai", .{fasta});
    defer std.Io.Dir.cwd().deleteFile(io, fai) catch {};
    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = fai, .data = "seq1\t8\t6\t8\t9\nseq2\t4\t21\t4\t5\n" });
    const script = "printf 'seq2\\nseq1\\n' > \"$1\" & exec \"$2\" get \"$3\" --names \"$1\"";
    try expectCliSuccess(allocator, &.{ "/bin/sh", "-c", script, "sh", fifo, ZFASTA_BIN, fasta }, ">seq2\nGGGG\n>seq1\nACGTACGT\n");
}

test "[cli] - [get bed]: converts coordinates and skips metadata lines" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const bed_path = try uniqueArtifactPath(allocator, "bed-parser-success", "bed");
    defer std.Io.Dir.cwd().deleteFile(io, bed_path) catch {};
    {
        const bed_file = try std.Io.Dir.cwd().createFile(io, bed_path, .{});
        defer bed_file.close(io);
        try std.Io.File.writeStreamingAll(
            bed_file,
            io,
            "track name=ignored\n# ignored\nbrowser position chr1:1-10\nseq1\t0\t1\nseq1\t5\t9\r\n",
        );
    }

    try expectCliSuccess(
        allocator,
        &.{ ZFASTA_BIN, "get", "tests/data/simple.fasta", "--bed", bed_path },
        ">seq1:1-1\nA\n>seq1:6-9\nCGTA\n",
    );
}

test "[cli] - [get bed]: reports parser boundary errors" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const bed_path = try uniqueArtifactPath(allocator, "bed-parser-failures", "bed");
    defer std.Io.Dir.cwd().deleteFile(io, bed_path) catch {};
    const Case = struct {
        line: []const u8,
        code: main.index_format.diagnostics.Code,
    };
    const cases = [_]Case{
        .{ .line = "\t0\t1\n", .code = .@"request.bed.field_missing" },
        .{ .line = "seq1\n", .code = .@"request.bed.field_missing" },
        .{ .line = "seq1\t0\n", .code = .@"request.bed.field_missing" },
        .{ .line = "seq1\t-0\t10\n", .code = .@"request.bed.invalid_coordinate" },
        .{ .line = "seq1\t+1\t10\n", .code = .@"request.bed.invalid_coordinate" },
        .{ .line = "seq1\t1_0\t20\n", .code = .@"request.bed.invalid_coordinate" },
        .{ .line = "seq1\t18446744073709551616\t20\n", .code = .@"request.bed.coordinate_out_of_range" },
        .{ .line = "seq1\t0\t+10\n", .code = .@"request.bed.invalid_coordinate" },
        .{ .line = "seq1\t0\t1_0\n", .code = .@"request.bed.invalid_coordinate" },
        .{ .line = "seq1\t0\t18446744073709551616\n", .code = .@"request.bed.coordinate_out_of_range" },
        .{ .line = "seq1\t10\t10\n", .code = .@"request.bed.invalid_interval" },
        .{ .line = "seq1\t10\t9\n", .code = .@"request.bed.invalid_interval" },
        .{
            .line = "seq1\t18446744073709551614\t18446744073709551615\n",
            .code = .@"request.start_after_sequence",
        },
    };

    for (cases) |case| {
        {
            const bed_file = try std.Io.Dir.cwd().createFile(io, bed_path, .{ .truncate = true });
            defer bed_file.close(io);
            try std.Io.File.writeStreamingAll(bed_file, io, case.line);
        }
        try support.expectCliFailureCode(
            allocator,
            &.{ ZFASTA_BIN, "get", "tests/data/simple.fasta", "--bed", bed_path },
            case.code,
        );
    }

    {
        const bed_file = try std.Io.Dir.cwd().createFile(io, bed_path, .{ .truncate = true });
        defer bed_file.close(io);
        try std.Io.File.writeStreamingAll(bed_file, io, "seq1\t0\t1\tname\t0\t?\n");
    }
    try expectCliSuccess(
        allocator,
        &.{ ZFASTA_BIN, "get", "tests/data/simple.fasta", "--bed", bed_path },
        ">seq1:1-1\nA\n",
    );
    const expected_delivery = try std.fmt.allocPrint(allocator, "error [request.bed.invalid_strand] get: {s}:1 column=17 offset=16 request=1: Selected BED strand is invalid. strand=\"?\" accepted=plus_minus_dot_or_absent\nhint: Correct the request named above.\n", .{try support.textLabel(allocator, bed_path)});
    defer allocator.free(expected_delivery);
    try expectCliFailure(
        allocator,
        &.{ ZFASTA_BIN, "get", "tests/data/simple.fasta", "--bed", bed_path, "--strand-aware" },
        1,
        expected_delivery,
    );
}

test "[cli] - [get]: applies each orientation and names it on request" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const cases = [_]struct { flag: []const u8, bases: []const u8, note: []const u8 }{
        .{ .flag = "--rc", .bases = "TACGT", .note = " (reverse complement)" },
        .{ .flag = "--complement-only", .bases = "TGCAT", .note = " (complement)" },
        .{ .flag = "--reverse-only", .bases = "ATGCA", .note = " (reverse)" },
    };
    for (cases) |case| {
        try expectCliSuccess(allocator, &.{ ZFASTA_BIN, "get", "tests/data/simple.fasta", "seq1:1-5", case.flag }, try std.fmt.allocPrint(allocator, ">seq1:1-5\n{s}\n", .{case.bases}));
        try expectCliSuccess(allocator, &.{ ZFASTA_BIN, "get", "tests/data/simple.fasta", "seq1:1-5", case.flag, "--annotate-rc" }, try std.fmt.allocPrint(allocator, ">seq1:1-5{s}\n{s}\n", .{ case.note, case.bases }));
    }
}

test "[cli] - [get]: each orientation is exact across the lines of a non-uniform record" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const bases = "ACGTTGCAAGTCCATGGATCAGTTGACCA";
    const fasta = ">nu\nACGTTGC\nAAG\nTCCATGGAT\n\nCAGTT\nGACCA\n";
    const fasta_path = try writeFastaArtifact(allocator, "get-orientation-nonuniform", fasta);
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta_path});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
    try support.expectCliResult(allocator, &.{ ZFASTA_BIN, "index", fasta_path }, 0, "", try std.fmt.allocPrint(allocator, "wrote {s} (1 sequence)\n", .{zfi_path}));

    const Span = struct { start: usize, end: usize };
    for ([_]Span{ .{ .start = 1, .end = 29 }, .{ .start = 6, .end = 12 }, .{ .start = 7, .end = 8 }, .{ .start = 18, .end = 25 }, .{ .start = 29, .end = 29 } }) |span| {
        const forward = bases[span.start - 1 .. span.end];
        const complement = try allocator.alloc(u8, forward.len);
        for (forward, complement) |base, *out| out.* = switch (base) {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            'T' => 'A',
            else => unreachable,
        };
        const reversed = try allocator.dupe(u8, forward);
        std.mem.reverse(u8, reversed);
        const reverse_complement = try allocator.dupe(u8, complement);
        std.mem.reverse(u8, reverse_complement);
        const region = try std.fmt.allocPrint(allocator, "nu:{d}-{d}", .{ span.start, span.end });
        const cases = [_]struct { flag: []const u8, want: []const u8 }{
            .{ .flag = "--rc", .want = reverse_complement },
            .{ .flag = "--complement-only", .want = complement },
            .{ .flag = "--reverse-only", .want = reversed },
        };
        for (cases) |case| {
            try expectCliSuccess(allocator, &.{ ZFASTA_BIN, "get", fasta_path, region, case.flag }, try std.fmt.allocPrint(allocator, ">{s}\n{s}\n", .{ region, case.want }));
        }
    }
}

test "[cli] - [get]: the complement guard samples each record's first bases and skips gaps" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const fasta = ">prot\nMKVLAADKTNVKAAWLLQHRSTEFIL\n>gap\nACGTACGT--------\n";
    const fasta_path = try writeFastaArtifact(allocator, "get-complement-sample", fasta);
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta_path});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
    try support.expectCliResult(allocator, &.{ ZFASTA_BIN, "index", fasta_path }, 0, "", try std.fmt.allocPrint(allocator, "wrote {s} (2 sequences)\n", .{zfi_path}));
    for ([_][]const []const u8{
        &.{ ZFASTA_BIN, "get", fasta_path, "prot:6-15", "--rc" },
        &.{ ZFASTA_BIN, "get", fasta_path, "prot:6-15", "prot", "--rc" },
        &.{ ZFASTA_BIN, "get", fasta_path, "prot:6-15", "--complement-only" },
    }) |argv| try support.expectCliFailureCode(allocator, argv, .@"transform.complement_on_protein");
    try expectCliSuccess(allocator, &.{ ZFASTA_BIN, "get", fasta_path, "gap", "--rc" }, ">gap\n--------ACGTACGT\n");
    try expectCliSuccess(allocator, &.{ ZFASTA_BIN, "get", fasta_path, "prot:6-15", "--reverse-only" }, ">prot:6-15\nWAAKVNTKDA\n");
}

test "[cli] - [get bed]: annotations describe the composed orientation" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const bed_path = try uniqueArtifactPath(allocator, "bed-annotation", "bed");
    defer std.Io.Dir.cwd().deleteFile(io, bed_path) catch {};
    {
        const bed_file = try std.Io.Dir.cwd().createFile(io, bed_path, .{});
        defer bed_file.close(io);
        try std.Io.File.writeStreamingAll(
            bed_file,
            io,
            "seq1\t0\t5\tplus\t0\t+\nseq1\t0\t5\tminus\t0\t-\n",
        );
    }

    try expectCliSuccess(
        allocator,
        &.{ ZFASTA_BIN, "get", "tests/data/simple.fasta", "--bed", bed_path, "--strand-aware", "--annotate-rc" },
        ">seq1:1-5\nACGTA\n>seq1:1-5 (reverse complement)\nTACGT\n",
    );
    try expectCliSuccess(
        allocator,
        &.{ ZFASTA_BIN, "get", "tests/data/simple.fasta", "--bed", bed_path, "--strand-aware", "--rc", "--annotate-rc" },
        ">seq1:1-5 (reverse complement)\nTACGT\n>seq1:1-5\nACGTA\n",
    );
}

test "[failure] - [bed parser]: retains field locations and distinguishes decimal overflow" {
    const diagnostics = main.index_format.diagnostics;
    const cases = [_]struct {
        row: []const u8,
        code: diagnostics.Code,
        column: u64,
        field: ?diagnostics.BedField = null,
        value: ?[]const u8 = null,
    }{
        .{ .row = "\t0\t1", .code = .@"request.bed.field_missing", .column = 1, .field = .chrom },
        .{ .row = "seq", .code = .@"request.bed.field_missing", .column = 4, .field = .start },
        .{ .row = "seq 0 1", .code = .@"request.bed.not_tab_separated", .column = 4 },
        .{ .row = "seq   0\r", .code = .@"request.bed.not_tab_separated", .column = 4 },
        .{ .row = "seq\t\t1", .code = .@"request.bed.field_missing", .column = 5, .field = .start },
        .{ .row = "seq\t0", .code = .@"request.bed.field_missing", .column = 6, .field = .end },
        .{ .row = "seq\t0\t", .code = .@"request.bed.field_missing", .column = 7, .field = .end },
        .{ .row = "seq\tx\t1", .code = .@"request.bed.invalid_coordinate", .column = 5, .field = .start, .value = "x" },
        .{ .row = "seq\t0\t-1", .code = .@"request.bed.invalid_coordinate", .column = 7, .field = .end, .value = "-1" },
        .{ .row = "seq\t0\t12\x00", .code = .@"request.bed.invalid_coordinate", .column = 7, .field = .end, .value = "12\x00" },
        .{ .row = "seq\t18446744073709551616\t1", .code = .@"request.bed.coordinate_out_of_range", .column = 5, .field = .start, .value = "18446744073709551616" },
        .{ .row = "seq\t0\t18446744073709551616", .code = .@"request.bed.coordinate_out_of_range", .column = 7, .field = .end, .value = "18446744073709551616" },
        .{ .row = "seq\t18446744073709551616000x\t1", .code = .@"request.bed.invalid_coordinate", .column = 5, .field = .start, .value = "18446744073709551616000x" },
        .{ .row = "seq\t2\t2", .code = .@"request.bed.invalid_interval", .column = 5 },
        .{ .row = "seq\t2\t1", .code = .@"request.bed.invalid_interval", .column = 5 },
        .{ .row = "seq\tx", .code = .@"request.bed.field_missing", .column = 6, .field = .end },
    };
    for (cases) |case| {
        var failure: diagnostics.Failure = undefined;
        failure.reset(.get);
        try std.testing.expectError(error.InvalidRequest, main.bed_parser.parseBedLine(case.row, false, &.{
            .source = .bed,
            .location = .{ .offset = 100, .line = 12 },
            .request = 8,
        }, &failure));
        const primary = failure.primary().?;
        try std.testing.expectEqual(case.code, primary.code());
        try std.testing.expectEqual(@as(?u64, case.column), primary.at.location.column);
        try std.testing.expectEqual(@as(?u64, 100 + case.column - 1), primary.at.location.offset);
        try std.testing.expectEqual(@as(?u64, 12), primary.at.location.line);
        try std.testing.expectEqual(@as(?u64, 8), primary.at.request);
        try std.testing.expectEqual(@as(?diagnostics.SourceId, .bed), primary.at.source);
        try std.testing.expectEqual(diagnostics.Stage.parse, primary.stage);
        try std.testing.expect(primary.cause == null);
        switch (primary.details) {
            .@"request.bed.not_tab_separated" => {},
            .@"request.bed.field_missing" => |detail| {
                const expected = case.field.?;
                try std.testing.expectEqual(expected, detail.field);
                try std.testing.expectEqual(@as(u8, switch (expected) {
                    .chrom => 1,
                    .start => 2,
                    .end => 3,
                }), detail.column_number);
            },
            .@"request.bed.invalid_coordinate" => |detail| {
                try std.testing.expectEqual(diagnostics.CoordinateSystem.zero_based_half_open, detail.coordinate_system);
                try std.testing.expectEqual(if (case.field.? == .start) diagnostics.BedCoordinate.start else .end, detail.field);
                try std.testing.expectEqualStrings(case.value.?, failure.preview(detail.value.?));
            },
            .@"request.bed.coordinate_out_of_range" => |detail| {
                try std.testing.expectEqual(std.math.maxInt(u64), detail.max_value);
                try std.testing.expectEqual(diagnostics.CoordinateSystem.zero_based_half_open, detail.coordinate_system);
                try std.testing.expectEqual(if (case.field.? == .start) diagnostics.BedCoordinate.start else .end, detail.field);
                try std.testing.expectEqualStrings(case.value.?, failure.preview(detail.value.?));
            },
            .@"request.bed.invalid_interval" => |detail| {
                try std.testing.expectEqual(@as(u64, 2), detail.start);
                try std.testing.expectEqual(diagnostics.CoordinateSystem.zero_based_half_open, detail.coordinate_system);
                try std.testing.expectEqual(@as(u64, if (std.mem.endsWith(u8, case.row, "2")) 2 else 1), detail.end);
            },
            else => return error.UnexpectedDiagnostic,
        }
    }
}

test "[edge] - [bed parser]: preserves skips, leading zeros, maximum coordinates and optional strand" {
    const diagnostics = main.index_format.diagnostics;
    for ([_][]const u8{ "", "\r", "# comment", "track", "track name=x", "browser", "browser position chr1" }) |row| {
        var failure: diagnostics.Failure = undefined;
        failure.reset(.get);
        const parsed = try main.bed_parser.parseBedLine(row, true, &.{}, &failure);
        try std.testing.expect(parsed == .skip);
        try std.testing.expect(failure.primary() == null);
    }
    const rows = [_][]const u8{
        "seq\t0000\t0001\tname\t0\t-\r",
        "seq\t18446744073709551614\t18446744073709551615",
        "seq\t0\t1\tname\t0\t?",
        "seq\t0\t1\tname\t0\t",
        "trackless\t0\t1",
        "browser\t0\t1\t\t\t-\tmore",
    };
    const expected = [_]main.bed_parser.Region{
        .{ .chrom = "seq", .start_1based = 1, .end_1based = 1, .strand = .reverse },
        .{ .chrom = "seq", .start_1based = std.math.maxInt(u64), .end_1based = std.math.maxInt(u64), .strand = .forward },
        .{ .chrom = "seq", .start_1based = 1, .end_1based = 1, .strand = .invalid },
        .{ .chrom = "seq", .start_1based = 1, .end_1based = 1, .strand = .forward },
        .{ .chrom = "trackless", .start_1based = 1, .end_1based = 1, .strand = .forward },
        .{ .chrom = "browser", .start_1based = 1, .end_1based = 1, .strand = .reverse },
    };
    for (rows, expected) |row, want| {
        var failure: diagnostics.Failure = undefined;
        failure.reset(.get);
        const parsed = try main.bed_parser.parseBedLine(row, false, &.{}, &failure);
        try std.testing.expect(failure.primary() == null);
        try std.testing.expectEqualDeep(main.bed_parser.ParseResult{ .region = want }, parsed);
    }
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    try std.testing.expectError(error.InvalidRequest, main.bed_parser.parseBedLine(rows[2], true, &.{
        .source = .bed,
        .location = .{ .line = 9, .offset = 40 },
    }, &failure));
    const primary = failure.primary().?;
    try std.testing.expectEqual(diagnostics.Code.@"request.bed.invalid_strand", primary.code());
    try std.testing.expectEqualStrings("?", failure.preview(primary.details.@"request.bed.invalid_strand".strand.?));
    try std.testing.expectEqual(@as(?u64, 16), primary.at.location.column);
    try std.testing.expectEqual(@as(?u64, 55), primary.at.location.offset);
    try std.testing.expectEqual(@as(?u64, 9), primary.at.location.line);
}

test "[failure] - [bed parser]: owns bounded previews after the input is reused" {
    const diagnostics = main.index_format.diagnostics;
    var row = [_]u8{'9'} ** 128;
    @memcpy(row[0..6], "seq\t0\t");
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    try std.testing.expectError(error.InvalidRequest, main.bed_parser.parseBedLine(&row, false, &.{ .source = .bed }, &failure));
    @memset(&row, 0);
    const primary = failure.primary().?;
    const preview = primary.details.@"request.bed.coordinate_out_of_range".value.?;
    try std.testing.expectEqual(@as(u64, 122), preview.original_bytes);
    try std.testing.expect(preview.truncated);
    try std.testing.expectEqualStrings("99999999999999999999999999999999", failure.preview(preview));
    try std.testing.expect(primary.at.location.offset == null);
    try std.testing.expectEqual(@as(?u64, 7), primary.at.location.column);
}

test "[failure] - [get diagnostics]: returns exact request facts without exiting" {
    const diagnostics = main.index_format.diagnostics;
    var idx = try support.loadIndex(std.testing.allocator, io, "tests/data/simple.fasta", .on_access);
    defer idx.deinit();
    const cases = [_]struct { request: []const u8, code: diagnostics.Code }{
        .{ .request = "missing", .code = .@"request.sequence_not_found" },
        .{ .request = "seq1:0-1", .code = .@"request.start_before_one" },
        .{ .request = "seq1:25-25", .code = .@"request.start_after_sequence" },
        .{ .request = "seq1:10-9", .code = .@"request.end_before_start" },
    };
    var failure: diagnostics.Failure = undefined;
    for (cases) |case| {
        try std.testing.expectError(error.InvalidRequest, main.getter.resolveRegion(&idx, case.request, &failure));
        const primary = failure.primary().?;
        try std.testing.expectEqual(case.code, primary.code());
        try std.testing.expectEqual(@as(?u64, 1), primary.at.request);
        try std.testing.expect(primary.cause == null);
        try std.testing.expectEqual(diagnostics.Stage.resolve, primary.stage);
        try std.testing.expectEqual(diagnostics.SourceId.request_snapshot, primary.at.source.?);
        try std.testing.expect(!failure.work_complete and !failure.complete);
        switch (primary.details) {
            .@"request.sequence_not_found" => |detail| {
                try std.testing.expectEqualStrings("missing", failure.preview(detail.identifier.?));
                try std.testing.expectEqual(diagnostics.LookupScope.retained_matches, detail.lookup_scope);
                try std.testing.expectEqual(diagnostics.SourceId.zfi, detail.index_source);
            },
            .@"request.start_before_one" => |detail| {
                try std.testing.expectEqual(@as(u64, 0), detail.start);
                try std.testing.expectEqual(diagnostics.CoordinateSystem.one_based_inclusive, detail.coordinate_system);
            },
            .@"request.start_after_sequence" => |detail| {
                try std.testing.expectEqual(@as(u64, 25), detail.start);
                try std.testing.expectEqual(@as(u64, 24), detail.sequence_length);
            },
            .@"request.end_before_start" => |detail| {
                try std.testing.expectEqual(@as(u64, 10), detail.start);
                try std.testing.expectEqual(@as(u64, 9), detail.end);
            },
            else => return error.UnexpectedDiagnostic,
        }
    }
    const good = try main.getter.resolveRegion(&idx, "seq1:1-999", &failure);
    try std.testing.expectEqual(@as(u64, 24), good.num_bases);
    try std.testing.expect(failure.primary() == null);
    try std.testing.expect(failure.complete);
}

test "[failure] - [get diagnostics]: retains FASTA read causes and exact short reads" {
    const diagnostics = main.index_format.diagnostics;
    const Fault = struct {
        fn read(_: ?*anyopaque, _: std.Io.File, _: []const []u8, _: u64) std.Io.File.ReadPositionalError!usize {
            return error.InputOutput;
        }
        fn short(_: ?*anyopaque, _: std.Io.File, _: []const []u8, _: u64) std.Io.File.ReadPositionalError!usize {
            return 0;
        }
    };
    var file = try support.ZfiFile.create(std.testing.allocator, "get-read-causes", ">seq1\n" ++ "ACGT" ** 2500 ++ "\n");
    defer file.remove();
    var idx = try support.loadIndex(std.testing.allocator, io, file.fasta_path, .on_access);
    defer idx.deinit();
    for (0..2) |i| {
        var vtable = io.vtable.*;
        vtable.fileReadPositional = if (i == 0) Fault.read else Fault.short;
        idx.io = .{ .userdata = io.userdata, .vtable = &vtable };
        defer idx.io = io;
        var output = std.Io.Writer.Allocating.init(std.testing.allocator);
        defer output.deinit();
        var failure: diagnostics.Failure = undefined;
        try std.testing.expectError(error.Io, main.getter.extractRegion(&idx, "seq1:9000-9001", &output.writer, &failure));
        const primary = failure.primary().?;
        try std.testing.expectEqual(@as(?u64, 6 + 8999), primary.at.location.offset);
        try std.testing.expectEqual(@as(?diagnostics.SourceId, .fasta), primary.at.source);
        try std.testing.expectEqual(@as(?u64, 1), primary.related.?.request);
        if (i == 0) {
            try std.testing.expectEqual(diagnostics.Code.@"io.read_failed", primary.code());
            try std.testing.expectEqual(error.InputOutput, primary.cause.?.zig);
            try std.testing.expectEqual(@as(?u64, 2), primary.details.@"io.read_failed".requested_bytes);
        } else {
            const detail = primary.details.@"io.unexpected_eof".exact;
            try std.testing.expectEqual(@as(u64, 2), detail.requested_bytes);
            try std.testing.expectEqual(@as(u64, 0), detail.received_bytes);
            try std.testing.expect(primary.cause == null);
        }
        try std.testing.expectEqualStrings(">seq1:9000-9001\n", output.written());
        try std.testing.expect(failure.outputs.file.may_be_partial);
    }
}

test "[failure] - [get diagnostics]: returns partial writer failure with no final flush" {
    const diagnostics = main.index_format.diagnostics;
    var idx = try support.loadIndex(std.testing.allocator, io, "tests/data/simple.fasta", .on_access);
    defer idx.deinit();
    var buffer: [1]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    var failure: diagnostics.Failure = undefined;
    try std.testing.expectError(error.Io, main.getter.extractRegion(&idx, "seq1", &writer, &failure));
    try std.testing.expectEqual(diagnostics.Code.@"io.write_failed", failure.primary().?.code());
    try std.testing.expectEqual(error.WriteFailed, failure.primary().?.cause.?.zig);
    try std.testing.expectEqual(@as(?diagnostics.SourceId, .output), failure.primary().?.at.source);
    try std.testing.expectEqualStrings(">", writer.buffered());
    try std.testing.expectEqual(.not_attempted, failure.outputs.file.final_flush);
    try std.testing.expect(failure.outputs.file.may_be_partial);
    try std.testing.expect(!failure.complete);
}

test "[failure] - [get diagnostics]: captures the actual protein sample and source priority" {
    const diagnostics = main.index_format.diagnostics;
    var failure: diagnostics.Failure = undefined;
    try std.testing.expectError(error.UnsupportedTransform, main.getter.runGet(std.testing.allocator, io, "tests/data/proteome.fasta", .{
        .source = .{ .positional = &.{"sp|P12345|PROT_HUMAN:1-10"} },
        .orientation = main.getter.Orientation.complementOnly(),
    }, &failure));
    const detail = failure.primary().?.details.@"transform.complement_on_protein";
    try std.testing.expectEqual(@as(u32, 51), detail.sample.symbols);
    try std.testing.expectEqual(@as(?u64, 1), detail.sample.request);
    try std.testing.expectEqual(diagnostics.Interval{ .start = 1, .end = 51 }, detail.sample.interval.?);
    try std.testing.expect(detail.transform.complement and !detail.transform.reverse);
    try std.testing.expectEqualStrings("sp|P12345|PROT_HUMAN", failure.preview(detail.identifier.?));
    try std.testing.expectEqual(.not_started, failure.outputs.stdout.state);
    try std.testing.expectError(error.Io, main.getter.runGet(std.testing.allocator, io, "tests/data/absent-native-get.fasta", .{
        .source = .{ .names = "absent-native-requests.txt" },
    }, &failure));
    try std.testing.expectEqual(diagnostics.Code.@"io.file_not_found", failure.primary().?.code());
    try std.testing.expectEqual(@as(?diagnostics.SourceId, .fasta), failure.primary().?.at.source);
}

test "[cli] - [get diagnostics]: a malformed BED row in a pipe discards what is still pending" {
    const allocator = std.testing.allocator;
    const path = try uniqueArtifactPath(allocator, "get-abort-bed", "bed");
    defer allocator.free(path);
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    var rows = std.Io.Writer.Allocating.init(allocator);
    defer rows.deinit();
    for (0..8192) |_| try rows.writer.writeAll("seq1\t0\t1\n");
    try rows.writer.writeAll("seq1\n");
    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = path, .data = rows.written() });
    var expected = std.Io.Writer.Allocating.init(allocator);
    defer expected.deinit();
    for (0..8192) |_| try expected.writer.writeAll(">seq1:1-1\nA\n");
    const label = try support.textLabel(allocator, path);
    defer allocator.free(label);
    for ([_][]const u8{ "\"stdin\"", label }, [_]usize{ 65537, 0 }) |source, delivered| {
        const message = try std.fmt.allocPrint(allocator, "error [request.bed.field_missing] get: {s}:8193 column=5 offset=73732 request=8193: A required BED field is missing or empty. field=start column_number=2\nhint: Correct the request named above.\n", .{source});
        defer allocator.free(message);
        if (delivered == 0) {
            try expectCliFailure(allocator, &.{ ZFASTA_BIN, "get", "tests/data/simple.fasta", "--bed", path, "--summary" }, 1, message);
        } else try support.expectCliStdinResult(allocator, &.{ ZFASTA_BIN, "get", "tests/data/simple.fasta", "--bed", "-", "--summary" }, rows.written(), 1, expected.written()[0..delivered], message);
    }
}

test "[failure] - [get diagnostics]: releases allocation failures in positional and cached file modes" {
    const allocator = std.testing.allocator;
    const names = try uniqueArtifactPath(allocator, "get-oom-names", "txt");
    defer allocator.free(names);
    defer std.Io.Dir.cwd().deleteFile(io, names) catch {};
    const bed = try uniqueArtifactPath(allocator, "get-oom-bed", "bed");
    defer allocator.free(bed);
    defer std.Io.Dir.cwd().deleteFile(io, bed) catch {};
    for ([_]struct { path: []const u8, bytes: []const u8 }{
        .{ .path = names, .bytes = "missing\n" }, .{ .path = bed, .bytes = "missing\t0\t1\n" },
    }) |fixture| {
        const file = try std.Io.Dir.cwd().createFile(io, fixture.path, .{});
        defer file.close(io);
        try std.Io.File.writeStreamingAll(file, io, fixture.bytes);
    }
    for ([_]main.getter.RequestSource{ .{ .positional = &.{"missing"} }, .{ .names = names }, .{ .bed = bed } }) |source|
        try std.testing.checkAllAllocationFailures(allocator, checkGetOperationAllocations, .{ "tests/data/simple.fasta", source });

    const fasta = try writeFastaArtifact(allocator, "get-oom-fai", ">seq1\nACGT\n");
    defer allocator.free(fasta);
    defer std.Io.Dir.cwd().deleteFile(io, fasta) catch {};
    const fai = try std.fmt.allocPrint(allocator, "{s}.fai", .{fasta});
    defer allocator.free(fai);
    defer std.Io.Dir.cwd().deleteFile(io, fai) catch {};
    {
        const file = try std.Io.Dir.cwd().createFile(io, fai, .{});
        defer file.close(io);
        try std.Io.File.writeStreamingAll(file, io, "seq1\t4\t6\t4\t5\n");
    }
    for ([_]main.getter.RequestSource{ .{ .names = names }, .{ .bed = bed } }) |source|
        try std.testing.checkAllAllocationFailures(allocator, checkGetOperationAllocations, .{ fasta, source });
}

test "[failure] - [get diagnostics]: distinguishes writes from final flush and retains the backend cause" {
    const diagnostics = main.index_format.diagnostics;
    const Fault = struct {
        fn operate(userdata: ?*anyopaque, operation: std.Io.Operation) std.Io.Cancelable!std.Io.Operation.Result {
            return switch (operation) {
                .file_write_streaming => .{ .file_write_streaming = error.BrokenPipe },
                else => std.testing.io.vtable.operate(userdata, operation),
            };
        }
    };
    var vtable = io.vtable.*;
    vtable.operate = Fault.operate;
    const fault_io = std.Io{ .userdata = io.userdata, .vtable = &vtable };
    var failure: diagnostics.Failure = undefined;
    try std.testing.expectError(error.Io, main.getter.runGet(std.testing.allocator, fault_io, "tests/data/simple.fasta", .{
        .source = .{ .positional = &.{"seq1"} },
    }, &failure));
    try std.testing.expectEqual(diagnostics.Code.@"io.flush_failed", failure.primary().?.code());
    try std.testing.expectEqual(error.BrokenPipe, failure.primary().?.cause.?.zig);
    try std.testing.expect(failure.work_complete and !failure.complete);
    try std.testing.expectEqual(.failed, failure.outputs.stdout.final_flush);
    try std.testing.expectEqual(@as(?u64, 1), failure.outputs.stdout.records);

    const path = try uniqueArtifactPath(std.testing.allocator, "get-write-fault", "txt");
    defer std.testing.allocator.free(path);
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    var rows = std.Io.Writer.Allocating.init(std.testing.allocator);
    defer rows.deinit();
    for (0..3000) |_| try rows.writer.writeAll("seq1\n");
    const file = try std.Io.Dir.cwd().createFile(io, path, .{});
    try std.Io.File.writeStreamingAll(file, io, rows.written());
    file.close(io);
    try std.testing.expectError(error.Io, main.getter.runGet(std.testing.allocator, fault_io, "tests/data/simple.fasta", .{
        .source = .{ .names = path },
    }, &failure));
    try std.testing.expectEqual(diagnostics.Code.@"io.write_failed", failure.primary().?.code());
    try std.testing.expectEqual(error.BrokenPipe, failure.primary().?.cause.?.zig);
    try std.testing.expect(!failure.work_complete and !failure.complete);
    try std.testing.expectEqual(.not_attempted, failure.outputs.stdout.final_flush);
    try std.testing.expect(failure.outputs.stdout.records.? > 0);
}

test "[cli] - [get diagnostics]: reports original lengths and bounded prefixes" {
    const allocator = std.testing.allocator;
    const name = "absent" ** 10;
    const path = try uniqueArtifactPath(allocator, "get-long-miss", "txt");
    defer allocator.free(path);
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    const file = try std.Io.Dir.cwd().createFile(io, path, .{});
    try std.Io.File.writeStreamingAll(file, io, name ++ "\n");
    file.close(io);
    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    for ([_]struct { argv: []const []const u8, source: []const u8 }{
        .{ .argv = &.{ ZFASTA_BIN, "get", "tests/data/simple.fasta", name, "--error-format=json" }, .source = "request_snapshot" },
        .{ .argv = &.{ ZFASTA_BIN, "get", "tests/data/simple.fasta", "--names", path, "--error-format=json" }, .source = "names" },
    }) |case| {
        const result = try std.process.run(allocator, threaded.io(), .{ .argv = case.argv });
        defer allocator.free(result.stdout);
        defer allocator.free(result.stderr);
        try std.testing.expectEqual(@as(u8, 1), result.term.exited);
        try std.testing.expectEqualStrings("", result.stdout);
        try support.expectDiagnostic(allocator, result.stderr, .@"request.sequence_not_found");
        const parsed = try std.json.parseFromSlice(std.json.Value, allocator, result.stderr, .{});
        defer parsed.deinit();
        const primary = parsed.value.object.get("failure").?.object.get("primary").?.object;
        try std.testing.expectEqualStrings(case.source, primary.get("source").?.string);
        try std.testing.expectEqualStrings("1", primary.get("request").?.string);
        const identifier = primary.get("data").?.object.get("identifier").?.object;
        try std.testing.expectEqualStrings("utf8", identifier.get("encoding").?.string);
        try std.testing.expectEqualStrings(name[0..32], identifier.get("value").?.string);
        try std.testing.expectEqualStrings("60", identifier.get("original_bytes").?.string);
        try std.testing.expect(identifier.get("truncated").?.bool);
    }
}

test "[cli] - [get]: frames metrics without changing FASTA output" {
    const allocator = std.testing.allocator;
    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    const result = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ ZFASTA_BIN, "get", "--error-format=json", "tests/data/simple.fasta", "seq1:1-4", "--summary" } });
    defer allocator.free(result.stdout);
    defer allocator.free(result.stderr);
    try std.testing.expectEqual(@as(u8, 0), result.term.exited);
    try std.testing.expectEqualStrings(">seq1:1-4\nACGT\n", result.stdout);
    const parsed = try std.json.parseFromSlice(std.json.Value, allocator, result.stderr, .{});
    defer parsed.deinit();
    const object = parsed.value.object;
    try std.testing.expectEqualStrings("summary", object.get("kind").?.string);
    try std.testing.expect(object.get("accepted").?.bool);
    try std.testing.expect(object.get("operation").?.object.get("complete").?.bool);
    try std.testing.expect(object.get("failure").? == .null);
    for (object.get("outputs").?.array.items) |item| {
        const output = item.object;
        if (!std.mem.eql(u8, output.get("destination").?.string, "stdout")) continue;
        try std.testing.expectEqualStrings("succeeded", output.get("final_flush").?.string);
        try std.testing.expect(!output.get("may_be_partial").?.bool);
        break;
    } else return error.MissingStdoutOutput;
    const metrics = object.get("metrics").?.object;
    try std.testing.expectEqualStrings("1", metrics.get("region_count").?.string);
    try std.testing.expectEqualStrings("4", metrics.get("total_bases").?.string);
    _ = try std.fmt.parseInt(u64, metrics.get("elapsed_ns").?.string, 10);
}

test "[cli] - [get diagnostics]: preserves opaque identifier bytes" {
    const allocator = std.testing.allocator;
    const names = try writeFastaArtifact(allocator, "get-machine-opaque", "\xff\n");
    defer allocator.free(names);
    defer std.Io.Dir.cwd().deleteFile(io, names) catch {};
    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    const result = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ ZFASTA_BIN, "get", "tests/data/simple.fasta", "--names", names, "--error-format=json" } });
    defer allocator.free(result.stdout);
    defer allocator.free(result.stderr);
    try std.testing.expectEqual(@as(u8, 1), result.term.exited);
    try std.testing.expectEqualStrings("", result.stdout);
    try support.expectDiagnostic(allocator, result.stderr, .@"request.sequence_not_found");
    const parsed = try std.json.parseFromSlice(std.json.Value, allocator, result.stderr, .{});
    defer parsed.deinit();
    const primary = parsed.value.object.get("failure").?.object.get("primary").?.object;
    try std.testing.expectEqualStrings("names", primary.get("source").?.string);
    try std.testing.expectEqualStrings("1", primary.get("location").?.object.get("line").?.string);
    try std.testing.expectEqualStrings("1", primary.get("request").?.string);
    const identifier = primary.get("data").?.object.get("identifier").?.object;
    try std.testing.expectEqualStrings("base64", identifier.get("encoding").?.string);
    try std.testing.expectEqualStrings("/w==", identifier.get("value").?.string);
    try std.testing.expect(!identifier.get("truncated").?.bool);
}

test "[cli] - [get]: many .zfi lookups keep every record's bytes, uniform or not" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var fasta: std.ArrayList(u8) = .empty;
    var names: std.ArrayList(u8) = .empty;
    var expected: std.ArrayList(u8) = .empty;
    var bases: [2_500][10]u8 = undefined;
    for (&bases, 0..) |*seq, i| {
        var rest = i;
        for (seq) |*base| {
            base.* = "ACGT"[rest % 4];
            rest /= 4;
        }
    }
    for (0..2_500) |i| {
        const seq: []const u8 = &bases[i];
        try fasta.print(allocator, ">rec{d}\n", .{i});
        if (i % 3 == 0) try fasta.print(allocator, "{s}\n{s}\n{s}\n", .{ seq[0..3], seq[3..8], seq[8..] }) else try fasta.print(allocator, "{s}\n{s}\n{s}\n", .{ seq[0..4], seq[4..8], seq[8..] });
    }
    for (0..2_500) |k| {
        const i = (k * 7) % 2_500;
        try names.print(allocator, "rec{d}\n", .{i});
        try expected.print(allocator, ">rec{d}\n{s}\n", .{ i, &bases[i] });
    }
    const fasta_path = try writeFastaArtifact(allocator, "get-many-lookups", fasta.items);
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta_path});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
    const names_path = try writeFastaArtifact(allocator, "get-many-lookups-names", names.items);
    defer std.Io.Dir.cwd().deleteFile(io, names_path) catch {};
    try support.expectCliResult(allocator, &.{ ZFASTA_BIN, "index", fasta_path }, 0, "", try std.fmt.allocPrint(allocator, "wrote {s} (2500 sequences)\n", .{zfi_path}));
    try expectCliSuccess(allocator, &.{ ZFASTA_BIN, "get", fasta_path, "--names", names_path }, expected.items);
}
