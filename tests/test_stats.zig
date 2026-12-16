//! Stats tests: type detection, exact reports, `.zfi` and `.fai` parity, and CLI failures.

const builtin = @import("builtin");
const std = @import("std");
const main = @import("main");
const support = @import("support.zig");
const stats = main.stats;
const diagnostics = main.index_format.diagnostics;
const io = std.testing.io;

const ZFASTA_BIN = support.ZFASTA_BIN;
const expectCliFailure = support.expectCliFailure;
const expectUnknownOptionRejected = support.expectUnknownOptionRejected;

fn countSymbols(symbols: []const u8) [256]u64 {
    var counts: [256]u64 = .{0} ** 256;
    for (symbols) |symbol| counts[symbol] += 1;
    return counts;
}

fn runStatsAndCapture(allocator: std.mem.Allocator, fasta_path: []const u8) ![]u8 {
    return captureStats(allocator, &.{ ZFASTA_BIN, "stats", fasta_path });
}

fn captureStats(allocator: std.mem.Allocator, argv: []const []const u8) ![]u8 {
    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();

    const result = try std.process.run(allocator, threaded.io(), .{
        .argv = argv,
        .stdout_limit = .limited(64 * 1024),
        .stderr_limit = .limited(64 * 1024),
    });
    errdefer allocator.free(result.stdout);
    defer allocator.free(result.stderr);

    switch (result.term) {
        .exited => |code| try std.testing.expectEqual(@as(u8, 0), code),
        else => return error.ChildProcessFailed,
    }
    try std.testing.expectEqualStrings("", result.stderr);
    return result.stdout;
}

fn writeSingleLineFaiFixture(
    allocator: std.mem.Allocator,
    stem: []const u8,
    name: []const u8,
    sequence: []const u8,
) !struct { fasta_path: []u8, fai_path: []u8 } {
    const fasta_path = try support.uniqueArtifactPath(allocator, stem, "fa");
    errdefer allocator.free(fasta_path);
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{fasta_path});
    errdefer allocator.free(fai_path);
    errdefer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    errdefer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};

    {
        const fasta_file = try std.Io.Dir.cwd().createFile(io, fasta_path, .{});
        defer fasta_file.close(io);
        try std.Io.File.writeStreamingAll(fasta_file, io, ">");
        try std.Io.File.writeStreamingAll(fasta_file, io, name);
        try std.Io.File.writeStreamingAll(fasta_file, io, "\n");
        try std.Io.File.writeStreamingAll(fasta_file, io, sequence);
        try std.Io.File.writeStreamingAll(fasta_file, io, "\n");
    }
    {
        const fai_file = try std.Io.Dir.cwd().createFile(io, fai_path, .{});
        defer fai_file.close(io);
        var buffer: [128]u8 = undefined;
        var writer = fai_file.writer(io, &buffer);
        try writer.interface.print("{s}\t{d}\t{d}\t{d}\t{d}\n", .{
            name,
            sequence.len,
            name.len + 2,
            sequence.len,
            sequence.len + 1,
        });
        try writer.interface.flush();
    }
    return .{ .fasta_path = fasta_path, .fai_path = fai_path };
}

fn expectComposition(expected: []const u8, report: []const u8) !void {
    const start = std.mem.indexOf(u8, report, "Composition:\n") orelse return error.TestExpectedEqual;
    try std.testing.expectEqualStrings(expected, report[start..]);
}

test "[unit] - [sequence type]: classifies representative alphabets" {
    const Case = struct {
        symbols: []const u8,
        expected: main.fasta.SequenceType,
    };
    const cases = [_]Case{
        .{ .symbols = "", .expected = .nucleotide },
        .{ .symbols = "ACGTACGT", .expected = .nucleotide },
        .{ .symbols = "acgtacgt", .expected = .nucleotide },
        .{ .symbols = "ACGTURYSWKMBDHVNacgturyswkmbdhvn", .expected = .nucleotide },
        .{ .symbols = "EFLPQXZJO*eflpqxzjo*", .expected = .protein },
    };

    for (cases) |case| {
        const counts = countSymbols(case.symbols);

        try std.testing.expectEqual(case.expected, main.fasta.detectType(&counts, case.symbols.len));
    }
}

test "[edge] - [sequence type]: uses a strict overflow-safe 90 percent boundary" {
    const Case = struct {
        total: u64,
        nucleotide: u64,
        expected: main.fasta.SequenceType,
    };
    const cases = [_]Case{
        .{ .total = 10, .nucleotide = 9, .expected = .protein },
        .{ .total = 10, .nucleotide = 10, .expected = .nucleotide },
        .{ .total = 11, .nucleotide = 10, .expected = .nucleotide },
        .{ .total = 1000, .nucleotide = 900, .expected = .protein },
        .{ .total = 1000, .nucleotide = 901, .expected = .nucleotide },
        .{
            .total = 2_300_000_000_000_000_000,
            .nucleotide = 2_070_000_000_000_000_000,
            .expected = .protein,
        },
        .{
            .total = 2_300_000_000_000_000_000,
            .nucleotide = 2_070_000_000_000_000_001,
            .expected = .nucleotide,
        },
    };

    for (cases) |case| {
        var counts: [256]u64 = .{0} ** 256;
        counts['A'] = case.nucleotide;
        counts['L'] = case.total - case.nucleotide;

        try std.testing.expectEqual(case.expected, main.fasta.detectType(&counts, case.total));
    }
}

test "[property] - [sequence type]: matches the threshold across generated counts" {
    const nucleotide_codes = "ACGTURYSWKMBDHVNacgturyswkmbdhvn";
    const protein_only_codes = "EFLPQXZJO*eflpqxzjo*";
    var prng = std.Random.DefaultPrng.init(std.testing.random_seed);
    const random = prng.random();

    for (0..4096) |i| {
        const total = random.intRangeAtMost(u64, 1, 1_000_000);
        const nucleotide = random.intRangeAtMost(u64, 0, total);
        var counts: [256]u64 = .{0} ** 256;
        counts[nucleotide_codes[i % nucleotide_codes.len]] = nucleotide;
        counts[protein_only_codes[i % protein_only_codes.len]] = total - nucleotide;
        const expected: main.fasta.SequenceType = if (@as(u128, nucleotide) * 10 > @as(u128, total) * 9)
            .nucleotide
        else
            .protein;

        std.testing.expectEqual(expected, main.fasta.detectType(&counts, total)) catch {
            std.debug.print(
                "sequence type mismatch: seed={d}, iteration={d}, total={d}, nucleotide={d}\n",
                .{ std.testing.random_seed, i, total, nucleotide },
            );
            return error.TestExpectedEqual;
        };
    }
}

test "[cli] - [stats]: rejects unknown options regardless of position" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const fasta = "tests/data/simple.fasta";

    try expectUnknownOptionRejected(allocator, &.{ ZFASTA_BIN, "stats", "--not-a-flag", fasta }, "--not-a-flag");
    try expectUnknownOptionRejected(allocator, &.{ ZFASTA_BIN, "stats", fasta, "--not-a-flag" }, "--not-a-flag");
    try expectUnknownOptionRejected(allocator, &.{ ZFASTA_BIN, "stats", "--index-only", fasta }, "--index-only");
}

test "[cli] - [stats]: rejects a missing path and a path that cannot be opened" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    try expectCliFailure(
        allocator,
        &.{ ZFASTA_BIN, "stats" },
        1,
        "error [usage.missing_argument] stats: A required argument is missing. argument=fasta_path\nhint: Correct the command arguments; use --help for accepted options.\n",
    );
    try expectCliFailure(
        allocator,
        &.{ ZFASTA_BIN, "stats", "tests/data/definitely-missing-cli-failure.fasta" },
        1,
        "error [io.file_not_found] stats: \"tests/data/definitely-missing-cli-failure.fasta\": Required file was not found. cause=\"FileNotFound\"\nhint: Check the name and the folder.\n",
    );
    try expectCliFailure(
        allocator,
        &.{ ZFASTA_BIN, "stats", "tests/data/simple.fasta/child" },
        1,
        "error [io.open_failed] stats: \"tests/data/simple.fasta/child\": Could not open the required input. cause=\"NotDir\"\nhint: Look at the file and the cause named above.\n",
    );
}

test "[cli] - [stats]: several files are answered in order, and a failure does not stop the others" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const first = "tests/data/simple.fasta";
    const second = "tests/data/proteome.fasta";
    const missing = "tests/data/definitely-missing-cli-failure.fasta";
    const refusal = "error [io.file_not_found] stats: \"" ++ missing ++ "\": Required file was not found. cause=\"FileNotFound\"\nhint: Check the name and the folder.\n";

    const reports = try std.mem.join(allocator, "\n", &.{ try runStatsAndCapture(allocator, first), try runStatsAndCapture(allocator, second) });
    try support.expectCliSuccess(allocator, &.{ ZFASTA_BIN, "stats", first, second }, reports);
    try support.expectCliResult(allocator, &.{ ZFASTA_BIN, "stats", missing, first, missing, second, missing }, 1, reports, refusal ** 3);
    try support.expectCliResult(allocator, &.{ ZFASTA_BIN, "stats", "--table", missing, missing }, 1, "", refusal ** 2);
    for ([_][]const u8{ "--table", "--json" }) |option| {
        const both = try captureStats(allocator, &.{ ZFASTA_BIN, "stats", first, option, second });
        try support.expectCliResult(allocator, &.{ ZFASTA_BIN, "stats", missing, first, second, option }, 1, both, refusal);
    }
}

test "[cli] - [stats report]: the table has one header and one row for each file" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const tabbed = try support.uniqueArtifactPath(allocator, "stats-tab\tname", "fa");
    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = tabbed, .data = ">p\nMKVLN\n>n\nN\n" });
    defer std.Io.Dir.cwd().deleteFile(io, tabbed) catch {};
    const ambiguous = try support.writeFastaArtifact(allocator, "stats-table", ">r\nRYNN\n");
    defer std.Io.Dir.cwd().deleteFile(io, ambiguous) catch {};
    const table = try std.fmt.allocPrint(allocator, "path\ttype\trecords\ttotal_symbols\tshortest_length\tmean\tlongest_length\tn50\tl50\tgc\tn\n" ++
        "tests/data/simple.fasta\tnucleotide_t\t2\t36\t12\t18\t24\t24\t1\t55.56\t0\n" ++
        "{s}\tprotein\t2\t6\t1\t3\t5\t5\t1\tn/a\tn/a\n" ++
        "{s}\tnucleotide\t1\t4\t4\t4\t4\t4\t1\tn/a\t2\n", .{ try std.mem.replaceOwned(u8, allocator, tabbed, "\t", "\\x09"), ambiguous });
    try support.expectCliSuccess(allocator, &.{ ZFASTA_BIN, "stats", "--table", "tests/data/simple.fasta", tabbed, ambiguous }, table);
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "stats", "--table", "--json", "tests/data/simple.fasta" }, .@"usage.conflicting_options");
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "stats", "tests/data/simple.fasta", "--json", "--table" }, .@"usage.conflicting_options");
}

test "[cli] - [stats report]: a genome size adds its marks, and one that is not reached has none" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const path = try support.writeFastaArtifact(allocator, "stats-genome-size", ">a\n" ++ "A" ** 25 ++ "\n>b\n" ++ "C" ** 40 ++ "\n>c\nGGG\n>d\n" ++ "T" ** 15 ++ "\n>e\nACGTA\n>f\nACGTACGTACGT\n");
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    const plain = try runStatsAndCapture(allocator, path);
    const cases = [_]struct { size: []const u8, ratio: []const u8, marks: [4][]const u8, aung: []const u8 }{
        .{ .size = "1", .ratio = "100.0000", .marks = .{ "40", "1", "40", "1" }, .aung = "2628.00" },
        .{ .size = "80", .ratio = "1.2500", .marks = .{ "40", "1", "15", "3" }, .aung = "32.85" },
        .{ .size = "100", .ratio = "1.0000", .marks = .{ "25", "2", "12", "4" }, .aung = "26.28" },
        .{ .size = "111", .ratio = "0.9009", .marks = .{ "25", "2", "3", "6" }, .aung = "23.68" },
        .{ .size = "112", .ratio = "0.8929", .marks = .{ "25", "2", "n/a", "n/a" }, .aung = "23.46" },
        .{ .size = "200", .ratio = "0.5000", .marks = .{ "3", "6", "n/a", "n/a" }, .aung = "13.14" },
        .{ .size = "201", .ratio = "0.4975", .marks = .{ "n/a", "n/a", "n/a", "n/a" }, .aung = "13.07" },
    };
    for (cases) |case| {
        const added = try std.fmt.allocPrint(allocator, "{s}\nGenome size:\n  genome_size: {s}\n  span_ratio: {s}\n  ng50: {s}\n  lg50: {s}\n  ng90: {s}\n  lg90: {s}\n  aung: {s}\n", .{ plain, case.size, case.ratio, case.marks[0], case.marks[1], case.marks[2], case.marks[3], case.aung });
        try support.expectCliSuccess(allocator, &.{ ZFASTA_BIN, "stats", "--genome-size", case.size, path }, added);
        try expectSameReport(allocator, added, try captureStats(allocator, &.{ ZFASTA_BIN, "stats", path, "--json", "--genome-size", case.size }));
        const table = try captureStats(allocator, &.{ ZFASTA_BIN, "stats", "--table", "--genome-size", case.size, path });
        const marks = try std.fmt.allocPrint(allocator, "\t0\t{s}\t{s}\n", .{ case.marks[0], case.marks[1] });
        try std.testing.expect(std.mem.find(u8, table, "\tn\tng50\tlg50\n") != null and std.mem.endsWith(u8, table, marks));
    }
    for ([_][]const u8{ "0", "3e9", "-1", "18446744073709551616" }) |size| {
        try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "stats", "--genome-size", size, path }, .@"usage.invalid_option_value");
    }
    try expectCliFailure(allocator, &.{ ZFASTA_BIN, "stats", path, "--genome-size" }, 1, "error [usage.missing_option_value] stats: A required option value is missing. option=genome_size expected=positive_usize\nhint: Correct the command arguments; use --help for accepted options.\n");
}

const SCAFFOLDS = ">s1\nnnnnnNNNNNACGTACGTACNNNNNNNNNACGT\nNNNNNNNNNNNN\n>s2\nNNNNNACGTACGNNNN\nNNNNNNTTT\n>empty\n>s3\nNNNNNNNNNNN\n>s4\n" ++
    "A" ** 1000 ++ "\n>s5\n" ++ "C" ** 4000 ++ "N" ** 15 ++ "G" ** 5000 ++ "\n";

test "[cli] - [stats report]: an assembly splits at 10 or more N, by index, file, and pipe" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const path = try support.writeFastaArtifact(allocator, "stats-assembly", SCAFFOLDS);
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    const added =
        \\
        \\Genome size:
        \\  genome_size: 20000
        \\  span_ratio: 0.5048
        \\  ng50: 1000
        \\  lg50: 2
        \\  ng90: n/a
        \\  lg90: n/a
        \\  aung: 4113.65
        \\
        \\Assembly:
        \\  gap_min_length: 10
        \\  gaps: 5
        \\  gap_symbols: 58
        \\  contigs: 6
        \\  contig_symbols: 10038
        \\  longest_contig: 5000
        \\  contig_n50: 4000
        \\  contig_l50: 2
        \\  contig_n90: 1000
        \\  contig_l90: 3
        \\  contig_aun: 4184.17
        \\  contig_ng50: 1000
        \\  contig_lg50: 3
        \\  contig_ng90: n/a
        \\  contig_lg90: n/a
        \\  contig_aung: 2100.03
        \\  records_at_least_1000: 2 10015
        \\  records_at_least_5000: 1 9015
        \\  records_at_least_10000: 0 0
        \\  records_at_least_25000: 0 0
        \\  records_at_least_50000: 0 0
        \\  contigs_at_least_1000: 3 10000
        \\  contigs_at_least_5000: 1 5000
        \\  contigs_at_least_10000: 0 0
        \\  contigs_at_least_25000: 0 0
        \\  contigs_at_least_50000: 0 0
        \\
    ;
    const options = [_][]const u8{ "--assembly", "--genome-size", "20000" };
    const plain = try runStatsAndCapture(allocator, path);
    const direct = try std.mem.concat(allocator, u8, &.{ plain, added });
    try support.expectCliSuccess(allocator, &(.{ ZFASTA_BIN, "stats", path } ++ options), direct);
    try expectSameReport(allocator, direct, try captureStats(allocator, &(.{ ZFASTA_BIN, "stats", "--json", path } ++ options)));
    const piped = try std.mem.replaceOwned(u8, allocator, direct, try std.fmt.allocPrint(allocator, "  path: {s}\n", .{path}), "  path: stdin\n");
    try support.expectCliStdinResult(allocator, &(.{ ZFASTA_BIN, "stats", "-" } ++ options), SCAFFOLDS, 0, piped, "");

    const table = try captureStats(allocator, &(.{ ZFASTA_BIN, "stats", "--table", path } ++ options));
    try std.testing.expect(std.mem.find(u8, table, "\tn\tng50\tlg50\tgaps\tcontigs\tcontig_n50\tcontig_l50\n") != null);
    try std.testing.expect(std.mem.endsWith(u8, table, "\t1000\t2\t5\t6\t4000\t2\n"));

    const fai = try std.fmt.allocPrint(allocator, "{s}.fai", .{path});
    defer std.Io.Dir.cwd().deleteFile(io, fai) catch {};
    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = fai, .data = "not an index\n" });
    try support.expectCliSuccess(allocator, &(.{ ZFASTA_BIN, "stats", path } ++ options), direct);

    const zfi = try std.fmt.allocPrint(allocator, "{s}.zfi", .{path});
    defer std.Io.Dir.cwd().deleteFile(io, zfi) catch {};
    try support.writeZfi(allocator, path, SCAFFOLDS);
    const indexed = try std.mem.replaceOwned(u8, allocator, direct, "  index: none\n", try std.fmt.allocPrint(allocator, "  index: {s}\n", .{zfi}));
    try support.expectCliSuccess(allocator, &(.{ ZFASTA_BIN, "stats", path } ++ options), indexed);
}

test "[edge] - [stats report]: an assembly of N alone has no contigs, and runs past the index's limit are read from the file" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var unread = try support.ZfiFile.create(allocator, "stats-only-n", ">a\nNNNNNNNNNNNN\n>b\nNNN\nNNNNNNN\n");
    defer unread.remove();
    const report = try captureStats(allocator, &.{ ZFASTA_BIN, "stats", "--assembly", "--genome-size", "22", unread.fasta_path });
    try std.testing.expect(std.mem.find(u8, report, "  gaps: 2\n  gap_symbols: 22\n  contigs: 0\n  contig_symbols: 0\n  longest_contig: 0\n  contig_n50: n/a\n  contig_l50: n/a\n  contig_n90: n/a\n  contig_l90: n/a\n  contig_aun: n/a\n  contig_ng50: n/a\n") != null);
    try std.testing.expect(std.mem.find(u8, report, "  contig_aung: 0.00\n  records_at_least_1000: 0 0\n") != null);

    var data = std.Io.Writer.Allocating.init(allocator);
    try data.writer.writeAll(">a\n");
    try data.writer.splatBytesAll("AN", main.fasta.LetterCounter.N_RUNS_LIMIT);
    try data.writer.writeAll("ANNNNNNNNNNNNA\n");
    var crowded = try support.ZfiFile.create(allocator, "stats-many-runs", data.written());
    defer crowded.remove();
    try std.testing.expect(crowded.section("NRUN") == null);
    const read = try captureStats(allocator, &.{ ZFASTA_BIN, "stats", "--assembly", crowded.fasta_path });
    try std.testing.expect(std.mem.find(u8, read, "  index: none\n") != null);
    try std.testing.expect(std.mem.find(u8, read, "  gaps: 1\n  gap_symbols: 12\n  contigs: 2\n  contig_symbols: 524290\n  longest_contig: 524289\n") != null);
}

test "[property] - [stats report]: gaps and contigs equal a walk over every base, by index and by file" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var prng = std.Random.DefaultPrng.init(std.testing.random_seed);
    const random = prng.random();
    for (0..40) |case| {
        _ = arena.reset(.retain_capacity);
        errdefer std.debug.print("seed={d} case={d}\n", .{ std.testing.random_seed, case });
        var data = std.Io.Writer.Allocating.init(allocator);
        var gaps = [2]u64{ 0, 0 };
        var contigs = [2]u64{ 0, 0 };
        var longest: u64 = 0;
        const many = case % 10 == 0;
        for (0..if (many) 3000 else random.intRangeAtMost(usize, 1, 6)) |record| {
            try data.writer.print(">r{d}\n", .{record});
            const width = ([_]u64{ 1, 7, 60, 61, 1 << 40 })[random.uintLessThan(usize, 5)];
            var at: u64 = 0;
            var contig: u64 = 0;
            var before_n = true;
            const pieces = if (many) 2 else ([_]usize{ 1, 3, 40, 9000 })[random.uintLessThan(usize, 4)];
            for (0..pieces) |_| {
                const is_n = !before_n or (at == 0 and random.boolean());
                before_n = is_n;
                const length: u64 = if (is_n) ([_]u64{ 1, 9, 10, 11, 70 })[random.uintLessThan(usize, 5)] else random.intRangeAtMost(u64, 1, if (pieces > 100) 9 else 1500);
                for (0..length) |_| {
                    try data.writer.writeByte(if (is_n) "Nn"[random.uintLessThan(usize, 2)] else "ACGTacgtRY"[random.uintLessThan(usize, 10)]);
                    at += 1;
                    if (at % width == 0) try data.writer.writeByte('\n');
                }
                if (!is_n or length < 10) {
                    contig += length;
                    continue;
                }
                gaps = .{ gaps[0] + 1, gaps[1] + length };
                if (contig != 0) contigs = .{ contigs[0] + 1, contigs[1] + contig };
                longest = @max(longest, contig);
                contig = 0;
            }
            if (contig != 0) contigs = .{ contigs[0] + 1, contigs[1] + contig };
            longest = @max(longest, contig);
            if (at % width != 0) try data.writer.writeByte('\n');
        }
        var file = try support.ZfiFile.create(allocator, "stats-gaps", data.written());
        defer file.remove();
        const expected = try std.fmt.allocPrint(allocator, "\n  gaps: {d}\n  gap_symbols: {d}\n  contigs: {d}\n  contig_symbols: {d}\n  longest_contig: {d}\n", .{ gaps[0], gaps[1], contigs[0], contigs[1], longest });
        const indexed = try captureStats(allocator, &.{ ZFASTA_BIN, "stats", "--assembly", "--genome-size", "9999", file.fasta_path });
        try std.testing.expect(std.mem.find(u8, indexed, expected) != null);
        try std.Io.Dir.cwd().deleteFile(io, file.zfi_path);
        const read = try captureStats(allocator, &.{ ZFASTA_BIN, "stats", "--assembly", "--genome-size", "9999", file.fasta_path });
        try std.testing.expectEqualStrings(try std.mem.replaceOwned(u8, allocator, indexed, try std.fmt.allocPrint(allocator, "  index: {s}\n", .{file.zfi_path}), "  index: none\n"), read);
    }
}

test "[cli] - [stats]: an assembly needs nucleotides" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    for ([_][]const u8{ ">p\nMKVLNNNNNNNNNNNNLL\n", ">x\nACGTACGTACGTNNNNNNNNNNNNACGTX\n" }) |data| {
        var file = try support.ZfiFile.create(allocator, "stats-assembly-refused", data);
        defer file.remove();
        const refusal = try std.fmt.allocPrint(allocator, "error [usage.option_requires] stats: {s}: An option prerequisite is missing. option=assembly required=nucleotides\nhint: Contigs are pieces of DNA or RNA, and this file holds other symbols. See what it holds with: z-fasta validate {s}\n", .{ try support.textLabel(allocator, file.fasta_path), file.fasta_path });
        try expectCliFailure(allocator, &.{ ZFASTA_BIN, "stats", "--assembly", file.fasta_path }, 1, refusal);
        try std.Io.Dir.cwd().deleteFile(io, file.zfi_path);
        try expectCliFailure(allocator, &.{ ZFASTA_BIN, "stats", "--assembly", file.fasta_path }, 1, refusal);
    }
}

test "[failure] - [stats]: runs of N that do not fit the records stop an assembly, and nothing else" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const NRun = main.fasta.NRun;
    const right = [2]NRun{ .{ .start = 2, .record = 0, .length = 10 }, .{ .start = 2, .record = 1, .length = 11 } };
    var file = try support.ZfiFile.create(allocator, "stats-runs", ">a\nACNNNNNNNNNNGT\n>b\nTTNNNNNNNNNNNAA\n>c\nACGT\n");
    defer file.remove();
    const plain = try runStatsAndCapture(allocator, file.fasta_path);
    const argv = [_][]const u8{ ZFASTA_BIN, "stats", "--assembly", file.fasta_path };
    const stored = file.section("NRUN").?[8..];
    try std.testing.expectEqualSlices(u8, std.mem.sliceAsBytes(&right), stored);
    for ([_][2]NRun{
        .{ .{ .start = 2, .record = 0, .length = 9 }, right[1] },
        .{ .{ .start = 5, .record = 0, .length = 10 }, right[1] },
        .{ .{ .start = std.math.maxInt(u64), .record = 0, .length = 10 }, right[1] },
        .{ .{ .start = 2, .record = 0, .length = 0 }, .{ .start = 2, .record = 1, .length = 21 } },
        .{ right[0], .{ .start = 3, .record = 0, .length = 11 } },
        .{ right[0], .{ .start = 2, .record = 3, .length = 11 } },
        .{ right[1], right[0] },
    }) |wrong| {
        errdefer std.debug.print("{any}\n", .{wrong});
        @memcpy(stored, std.mem.sliceAsBytes(&wrong));
        file.sealSection("NRUN");
        try file.save();
        try support.expectCliFailureCode(allocator, &argv, .@"index.checksum_mismatch");
    }
    @memcpy(stored, std.mem.sliceAsBytes(&right));
    try file.save();
    try support.expectCliFailureCode(allocator, &argv, .@"index.checksum_mismatch");
    try std.testing.expectEqualStrings(plain, try runStatsAndCapture(allocator, file.fasta_path));
    file.sealSection("NRUN");
    const length = std.mem.find(u8, file.bytes[0..200], "NRUN").? + 8;
    file.bytes[length] -= 1;
    file.sealFront();
    try file.save();
    try support.expectCliFailureCode(allocator, &argv, .@"index.checksum_mismatch");
    file.bytes[length] += 1;
    file.sealFront();
    try file.save();
    try std.testing.expect(std.mem.startsWith(u8, try captureStats(allocator, &argv), plain));
}

fn expectSameReport(allocator: std.mem.Allocator, report: []const u8, line: []const u8) !void {
    const envelope = (try std.json.parseFromSliceLeaky(std.json.Value, allocator, line, .{})).object;
    try std.testing.expect(envelope.get("accepted").?.bool);
    try std.testing.expectEqualStrings("stats", envelope.get("operation").?.object.get("name").?.string);
    const sections = envelope.get("stats").?.object;
    var section: std.json.ObjectMap = undefined;
    var compared: usize = 0;
    var lines = std.mem.tokenizeScalar(u8, report, '\n');
    while (lines.next()) |shown| {
        errdefer std.debug.print("{s}\n", .{shown});
        if (shown[0] != ' ') {
            const title = try std.ascii.allocLowerString(allocator, shown[0 .. shown.len - 1]);
            std.mem.replaceScalar(u8, title, ' ', '_');
            section = sections.get(title).?.object;
            continue;
        }
        const colon = std.mem.find(u8, shown, ": ").?;
        const key = shown[2..colon];
        const text = shown[colon + 2 ..];
        if (std.mem.eql(u8, key, "percent_denominator")) continue;
        compared += 1;
        switch (section.get(key).?) {
            .null => try std.testing.expect(std.mem.eql(u8, text, "n/a") or std.mem.eql(u8, text, "none")),
            .object => |object| if (object.get("value")) |name|
                try std.testing.expectEqualStrings(text, name.string)
            else
                try std.testing.expectEqualStrings(text, try std.mem.join(allocator, " ", &.{ object.get("count").?.string, object.get("symbols").?.string })),
            .string => |value| if (std.mem.eql(u8, key, "index"))
                try std.testing.expect(std.mem.endsWith(u8, text, value))
            else
                try std.testing.expectEqualStrings(std.mem.sliceTo(std.mem.sliceTo(text, ' '), '%'), value),
            else => return error.TestUnexpectedResult,
        }
    }
    var listed: usize = 0;
    for (sections.values()) |value| listed += value.object.count();
    try std.testing.expectEqual(listed, compared);
}

test "[cli] - [stats report]: JSON holds every value of the text, one object on a line" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const mixed = try writeSingleLineFaiFixture(allocator, "stats-json", "mixed", "acgtuACGTURYSWKMBDHVN?");
    defer std.Io.Dir.cwd().deleteFile(io, mixed.fasta_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, mixed.fai_path) catch {};
    const ambiguous = try support.writeFastaArtifact(allocator, "stats-json-ambiguous", ">r\nRYNN\n>s\nNNNNNNNNN\n");
    defer std.Io.Dir.cwd().deleteFile(io, ambiguous) catch {};
    const paths = [_][]const u8{ "tests/data/simple.fasta", "tests/data/proteome.fasta", mixed.fasta_path, ambiguous };
    var argv: std.ArrayList([]const u8) = .empty;
    try argv.appendSlice(allocator, &.{ ZFASTA_BIN, "stats", "--json" });
    try argv.appendSlice(allocator, &paths);
    const output = try captureStats(allocator, argv.items);
    var lines = std.mem.splitScalar(u8, output, '\n');
    for (paths) |path| try expectSameReport(allocator, try runStatsAndCapture(allocator, path), lines.next().?);
    try std.testing.expectEqualStrings("", lines.rest());
}

test "[cli] - [stats]: rejects a FASTA without records" {
    try expectCliFailure(
        std.testing.allocator,
        &.{ ZFASTA_BIN, "stats", "tests/data/empty.fasta" },
        1,
        "error [fasta.no_records] stats: \"tests/data/empty.fasta\": No FASTA records were found.\nhint: The file has no line that starts with '>'.\n",
    );
}

test "[cli] - [stats]: a file without an index and standard input get the report of a .zfi" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const cases = [_][]const u8{
        ">a one\nACGTNNRY\nacgt\n>b\nGG\n>empty\n>a\nGGCC\n",
        "\n\r\n>a\r\nAC GT\r\nACGTACGT\r\n\r\nAC\r\n>b\r\nTT",
        ">p\nMKV*-X\nMKVLLAA\n>q\nMK;?\n",
        ">long\n" ++ "ACGTTGCAAC\n" ** 400 ++ "ACG\n>short\nT\n",
    };
    for (cases) |data| {
        errdefer std.debug.print("{s}\n", .{data[0..@min(data.len, 80)]});
        const path = try support.writeFastaArtifact(allocator, "stats-without-index", data);
        defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
        const direct = try runStatsAndCapture(allocator, path);
        const zfi = try std.fmt.allocPrint(allocator, "{s}.zfi", .{path});
        defer std.Io.Dir.cwd().deleteFile(io, zfi) catch {};
        try support.writeZfi(allocator, path, data);
        const indexed = try runStatsAndCapture(allocator, path);
        const line = try std.fmt.allocPrint(allocator, "  index: {s}\n", .{zfi});
        try std.testing.expectEqualStrings(try std.mem.replaceOwned(u8, allocator, indexed, line, "  index: none\n"), direct);
        const piped = try std.mem.replaceOwned(u8, allocator, direct, try std.fmt.allocPrint(allocator, "  path: {s}\n", .{path}), "  path: stdin\n");
        try support.expectCliStdinResult(allocator, &.{ ZFASTA_BIN, "stats", "-" }, data, 0, piped, "");
    }
}

test "[cli] - [stats]: several pipes are read by their paths" {
    if (comptime builtin.os.tag != .linux) return error.SkipZigTest;
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const linux = std.os.linux;
    const sources = [_][]const u8{ "tests/data/simple.fasta", "tests/data/proteome.fasta" };
    var pipes: [2][]const u8 = undefined;
    var made: usize = 0;
    defer for (pipes[0..made]) |path| std.Io.Dir.cwd().deleteFile(io, path) catch {};
    for (&pipes) |*path| {
        path.* = try support.uniqueArtifactPath(allocator, "stats-pipe", "fa");
        try std.testing.expectEqual(linux.E.SUCCESS, linux.errno(linux.mknodat(linux.AT.FDCWD, try allocator.dupeZ(u8, path.*), linux.S.IFIFO | 0o600, 0)));
        made += 1;
    }
    const script = "cat \"$1\" > \"$3\" & cat \"$2\" > \"$4\" & exec \"$5\" stats --table \"$3\" \"$4\"";
    const piped = try captureStats(allocator, &.{ "/bin/sh", "-c", script, "sh", sources[0], sources[1], pipes[0], pipes[1], ZFASTA_BIN });
    var expected = try captureStats(allocator, &.{ ZFASTA_BIN, "stats", "--table", sources[0], sources[1] });
    for (sources, pipes) |source, path| expected = try std.mem.replaceOwned(u8, allocator, expected, source, path);
    try std.testing.expectEqualStrings(expected, piped);
}

test "[cli] - [stats]: a file without an index is refused where index refuses it" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const cases = [_]struct { data: []const u8, code: diagnostics.Code }{
        .{ .data = "ACGT\n>a\nAC\n", .code = .@"index.initial_header_required" },
        .{ .data = ">a\n>b\n", .code = .@"index.no_indexable_records" },
        .{ .data = ">a\nACGT>b\nGG\n", .code = .@"fasta.sequence_header_marker" },
        .{ .data = ">a\nAC\x00GT\n", .code = .@"fasta.sequence_control_byte" },
        .{ .data = "\x1f\x8b\x08\x00", .code = .@"input.unsupported_format" },
    };
    for (cases) |case| {
        errdefer std.debug.print("{s}\n", .{@tagName(case.code)});
        const path = try support.writeFastaArtifact(allocator, "stats-refused", case.data);
        defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
        for ([_][]const u8{ "index", "stats" }) |command| try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, command, path }, case.code);
    }
}

test "[cli] - [stats]: reports a corrupt index" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const fasta = try support.writeFastaArtifact(allocator, "stats-index-errors", ">seq\nACGT\n");
    defer std.Io.Dir.cwd().deleteFile(io, fasta) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};

    {
        const zfi_file = try std.Io.Dir.cwd().createFile(io, zfi_path, .{});
        defer zfi_file.close(io);
        try std.Io.File.writeStreamingAll(zfi_file, io, "not a zfi index");
    }

    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "stats", fasta }, .@"index.invalid_magic");
}

test "[cli] - [stats report]: renders the exact nucleotide report" {
    const expected =
        \\File:
        \\  path: tests/data/simple.fasta
        \\  index: tests/data/simple.fasta.zfi
        \\  size_bytes: 82
        \\
        \\Lengths:
        \\  records: 2
        \\  total_symbols: 36
        \\  shortest_length: 12
        \\  shortest_name: seq2
        \\  longest_length: 24
        \\  longest_name: seq1
        \\  mean: 18
        \\  q1: 12
        \\  median: 18
        \\  q3: 24
        \\  range: 12
        \\
        \\Nx:
        \\  n50: 24
        \\  l50: 1
        \\  n90: 12
        \\  l90: 2
        \\  aun: 20.00
        \\
        \\Composition:
        \\  type: nucleotide_t
        \\  percent_denominator: total_symbols
        \\  a: 10 27.78%
        \\  c: 10 27.78%
        \\  g: 10 27.78%
        \\  t: 6 16.67%
        \\  u: 0 0.00%
        \\  n: 0 0.00%
        \\  iupac_ambiguous: 0 0.00%
        \\  gap: 0 0.00%
        \\  stop: 0 0.00%
        \\  invalid: 0 0.00%
        \\  gc: 55.56%
        \\  gc_skew: 0.000
        \\  lowercase: 0 0.00%
        \\
    ;

    const output = try runStatsAndCapture(std.testing.allocator, "tests/data/simple.fasta");
    defer std.testing.allocator.free(output);

    try std.testing.expectEqualStrings(expected, output);
}

test "[integration] - [stats report]: ZFI and FAI render identical mixed nucleotide statistics" {
    const fasta_data = ">mixed\nacgtuACGTURYSWKMBDHVN?\n";
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const paths = try writeSingleLineFaiFixture(
        allocator,
        "stats-index-parity",
        "mixed",
        "acgtuACGTURYSWKMBDHVN?",
    );
    const fasta_path = paths.fasta_path;
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fasta_path});
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};
    try support.writeZfi(allocator, fasta_path, fasta_data);

    const expected_composition =
        \\Composition:
        \\  type: nucleotide_mixed_tu
        \\  percent_denominator: total_symbols
        \\  a: 2 9.09%
        \\  c: 2 9.09%
        \\  g: 2 9.09%
        \\  t: 2 9.09%
        \\  u: 2 9.09%
        \\  n: 1 4.55%
        \\  iupac_ambiguous: 10 45.45%
        \\  gap: 0 0.00%
        \\  stop: 0 0.00%
        \\  invalid: 1 4.55%
        \\  gc: 40.00%
        \\  gc_skew: 0.000
        \\  lowercase: 5 22.73%
        \\
    ;

    const zfi_output = try runStatsAndCapture(allocator, fasta_path);
    defer allocator.free(zfi_output);
    try expectComposition(expected_composition, zfi_output);

    try std.Io.Dir.cwd().deleteFile(io, zfi_path);
    const fai_output = try runStatsAndCapture(allocator, fasta_path);
    defer allocator.free(fai_output);
    try expectComposition(expected_composition, fai_output);

    const zfi_index = try std.fmt.allocPrint(allocator, "  index: {s}.zfi\n", .{fasta_path});
    const fai_index = try std.fmt.allocPrint(allocator, "  index: {s}.fai\n", .{fasta_path});
    const zfi_index_start = std.mem.indexOf(u8, zfi_output, zfi_index) orelse return error.TestExpectedEqual;
    const fai_index_start = std.mem.indexOf(u8, fai_output, fai_index) orelse return error.TestExpectedEqual;
    try std.testing.expectEqualStrings(zfi_output[0..zfi_index_start], fai_output[0..fai_index_start]);
    try std.testing.expectEqualStrings(
        zfi_output[zfi_index_start + zfi_index.len ..],
        fai_output[fai_index_start + fai_index.len ..],
    );
}

test "[cli] - [stats report]: renders RNA and ambiguity-only nucleotide variants" {
    const Case = struct {
        stem: []const u8,
        name: []const u8,
        sequence: []const u8,
        composition: []const u8,
    };
    const cases = [_]Case{
        .{
            .stem = "stats-rna",
            .name = "rna",
            .sequence = "ACcuUU",
            .composition =
            \\Composition:
            \\  type: nucleotide_u
            \\  percent_denominator: total_symbols
            \\  a: 1 16.67%
            \\  c: 2 33.33%
            \\  g: 0 0.00%
            \\  t: 0 0.00%
            \\  u: 3 50.00%
            \\  n: 0 0.00%
            \\  iupac_ambiguous: 0 0.00%
            \\  gap: 0 0.00%
            \\  stop: 0 0.00%
            \\  invalid: 0 0.00%
            \\  gc: 33.33%
            \\  gc_skew: -1.000
            \\  lowercase: 2 33.33%
            \\
            ,
        },
        .{
            .stem = "stats-ambiguity",
            .name = "ambiguity",
            .sequence = "RYSWKMBDHVNN",
            .composition =
            \\Composition:
            \\  type: nucleotide
            \\  percent_denominator: total_symbols
            \\  a: 0 0.00%
            \\  c: 0 0.00%
            \\  g: 0 0.00%
            \\  t: 0 0.00%
            \\  u: 0 0.00%
            \\  n: 2 16.67%
            \\  iupac_ambiguous: 10 83.33%
            \\  gap: 0 0.00%
            \\  stop: 0 0.00%
            \\  invalid: 0 0.00%
            \\  gc: n/a
            \\  gc_skew: n/a
            \\  lowercase: 0 0.00%
            \\
            ,
        },
    };
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    for (cases) |case| {
        const paths = try writeSingleLineFaiFixture(
            allocator,
            case.stem,
            case.name,
            case.sequence,
        );
        defer std.Io.Dir.cwd().deleteFile(io, paths.fasta_path) catch {};
        defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};

        const output = try runStatsAndCapture(allocator, paths.fasta_path);
        defer allocator.free(output);
        try expectComposition(case.composition, output);
    }
}

test "[cli] - [stats report]: renders the exact protein report" {
    const expected =
        \\File:
        \\  path: tests/data/proteome.fasta
        \\  index: tests/data/proteome.fasta.zfi
        \\  size_bytes: 187
        \\
        \\Lengths:
        \\  records: 2
        \\  total_symbols: 71
        \\  shortest_length: 20
        \\  shortest_name: sp|Q98765|ANOT_MOUSE
        \\  longest_length: 51
        \\  longest_name: sp|P12345|PROT_HUMAN
        \\  mean: 35
        \\  q1: 20
        \\  median: 35
        \\  q3: 51
        \\  range: 31
        \\
        \\Nx:
        \\  n50: 51
        \\  l50: 1
        \\  n90: 20
        \\  l90: 2
        \\  aun: 42.27
        \\
        \\Composition:
        \\  type: protein
        \\  percent_denominator: total_symbols
        \\  a_alanine: 8 11.27%
        \\  r_arginine: 2 2.82%
        \\  n_asparagine: 2 2.82%
        \\  d_aspartate: 3 4.23%
        \\  c_cysteine: 1 1.41%
        \\  e_glutamate: 4 5.63%
        \\  q_glutamine: 1 1.41%
        \\  g_glycine: 5 7.04%
        \\  h_histidine: 4 5.63%
        \\  i_isoleucine: 1 1.41%
        \\  l_leucine: 5 7.04%
        \\  k_lysine: 5 7.04%
        \\  m_methionine: 3 4.23%
        \\  f_phenylalanine: 5 7.04%
        \\  p_proline: 4 5.63%
        \\  s_serine: 4 5.63%
        \\  t_threonine: 5 7.04%
        \\  w_tryptophan: 2 2.82%
        \\  y_tyrosine: 3 4.23%
        \\  v_valine: 4 5.63%
        \\  b_asx: 0 0.00%
        \\  z_glx: 0 0.00%
        \\  j_xle: 0 0.00%
        \\  x_unknown: 0 0.00%
        \\  u_selenocysteine: 0 0.00%
        \\  o_pyrrolysine: 0 0.00%
        \\  gap: 0 0.00%
        \\  stop: 0 0.00%
        \\  invalid: 0 0.00%
        \\  lowercase: 0 0.00%
        \\
    ;

    const output = try runStatsAndCapture(std.testing.allocator, "tests/data/proteome.fasta");
    defer std.testing.allocator.free(output);

    try std.testing.expectEqualStrings(expected, output);
}

test "[cli] - [stats report]: counts the complete protein alphabet and exceptional symbols" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();

    const paths = try writeSingleLineFaiFixture(
        allocator,
        "stats-protein-categories",
        "protein",
        "ARNDCEQGHILKMFPSTWYVBZJXUOar*?",
    );
    defer std.Io.Dir.cwd().deleteFile(io, paths.fasta_path) catch {};
    defer std.Io.Dir.cwd().deleteFile(io, paths.fai_path) catch {};

    const expected =
        \\Composition:
        \\  type: protein
        \\  percent_denominator: total_symbols
        \\  a_alanine: 2 6.67%
        \\  r_arginine: 2 6.67%
        \\  n_asparagine: 1 3.33%
        \\  d_aspartate: 1 3.33%
        \\  c_cysteine: 1 3.33%
        \\  e_glutamate: 1 3.33%
        \\  q_glutamine: 1 3.33%
        \\  g_glycine: 1 3.33%
        \\  h_histidine: 1 3.33%
        \\  i_isoleucine: 1 3.33%
        \\  l_leucine: 1 3.33%
        \\  k_lysine: 1 3.33%
        \\  m_methionine: 1 3.33%
        \\  f_phenylalanine: 1 3.33%
        \\  p_proline: 1 3.33%
        \\  s_serine: 1 3.33%
        \\  t_threonine: 1 3.33%
        \\  w_tryptophan: 1 3.33%
        \\  y_tyrosine: 1 3.33%
        \\  v_valine: 1 3.33%
        \\  b_asx: 1 3.33%
        \\  z_glx: 1 3.33%
        \\  j_xle: 1 3.33%
        \\  x_unknown: 1 3.33%
        \\  u_selenocysteine: 1 3.33%
        \\  o_pyrrolysine: 1 3.33%
        \\  gap: 0 0.00%
        \\  stop: 1 3.33%
        \\  invalid: 1 3.33%
        \\  lowercase: 2 6.67%
        \\
    ;

    const output = try runStatsAndCapture(allocator, paths.fasta_path);
    defer allocator.free(output);
    try expectComposition(expected, output);
}

fn discardStdout(userdata: ?*anyopaque, operation: std.Io.Operation) std.Io.Cancelable!std.Io.Operation.Result {
    return switch (operation) {
        .file_write_streaming => |write| blk: {
            var size = write.header.len;
            for (write.data, 0..) |data, i| size += data.len * (if (i + 1 == write.data.len) write.splat else 1);
            break :blk .{ .file_write_streaming = size };
        },
        else => io.vtable.operate(userdata, operation),
    };
}

fn runStatsForAllocationCheck(allocator: std.mem.Allocator, path: []const u8, seen: *u64) !void {
    var vtable = io.vtable.*;
    vtable.operate = discardStdout;
    var failure: diagnostics.Failure = undefined;
    stats.runStats(allocator, .{ .userdata = io.userdata, .vtable = &vtable }, path, .{ .assembly = true, .genome_size = 30 }, &failure) catch |err| {
        try std.testing.expectEqual(error.OutOfMemory, err);
        seen.* |= @as(u64, 1) << @intCast(@intFromEnum(failure.primary().?.details.@"resource.out_of_memory".allocation_role));
        return error.OutOfMemory;
    };
}

test "[failure] - [stats diagnostics]: releases the runs of N and the contigs" {
    var file = try support.ZfiFile.create(std.testing.allocator, "stats-gaps", ">a\nACGTNNNNNNNNNNNNAC\n>b\nNNNNNNNNNNNACGNNNNNNNNNNG\n");
    defer file.remove();
    for ([_]bool{ true, false }) |indexed| {
        if (!indexed) try std.Io.Dir.cwd().deleteFile(io, file.zfi_path);
        var seen: u64 = 0;
        try std.testing.checkAllAllocationFailures(std.testing.allocator, runStatsForAllocationCheck, .{ file.fasta_path, &seen });
        for ([_]diagnostics.AllocationRole{ .lengths, .retained_names }) |role| try std.testing.expect(seen & (@as(u64, 1) << @intFromEnum(role)) != 0);
        try std.testing.expectEqual(indexed, seen & (@as(u64, 1) << @intFromEnum(diagnostics.AllocationRole.n_runs)) == 0);
    }
}

test "[failure] - [stats diagnostics]: retains final flush cause and resets operation facts" {
    const Fault = struct {
        fn operate(userdata: ?*anyopaque, operation: std.Io.Operation) std.Io.Cancelable!std.Io.Operation.Result {
            return switch (operation) {
                .file_write_streaming => .{ .file_write_streaming = error.BrokenPipe },
                else => std.testing.io.vtable.operate(userdata, operation),
            };
        }
    };
    var vtable = io.vtable.*;
    const fault_io = std.Io{ .userdata = io.userdata, .vtable = &vtable };
    for (std.enums.values(stats.Format)) |format| {
        vtable.operate = Fault.operate;
        var failure: diagnostics.Failure = undefined;
        try std.testing.expectError(error.Io, stats.runStats(std.testing.allocator, fault_io, "tests/data/simple.fasta", .{ .format = format }, &failure));
        try std.testing.expectEqual(diagnostics.Code.@"io.flush_failed", failure.primary().?.code());
        try std.testing.expectEqual(error.BrokenPipe, failure.primary().?.cause.?.zig);
        try std.testing.expect(failure.work_complete and !failure.complete);
        try std.testing.expectEqual(.failed, failure.outputs.stdout.final_flush);
        try std.testing.expect(failure.outputs.stdout.may_be_partial);
        try std.testing.expectError(error.Io, stats.runStats(std.testing.allocator, fault_io, "tests/data/stats-file-does-not-exist.fa", .{ .format = format }, &failure));
        try std.testing.expectEqual(diagnostics.Code.@"io.file_not_found", failure.primary().?.code());
        try std.testing.expect(!failure.work_complete and !failure.complete);
        try std.testing.expectEqual(.not_started, failure.outputs.stdout.state);
        try std.testing.expectEqual(.not_attempted, failure.outputs.stdout.final_flush);
        vtable.operate = discardStdout;
        try stats.runStats(std.testing.allocator, fault_io, "tests/data/simple.fasta", .{ .format = format }, &failure);
        try std.testing.expect(failure.work_complete and failure.complete);
        try std.testing.expect(failure.primary() == null);
        try std.testing.expectEqual(.succeeded, failure.outputs.stdout.final_flush);
    }
}

test "[cli] - [stats]: ties go to the first indexed record, and an out-of-order .fai reports the same values" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const fasta_path = try support.writeFastaArtifact(allocator, "stats-ties", ">b\nAC\n>a\nACG\n>c\nAC\n>d\nACGT\n");
    defer std.Io.Dir.cwd().deleteFile(io, fasta_path) catch {};
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{fasta_path});
    defer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};

    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = fai_path, .data = "b\t2\t3\t2\t3\na\t3\t9\t3\t4\nc\t2\t16\t2\t3\nd\t4\t22\t4\t5\n" });
    const ordered = try runStatsAndCapture(allocator, fasta_path);
    try std.testing.expect(std.mem.find(u8, ordered, "  shortest_name: b\n") != null);
    try std.testing.expect(std.mem.find(u8, ordered, "  longest_name: d\n") != null);

    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = fai_path, .data = "d\t4\t22\t4\t5\nc\t2\t16\t2\t3\na\t3\t9\t3\t4\nb\t2\t3\t2\t3\n" });
    const reversed = try runStatsAndCapture(allocator, fasta_path);
    try std.testing.expect(std.mem.find(u8, reversed, "  shortest_name: c\n") != null);
    const ordered_rest = try std.mem.replaceOwned(u8, allocator, ordered, "  shortest_name: b\n", "");
    const reversed_rest = try std.mem.replaceOwned(u8, allocator, reversed, "  shortest_name: c\n", "");
    try std.testing.expectEqualStrings(ordered_rest, reversed_rest);
}

test "[cli] - [stats]: names and the path are escaped as diagnostics escape them" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const path = try support.uniqueArtifactPath(allocator, "stats-escape\nline", "fa");
    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = path, .data = ">x\x1b[31mRED\x07\xff\nACGT\n>y\"\\\nAC\n" });
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    try support.expectCliResult(allocator, &.{ ZFASTA_BIN, "index", "--emit-fai", path }, 0, "x\x1b[31mRED\x07\xff\t4\t13\t4\t5\ny\"\\\t2\t23\t2\t3\n", "");
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{path});
    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = fai_path, .data = "x\x1b[31mRED\x07\xff\t4\t13\t4\t5\ny\"\\\t2\t23\t2\t3\n" });
    defer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};
    const report = try runStatsAndCapture(allocator, path);
    const escaped_path = try std.mem.replaceOwned(u8, allocator, path, "\n", "\\x0a");
    const head = try std.fmt.allocPrint(allocator, "File:\n  path: {s}\n  index: {s}.fai\n", .{ escaped_path, escaped_path });
    try std.testing.expect(std.mem.startsWith(u8, report, head));
    try std.testing.expect(std.mem.find(u8, report, "  shortest_name: y\\\"\\\\\n") != null);
    try std.testing.expect(std.mem.find(u8, report, "  longest_name: x\\x1b[31mRED\\x07\\xff\n") != null);
    for (report) |byte| try std.testing.expect(byte == '\n' or (byte >= 0x20 and byte < 0x7f));
}

test "[cli] - [stats]: a gapped nucleotide alignment classifies as nucleotide" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const path = try support.writeFastaArtifact(allocator, "stats-gapped", ">al\nACGTACGTACGT--------ACGT------*?\n");
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    const zfi_path = try std.fmt.allocPrint(allocator, "{s}.zfi", .{path});
    defer std.Io.Dir.cwd().deleteFile(io, zfi_path) catch {};
    try support.expectCliResult(allocator, &.{ ZFASTA_BIN, "index", path }, 0, "", try std.fmt.allocPrint(allocator, "wrote {s} (1 sequence)\nwarning: 1 symbol is not a nucleotide code. See where with: z-fasta validate {s}\n", .{ zfi_path, path }));
    const report = try runStatsAndCapture(allocator, path);
    for ([_][]const u8{ "  type: nucleotide", "\n  gap: 14 43.75%\n", "\n  stop: 1 3.13%\n", "\n  invalid: 1 3.13%\n" }) |line| try std.testing.expect(std.mem.find(u8, report, line) != null);
}

test "[integration] - [stats]: a .zfi answers without a look at the sequence, and must agree with itself" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var file = try support.ZfiFile.create(allocator, "stats-from-index", ">a\nACGT\nacgn\n>b\nCC\n");
    defer file.remove();
    const before = try runStatsAndCapture(allocator, file.fasta_path);
    try std.testing.expect(std.mem.find(u8, before, "  c: 4 40.00%\n") != null);
    try std.testing.expect(std.mem.find(u8, before, "  lowercase: 4 40.00%\n") != null);

    const cwd = std.Io.Dir.cwd();
    const written = (try cwd.statFile(io, file.fasta_path, .{})).mtime;
    try cwd.writeFile(io, .{ .sub_path = file.fasta_path, .data = ">a\nTTTT\nTTTT\n>b\nTT\n" });
    try cwd.setTimestamps(io, file.fasta_path, .{ .modify_timestamp = .{ .new = written } });
    try std.testing.expectEqualStrings(before, try runStatsAndCapture(allocator, file.fasta_path));

    file.section("LETT").?[16] += 1;
    try file.save();
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "stats", file.fasta_path }, .@"index.checksum_mismatch");
    try support.expectCliSuccess(allocator, &.{ ZFASTA_BIN, "get", file.fasta_path, "b" }, ">b\nTT\n");
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "get", file.fasta_path, "b", "--rc" }, .@"index.checksum_mismatch");
    file.sealSection("LETT");
    try file.save();
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "stats", file.fasta_path }, .@"pair.total_length_mismatch");
    const empty = main.index_format.ZfiRecord.encode(.{ .header_offset = 0, .seq_len = 0, .shape = .{ .lines = .{ .gap = 3, .line_bases = 4, .crlf = false } } }).?;
    file.section("RECS").?[0..16].* = std.mem.toBytes(empty);
    try file.save();
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "stats", file.fasta_path }, .@"index.zero_sequence_length");
}
