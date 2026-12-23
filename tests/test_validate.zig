//! Validate tests: finding codes and counts, read splits, the vector path, `--fix`, and the CLI.

const std = @import("std");
const builtin = @import("builtin");
const main = @import("main");
const support = @import("support.zig");

const io = std.testing.io;
const validator = main.validator;
const diagnostics = main.index_format.diagnostics;
const reporting = main.reporting;

const ZFASTA_BIN = support.ZFASTA_BIN;
const expectCliResult = support.expectCliResult;
const readTestFile = support.readRequiredFile;
const writeFastaArtifact = support.writeFastaArtifact;
const writeZfi = support.writeZfi;
const captureExtractRegion = support.captureExtractRegion;

const Expected = struct {
    code: diagnostics.Code,
    occurrences: u64,
    records: u64,
    offset: ?u64,
    line: ?u64,
    column: ?u64,
    record: ?u64,
};

fn reportWith(allocator: std.mem.Allocator, data: []const u8, buffer_len: usize, rules: validator.Rules) !*validator.Report {
    const report = try allocator.create(validator.Report);
    errdefer allocator.destroy(report);
    const buffer = try allocator.alloc(u8, buffer_len);
    defer allocator.free(buffer);
    var reader = std.Io.Reader.fixed(data);
    var failure: diagnostics.Failure = undefined;
    try validator.validate(allocator, &reader, buffer, null, rules, report, &failure);
    return report;
}

fn reportBytes(allocator: std.mem.Allocator, data: []const u8, rules: validator.Rules) !*validator.Report {
    return reportWith(allocator, data, validator.READ_BUFFER_BYTES, rules);
}

fn repairBytes(allocator: std.mem.Allocator, data: []const u8, width: u64) ![]u8 {
    return (try repairCopy(allocator, data, .{}, width)).bytes;
}

fn repairCopy(allocator: std.mem.Allocator, data: []const u8, rules: validator.Rules, width: u64) !struct { bytes: []u8, changes: reporting.Validation.Copy } {
    const report = try allocator.create(validator.Report);
    defer allocator.destroy(report);
    const buffer = try allocator.alloc(u8, 4096);
    defer allocator.free(buffer);
    var reader = std.Io.Reader.fixed(data);
    var output: std.Io.Writer.Allocating = .init(allocator);
    errdefer output.deinit();
    var failure: diagnostics.Failure = undefined;
    errdefer std.testing.expectEqual(null, report.copy) catch @panic("a failed repair described a copy");
    try validator.repair(allocator, &reader, buffer, null, rules, width, &output.writer, report, &failure);
    return .{ .bytes = try output.toOwnedSlice(), .changes = report.copy.? };
}

fn differencesOf(allocator: std.mem.Allocator, input: []const u8, output: []const u8, width: u64) !reporting.Validation.Copy {
    var differences = reporting.Validation.Copy{ .wrap_width = width, .byte_order_mark_removed = std.mem.startsWith(u8, input, "\xEF\xBB\xBF") };
    var layouts: [2]std.ArrayList(std.ArrayList(usize)) = .{ .empty, .empty };
    defer for (&layouts) |*records| {
        for (records.items) |*lines| lines.deinit(allocator);
        records.deinit(allocator);
    };
    for ([_][]const u8{ if (differences.byte_order_mark_removed) input[3..] else input, output }, &layouts, 0..) |data, *records, side| {
        var rest = data;
        while (rest.len != 0) {
            const end = std.mem.findScalar(u8, rest, '\n');
            const line = rest[0 .. end orelse rest.len];
            rest = rest[if (end) |at| at + 1 else rest.len..];
            const is_header = line.len != 0 and (line[0] == '>' or (line[0] == ';' and records.items.len == 0));
            var symbols: usize = 0;
            for (line) |byte| symbols += @intFromBool(byte > ' ');
            if (is_header) {
                if (line[0] == '>') try records.append(allocator, .empty);
            } else if (symbols != 0) try records.items[records.items.len - 1].append(allocator, symbols);
            if (side == 1) continue;
            if (!is_header and symbols == 0) {
                differences.blank_lines_removed += 1;
                continue;
            }
            const has_cr = end != null and line[line.len - 1] == '\r';
            differences.crlf_lines_changed += @intFromBool(has_cr);
            differences.final_newline_added = end == null;
            differences.lines_stripped_of_whitespace += @intFromBool(!is_header and symbols != line.len - @intFromBool(has_cr));
        }
    }
    try std.testing.expectEqual(layouts[0].items.len, layouts[1].items.len);
    for (layouts[0].items, layouts[1].items) |before, after| differences.records_rewrapped += @intFromBool(!std.mem.eql(usize, before.items, after.items));
    return differences;
}

fn renderJson(allocator: std.mem.Allocator, report: *const validator.Report, rules: validator.Rules) ![]u8 {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.validate);
    failure.succeed();
    const view = report.validation(rules, false);
    var output: std.Io.Writer.Allocating = .init(allocator);
    errdefer output.deinit();
    try reporting.writeJson(&output.writer, &failure, .{ .validation = &view });
    return output.toOwnedSlice();
}

fn expectFindings(report: *const validator.Report, expected: []const Expected) !void {
    var occurred: usize = 0;
    for (report.findings) |finding| {
        if (finding.occurrences != 0) occurred += 1;
    }
    try std.testing.expectEqual(expected.len, occurred);
    for (expected) |want| {
        const finding = for (report.findings) |finding| {
            if (finding.code == want.code) break finding;
        } else return error.TestUnexpectedResult;
        errdefer std.debug.print("code {s}\n", .{@tagName(want.code)});
        try std.testing.expectEqual(want.occurrences, finding.occurrences);
        try std.testing.expectEqual(want.records, finding.records);
        const first = finding.first.?;
        try std.testing.expectEqual(want.code, std.meta.activeTag(first.details));
        try std.testing.expectEqual(want.offset, first.at.location.offset);
        try std.testing.expectEqual(want.line, first.at.location.line);
        try std.testing.expectEqual(want.column, first.at.location.column);
        try std.testing.expectEqual(want.record, first.at.record);
    }
}

fn expectSameFindings(a: *const validator.Report, b: *const validator.Report) !void {
    try std.testing.expectEqual(a.completion, b.completion);
    try std.testing.expectEqual(a.examined, b.examined);
    try std.testing.expectEqual(a.records_with_errors, b.records_with_errors);
    try std.testing.expectEqual(a.records_with_warnings, b.records_with_warnings);
    try std.testing.expectEqualSlices(u64, &a.invalid_symbols, &b.invalid_symbols);
    for (a.findings, b.findings) |left, right| {
        errdefer std.debug.print("code {s}\n", .{@tagName(left.code)});
        try std.testing.expectEqual(left.occurrences, right.occurrences);
        try std.testing.expectEqual(left.records, right.records);
        try std.testing.expectEqual(left.first == null, right.first == null);
        const first = left.first orelse continue;
        const other = right.first.?;
        try std.testing.expectEqual(first.at, other.at);
        try std.testing.expectEqual(first.related, other.related);
        try std.testing.expectEqual(first.identifier == null, other.identifier == null);
        if (first.identifier) |identifier| try std.testing.expectEqualSlices(u8, identifier.slice(), other.identifier.?.slice());
        switch (first.details) {
            .@"sequence.invalid_symbol" => |facts| try std.testing.expectEqual(facts.byte, other.details.@"sequence.invalid_symbol".byte),
            else => try std.testing.expectEqualDeep(first.details, other.details),
        }
    }
}

fn largeInput(allocator: std.mem.Allocator, random: std.Random, protein: bool) ![]u8 {
    const alphabet = if (protein) "ACDEFGHIKLMNPQRSTVWY" else "ACGTNacgtn";
    const odd = "RYKMSWBDHVU?@1.*->\x00\x01\x7f\xff \t\r";
    const eol: []const u8 = if (random.boolean()) "\n" else "\r\n";
    const width = random.intRangeAtMost(usize, 50, 80);
    var out: std.ArrayList(u8) = .empty;
    errdefer out.deinit(allocator);
    try out.appendSlice(allocator, ">lead clean");
    try out.appendSlice(allocator, eol);
    for (0..110_000 / width + 1) |_| {
        for (0..width) |_| try out.append(allocator, alphabet[random.uintLessThan(usize, alphabet.len)]);
        try out.appendSlice(allocator, eol);
    }
    for (0..random.intRangeAtMost(usize, 30, 60)) |_| {
        try out.print(allocator, ">{s}r{d}{s}", .{ if (random.uintLessThan(u8, 20) == 0) " " else "", random.uintLessThan(u8, 20), if (random.uintLessThan(u8, 20) == 0) "\x01" else " desc" });
        try out.appendSlice(allocator, if (random.uintLessThan(u8, 30) == 0) "\r\n" else eol);
        const lines = random.uintLessThan(usize, 90);
        const record_width = if (random.uintLessThan(u8, 4) == 0) random.intRangeAtMost(usize, 1, 12) else width;
        for (0..lines) |k| {
            const len = if (k + 1 < lines) record_width else random.intRangeAtMost(usize, 1, record_width + 2);
            if (random.uintLessThan(u8, 100) == 0) {
                try out.appendSlice(allocator, eol);
                continue;
            }
            const start = out.items.len;
            for (0..len) |_| try out.append(allocator, alphabet[random.uintLessThan(usize, alphabet.len)]);
            if (random.uintLessThan(u8, 25) == 0) out.items[start + random.uintLessThan(usize, len)] = odd[random.uintLessThan(usize, odd.len)];
            if (random.uintLessThan(u8, 40) == 0) out.items[start] = ';';
            try out.appendSlice(allocator, if (random.uintLessThan(u8, 100) == 0) "\r\n" else eol);
        }
    }
    if (random.uintLessThan(u8, 5) == 0) _ = out.pop();
    return out.toOwnedSlice(allocator);
}

const FailingSource = struct {
    data: []const u8,
    fail_at: usize,
    position: usize = 0,
    reader: std.Io.Reader,

    fn init(data: []const u8, fail_at: usize) FailingSource {
        return .{ .data = data, .fail_at = fail_at, .reader = .{ .vtable = &.{ .stream = stream }, .buffer = &.{}, .seek = 0, .end = 0 } };
    }

    fn stream(reader: *std.Io.Reader, writer: *std.Io.Writer, limit: std.Io.Limit) std.Io.Reader.StreamError!usize {
        const self: *FailingSource = @fieldParentPtr("reader", reader);
        if (self.position == self.fail_at) return error.ReadFailed;
        const stop = @min(self.fail_at, self.data.len);
        if (self.position == stop) return error.EndOfStream;
        const rest = self.data[self.position..stop];
        const n = try writer.write(rest[0..limit.minInt(rest.len)]);
        self.position += n;
        return n;
    }
};

fn fuzzValidator(_: void, smith: *std.testing.Smith) !void {
    var storage: [512]u8 = undefined;
    const data = storage[0..smith.slice(&storage)];
    const rules = validator.Rules{ .alphabet = smith.value(validator.Alphabet) };
    const width = smith.valueRangeAtMost(u8, 1, 80);
    try checkValidatorProperties(data, rules, width, smith.valueRangeAtMost(u8, 1, 64));
}

fn checkValidatorProperties(data: []const u8, rules: validator.Rules, width: u64, split: usize) !void {
    const allocator = std.testing.allocator;
    const report = reportWith(allocator, data, 1024, rules) catch |err| return support.expectCompressed(data, err);
    defer allocator.destroy(report);
    const in_parts = try reportWith(allocator, data, split, rules);
    defer allocator.destroy(in_parts);
    try expectSameFindings(report, in_parts);
    try std.testing.expectEqual(reporting.Validation.Completion.complete, report.completion);
    try std.testing.expectEqual(@as(u64, data.len), report.examined.bytes);
    try std.testing.expectEqual(report.examined.records, report.examined.records_completed);
    const fixed = repairCopy(allocator, data, rules, width) catch |err| switch (err) {
        error.RepairRefused => return,
        else => return err,
    };
    defer allocator.free(fixed.bytes);
    try expectSameContent(data, fixed.bytes);
    try std.testing.expectEqual(try differencesOf(allocator, data, fixed.bytes, width), fixed.changes);
    try std.testing.expectEqual(std.mem.eql(u8, data, fixed.bytes), std.meta.eql(fixed.changes, .{ .wrap_width = width }));
    const again = try reportWith(allocator, fixed.bytes, 1024, rules);
    defer allocator.destroy(again);
    for (again.findings) |finding| {
        if (finding.occurrences != 0) try std.testing.expect(diagnostics.metadata(finding.code).category != .format);
    }
    const twice = try repairCopy(allocator, fixed.bytes, rules, width);
    defer allocator.free(twice.bytes);
    try std.testing.expectEqualStrings(fixed.bytes, twice.bytes);
    try std.testing.expectEqual(reporting.Validation.Copy{ .wrap_width = width }, twice.changes);
}

fn expectSameContent(input: []const u8, copy: []const u8) !void {
    var before = Content{ .rest = if (std.mem.startsWith(u8, input, "\xEF\xBB\xBF")) input[3..] else input };
    var after = Content{ .rest = copy };
    while (before.next()) |piece| try std.testing.expectEqualDeep(@as(?Content.Piece, piece), after.next());
    try std.testing.expectEqual(null, after.next());
}

const Content = struct {
    const Piece = union(enum) { header: []const u8, symbol: u8 };
    rest: []const u8,
    at_line_start: bool = true,
    in_records: bool = false,

    fn next(self: *Content) ?Piece {
        while (self.rest.len != 0) {
            const byte = self.rest[0];
            if (self.at_line_start and (byte == '>' or (byte == ';' and !self.in_records))) {
                self.in_records = byte == '>';
                const end = std.mem.findScalar(u8, self.rest, '\n') orelse self.rest.len;
                const line = self.rest[0..end];
                self.rest = self.rest[end..];
                return .{ .header = std.mem.trimEnd(u8, line, "\r") };
            }
            self.rest = self.rest[1..];
            self.at_line_start = byte == '\n';
            if (byte > ' ') return .{ .symbol = byte };
        }
        return null;
    }
};

fn checkReportAllocations(allocator: std.mem.Allocator, data: []const u8) !void {
    const report = try std.testing.allocator.create(validator.Report);
    defer std.testing.allocator.destroy(report);
    var buffer: [64]u8 = undefined;
    var reader = std.Io.Reader.fixed(data);
    var failure: diagnostics.Failure = undefined;
    validator.validate(allocator, &reader, &buffer, null, .{}, report, &failure) catch |err| {
        try std.testing.expectEqual(error.OutOfMemory, err);
        try std.testing.expectEqual(reporting.Validation.Completion.interrupted, report.completion);
        try std.testing.expectEqual(diagnostics.Code.@"resource.out_of_memory", failure.primary().?.code());
        try std.testing.expect(report.examined.bytes <= data.len);
        try std.testing.expect(report.examined.records_completed <= report.examined.records);
        return error.OutOfMemory;
    };
    try std.testing.expectEqual(reporting.Validation.Completion.complete, report.completion);
}

const Layout = struct { records: u64 = 0, symbols: u64 = 0, side_tables: u64 = 0 };

fn indexedLayout(allocator: std.mem.Allocator, data: []const u8) !Layout {
    const Sink = struct {
        fn emit(layout: *Layout, record: main.fasta.ScannedRecord) !void {
            layout.records += 1;
            layout.symbols += record.seq_len;
            layout.side_tables += @intFromBool(record.side_table.len != 0);
        }
    };
    var reader = std.Io.Reader.fixed(data);
    var read_buf: [4096]u8 = undefined;
    var layout = Layout{};
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    _ = try main.fasta.scanRecords(allocator, &reader, &read_buf, .{ .collect_side_tables = true, .failure = &failure }, &layout, Sink.emit);
    return layout;
}

fn expectFixPreservesRegion(allocator: std.mem.Allocator, stem: []const u8, broken: []const u8, region: []const u8, expected: []const u8) !void {
    try std.testing.expect((try indexedLayout(allocator, broken)).side_tables > 0);
    const fixed = try repairBytes(allocator, broken, 4);
    defer allocator.free(fixed);
    try std.testing.expectEqual(@as(u64, 0), (try indexedLayout(allocator, fixed)).side_tables);

    const broken_stem = try std.fmt.allocPrint(allocator, "{s}-broken", .{stem});
    const fixed_stem = try std.fmt.allocPrint(allocator, "{s}-fixed", .{stem});
    const broken_path = try writeFastaArtifact(allocator, broken_stem, broken);
    defer std.Io.Dir.cwd().deleteFile(io, broken_path) catch {};
    const fixed_path = try writeFastaArtifact(allocator, fixed_stem, fixed);
    defer std.Io.Dir.cwd().deleteFile(io, fixed_path) catch {};
    const broken_zfi = try std.fmt.allocPrint(allocator, "{s}.zfi", .{broken_path});
    defer std.Io.Dir.cwd().deleteFile(io, broken_zfi) catch {};
    const fixed_zfi = try std.fmt.allocPrint(allocator, "{s}.zfi", .{fixed_path});
    defer std.Io.Dir.cwd().deleteFile(io, fixed_zfi) catch {};
    try writeZfi(allocator, broken_path, broken);
    try writeZfi(allocator, fixed_path, fixed);
    const broken_output = try captureExtractRegion(allocator, broken_path, region);
    const fixed_output = try captureExtractRegion(allocator, fixed_path, region);
    try std.testing.expectEqualStrings(broken_output, fixed_output);
    try std.testing.expectEqualStrings(expected, fixed_output);
}

test "[unit] - [validate report]: counts every invalid byte" {
    const report = try reportBytes(std.testing.allocator, ">s\nACGT????\n", .{});
    defer std.testing.allocator.destroy(report);
    try expectFindings(report, &.{
        .{ .code = .@"sequence.invalid_symbol", .occurrences = 4, .records = 1, .offset = 7, .line = 2, .column = 5, .record = 1 },
    });
    try std.testing.expectEqual(@as(u64, 4), report.invalid_symbols['?']);
    try std.testing.expectEqual(diagnostics.Alphabet.protein, report.alphabet.alphabet);
    try std.testing.expectEqual(@as(u8, 1), report.status(false, false));
}

test "[unit] - [validate report]: counts structure and identifier codes in their units" {
    const data = "\xEF\xBB\xBFjunk\n>a desc\nACGT\n>a\x01x\r\n>a\nAC\n>\n>NC_1 a long description\nACGT";
    const rules: validator.Rules = .{ .max_header_bytes = 20, .schema = .refseq };
    const report = try reportBytes(std.testing.allocator, data, rules);
    defer std.testing.allocator.destroy(report);
    try expectFindings(report, &.{
        .{ .code = .@"fasta.content_before_header", .occurrences = 1, .records = 0, .offset = 3, .line = 1, .column = 4, .record = null },
        .{ .code = .@"fasta.header_control_byte", .occurrences = 1, .records = 1, .offset = 23, .line = 4, .column = 3, .record = 2 },
        .{ .code = .@"fasta.empty_record", .occurrences = 2, .records = 2, .offset = 21, .line = 4, .column = 1, .record = 2 },
        .{ .code = .@"fasta.empty_identifier", .occurrences = 1, .records = 1, .offset = 34, .line = 7, .column = 2, .record = 4 },
        .{ .code = .@"fasta.duplicate_identifier", .occurrences = 1, .records = 1, .offset = 28, .line = 5, .column = 2, .record = 3 },
        .{ .code = .@"fasta.long_header", .occurrences = 1, .records = 1, .offset = 35, .line = 8, .column = 1, .record = 5 },
        .{ .code = .@"header.convention_mismatch", .occurrences = 4, .records = 4, .offset = 8, .line = 2, .column = 1, .record = 1 },
        .{ .code = .@"format.leading_bom", .occurrences = 1, .records = 0, .offset = 0, .line = 1, .column = 1, .record = null },
        .{ .code = .@"format.missing_terminal_newline", .occurrences = 1, .records = 0, .offset = 64, .line = 9, .column = 5, .record = null },
        .{ .code = .@"format.mixed_line_endings", .occurrences = 1, .records = 0, .offset = 25, .line = 4, .column = 5, .record = null },
    });
    const control = report.finding(.@"fasta.header_control_byte").first.?.details.@"fasta.header_control_byte";
    try std.testing.expectEqual(@as(u8, 1), control.byte);
    try std.testing.expectEqual(diagnostics.Grammar.controls_except_tab, control.grammar);
    const long = report.finding(.@"fasta.long_header").first.?.details.@"fasta.long_header";
    try std.testing.expectEqual(@as(u64, 23), long.observed_bytes);
    try std.testing.expectEqual(@as(u64, 20), long.limit_bytes);
    try std.testing.expectEqual(@as(u64, 4), report.finding(.@"fasta.content_before_header").first.?.details.@"fasta.content_before_header".content_bytes.exact);
    try std.testing.expectEqual(reporting.Validation.Examined{ .bytes = 64, .lines = 9, .records = 5, .records_completed = 5, .symbols = 10 }, report.examined);
    try std.testing.expectEqual(@as(u64, 3), report.records_with_errors);
    try std.testing.expectEqual(@as(u64, 5), report.records_with_warnings);
    try std.testing.expectEqual(reporting.Validation.Completion.complete, report.completion);
}

test "[unit] - [validate report]: counts sequence and format codes in their units" {
    const data = ">s1\nACGTACGT\nAC GT\tAC\n\nAC?G\x00T\n>s2\nACGTACGT\nACGTACGTAC\n  \nA*\x7f\n";
    const report = try reportBytes(std.testing.allocator, data, .{});
    defer std.testing.allocator.destroy(report);
    try expectFindings(report, &.{
        .{ .code = .@"fasta.sequence_control_byte", .occurrences = 1, .records = 1, .offset = 27, .line = 5, .column = 5, .record = 1 },
        .{ .code = .@"sequence.invalid_symbol", .occurrences = 3, .records = 2, .offset = 25, .line = 5, .column = 3, .record = 1 },
        .{ .code = .@"format.sequence_whitespace", .occurrences = 2, .records = 2, .offset = 15, .line = 3, .column = 3, .record = 1 },
        .{ .code = .@"format.blank_sequence_line", .occurrences = 1, .records = 1, .offset = 22, .line = 4, .column = 1, .record = 1 },
        .{ .code = .@"format.inconsistent_wrapping", .occurrences = 2, .records = 2, .offset = 13, .line = 3, .column = 1, .record = 1 },
    });
    try std.testing.expectEqual(@as(u64, 2), report.finding(.@"format.sequence_whitespace").first.?.details.@"format.sequence_whitespace".whitespace_bytes);
    const wrapping = report.finding(.@"format.inconsistent_wrapping").first.?.details.@"format.inconsistent_wrapping";
    try std.testing.expectEqual(@as(u64, 8), wrapping.expected_width);
    try std.testing.expectEqual(@as(u64, 6), wrapping.actual_width);
    const invalid = report.finding(.@"sequence.invalid_symbol").first.?.details.@"sequence.invalid_symbol";
    try std.testing.expectEqual(@as(u8, '?'), invalid.byte);
    try std.testing.expectEqual(diagnostics.Alphabet.nucleotide, invalid.policy.alphabet);
    try std.testing.expectEqual(@as(u32, 40), invalid.policy.sample.?.symbols);
    for (report.invalid_symbols, 0..) |occurrences, byte| {
        try std.testing.expectEqual(@as(u64, if (byte == '*' or byte == '?' or byte == 0x7f) 1 else 0), occurrences);
    }
    try std.testing.expectEqual(reporting.Validation.Examined{ .bytes = 61, .lines = 10, .records = 2, .records_completed = 2, .symbols = 40 }, report.examined);
    try std.testing.expectEqual(@as(u64, 2), report.records_with_errors);
    try std.testing.expectEqual(@as(u64, 2), report.records_with_warnings);
}

test "[unit] - [validate report]: names comment lines and leaves their text out of the symbols" {
    const allocator = std.testing.allocator;
    const data = ";made by export\n>p\nMKWVLL\n;NOTE AAAAAAAAAAAA\nMKWV\n>q\n;\nEFIL\n";
    for ([_]validator.Rules{ .{}, .{ .alphabet = .protein }, .{ .alphabet = .any }, .{ .custom_alphabet = "EFIKLMVW" } }) |rules| {
        const report = try reportBytes(allocator, data, rules);
        defer allocator.destroy(report);
        try expectFindings(report, &.{
            .{ .code = .@"fasta.leading_comment", .occurrences = 1, .records = 0, .offset = 0, .line = 1, .column = 1, .record = null },
            .{ .code = .@"fasta.comment_line", .occurrences = 2, .records = 2, .offset = 26, .line = 4, .column = 1, .record = 1 },
        });
        try std.testing.expectEqual(@as(u64, 14), report.examined.symbols);
        try std.testing.expectEqual(@as(u64, 8), report.examined.lines);
        if (report.alphabet.sample) |sample| try std.testing.expectEqual(@as(u32, 14), sample.symbols);
        try std.testing.expectEqual(@as(u8, 1), report.status(false, false));
    }
    const symbol = try reportBytes(allocator, "\n;~ x\n>a\nACGT\n;CGT\n", .{ .custom_alphabet = "ACGT;" });
    defer allocator.destroy(symbol);
    try expectFindings(symbol, &.{
        .{ .code = .@"fasta.leading_comment", .occurrences = 1, .records = 0, .offset = 1, .line = 2, .column = 1, .record = null },
    });
    try std.testing.expectEqual(@as(u8, 2), symbol.status(false, false));
    try std.testing.expectEqual(@as(u64, 8), symbol.examined.symbols);
}

test "[edge] - [validate report]: repeated findings in one record count the record once" {
    const report = try reportBytes(std.testing.allocator, ">a\nA\x01C\x02\nA C\n AC\n>b\nACGT\nACGTAC\n", .{});
    defer std.testing.allocator.destroy(report);
    try expectFindings(report, &.{
        .{ .code = .@"fasta.sequence_control_byte", .occurrences = 2, .records = 1, .offset = 4, .line = 2, .column = 2, .record = 1 },
        .{ .code = .@"format.sequence_whitespace", .occurrences = 2, .records = 1, .offset = 9, .line = 3, .column = 2, .record = 1 },
        .{ .code = .@"format.inconsistent_wrapping", .occurrences = 1, .records = 1, .offset = 24, .line = 7, .column = 1, .record = 2 },
    });
    try std.testing.expectEqual(@as(u64, 1), report.records_with_errors);
    try std.testing.expectEqual(@as(u64, 2), report.records_with_warnings);
}

test "[edge] - [validate report]: empty and whitespace-only input report only missing records" {
    for ([_][]const u8{ "", "  \n\t\n", "\r\n" }) |data| {
        const report = try reportBytes(std.testing.allocator, data, .{});
        defer std.testing.allocator.destroy(report);
        try expectFindings(report, &.{
            .{ .code = .@"fasta.no_records", .occurrences = 1, .records = 0, .offset = null, .line = null, .column = null, .record = null },
        });
        try std.testing.expectEqual(@as(u64, data.len), report.examined.bytes);
        try std.testing.expectEqual(@as(u8, 1), report.status(false, false));
    }
}

test "[edge] - [validate report]: a duplicate points at its first definition" {
    const data = "\xEF\xBB\xBF>dup one\nAC\n>other\nAC\n>dup two\nAC\n>dup three\n";
    const report = try reportBytes(std.testing.allocator, data, .{});
    defer std.testing.allocator.destroy(report);
    const duplicate = report.finding(.@"fasta.duplicate_identifier");
    try std.testing.expectEqual(@as(u64, 2), duplicate.occurrences);
    try std.testing.expectEqual(@as(?diagnostics.Reference, null), duplicate.first.?.related);

    var temporary = std.testing.tmpDir(.{});
    defer temporary.cleanup();
    try temporary.dir.writeFile(io, .{ .sub_path = "dup.fa", .data = data });
    const file = try temporary.dir.openFile(io, "dup.fa", .{});
    defer file.close(io);
    var buffer: [8]u8 = undefined;
    var file_reader = file.reader(io, &.{});
    const from_file = try std.testing.allocator.create(validator.Report);
    defer std.testing.allocator.destroy(from_file);
    var failure: diagnostics.Failure = undefined;
    try validator.validate(std.testing.allocator, &file_reader.interface, &buffer, .{ .io = io, .file = file, .size = data.len }, .{}, from_file, &failure);
    const related = from_file.finding(.@"fasta.duplicate_identifier").first.?.related.?;
    try std.testing.expectEqual(@as(?u64, 4), related.location.offset);
    try std.testing.expectEqual(@as(?u64, 1), related.location.line);
    try std.testing.expectEqual(@as(?u64, 5), related.location.column);
    try std.testing.expectEqual(@as(?u64, 1), related.record);
}

test "[property] - [validate report]: a file with many names gets the report and the copy of a stream" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(std.testing.random_seed);
    const random = prng.random();
    var temporary = std.testing.tmpDir(.{});
    defer temporary.cleanup();
    for ([_]usize{ 0, 1, 3, 20_000 }) |repeats| {
        errdefer std.debug.print("seed={d} repeats={d}\n", .{ std.testing.random_seed, repeats });
        var data: std.ArrayList(u8) = .empty;
        defer data.deinit(allocator);
        const count = 66_000 + random.uintLessThan(usize, 3000);
        for (0..count) |i| {
            const is_repeat = i != 0 and random.uintLessThan(usize, count) < repeats;
            try data.print(allocator, ">name{d}{s}\n{s}\n", .{ if (is_repeat) random.uintLessThan(usize, i) else i, if (i % 3 == 0) " text" else "", ([_][]const u8{ "ACGT", "AC GT", "AC!T", "ACGT\nA\nACG", "" })[random.uintLessThan(usize, 5)] });
        }
        try temporary.dir.writeFile(io, .{ .sub_path = "many.fa", .data = data.items });
        const file = try temporary.dir.openFile(io, "many.fa", .{});
        defer file.close(io);
        const from_stream = try allocator.create(validator.Report);
        defer allocator.destroy(from_stream);
        const from_file = try allocator.create(validator.Report);
        defer allocator.destroy(from_file);
        const buffer = try allocator.alloc(u8, 5000 + random.uintLessThan(usize, 100_000));
        defer allocator.free(buffer);
        var copies: [2]std.Io.Writer.Allocating = .{ .init(allocator), .init(allocator) };
        defer for (&copies) |*copy| copy.deinit();
        var failure: diagnostics.Failure = undefined;
        var fixed = std.Io.Reader.fixed(data.items);
        try validator.repair(allocator, &fixed, buffer, null, .{}, 60, &copies[0].writer, from_stream, &failure);
        var reader = file.reader(io, &.{});
        try validator.repair(allocator, &reader.interface, buffer, .{ .io = io, .file = file, .size = data.items.len, .environ = .empty }, .{}, 60, &copies[1].writer, from_file, &failure);
        const first = &from_file.findings[
            for (&from_file.findings, 0..) |*found, i| {
                if (found.code == .@"fasta.duplicate_identifier") break i;
            } else unreachable
        ].first;
        if (first.*) |*found| {
            try std.testing.expect(found.related != null);
            found.related = null;
        }
        try expectSameFindings(from_stream, from_file);
        try std.testing.expectEqual(from_stream.copy, from_file.copy);
        try std.testing.expectEqualSlices(u8, copies[0].written(), copies[1].written());
    }
}

test "[edge] - [validate report]: compares identifiers up to 65,535 bytes and reports longer ones" {
    const allocator = std.testing.allocator;
    const at_limit = "N" ** 65_535;
    const over = "N" ** 70_000;
    const data = ">" ++ at_limit ++ "\nAC\n>b\nAC\n>" ++ at_limit ++ "\nAC\n>" ++ over ++ "\nAC\n>" ++ over ++ "x\nAC\n>" ++ at_limit ++ "N\nAC\n";
    const copied = try reportBytes(allocator, data, .{});
    defer allocator.destroy(copied);

    var temporary = std.testing.tmpDir(.{});
    defer temporary.cleanup();
    try temporary.dir.writeFile(io, .{ .sub_path = "long.fa", .data = data });
    const file = try temporary.dir.openFile(io, "long.fa", .{});
    defer file.close(io);
    var buffer: [4096]u8 = undefined;
    var file_reader = file.reader(io, &.{});
    const from_file = try allocator.create(validator.Report);
    defer allocator.destroy(from_file);
    var failure: diagnostics.Failure = undefined;
    try validator.validate(allocator, &file_reader.interface, &buffer, .{ .io = io, .file = file, .size = data.len }, .{}, from_file, &failure);

    for ([_]*const validator.Report{ copied, from_file }) |report| {
        const duplicate = report.finding(.@"fasta.duplicate_identifier");
        try std.testing.expectEqual(@as(u64, 1), duplicate.occurrences);
        try std.testing.expectEqual(@as(?u64, 3), duplicate.first.?.at.record);
        const long = report.finding(.@"fasta.identifier_too_long");
        try std.testing.expectEqual(@as(u64, 3), long.occurrences);
        try std.testing.expectEqual(@as(?u64, 4), long.first.?.at.record);
        const facts = long.first.?.details.@"fasta.identifier_too_long";
        try std.testing.expectEqual(@as(u64, 70_000), facts.observed_bytes);
        try std.testing.expectEqual(@as(u64, 65_535), facts.limit_bytes);
        try std.testing.expectEqual(@as(u64, 70_000), long.first.?.identifier.?.original_bytes);
        try std.testing.expectEqual(@as(u8, 1), report.status(false, false));
    }
}

test "[edge] - [validate report]: layout does not change symbol and alphabet counts" {
    const layouts = [_][]const u8{
        ">a\nACGTNACGTN\nACG*\n>b\nMKV?\n",
        ">a\r\nACGTN\r\nACGTN\r\nACG*\r\n>b\r\nMK\r\nV?\r\n",
        ">a\nAC GT\tNACGTNACG*\n>b\nM K V ?\n",
    };
    for (layouts) |data| {
        const report = try reportBytes(std.testing.allocator, data, .{});
        defer std.testing.allocator.destroy(report);
        try std.testing.expectEqual(@as(u64, 18), report.examined.symbols);
        try std.testing.expectEqual(@as(u64, 2), report.examined.records);
        try std.testing.expectEqual(diagnostics.Alphabet.protein, report.alphabet.alphabet);
        const invalid = report.finding(.@"sequence.invalid_symbol");
        try std.testing.expectEqual(@as(u64, 1), invalid.occurrences);
        try std.testing.expectEqual(@as(u64, 1), invalid.records);
        try std.testing.expectEqual(@as(u8, '?'), invalid.first.?.details.@"sequence.invalid_symbol".byte);
        try std.testing.expectEqual(@as(?u64, 2), invalid.first.?.at.record);
    }
}

test "[edge] - [validate report]: more than 10,000 findings keep exact counts and acceptance" {
    var data: std.ArrayList(u8) = .empty;
    defer data.deinit(std.testing.allocator);
    for (0..10_001) |index| try data.print(std.testing.allocator, ">r{d}\n", .{index});
    const report = try reportBytes(std.testing.allocator, data.items, .{});
    defer std.testing.allocator.destroy(report);
    try std.testing.expectEqual(@as(u64, 10_001), report.finding(.@"fasta.empty_record").occurrences);
    try std.testing.expectEqual(reporting.Validation.Completion.complete, report.completion);
    try std.testing.expectEqual(@as(u8, 2), report.status(false, false));
    try std.testing.expectEqual(@as(u8, 1), report.status(true, false));
}

test "[edge] - [validate report]: a name budget stops only the duplicate check" {
    const allocator = std.testing.allocator;
    var data: std.ArrayList(u8) = .empty;
    defer data.deinit(allocator);
    for (0..40_000) |index| try data.print(allocator, ">name{d:0>6}\nAC\n", .{index % 30_000});

    const whole = try reportBytes(allocator, data.items, .{});
    defer allocator.destroy(whole);
    try std.testing.expectEqual(@as(u64, 10_000), whole.finding(.@"fasta.duplicate_identifier").occurrences);
    try std.testing.expectEqual(reporting.Validation.Completion.complete, whole.completion);

    var temporary = std.testing.tmpDir(.{});
    defer temporary.cleanup();
    try temporary.dir.writeFile(io, .{ .sub_path = "names.fa", .data = data.items });
    const file = try temporary.dir.openFile(io, "names.fa", .{});
    defer file.close(io);
    for ([_]bool{ false, true }) |from_file| {
        errdefer std.debug.print("from file: {}\n", .{from_file});
        const report = try allocator.create(validator.Report);
        defer allocator.destroy(report);
        var buffer: [4096]u8 = undefined;
        var fixed = std.Io.Reader.fixed(data.items);
        var file_reader = file.reader(io, &.{});
        const source: *std.Io.Reader = if (from_file) &file_reader.interface else &fixed;
        const names: ?validator.NameSource = if (from_file) .{ .io = io, .file = file, .size = data.items.len } else null;
        var failure: diagnostics.Failure = undefined;
        const budget: u64 = if (from_file) 1024 * 1024 else 700 * 1024;
        try validator.validate(allocator, source, &buffer, names, .{ .max_name_bytes = budget }, report, &failure);
        try std.testing.expect(failure.complete);
        const stop = report.name_budget_stop.?;
        try std.testing.expectEqual(budget, stop.budget_bytes);
        try std.testing.expect(stop.stopped_at_record > 1 and stop.stopped_at_record <= 30_000);
        try std.testing.expectEqual(@as(u64, 0), report.finding(.@"fasta.duplicate_identifier").occurrences);
        try std.testing.expectEqual(reporting.Validation.Completion.incomplete, report.completion);
        try std.testing.expectEqual(@as(u64, data.items.len), report.examined.bytes);
        try std.testing.expectEqual(@as(u64, 40_000), report.examined.records_completed);
        const view = report.validation(.{}, false);
        try std.testing.expectEqual(reporting.Validation.CheckState.incomplete, view.check(.identifiers));
        try std.testing.expectEqual(reporting.Validation.CheckState.passed, view.check(.structure));
        try std.testing.expectEqual(reporting.Validation.Outcome.incomplete, view.outcome());
        try std.testing.expectEqual(@as(u8, 1), report.status(false, false));
    }
}

test "[unit] - [validate report]: an error found makes the outcome invalid even when the duplicate check stopped" {
    const allocator = std.testing.allocator;
    const report = try reportBytes(allocator, ">a\nAC?\n>b\n>b\n>c\nAC\n", .{ .max_name_bytes = 1 });
    defer allocator.destroy(report);
    try std.testing.expectEqual(reporting.Validation.Completion.incomplete, report.completion);
    const view = report.validation(.{ .max_name_bytes = 1 }, false);
    try std.testing.expectEqual(reporting.Validation.Outcome.invalid, view.outcome());
    try std.testing.expectEqual(@as(u8, 1), report.status(false, false));
}

test "[property] - [validate scan]: read splits give identical reports" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(std.testing.random_seed);
    var inputs: [5][]const u8 = undefined;
    inputs[0] = try allocator.dupe(u8, "\xEF\xBB\xBFjunk\n>a desc\nACGT\n>a\x01x\r\n>a\nAC\n>\n>NC_1 a long description\nACGT");
    inputs[1] = try allocator.dupe(u8, ">s1\nACGTACGT\nAC GT\tAC\n\nAC?G\x00T\r\n>s2\nACGTACGT\nACGTACGTAC\n  \nA*\x7f\r");
    inputs[2] = try allocator.dupe(u8, "\xEF\xBB");
    inputs[3] = try largeInput(allocator, prng.random(), false);
    inputs[4] = try largeInput(allocator, prng.random(), true);
    defer for (inputs) |input| allocator.free(input);
    for (inputs) |data| {
        const whole = try reportBytes(allocator, data, .{});
        defer allocator.destroy(whole);
        const expected = try renderJson(allocator, whole, .{});
        defer allocator.free(expected);
        for ([_]usize{ 1, 2, 3, 31, 64, 4096 }) |size| {
            errdefer std.debug.print("buffer {d}, input {d} bytes\n", .{ size, data.len });
            const split = try reportWith(allocator, data, size, .{});
            defer allocator.destroy(split);
            const actual = try renderJson(allocator, split, .{});
            defer allocator.free(actual);
            try std.testing.expectEqualStrings(expected, actual);
        }
    }
}

test "[property] - [validate scan]: vector checks agree with the per-byte path" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(std.testing.random_seed);
    for (0..6) |round| {
        const protein = round % 2 == 1;
        const data = try largeInput(allocator, prng.random(), protein);
        defer allocator.free(data);
        const vector = try reportBytes(allocator, data, .{});
        defer allocator.destroy(vector);
        try std.testing.expectEqual(if (protein) diagnostics.Alphabet.protein else diagnostics.Alphabet.nucleotide, vector.alphabet.alphabet);
        const per_byte = try reportBytes(allocator, data, .{ .custom_alphabet = if (protein) main.fasta.PROTEIN_SYMBOLS else main.fasta.NUCLEOTIDE_SYMBOLS });
        defer allocator.destroy(per_byte);
        try expectSameFindings(vector, per_byte);
    }
}

test "[failure] - [validate report]: a read failure keeps what was examined" {
    const data = ">a\nACGT\n>b\nACGT\n>c\nACGT\n";
    var source = FailingSource.init(data, 13);
    const report = try std.testing.allocator.create(validator.Report);
    defer std.testing.allocator.destroy(report);
    var buffer: [4]u8 = undefined;
    var failure: diagnostics.Failure = undefined;
    try std.testing.expectError(error.Io, validator.validate(std.testing.allocator, &source.reader, &buffer, null, .{}, report, &failure));
    try std.testing.expectEqual(diagnostics.Code.@"io.read_failed", failure.primary().?.code());
    try std.testing.expectEqual(@as(?u64, 12), failure.primary().?.at.location.offset);
    try std.testing.expectEqual(reporting.Validation.Completion.interrupted, report.completion);
    try std.testing.expectEqual(@as(u64, 12), report.examined.bytes);
    try std.testing.expectEqual(@as(u64, 3), report.examined.lines);
    try std.testing.expectEqual(@as(u64, 2), report.examined.records);
    try std.testing.expectEqual(@as(u64, 1), report.examined.records_completed);
    try std.testing.expectEqual(@as(u64, 0), report.finding(.@"fasta.no_records").occurrences);
    try std.testing.expectEqual(@as(u8, 1), report.status(false, false));
}

test "[failure] - [validate report]: running out of memory in the name set names the record" {
    const data = ">a\nA\n>b\nA\n>c\nA\n";
    const report = try std.testing.allocator.create(validator.Report);
    defer std.testing.allocator.destroy(report);
    var buffer: [256]u8 = undefined;
    var located: usize = 0;
    var fail_index: usize = 0;
    while (true) : (fail_index += 1) {
        var failing = std.testing.FailingAllocator.init(std.testing.allocator, .{ .fail_index = fail_index });
        var source = std.Io.Reader.fixed(data);
        var failure: diagnostics.Failure = undefined;
        validator.validate(failing.allocator(), &source, &buffer, null, .{}, report, &failure) catch {
            const primary = failure.primary().?;
            const role = primary.details.@"resource.out_of_memory".allocation_role;
            if (role != .dedup_table and role != .names) continue;
            try std.testing.expectEqual(@as(?u64, 1), primary.at.record);
            try std.testing.expectEqual(@as(?u64, 1), primary.at.location.offset);
            located += 1;
            continue;
        };
        break;
    }
    try std.testing.expect(located >= 2);
}

test "[failure] - [validate repair]: a read failure mid-scan fails the repair with the read code" {
    const data = ">a\nACGT\n>b\nACGT\n>c\nACGT\n";
    var source = FailingSource.init(data, 13);
    const report = try std.testing.allocator.create(validator.Report);
    defer std.testing.allocator.destroy(report);
    var buffer: [4]u8 = undefined;
    var output: std.Io.Writer.Allocating = .init(std.testing.allocator);
    defer output.deinit();
    var failure: diagnostics.Failure = undefined;
    try std.testing.expectError(error.Io, validator.repair(std.testing.allocator, &source.reader, &buffer, null, .{}, 60, &output.writer, report, &failure));
    try std.testing.expectEqual(diagnostics.Code.@"io.read_failed", failure.primary().?.code());
    try std.testing.expectEqual(@as(?u64, 12), failure.primary().?.at.location.offset);
    try std.testing.expectEqual(reporting.Validation.Completion.interrupted, report.completion);
    try std.testing.expect(std.mem.startsWith(u8, ">a\nACGT\n>b\nACGT\n", output.written()));
}

test "[cli] - [validate report]: the validation header escapes the source label" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const path = try support.uniqueArtifactPath(allocator, "label\x1b[31m\"q", "fa");
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = path, .data = ">a\nACGT\n" });
    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    const result = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ ZFASTA_BIN, "validate", path } });
    try std.testing.expectEqual(std.process.Child.Term{ .exited = 0 }, result.term);
    try std.testing.expect(std.mem.findScalar(u8, result.stdout, 0x1b) == null);
    try std.testing.expect(std.mem.find(u8, result.stdout, "label\\x1b[31m\\\"q") != null);
}

test "[failure] - [validate report]: running out of memory interrupts the report" {
    var data: std.ArrayList(u8) = .empty;
    defer data.deinit(std.testing.allocator);
    for (0..64) |index| try data.print(std.testing.allocator, ">r{d:0>2} {s}\nACGT\n", .{ index % 40, "description" });
    try std.testing.checkAllAllocationFailures(std.testing.allocator, checkReportAllocations, .{data.items});
}

test "[fuzz] - [validate scan]: completes on any bytes and repairs idempotently" {
    try std.testing.fuzz({}, fuzzValidator, .{ .corpus = &.{
        support.fuzzSeed(">a b\nACGTAC\nACG>AC\nACGTAC\n", &.{ @intFromEnum(validator.Alphabet.any), 3, 64 }),
        support.fuzzSeed(">a b\nACGTAC\nACG;AC\nACGTAC\n", &.{ @intFromEnum(validator.Alphabet.any), 3, 64 }),
        support.fuzzSeed("\xEF\xBB\xBF\r\n>a b\r\nAC GT\r\n\r\nACG\r\n>a\r\n>c\r\nMKV*-", &.{ @intFromEnum(validator.Alphabet.auto), 3, 5 }),
        support.fuzzSeed(";note\n>a\nACGT\n;note\n", &.{ @intFromEnum(validator.Alphabet.dna), 60, 1 }),
        support.fuzzSeed("\n;~ note >b \r\n;\n>a\nACGT\n", &.{ @intFromEnum(validator.Alphabet.dna), 3, 2 }),
        support.fuzzSeed("\x1f\x8b\x08", &.{ @intFromEnum(validator.Alphabet.auto), 60, 1 }),
    } });
}

test "[property] - [validate headers]: a control byte is found at every place of a header, and a tab is none" {
    const allocator = std.testing.allocator;
    var data: [80]u8 = undefined;
    for (1..72) |len| {
        for (0..len) |place| {
            for ([_]u8{ 0x00, 0x1f, '\t', 0xff }) |byte| {
                errdefer std.debug.print("header of {d} bytes, 0x{x} at {d}\n", .{ len, byte, place });
                @memset(data[1..][0..len], 'h');
                data[0] = '>';
                data[1 + place] = byte;
                @memcpy(data[1 + len ..][0..3], "\nA\n");
                for ([_]usize{ data.len, 1 + place }) |buffer_len| {
                    const report = try reportWith(allocator, data[0 .. len + 4], buffer_len, .{});
                    defer allocator.destroy(report);
                    const found = report.finding(.@"fasta.header_control_byte");
                    const is_control = byte < ' ' and byte != '\t';
                    try std.testing.expectEqual(@as(u64, @intFromBool(is_control)), found.occurrences);
                    if (is_control) try std.testing.expectEqual(@as(?u64, 1 + place), found.first.?.at.location.offset);
                }
            }
        }
    }
}

test "[property] - [validate alphabet]: accepts every symbol of the chosen alphabet" {
    const nucleotide = try std.fmt.allocPrint(std.testing.allocator, ">n\n{s}\n", .{main.fasta.NUCLEOTIDE_SYMBOLS});
    defer std.testing.allocator.free(nucleotide);
    const protein = try std.fmt.allocPrint(std.testing.allocator, ">p\n{s}\n", .{main.fasta.PROTEIN_SYMBOLS});
    defer std.testing.allocator.free(protein);
    for ([_][]const u8{ nucleotide, protein }) |data| {
        const report = try reportBytes(std.testing.allocator, data, .{});
        defer std.testing.allocator.destroy(report);
        try std.testing.expectEqual(@as(u64, 0), report.finding(.@"sequence.invalid_symbol").occurrences);
    }
}

test "[unit] - [validate alphabet]: a custom alphabet is exact and case-sensitive" {
    const report = try reportBytes(std.testing.allocator, ">s\nACGTacgt-\n", .{ .custom_alphabet = "ACGT-" });
    defer std.testing.allocator.destroy(report);
    try std.testing.expectEqual(@as(u64, 4), report.finding(.@"sequence.invalid_symbol").occurrences);
    try std.testing.expectEqual(diagnostics.Alphabet.custom, report.alphabet.alphabet);
    try std.testing.expectEqual(@as(?diagnostics.Sample, null), report.alphabet.sample);
}

test "[unit] - [validate alphabet]: explicit alphabets check every symbol" {
    const data = ">a\nACGTU\n>b\nacgun\n>c\nMKV*-\n";
    const Case = struct { alphabet: validator.Alphabet, occurrences: u64, records: u64, offset: ?u64, column: ?u64 };
    const cases = [_]Case{
        .{ .alphabet = .dna, .occurrences = 4, .records = 3, .offset = 7, .column = 5 },
        .{ .alphabet = .rna, .occurrences = 3, .records = 2, .offset = 6, .column = 4 },
        .{ .alphabet = .protein, .occurrences = 0, .records = 0, .offset = null, .column = null },
        .{ .alphabet = .any, .occurrences = 0, .records = 0, .offset = null, .column = null },
    };
    for (cases) |case| {
        errdefer std.debug.print("alphabet {s}\n", .{@tagName(case.alphabet)});
        const report = try reportBytes(std.testing.allocator, data, .{ .alphabet = case.alphabet });
        defer std.testing.allocator.destroy(report);
        const invalid = report.finding(.@"sequence.invalid_symbol");
        try std.testing.expectEqual(case.occurrences, invalid.occurrences);
        try std.testing.expectEqual(case.records, invalid.records);
        try std.testing.expectEqual(case.offset, if (invalid.first) |first| first.at.location.offset else null);
        try std.testing.expectEqual(case.column, if (invalid.first) |first| first.at.location.column else null);
        try std.testing.expectEqual(diagnostics.AlphabetSelection.explicit, report.alphabet.selection);
        try std.testing.expectEqual(@as(?diagnostics.Sample, null), report.alphabet.sample);
    }
    const dna = try reportBytes(std.testing.allocator, data, .{ .alphabet = .dna });
    defer std.testing.allocator.destroy(dna);
    for ([_]u8{ 'U', 'u', '*', '-' }) |byte| try std.testing.expectEqual(@as(u64, 1), dna.invalid_symbols[byte]);
    const any = try reportBytes(std.testing.allocator, ">a\nA?\x01 C\n", .{ .alphabet = .any });
    defer std.testing.allocator.destroy(any);
    try std.testing.expectEqual(@as(u64, 1), any.finding(.@"fasta.sequence_control_byte").occurrences);
    try std.testing.expectEqual(@as(u64, 1), any.finding(.@"format.sequence_whitespace").occurrences);
    try std.testing.expectEqual(@as(u64, 3), any.examined.symbols);
}

test "[property] - [validate alphabet]: an explicit alphabet does not depend on record order" {
    const allocator = std.testing.allocator;
    const first = try reportBytes(allocator, ">p\nMKVLAQ\n>n\nACGTACGT\n", .{ .alphabet = .dna });
    defer allocator.destroy(first);
    const second = try reportBytes(allocator, ">n\nACGTACGT\n>p\nMKVLAQ\n", .{ .alphabet = .dna });
    defer allocator.destroy(second);
    try std.testing.expectEqual(first.finding(.@"sequence.invalid_symbol").occurrences, second.finding(.@"sequence.invalid_symbol").occurrences);
    try std.testing.expectEqual(@as(u64, 2), first.finding(.@"sequence.invalid_symbol").occurrences);
    try std.testing.expectEqualSlices(u64, &first.invalid_symbols, &second.invalid_symbols);
}

test "[property] - [validate scan]: explicit vector checks agree with the per-byte path" {
    const allocator = std.testing.allocator;
    var everything: [223]u8 = undefined;
    for (&everything, 0x21..) |*byte, value| byte.* = @intCast(if (value == ';') 'A' else value);
    var prng = std.Random.DefaultPrng.init(std.testing.random_seed);
    const Case = struct { protein: bool, alphabet: validator.Alphabet, symbols: []const u8 };
    const cases = [_]Case{
        .{ .protein = false, .alphabet = .dna, .symbols = main.fasta.DNA_SYMBOLS },
        .{ .protein = false, .alphabet = .rna, .symbols = main.fasta.RNA_SYMBOLS },
        .{ .protein = true, .alphabet = .protein, .symbols = main.fasta.PROTEIN_SYMBOLS },
        .{ .protein = false, .alphabet = .any, .symbols = &everything },
    };
    for (cases) |case| {
        errdefer std.debug.print("alphabet {s}\n", .{@tagName(case.alphabet)});
        const data = try largeInput(allocator, prng.random(), case.protein);
        defer allocator.free(data);
        const vector = try reportBytes(allocator, data, .{ .alphabet = case.alphabet });
        defer allocator.destroy(vector);
        const per_byte = try reportBytes(allocator, data, .{ .custom_alphabet = case.symbols });
        defer allocator.destroy(per_byte);
        try expectSameFindings(vector, per_byte);
    }
}

test "[unit] - [validate schemas]: checks UniProt and RefSeq identifiers" {
    const data = ">sp|P12345|NAME_HUMAN desc\nM\n>tr|Q1|X\nM\n>db|A|B\nM\n>sp|P1\nM\n>NC_000001.11 chr1\nA\n>chr2\nA\n";
    const uniprot = try reportBytes(std.testing.allocator, data, .{ .schema = .uniprot });
    defer std.testing.allocator.destroy(uniprot);
    try std.testing.expectEqual(@as(u64, 4), uniprot.finding(.@"header.convention_mismatch").occurrences);
    try std.testing.expectEqual(@as(?u64, 3), uniprot.finding(.@"header.convention_mismatch").first.?.at.record);
    const refseq = try reportBytes(std.testing.allocator, data, .{ .schema = .refseq });
    defer std.testing.allocator.destroy(refseq);
    try std.testing.expectEqual(@as(u64, 5), refseq.finding(.@"header.convention_mismatch").occurrences);

    const prefixes = [_][]const u8{ "AC_", "NC_", "NG_", "NT_", "NW_", "NZ_", "NM_", "XM_", "NR_", "XR_", "AP_", "NP_", "WP_", "XP_", "YP_", "ZP_", "np_" };
    for (prefixes, 0..) |prefix, i| {
        const record = try std.fmt.allocPrint(std.testing.allocator, ">{s}000001.1 x\nACGT\n", .{prefix});
        defer std.testing.allocator.free(record);
        const one = try reportBytes(std.testing.allocator, record, .{ .schema = .refseq });
        defer std.testing.allocator.destroy(one);
        try std.testing.expectEqual(@as(u64, if (i < 15) 0 else 1), one.finding(.@"header.convention_mismatch").occurrences);
    }
}

test "[edge] - [validate scan]: warns only above the header byte limit" {
    const report = try reportBytes(std.testing.allocator, ">abcd\nA\n>abcde\nA\n>ab\r\nA\r\n", .{ .max_header_bytes = 4 });
    defer std.testing.allocator.destroy(report);
    const long = report.finding(.@"fasta.long_header");
    try std.testing.expectEqual(@as(u64, 1), long.occurrences);
    try std.testing.expectEqual(@as(?u64, 2), long.first.?.at.record);
}

test "[unit] - [validate json]: identifiers keep their bytes" {
    const allocator = std.testing.allocator;
    var long_name: [300]u8 = undefined;
    @memset(&long_name, 'n');
    const data = ">bad\xff\n>bad\xc3\xbf\nAC\n>bad\xc3\xbf\n>c\\q\"\x01\nAC\n";
    const report = try reportBytes(allocator, data, .{ .max_header_bytes = 4 });
    defer allocator.destroy(report);
    const json = try renderJson(allocator, report, .{ .max_header_bytes = 4 });
    defer allocator.free(json);
    var parsed = try std.json.parseFromSlice(std.json.Value, allocator, json, .{});
    defer parsed.deinit();
    const codes = parsed.value.object.get("validation").?.object.get("codes").?.array.items;
    const Want = struct { code: []const u8, encoding: []const u8, bytes: []const u8, original: []const u8 };
    const wants = [_]Want{
        .{ .code = "fasta.header_control_byte", .encoding = "utf8", .bytes = "c\\q\"\x01", .original = "5" },
        .{ .code = "fasta.empty_record", .encoding = "base64", .bytes = "bad\xff", .original = "4" },
        .{ .code = "fasta.duplicate_identifier", .encoding = "utf8", .bytes = "bad\xc3\xbf", .original = "5" },
    };
    var buffer: [diagnostics.PREVIEW_BYTES]u8 = undefined;
    for (wants) |want| {
        const code = for (codes) |code| {
            if (std.mem.eql(u8, code.object.get("code").?.string, want.code)) break code;
        } else return error.TestUnexpectedResult;
        const identifier = code.object.get("first").?.object.get("identifier").?.object;
        try std.testing.expectEqualStrings(want.encoding, identifier.get("encoding").?.string);
        const value = identifier.get("value").?.string;
        const bytes = if (std.mem.eql(u8, want.encoding, "base64")) blk: {
            const len = try std.base64.standard.Decoder.calcSizeForSlice(value);
            try std.base64.standard.Decoder.decode(buffer[0..len], value);
            break :blk buffer[0..len];
        } else value;
        try std.testing.expectEqualSlices(u8, want.bytes, bytes);
        try std.testing.expectEqualStrings(want.original, identifier.get("original_bytes").?.string);
        try std.testing.expect(!identifier.get("truncated").?.bool);
        if (std.mem.eql(u8, want.code, "fasta.duplicate_identifier")) {
            const data_identifier = code.object.get("first").?.object.get("data").?.object.get("identifier").?.object;
            try std.testing.expectEqualStrings(value, data_identifier.get("value").?.string);
            try std.testing.expectEqualStrings(want.original, data_identifier.get("original_bytes").?.string);
        }
    }

    const long_input = ">" ++ long_name ++ "\n";
    const long_report = try reportBytes(allocator, long_input, .{});
    defer allocator.destroy(long_report);
    const long_json = try renderJson(allocator, long_report, .{});
    defer allocator.free(long_json);
    var long_parsed = try std.json.parseFromSlice(std.json.Value, allocator, long_json, .{});
    defer long_parsed.deinit();
    const preview = long_parsed.value.object.get("validation").?.object.get("codes").?.array.items[0].object.get("first").?.object.get("identifier").?.object;
    try std.testing.expect(preview.get("truncated").?.bool);
    try std.testing.expectEqualStrings("300", preview.get("original_bytes").?.string);
    try std.testing.expectEqualStrings(long_name[0..diagnostics.PREVIEW_BYTES], preview.get("value").?.string);
}

test "[unit] - [validate json]: states the outcome, checks, and totals" {
    const allocator = std.testing.allocator;
    const report = try reportBytes(allocator, ">a\nAC?\n>a\n", .{});
    defer allocator.destroy(report);
    const json = try renderJson(allocator, report, .{});
    defer allocator.free(json);
    var parsed = try std.json.parseFromSlice(std.json.Value, allocator, json, .{});
    defer parsed.deinit();
    const validation = parsed.value.object.get("validation").?.object;
    try std.testing.expectEqualStrings("invalid", validation.get("outcome").?.string);
    const checks = validation.get("checks").?.object;
    try std.testing.expectEqualStrings("warnings", checks.get("structure").?.string);
    try std.testing.expectEqualStrings("failed", checks.get("identifiers").?.string);
    try std.testing.expectEqualStrings("failed", checks.get("alphabet").?.string);
    try std.testing.expectEqualStrings("passed", checks.get("format").?.string);
    const findings = validation.get("findings").?.object;
    try std.testing.expectEqualStrings("2", findings.get("errors").?.string);
    try std.testing.expectEqualStrings("1", findings.get("warnings").?.string);
    try std.testing.expectEqualStrings("2", findings.get("error_codes").?.string);
    const categories = validation.get("categories").?.object;
    try std.testing.expectEqualStrings("1", categories.get("identifiers").?.object.get("errors").?.string);
    try std.testing.expectEqualStrings("1", categories.get("structure").?.object.get("warnings").?.string);
    try std.testing.expectEqualStrings("2", validation.get("examined").?.object.get("records_completed").?.string);
}

test "[unit] - [validate fix]: rewrites layout and keeps headers and symbols" {
    const allocator = std.testing.allocator;
    const fixed = try repairBytes(allocator, "\xEF\xBB\xBF>a desc\r\nAC GT\r\nACG\n\nTTTTTT\t\n>b\n>c\nAC?", 4);
    defer allocator.free(fixed);
    try std.testing.expectEqualStrings(">a desc\nACGT\nACGT\nTTTT\nT\n>b\n>c\nAC?\n", fixed);
    const clean = try repairBytes(allocator, ">x\nACGTACGT\nACG\n", 8);
    defer allocator.free(clean);
    try std.testing.expectEqualStrings(">x\nACGTACGT\nACG\n", clean);
    const commented = try repairBytes(allocator, "\xEF\xBB\xBF;~ made  by: >b \r\n\r\n;\n>x\nACGTAC\n", 4);
    defer allocator.free(commented);
    try std.testing.expectEqualStrings(";~ made  by: >b \n;\n>x\nACGT\nAC\n", commented);
}

test "[failure] - [validate fix]: refuses what it cannot keep" {
    for ([_][]const u8{ "junk\n>a\nAC\n", ";note\n", ">a\n;note\nAC\n", ";note\n>a\n;note\nAC\n", ">a\x01\nAC\n", ">a\nA\x00C\n", "", "  \n" }) |data| {
        try std.testing.expectError(error.RepairRefused, repairBytes(std.testing.allocator, data, 60));
    }
}

test "[property] - [validate fix]: repairs once and keeps duplicates and invalid symbols" {
    const inputs = [_][]const u8{
        ">dup\nAC??\n>dup\nAAAA  \nCCCC\nGGGGTT\n",
        ">mixed\r\nAAAACCCCGGGG\nTTTTAA\r\nAACCCCGGGGTT\nTT",
        "\xEF\xBB\xBF>e\n>f\n\nACGT\n",
    };
    for (inputs) |data| try checkValidatorProperties(data, .{}, 7, 3);
}

test "[property] - [validate fix]: the report names every change of the copy, and none when the bytes are the same" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(std.testing.random_seed);
    const random = prng.random();
    for (0..12) |round| {
        errdefer std.debug.print("seed={d} round={d}\n", .{ std.testing.random_seed, round });
        const messy = try largeInput(allocator, random, round % 2 == 1);
        defer allocator.free(messy);
        for (messy, 0..) |*byte, i| {
            const lone_cr = byte.* == '\r' and (i + 1 == messy.len or messy[i + 1] != '\n');
            const marks_nothing = byte.* == ';' or (byte.* == '>' and i != 0 and messy[i - 1] != '\n');
            if (lone_cr or marks_nothing or (byte.* < ' ' and std.mem.findScalar(u8, "\r\n\t", byte.*) == null)) byte.* = 'A';
        }
        const lead = ([_][]const u8{ "", "\xEF\xBB\xBF", "\n \t\r\n", "\xEF\xBB\xBF\r\n", ";~ a: >b \r\n\n;\n" })[random.uintLessThan(usize, 5)];
        const data = try std.mem.concat(allocator, u8, &.{ lead, messy });
        defer allocator.free(data);
        const width = ([_]u64{ 1, 7, 60, 61, 80, 1000 })[random.uintLessThan(usize, 6)];
        const fixed = try repairCopy(allocator, data, .{}, width);
        defer allocator.free(fixed.bytes);
        try std.testing.expectEqual(try differencesOf(allocator, data, fixed.bytes, width), fixed.changes);
        const twice = try repairCopy(allocator, fixed.bytes, .{}, width);
        defer allocator.free(twice.bytes);
        try std.testing.expectEqualStrings(fixed.bytes, twice.bytes);
        try std.testing.expectEqual(reporting.Validation.Copy{ .wrap_width = width }, twice.changes);
    }
}

test "[integration] - [validate fix]: preserves indexed retrieval across layout rewrites" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const cases = [_]struct { stem: []const u8, broken: []const u8, region: []const u8, expected: []const u8 }{
        .{ .stem = "validate-fix-crafted", .broken = ">messy_seq widths and trailing ws\nAAAA    \nCCCC\nGGGGTT\n", .region = "messy_seq:1-14", .expected = ">messy_seq:1-14\nAAAACCCCGGGGTT\n" },
        .{ .stem = "validate-fix-mixed", .broken = ">mixed_widths internal line widths vary\nAAAACCCCGGGG\nTTTTAA\nAACCCCGGGGTT\nTT\n", .region = "mixed_widths:3-24", .expected = ">mixed_widths:3-24\nAACCCCGGGGTTTTAAAACCCC\n" },
        .{ .stem = "validate-fix-trailing", .broken = ">trailing_whitespace spaces and tabs after sequence bytes\nAAAACCCC    \nGGGGTTTT\t\nCCCCAAAA\n", .region = "trailing_whitespace:1-16", .expected = ">trailing_whitespace:1-16\nAAAACCCCGGGGTTTT\n" },
    };
    for (cases) |case| try expectFixPreservesRegion(allocator, case.stem, case.broken, case.region, case.expected);
}

test "[integration] - [validate]: agrees with index on records and symbols" {
    const allocator = std.testing.allocator;
    const data = try readTestFile(allocator, "tests/data/validator_indexer_agreement.fasta");
    defer allocator.free(data);
    const report = try reportBytes(allocator, data, .{});
    defer allocator.destroy(report);
    try std.testing.expectEqual(@as(u64, 6), report.examined.records);
    try std.testing.expectEqual(@as(u64, 1), report.finding(.@"fasta.empty_record").occurrences);
    for ([_]diagnostics.Code{ .@"format.inconsistent_wrapping", .@"format.sequence_whitespace", .@"format.mixed_line_endings", .@"format.missing_terminal_newline", .@"fasta.long_header" }) |code| {
        const found = for (report.findings) |finding| {
            if (finding.code == code) break finding.occurrences;
        } else 0;
        try std.testing.expect(found >= 1);
    }
    const layout = try indexedLayout(allocator, data);
    try std.testing.expectEqual(@as(u64, 5), layout.records);
    try std.testing.expectEqual(layout.symbols, report.examined.symbols);
}

test "[cli] - [validate]: rejects unknown options regardless of position" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const fasta = "tests/data/simple.fasta";
    const stderr = "error [usage.unknown_option] validate: Unknown option. option=\"--not-a-flag\"\nhint: Correct the command arguments; use --help for accepted options.\n";
    try expectCliResult(allocator, &.{ ZFASTA_BIN, "validate", "--not-a-flag", fasta }, 1, "", stderr);
    try expectCliResult(allocator, &.{ ZFASTA_BIN, "validate", fasta, "--not-a-flag" }, 1, "", stderr);
    try expectCliResult(allocator, &.{ ZFASTA_BIN, "validate", "--summary", fasta }, 1, "", "error [usage.unknown_option] validate: Unknown option. option=\"--summary\"\nhint: Correct the command arguments; use --help for accepted options.\n");
}

test "[cli] - [validate]: rejects invalid arguments with exact diagnostics" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const hint = "\nhint: Correct the command arguments; use --help for accepted options.\n";
    const cases = [_]struct { argv: []const []const u8, stderr: []const u8 }{
        .{ .argv = &.{ ZFASTA_BIN, "validate", "-o", "zig-cache/test-artifacts/unused.fasta", "tests/data/simple.fasta" }, .stderr = "error [usage.option_requires] validate: An option prerequisite is missing. option=output required=fix" ++ hint },
        .{ .argv = &.{ ZFASTA_BIN, "validate", "--width", "70", "tests/data/simple.fasta" }, .stderr = "error [usage.option_requires] validate: An option prerequisite is missing. option=width required=fix" ++ hint },
        .{ .argv = &.{ ZFASTA_BIN, "validate", "--fix", "--width", "0", "tests/data/simple.fasta" }, .stderr = "error [usage.invalid_option_value] validate: Invalid option value. option=width expected=positive_usize value=\"0\"" ++ hint },
        .{ .argv = &.{ ZFASTA_BIN, "validate", "--fix", "--width", "1_0", "tests/data/simple.fasta" }, .stderr = "error [usage.invalid_option_value] validate: Invalid option value. option=width expected=positive_usize value=\"1_0\"" ++ hint },
        .{ .argv = &.{ ZFASTA_BIN, "validate", "--fix", "--width", "+4", "tests/data/simple.fasta" }, .stderr = "error [usage.invalid_option_value] validate: Invalid option value. option=width expected=positive_usize value=\"+4\"" ++ hint },
        .{ .argv = &.{ ZFASTA_BIN, "validate", "--width" }, .stderr = "error [usage.missing_option_value] validate: A required option value is missing. option=width expected=positive_usize" ++ hint },
        .{ .argv = &.{ ZFASTA_BIN, "validate" }, .stderr = "error [usage.missing_argument] validate: A required argument is missing. argument=fasta_path" ++ hint },
        .{ .argv = &.{ ZFASTA_BIN, "validate", "tests/data/definitely-missing-cli-failure.fasta" }, .stderr = "error [io.file_not_found] validate: \"tests/data/definitely-missing-cli-failure.fasta\": Required file was not found. cause=\"FileNotFound\"\nhint: Check the name and the folder.\n" },
        .{ .argv = &.{ ZFASTA_BIN, "validate", "tests/data/simple.fasta/child" }, .stderr = "error [io.open_failed] validate: \"tests/data/simple.fasta/child\": Could not open the required input. cause=\"NotDir\"\nhint: Look at the file and the cause named above.\n" },
        .{ .argv = &.{ ZFASTA_BIN, "validate", "tests/data/simple.fasta", "tests/data/single.fasta" }, .stderr = "error [usage.extra_argument] validate: Too many arguments. argument=fasta_path allowed_count=1" ++ hint },
        .{ .argv = &.{ ZFASTA_BIN, "validate", "-o" }, .stderr = "error [usage.missing_option_value] validate: A required option value is missing. option=output expected=path" ++ hint },
        .{ .argv = &.{ ZFASTA_BIN, "validate", "--fix", "-o", "-", "tests/data/simple.fasta" }, .stderr = "error [usage.invalid_option_value] validate: Invalid option value. option=output expected=path value=\"-\"" ++ hint },
        .{ .argv = &.{ ZFASTA_BIN, "validate", "--schema" }, .stderr = "error [usage.missing_option_value] validate: A required option value is missing. option=schema expected=schema" ++ hint },
        .{ .argv = &.{ ZFASTA_BIN, "validate", "--schema", "ena", "tests/data/simple.fasta" }, .stderr = "error [usage.invalid_option_value] validate: Invalid option value. option=schema expected=schema value=\"ena\"\nhint: Use uniprot or refseq.\n" },
        .{ .argv = &.{ ZFASTA_BIN, "validate", "--custom-alphabet" }, .stderr = "error [usage.missing_option_value] validate: A required option value is missing. option=custom_alphabet expected=alphabet" ++ hint },
        .{ .argv = &.{ ZFASTA_BIN, "validate", "--max-header-len" }, .stderr = "error [usage.missing_option_value] validate: A required option value is missing. option=max_header_len expected=positive_usize" ++ hint },
        .{ .argv = &.{ ZFASTA_BIN, "validate", "--max-header-len", "0", "tests/data/simple.fasta" }, .stderr = "error [usage.invalid_option_value] validate: Invalid option value. option=max_header_len expected=positive_usize value=\"0\"" ++ hint },
        .{ .argv = &.{ ZFASTA_BIN, "validate", "--fix", "tests/data/simple.fasta" }, .stderr = "error [usage.option_requires] validate: \"tests/data/simple.fasta\": An option prerequisite is missing. option=fix required=output\nhint: Name the copy, as in --fix -o clean.fa.\n" },
        .{ .argv = &.{ ZFASTA_BIN, "validate", "--max-name-memory", "0", "tests/data/simple.fasta" }, .stderr = "error [usage.invalid_option_value] validate: Invalid option value. option=max_name_memory expected=positive_usize value=\"0\"" ++ hint },
        .{ .argv = &.{ ZFASTA_BIN, "validate", "--type", "dnaa", "tests/data/simple.fasta" }, .stderr = "error [usage.invalid_option_value] validate: Invalid option value. option=sequence_type expected=sequence_type value=\"dnaa\"\nhint: Use auto, dna, rna, protein, or any.\n" },
        .{ .argv = &.{ ZFASTA_BIN, "validate", "--type", "dna", "--custom-alphabet", "ACGT", "tests/data/simple.fasta" }, .stderr = "error [usage.conflicting_options] validate: Selected options conflict. arguments=custom_alphabet,sequence_type" ++ hint },
    };
    for (cases) |case| try expectCliResult(allocator, case.argv, 1, "", case.stderr);
}

test "[cli] - [validate]: returns exact status and text for each outcome" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const warn = try writeFastaArtifact(allocator, "cli-validate-warn", ">empty_rec\n");
    defer std.Io.Dir.cwd().deleteFile(io, warn) catch {};
    const invalid = try writeFastaArtifact(allocator, "cli-validate-error", "not FASTA\n");
    defer std.Io.Dir.cwd().deleteFile(io, invalid) catch {};

    try expectCliResult(allocator, &.{ ZFASTA_BIN, "validate", "tests/data/simple.fasta" }, 0,
        \\OK tests/data/simple.fasta: no findings
        \\complete: examined 82 bytes, 5 lines, 2 records, 36 symbols; nucleotide alphabet chosen from 36 symbols
        \\
    , "");
    const warning_text = try std.fmt.allocPrint(allocator,
        \\WARNINGS {s}: 0 errors in 0 codes, 1 warning in 1 code; 0 of 1 record with errors, 1 with warnings
        \\warning [fasta.empty_record] 1 record; first at line 1 column 1, record 1 "empty_rec": FASTA record contains no sequence symbols.
        \\complete: examined 11 bytes, 1 line, 1 record, 0 symbols; nucleotide alphabet chosen from 0 symbols
        \\
    , .{warn});
    try expectCliResult(allocator, &.{ ZFASTA_BIN, "validate", warn }, 2, warning_text, "");
    try expectCliResult(allocator, &.{ ZFASTA_BIN, "validate", "--strict", warn }, 1, warning_text, "");
    const error_text = try std.fmt.allocPrint(allocator,
        \\INVALID {s}: 2 errors in 2 codes, 0 warnings in 0 codes; 0 of 0 records with errors, 0 with warnings
        \\error [fasta.no_records]: No FASTA records were found.
        \\error [fasta.content_before_header] 1 line; first at line 1 column 1: Content appears before the first FASTA header. content_bytes=9
        \\complete: examined 10 bytes, 1 line, 0 records, 0 symbols; nucleotide alphabet chosen from 0 symbols
        \\
    , .{invalid});
    try expectCliResult(allocator, &.{ ZFASTA_BIN, "validate", invalid }, 1, error_text, "");
}

test "[cli] - [validate]: each option reaches its rule" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const path = try writeFastaArtifact(allocator, "cli-validate-options", ">ab x\nACGT\n>cd\nAC\n");
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    const cases = [_]struct { options: []const []const u8, code: []const u8, occurrences: []const u8 }{
        .{ .options = &.{ "--type", "rna" }, .code = "sequence.invalid_symbol", .occurrences = "1" },
        .{ .options = &.{ "--custom-alphabet", "ACG" }, .code = "sequence.invalid_symbol", .occurrences = "1" },
        .{ .options = &.{ "--schema", "uniprot" }, .code = "header.convention_mismatch", .occurrences = "2" },
        .{ .options = &.{ "--max-header-len", "2" }, .code = "fasta.long_header", .occurrences = "1" },
    };
    for (cases) |case| {
        const argv = try std.mem.concat(allocator, []const u8, &.{ &.{ ZFASTA_BIN, "validate", "--json" }, case.options, &.{path} });
        const result = try std.process.run(allocator, threaded.io(), .{ .argv = argv });
        const validation = (try std.json.parseFromSlice(std.json.Value, allocator, result.stdout, .{})).value.object.get("validation").?.object;
        const codes = validation.get("codes").?.array.items;
        try std.testing.expectEqual(@as(usize, 1), codes.len);
        try std.testing.expectEqualStrings(case.code, codes[0].object.get("code").?.string);
        try std.testing.expectEqualStrings(case.occurrences, codes[0].object.get("occurrences").?.string);
    }
    const budget = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ ZFASTA_BIN, "validate", "--json", "--max-name-memory", "1", path } });
    try std.testing.expectEqual(std.process.Child.Term{ .exited = 1 }, budget.term);
    const report = (try std.json.parseFromSlice(std.json.Value, allocator, budget.stdout, .{})).value.object.get("validation").?.object;
    try std.testing.expectEqualStrings("incomplete", report.get("completion").?.string);
    try std.testing.expectEqualStrings("1", report.get("name_budget").?.object.get("stopped_at_record").?.string);
}

test "[cli] - [validate json]: writes one report object with the status" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const path = try writeFastaArtifact(allocator, "cli-validate-json", ">empty_rec\n");
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    for ([_][]const []const u8{
        &.{ ZFASTA_BIN, "validate", "--json", path },
        &.{ ZFASTA_BIN, "validate", "--json", "--error-format=json", path },
    }) |argv| {
        const result = try std.process.run(allocator, threaded.io(), .{ .argv = argv });
        switch (result.term) {
            .exited => |code| try std.testing.expectEqual(@as(u8, 2), code),
            else => return error.ChildProcessFailed,
        }
        try std.testing.expectEqualStrings("", result.stderr);
        try std.testing.expect(std.mem.endsWith(u8, result.stdout, "}\n"));
        try std.testing.expectEqual(@as(usize, 1), std.mem.count(u8, result.stdout, "\n"));
        const parsed = try std.json.parseFromSlice(std.json.Value, allocator, result.stdout, .{});
        const object = parsed.value.object;
        try std.testing.expectEqualStrings("summary", object.get("kind").?.string);
        try std.testing.expect(object.get("accepted").?.bool);
        try std.testing.expect(object.get("failure").? == .null);
        const validation = object.get("validation").?.object;
        try std.testing.expectEqualStrings("warnings", validation.get("outcome").?.string);
        try std.testing.expectEqualStrings("complete", validation.get("completion").?.string);
        const code = validation.get("codes").?.array.items[0].object;
        try std.testing.expectEqualStrings("fasta.empty_record", code.get("code").?.string);
        try std.testing.expectEqualStrings("empty_rec", code.get("first").?.object.get("identifier").?.object.get("value").?.string);
    }
}

test "[cli] - [validate fix]: writes the repaired copy and reports the input" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const input = try writeFastaArtifact(allocator, "validate-fix-input", ">a\r\nACGT ACGT\r\nAC\r\n>a\nAC?\n");
    defer std.Io.Dir.cwd().deleteFile(io, input) catch {};
    const output = try support.uniqueArtifactPath(allocator, "validate-fix-output", "fa");
    defer std.Io.Dir.cwd().deleteFile(io, output) catch {};
    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    const result = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ ZFASTA_BIN, "validate", "--fix", "--width", "3", "-o", output, input } });
    try std.testing.expectEqual(std.process.Child.Term{ .exited = 1 }, result.term);
    try std.testing.expectEqualStrings(try std.fmt.allocPrint(allocator,
        \\INVALID {s}: 2 errors in 2 codes, 2 warnings in 2 codes; 1 of 2 records with errors, 1 with warnings
        \\error [fasta.duplicate_identifier] 1 record; first at line 4 column 2, record 2 "a": Identifier duplicates an earlier record. First defined at line 1 column 2.
        \\error [sequence.invalid_symbol] 1 byte in 1 record; first at line 5 column 3, record 2 "a": Sequence byte is outside the selected alphabet. byte=0x3f
        \\warning [format.sequence_whitespace] 1 line in 1 record; first at line 2 column 5, record 1 "a": Sequence line contains whitespace. whitespace_bytes=1
        \\warning [format.mixed_line_endings] at line 4 column 3: File mixes LF and CRLF line endings.
        \\complete: examined 26 bytes, 5 lines, 2 records, 13 symbols; nucleotide alphabet chosen from 13 symbols
        \\copy wrapped at 3: 1 record rewrapped, 3 lines changed from CRLF to LF, 1 line stripped of whitespace
        \\
    , .{input}), result.stdout);
    try std.testing.expectEqualStrings("", result.stderr);
    try std.testing.expectEqualStrings(">a\nACG\nTAC\nGTA\nC\n>a\nAC?\n", try readTestFile(allocator, output));

    const warnings = try writeFastaArtifact(allocator, "validate-fix-warnings", ">b\nACGT  \nAC\n");
    defer std.Io.Dir.cwd().deleteFile(io, warnings) catch {};
    const repaired = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ ZFASTA_BIN, "validate", "--json", "--fix", "-o", output, warnings } });
    try std.testing.expectEqual(std.process.Child.Term{ .exited = 0 }, repaired.term);
    const validation = (try std.json.parseFromSlice(std.json.Value, allocator, repaired.stdout, .{})).value.object.get("validation").?.object;
    try std.testing.expectEqualStrings("warnings", validation.get("outcome").?.string);
    const changes = validation.get("copy").?.object;
    for ([_][]const u8{ "wrap_width", "records_rewrapped", "crlf_lines_changed", "blank_lines_removed", "lines_stripped_of_whitespace" }, [_][]const u8{ "60", "1", "0", "0", "1" }) |name, count| {
        try std.testing.expectEqualStrings(count, changes.get(name).?.string);
    }
    try std.testing.expect(!changes.get("byte_order_mark_removed").?.bool and !changes.get("final_newline_added").?.bool);
    try std.testing.expectEqualStrings(">b\nACGTAC\n", try readTestFile(allocator, output));

    const strict = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ ZFASTA_BIN, "validate", "--json", "--strict", "--fix", "-o", output, warnings } });
    try std.testing.expectEqual(std.process.Child.Term{ .exited = 0 }, strict.term);
    try std.testing.expect((try std.json.parseFromSlice(std.json.Value, allocator, strict.stdout, .{})).value.object.get("accepted").?.bool);
    const unrepaired = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ ZFASTA_BIN, "validate", "--json", "--strict", warnings } });
    try std.testing.expectEqual(std.process.Child.Term{ .exited = 1 }, unrepaired.term);
    const report = (try std.json.parseFromSlice(std.json.Value, allocator, unrepaired.stdout, .{})).value.object;
    try std.testing.expect(!report.get("accepted").?.bool);
    try std.testing.expect(report.get("validation").?.object.get("copy").? == .null);
}

test "[unit] - [validate repair]: a '>' or ';' inside a sequence line is reported and blocks repair" {
    const allocator = std.testing.allocator;
    const Case = struct { mark: u8, code: diagnostics.Code };
    const cases = [_]Case{ .{ .mark = '>', .code = .@"fasta.sequence_header_marker" }, .{ .mark = ';', .code = .@"fasta.sequence_comment_marker" } };
    const all_rules = [_]validator.Rules{ .{}, .{ .alphabet = .protein }, .{ .alphabet = .any }, .{ .custom_alphabet = "ACGT>" } };
    inline for (cases) |case| {
        errdefer std.debug.print("mark {c}\n", .{case.mark});
        const scattered = try std.mem.replaceOwned(u8, allocator, ">a\nAC#CD\n" ++ "ACGT" ** 40 ++ "#" ++ "ACGT" ** 40 ++ "\n>b\n #X\n", "#", &.{case.mark});
        defer allocator.free(scattered);
        for (all_rules) |rules| {
            const report = try reportBytes(allocator, scattered, rules);
            defer allocator.destroy(report);
            const found = report.finding(case.code);
            try std.testing.expectEqual(@as(u64, 3), found.occurrences);
            try std.testing.expectEqual(@as(u64, 2), found.records);
            try std.testing.expectEqual(@as(?u64, 5), found.first.?.at.location.offset);

            for ([_][]const u8{ "ACGTACGTAC\n", "ACGTACGTAC\r\n" }) |line| {
                for ([_]usize{ 0, 1, 2, 7, 11 }) |at_line| for ([_]usize{ 1, 9 }) |column| {
                    errdefer std.debug.print("rules {s} line {d} column {d}\n", .{ @tagName(rules.alphabet), at_line, column });
                    var data: std.ArrayList(u8) = .empty;
                    defer data.deinit(allocator);
                    try data.appendSlice(allocator, ">a\n");
                    for (0..12) |_| try data.appendSlice(allocator, line);
                    const offset = 3 + at_line * line.len + column;
                    data.items[offset] = case.mark;
                    const even = try reportBytes(allocator, data.items, rules);
                    defer allocator.destroy(even);
                    try std.testing.expectEqual(@as(u64, 1), even.finding(case.code).occurrences);
                    try expectBlockedRepair(data.items, rules, case.code, offset);
                };
            }
        }
    }
    const declared = try repairCopy(allocator, ">a\nAC;GT\n", .{ .custom_alphabet = "ACGT;" }, 2);
    defer allocator.free(declared.bytes);
    try std.testing.expectEqualStrings(">a\nAC\n;G\nT\n", declared.bytes);
}

fn expectBlockedRepair(data: []const u8, rules: validator.Rules, code: diagnostics.Code, offset: usize) !void {
    const allocator = std.testing.allocator;
    const report = try allocator.create(validator.Report);
    defer allocator.destroy(report);
    var buffer: [4096]u8 = undefined;
    var reader = std.Io.Reader.fixed(data);
    var output: std.Io.Writer.Allocating = .init(allocator);
    defer output.deinit();
    var failure: diagnostics.Failure = undefined;
    try std.testing.expectError(error.RepairRefused, validator.repair(allocator, &reader, &buffer, null, rules, 7, &output.writer, report, &failure));
    const primary = failure.primary().?;
    try std.testing.expectEqual(code, primary.details.@"repair.blocked".blocker.code());
    try std.testing.expectEqual(@as(?u64, offset), primary.at.location.offset);
}

test "[cli] - [validate fix]: refuses blocked rewrites and keeps the destination" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const output = try writeFastaArtifact(allocator, "validate-blocked-output", "previous destination\n");
    defer std.Io.Dir.cwd().deleteFile(io, output) catch {};
    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    const Case = struct { data: []const u8, report: []const u8 };
    const cases = [_]Case{
        .{ .data = "junk\n>seq1\nACGT\n", .report =
        \\1 error in 1 code, 0 warnings in 0 codes; 0 of 1 record with errors, 0 with warnings
        \\error [fasta.content_before_header] 1 line; first at line 1 column 1: Content appears before the first FASTA header. content_bytes=4
        \\complete: examined 16 bytes, 3 lines, 1 record, 4 symbols; nucleotide alphabet chosen from 4 symbols
        \\
        },
        .{ .data = ">a\nACGT\n;a note\nAC\n", .report =
        \\1 error in 1 code, 0 warnings in 0 codes; 1 of 1 record with errors, 0 with warnings
        \\error [fasta.comment_line] 1 line in 1 record; first at line 3 column 1, record 1 "a": Line is a ';' comment, which most tools refuse or read as sequence.
        \\complete: examined 19 bytes, 4 lines, 1 record, 6 symbols; nucleotide alphabet chosen from 6 symbols
        \\
        },
        .{ .data = ">a\x01\nAC\n", .report =
        \\1 error in 1 code, 0 warnings in 0 codes; 1 of 1 record with errors, 0 with warnings
        \\error [fasta.header_control_byte] 1 byte in 1 record; first at line 1 column 3, record 1 "a\x01": Header contains a prohibited control byte. byte=0x01 grammar=controls_except_tab
        \\complete: examined 7 bytes, 2 lines, 1 record, 2 symbols; nucleotide alphabet chosen from 2 symbols
        \\
        },
        .{ .data = ">a\nA\x00C\n", .report =
        \\1 error in 1 code, 0 warnings in 0 codes; 1 of 1 record with errors, 0 with warnings
        \\error [fasta.sequence_control_byte] 1 byte in 1 record; first at line 2 column 2, record 1 "a": Sequence contains a prohibited control byte. byte=0x00 grammar=controls_except_tab
        \\complete: examined 7 bytes, 2 lines, 1 record, 2 symbols; nucleotide alphabet chosen from 2 symbols
        \\
        },
        .{ .data = "", .report =
        \\1 error in 1 code, 0 warnings in 0 codes; 0 of 0 records with errors, 0 with warnings
        \\error [fasta.no_records]: No FASTA records were found.
        \\complete: examined 0 bytes, 0 lines, 0 records, 0 symbols; nucleotide alphabet chosen from 0 symbols
        \\
        },
    };
    for (cases) |case| {
        const data = case.data;
        const input = try writeFastaArtifact(allocator, "validate-blocked-input", data);
        defer std.Io.Dir.cwd().deleteFile(io, input) catch {};
        const result = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ ZFASTA_BIN, "validate", "--error-format=json", "--fix", "-o", output, input } });
        try std.testing.expectEqual(std.process.Child.Term{ .exited = 1 }, result.term);
        try std.testing.expectEqualStrings(try std.fmt.allocPrint(allocator, "INVALID {s}: {s}", .{ input, case.report }), result.stdout);
        try support.expectDiagnostic(allocator, result.stderr, .@"repair.blocked");
        try std.testing.expectEqualStrings("previous destination\n", try readTestFile(allocator, output));
        try std.testing.expectEqualStrings(data, try readTestFile(allocator, input));
        const hint = if (std.mem.find(u8, data, "\n;") == null) "Correct the file at the place named above first." else try std.fmt.allocPrint(allocator, "Take the comment lines out of the records first: awk '/^>/ {{ r = 1 }} !r || !/^;/' {s}", .{input});
        const text = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ ZFASTA_BIN, "validate", "--fix", "-o", output, input } });
        try std.testing.expect(std.mem.endsWith(u8, text.stderr, try std.fmt.allocPrint(allocator, "\nhint: {s}\n", .{hint})));
    }
}

test "[cli] - [validate fix]: rejects an aliased input path without modifying it" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const broken = ">seq\nAAAA  \n";
    const in_path = try writeFastaArtifact(allocator, "validate-fix-input-alias", broken);
    defer std.Io.Dir.cwd().deleteFile(io, in_path) catch {};
    const output_alias = try std.fmt.allocPrint(allocator, "./{s}", .{in_path});
    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    const result = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ ZFASTA_BIN, "validate", "--error-format=json", "--fix", "-o", output_alias, in_path } });
    try std.testing.expectEqual(std.process.Child.Term{ .exited = 1 }, result.term);
    try std.testing.expectEqual(@as(usize, 0), result.stdout.len);
    try support.expectDiagnostic(allocator, result.stderr, .@"repair.output_is_input");
    try std.testing.expectEqualStrings(broken, try readTestFile(allocator, in_path));
}

test "[cli] - [validate fix]: rejects a symlink alias and safely replaces a separate hard link" {
    const allocator = std.testing.allocator;
    const broken = ">seq1\nACGT";
    const input = try writeFastaArtifact(allocator, "validate-link-input", broken);
    defer allocator.free(input);
    defer std.Io.Dir.cwd().deleteFile(io, input) catch {};
    const hard = try support.uniqueArtifactPath(allocator, "validate-hard-output", "fa");
    defer allocator.free(hard);
    defer std.Io.Dir.cwd().deleteFile(io, hard) catch {};
    const sym = try support.uniqueArtifactPath(allocator, "validate-sym-output", "fa");
    defer allocator.free(sym);
    defer std.Io.Dir.cwd().deleteFile(io, sym) catch {};
    const absolute_input = try std.Io.Dir.cwd().realPathFileAlloc(io, input, allocator);
    defer allocator.free(absolute_input);
    try std.Io.Dir.cwd().symLink(io, absolute_input, sym, .{});
    try std.Io.Dir.cwd().hardLink(input, std.Io.Dir.cwd(), hard, io, .{});
    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    const rejected = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ ZFASTA_BIN, "validate", "--fix", "-o", sym, input } });
    defer allocator.free(rejected.stdout);
    defer allocator.free(rejected.stderr);
    try std.testing.expectEqual(std.process.Child.Term{ .exited = 1 }, rejected.term);
    const accepted = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ ZFASTA_BIN, "validate", "--fix", "-o", hard, input } });
    defer allocator.free(accepted.stdout);
    defer allocator.free(accepted.stderr);
    try std.testing.expectEqual(std.process.Child.Term{ .exited = 0 }, accepted.term);
    const input_after = try readTestFile(allocator, input);
    defer allocator.free(input_after);
    const output_after = try readTestFile(allocator, hard);
    defer allocator.free(output_after);
    try std.testing.expectEqualStrings(broken, input_after);
    try std.testing.expectEqualStrings(">seq1\nACGT\n", output_after);
}

test "[failure] - [validate fix]: refuses an output open failure before staging" {
    const allocator = std.testing.allocator;
    const broken = ">seq1\nACGT";
    const input = try writeFastaArtifact(allocator, "validate-identity-input", broken);
    defer allocator.free(input);
    defer std.Io.Dir.cwd().deleteFile(io, input) catch {};
    const output = try support.uniqueArtifactPath(allocator, "validate-identity-loop", "fa");
    defer allocator.free(output);
    defer std.Io.Dir.cwd().deleteFile(io, output) catch {};
    const directory = try std.Io.Dir.cwd().realPathFileAlloc(io, ".", allocator);
    defer allocator.free(directory);
    const absolute_output = try std.fs.path.join(allocator, &.{ directory, output });
    defer allocator.free(absolute_output);
    try std.Io.Dir.cwd().symLink(io, absolute_output, output, .{});
    var failure: diagnostics.Failure = undefined;
    try std.testing.expectError(error.RepairRefused, validator.runValidate(allocator, io, .empty, input, .{ .fix = true, .output_path = output }, &failure));
    const primary = failure.primary().?;
    try std.testing.expectEqual(diagnostics.Code.@"repair.output_identity_unknown", primary.code());
    try std.testing.expectEqual(diagnostics.Stage.check_identity, primary.stage);
    try std.testing.expectEqual(diagnostics.SourceId.output, primary.at.source.?);
    try std.testing.expectEqual(error.SymLinkLoop, primary.cause.?.zig);
    try std.testing.expectEqual(.not_started, failure.outputs.file.state);
    try std.testing.expectEqual(.not_started, failure.outputs.stdout.state);
    try std.testing.expect(!failure.work_complete and !failure.complete);
    const after = try readTestFile(allocator, input);
    defer allocator.free(after);
    try std.testing.expectEqualStrings(broken, after);
}

test "[failure] - [validate diagnostics]: retains a stat cause before scanning" {
    const Fault = struct {
        fn stat(_: ?*anyopaque, _: std.Io.File) std.Io.File.StatError!std.Io.File.Stat {
            return error.AccessDenied;
        }
    };
    var vtable = io.vtable.*;
    vtable.fileStat = Fault.stat;
    const fault_io = std.Io{ .userdata = io.userdata, .vtable = &vtable };
    var failure: diagnostics.Failure = undefined;
    try std.testing.expectError(error.Io, validator.runValidate(std.testing.allocator, fault_io, .empty, "tests/data/simple.fasta", .{}, &failure));
    try std.testing.expectEqual(diagnostics.Code.@"io.stat_failed", failure.primary().?.code());
    try std.testing.expectEqual(error.AccessDenied, failure.primary().?.cause.?.zig);
    try std.testing.expect(!failure.work_complete and !failure.complete);
    try std.testing.expectEqual(.not_started, failure.outputs.stdout.state);
}

test "[failure] - [validate diagnostics]: preserves published output after report flush failure" {
    const Fault = struct {
        fn operate(userdata: ?*anyopaque, operation: std.Io.Operation) std.Io.Cancelable!std.Io.Operation.Result {
            return switch (operation) {
                .file_write_streaming => |write| if (write.file.handle == std.Io.File.stdout().handle)
                    .{ .file_write_streaming = error.BrokenPipe }
                else
                    io.vtable.operate(userdata, operation),
                else => io.vtable.operate(userdata, operation),
            };
        }
    };
    const allocator = std.testing.allocator;
    const input = try writeFastaArtifact(allocator, "validate-published-input", ">seq\nACGT");
    defer allocator.free(input);
    defer std.Io.Dir.cwd().deleteFile(io, input) catch {};
    const output = try writeFastaArtifact(allocator, "validate-published-output", "old destination\n");
    defer allocator.free(output);
    defer std.Io.Dir.cwd().deleteFile(io, output) catch {};
    var vtable = io.vtable.*;
    vtable.operate = Fault.operate;
    const fault_io = std.Io{ .userdata = io.userdata, .vtable = &vtable };
    var failure: diagnostics.Failure = undefined;
    try std.testing.expectError(error.Io, validator.runValidate(allocator, fault_io, .empty, input, .{ .fix = true, .output_path = output }, &failure));
    try std.testing.expectEqual(diagnostics.Code.@"io.flush_failed", failure.primary().?.code());
    try std.testing.expectEqual(diagnostics.SourceId.stdout, failure.primary().?.at.source);
    try std.testing.expectEqual(error.BrokenPipe, failure.primary().?.cause.?.zig);
    try std.testing.expect(failure.work_complete and !failure.complete);
    try std.testing.expectEqual(.published, failure.outputs.file.state);
    try std.testing.expectEqual(.succeeded, failure.outputs.file.final_flush);
    try std.testing.expectEqual(.failed, failure.outputs.stdout.final_flush);
    const written = try readTestFile(allocator, output);
    defer allocator.free(written);
    try std.testing.expectEqualStrings(">seq\nACGT\n", written);
}

test "[failure] - [validate diagnostics]: retains the final flush cause and resets for reuse" {
    const Fault = struct {
        fn operate(userdata: ?*anyopaque, operation: std.Io.Operation) std.Io.Cancelable!std.Io.Operation.Result {
            return switch (operation) {
                .file_write_streaming => .{ .file_write_streaming = error.BrokenPipe },
                else => io.vtable.operate(userdata, operation),
            };
        }
        fn discard(userdata: ?*anyopaque, operation: std.Io.Operation) std.Io.Cancelable!std.Io.Operation.Result {
            return switch (operation) {
                .file_write_streaming => |write| blk: {
                    var size = write.header.len;
                    for (write.data, 0..) |data, i| size += data.len * (if (i + 1 == write.data.len) write.splat else 1);
                    break :blk .{ .file_write_streaming = size };
                },
                else => io.vtable.operate(userdata, operation),
            };
        }
    };
    var vtable = io.vtable.*;
    vtable.operate = Fault.operate;
    const fault_io = std.Io{ .userdata = io.userdata, .vtable = &vtable };
    var failure: diagnostics.Failure = undefined;
    try std.testing.expectError(error.Io, validator.runValidate(std.testing.allocator, fault_io, .empty, "tests/data/simple.fasta", .{ .json = true }, &failure));
    try std.testing.expectEqual(diagnostics.Code.@"io.flush_failed", failure.primary().?.code());
    try std.testing.expectEqual(error.BrokenPipe, failure.primary().?.cause.?.zig);
    try std.testing.expect(failure.work_complete and !failure.complete);
    try std.testing.expectEqual(.failed, failure.outputs.stdout.final_flush);
    try std.testing.expectError(error.Io, validator.runValidate(std.testing.allocator, fault_io, .empty, "tests/data/validate-file-does-not-exist.fa", .{}, &failure));
    try std.testing.expectEqual(diagnostics.Code.@"io.file_not_found", failure.primary().?.code());
    try std.testing.expect(!failure.work_complete and !failure.complete);
    vtable.operate = Fault.discard;
    const result = try validator.runValidate(std.testing.allocator, fault_io, .empty, "tests/data/simple.fasta", .{ .json = true }, &failure);
    try std.testing.expectEqual(@as(u8, 0), result.status);
    try std.testing.expect(failure.work_complete and failure.complete);
    try std.testing.expect(failure.primary() == null);
    try std.testing.expectEqual(.succeeded, failure.outputs.stdout.final_flush);
}

test "[cli] - [validate]: reads standard input" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const data = ">a\nAC GT\n>a\nAC\n";
    const output = try support.uniqueArtifactPath(allocator, "validate-stdin-output", "fa");
    defer std.Io.Dir.cwd().deleteFile(io, output) catch {};
    const report =
        \\INVALID stdin: 1 error in 1 code, 1 warning in 1 code; 1 of 2 records with errors, 1 with warnings
        \\error [fasta.duplicate_identifier] 1 record; first at line 3 column 2, record 2 "a": Identifier duplicates an earlier record.
        \\warning [format.sequence_whitespace] 1 line in 1 record; first at line 2 column 3, record 1 "a": Sequence line contains whitespace. whitespace_bytes=1
        \\complete: examined 15 bytes, 4 lines, 2 records, 6 symbols; nucleotide alphabet chosen from 6 symbols
        \\
    ;
    try support.expectCliStdinResult(allocator, &.{ ZFASTA_BIN, "validate", "-" }, data, 1, report, "");
    try support.expectCliStdinResult(allocator, &.{ ZFASTA_BIN, "validate", "--fix", "-o", output, "-" }, data, 1, report ++ "copy wrapped at 60: 1 line stripped of whitespace\n", "");
    try std.testing.expectEqualStrings(">a\nACGT\n>a\nAC\n", try readTestFile(allocator, output));
}

test "[cli] - [validate]: a pipe path gets the report and the repair that standard input gets" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const output = try support.uniqueArtifactPath(allocator, "validate-pipe-output", "fa");
    defer std.Io.Dir.cwd().deleteFile(io, output) catch {};
    const report =
        \\INVALID /dev/stdin: 1 error in 1 code, 0 warnings in 0 codes; 1 of 3 records with errors, 0 with warnings
        \\error [fasta.duplicate_identifier] 1 record; first at line 5 column 2, record 3 "a": Identifier duplicates an earlier record.
        \\complete: examined 21 bytes, 6 lines, 3 records, 9 symbols; nucleotide alphabet chosen from 9 symbols
        \\
    ;
    const data = ">a\nACG\n>b\nACG\n>a\nACG\n";
    try support.expectCliStdinResult(allocator, &.{ ZFASTA_BIN, "validate", "/dev/stdin" }, data, 1, report, "");
    try support.expectCliStdinResult(allocator, &.{ ZFASTA_BIN, "validate", "--fix", "-o", output, "/dev/stdin" }, data, 1, report ++ "copy wrapped at 60: no changes\n", "");
    try std.testing.expectEqualStrings(data, try readTestFile(allocator, output));
}

test "[failure] - [validate diagnostics]: a report delivered after an interrupted validate is not partial" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const path = try support.writeFastaArtifact(allocator, "interrupted-report", "\x1f\x8b\x08");
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    const result = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ ZFASTA_BIN, "validate", "--error-format=json", path } });
    const parsed = try std.json.parseFromSlice(std.json.Value, allocator, result.stderr, .{});
    for (parsed.value.object.get("outputs").?.array.items) |item| {
        if (!std.mem.eql(u8, item.object.get("destination").?.string, "stdout")) continue;
        try std.testing.expectEqualStrings("succeeded", item.object.get("final_flush").?.string);
        try std.testing.expect(!item.object.get("may_be_partial").?.bool);
        break;
    } else return error.MissingStdoutOutput;
}

test "[regression] - [validate]: a pipe path with colliding name fingerprints completes" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const first_collision = 216_408;
    var data: std.ArrayList(u8) = .empty;
    for (1..first_collision + 1) |i| try data.print(allocator, ">t{d}\nA\n", .{i});
    const report = try std.fmt.allocPrint(allocator, "OK /dev/stdin: no findings\ncomplete: examined {d} bytes, 432816 lines, 216408 records, 216408 symbols; nucleotide alphabet chosen from 100000 symbols\n", .{data.items.len});
    try support.expectCliStdinResult(allocator, &.{ ZFASTA_BIN, "validate", "/dev/stdin" }, data.items, 0, report, "");
}

test "[regression] - [validate fix]: repairs a FIFO whose time changes while it is read" {
    if (comptime builtin.os.tag != .linux) return error.SkipZigTest;
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const larger_than_a_pipe = 512 * 1024;
    const data = try std.mem.concat(allocator, u8, &.{ ">a\n", try allocator.alloc(u8, larger_than_a_pipe), "\n" });
    @memset(data[3..][0..larger_than_a_pipe], 'A');
    const source = try writeFastaArtifact(allocator, "validate-fifo-source", data);
    defer std.Io.Dir.cwd().deleteFile(io, source) catch {};
    const fifo = try support.uniqueArtifactPath(allocator, "validate-fifo", "fa");
    defer std.Io.Dir.cwd().deleteFile(io, fifo) catch {};
    const output = try support.uniqueArtifactPath(allocator, "validate-fifo-output", "fa");
    defer std.Io.Dir.cwd().deleteFile(io, output) catch {};
    const linux = std.os.linux;
    try std.testing.expectEqual(linux.E.SUCCESS, linux.errno(linux.mknodat(linux.AT.FDCWD, try allocator.dupeZ(u8, fifo), linux.S.IFIFO | 0o600, 0)));
    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    const script = "dd if=\"$1\" of=\"$2\" bs=128k 2>/dev/null & exec \"$3\" validate --fix -o \"$4\" \"$2\"";
    const result = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ "/bin/sh", "-c", script, "sh", source, fifo, ZFASTA_BIN, output } });
    try std.testing.expectEqualStrings("", result.stderr);
    try std.testing.expectEqual(std.process.Child.Term{ .exited = 0 }, result.term);
    const lines = larger_than_a_pipe / 60 + 1;
    try std.testing.expectEqual(data.len + lines - 1, (try readTestFile(allocator, output)).len);
}

fn discardValidateStdout(userdata: ?*anyopaque, operation: std.Io.Operation) std.Io.Cancelable!std.Io.Operation.Result {
    return switch (operation) {
        .file_write_streaming => |write| blk: {
            var size = write.header.len;
            for (write.data, 0..) |data, i| size += data.len * (if (i + 1 == write.data.len) write.splat else 1);
            break :blk .{ .file_write_streaming = size };
        },
        else => io.vtable.operate(userdata, operation),
    };
}

fn runValidateForAllocationCheck(allocator: std.mem.Allocator, path: []const u8, options: validator.Options) !void {
    var vtable = io.vtable.*;
    vtable.operate = discardValidateStdout;
    var failure: diagnostics.Failure = undefined;
    _ = validator.runValidate(allocator, .{ .userdata = io.userdata, .vtable = &vtable }, .empty, path, options, &failure) catch |err| {
        if (err == error.OutOfMemory) try std.testing.expectEqual(diagnostics.Code.@"resource.out_of_memory", failure.primary().?.code());
        return err;
    };
}

fn deletePair(allocator: std.mem.Allocator, path: []const u8, suffix: []const u8) void {
    const sidecar = std.fmt.allocPrint(allocator, "{s}{s}", .{ path, suffix }) catch return;
    std.Io.Dir.cwd().deleteFile(io, sidecar) catch {};
    std.Io.Dir.cwd().deleteFile(io, path) catch {};
}

test "[failure] - [validate]: every allocation failure in a run is reported and released" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const data = ">a desc\nACGT  \nAC\n>b\nGG\nGGGG\n>a\nTT\n";
    const path = try writeFastaArtifact(allocator, "validate-allocation", data);
    defer deletePair(allocator, path, ".zfi");
    try writeZfi(allocator, path, data);
    const output = try support.uniqueArtifactPath(allocator, "validate-allocation-output", "fa");
    defer std.Io.Dir.cwd().deleteFile(io, output) catch {};
    for ([_]validator.Options{
        .{},
        .{ .fix = true, .output_path = output },
        .{ .index = .automatic },
    }) |options| {
        try std.testing.checkAllAllocationFailures(std.testing.allocator, runValidateForAllocationCheck, .{ path, options });
    }
}

test "[cli] - [validate index]: matches the records index writes" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const data = ">e\n>b desc\nACGT\nAC\n>b\nAAAA\n>c\nGG\nG\nGGG\n";
    {
        const path = try writeFastaArtifact(allocator, "validate-index-clean", data);
        defer deletePair(allocator, path, ".zfi");
        try writeZfi(allocator, path, data);
        const expected = try std.fmt.allocPrint(allocator,
            \\INVALID {s}: 1 error in 1 code, 2 warnings in 2 codes; 1 of 4 records with errors, 2 with warnings
            \\warning [fasta.empty_record] 1 record; first at line 1 column 1, record 1 "e": FASTA record contains no sequence symbols.
            \\error [fasta.duplicate_identifier] 1 record; first at line 5 column 2, record 3 "b": Identifier duplicates an earlier record. First defined at line 2 column 2.
            \\warning [format.inconsistent_wrapping] 1 record; first at line 9 column 1, record 4 "c": Sequence line width differs from the record's wrap width. expected_width=2 actual_width=1
            \\complete: examined 39 bytes, 10 lines, 4 records, 16 symbols; nucleotide alphabet chosen from 16 symbols; {s}
            \\
        , .{ path, "zfi index: 3 of 3 entries matched" });
        try expectCliResult(allocator, &.{ ZFASTA_BIN, "validate", "--index", path }, 1, expected, "");
    }

    {
        const commented = ";~ GGGG\n\n>a\nACGT\n";
        const path = try writeFastaArtifact(allocator, "validate-index-commented", commented);
        defer deletePair(allocator, path, ".zfi");
        try writeZfi(allocator, path, commented);
        try expectCliResult(allocator, &.{ ZFASTA_BIN, "validate", "--index", path }, 2, try std.fmt.allocPrint(allocator,
            \\WARNINGS {s}: 0 errors in 0 codes, 1 warning in 1 code; 0 of 1 record with errors, 0 with warnings
            \\warning [fasta.leading_comment] 1 line; first at line 1 column 1: Line above the first header is a ';' comment, which some tools refuse.
            \\complete: examined 17 bytes, 4 lines, 1 record, 4 symbols; nucleotide alphabet chosen from 4 symbols; zfi index: 1 of 1 entry matched
            \\
        , .{path}), "");
    }

    const uniform = try writeFastaArtifact(allocator, "validate-index-fai", ">a\nACGT\nAC\n>b\nGG\n");
    defer deletePair(allocator, uniform, ".fai");
    {
        const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{uniform});
        const fai = try std.Io.Dir.cwd().createFile(io, fai_path, .{});
        defer fai.close(io);
        try std.Io.File.writeStreamingAll(fai, io, "a\t6\t3\t4\t5\nb\t2\t14\t2\t3\n");
    }
    try expectCliResult(allocator, &.{ ZFASTA_BIN, "validate", "--index", uniform }, 0, try std.fmt.allocPrint(allocator,
        \\OK {s}: no findings
        \\complete: examined 17 bytes, 5 lines, 2 records, 8 symbols; nucleotide alphabet chosen from 8 symbols; fai index: 2 of 2 entries matched
        \\
    , .{uniform}), "");

    try writeZfi(allocator, uniform, ">a\nACGT\nAC\n>b\nGG\n");
    defer deletePair(allocator, uniform, ".zfi");
    const explicit = try std.fmt.allocPrint(allocator, "--index={s}.fai", .{uniform});
    for ([_]struct { option: []const u8, format: []const u8 }{ .{ .option = "--index", .format = "zfi" }, .{ .option = explicit, .format = "fai" } }) |case| {
        try expectCliResult(allocator, &.{ ZFASTA_BIN, "validate", case.option, uniform }, 0, try std.fmt.allocPrint(allocator,
            \\OK {s}: no findings
            \\complete: examined 17 bytes, 5 lines, 2 records, 8 symbols; nucleotide alphabet chosen from 8 symbols; {s} index: 2 of 2 entries matched
            \\
        , .{ uniform, case.format }), "");
    }

    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    const result = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ ZFASTA_BIN, "validate", "--json", explicit, uniform } });
    try std.testing.expectEqual(std.process.Child.Term{ .exited = 0 }, result.term);
    const parsed = try std.json.parseFromSlice(std.json.Value, allocator, result.stdout, .{});
    const validation = parsed.value.object.get("validation").?.object;
    try std.testing.expectEqualStrings("passed", validation.get("checks").?.object.get("index_match").?.string);
    const index = validation.get("index").?.object;
    try std.testing.expectEqualStrings("fai", index.get("format").?.string);
    try std.testing.expectEqualStrings("2", index.get("entries").?.string);
    try std.testing.expectEqualStrings("2", index.get("matched").?.string);
    try std.testing.expectEqualStrings("0", index.get("omitted_duplicates").?.string);
}

test "[cli] - [validate index]: a .fai of many names may leave out repeats or keep another order" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const count = 66_000;
    var data: std.ArrayList(u8) = .empty;
    var rows: [count][]const u8 = undefined;
    for (&rows, 0..) |*row, i| {
        try data.print(allocator, ">n{d}\nAC\n", .{i});
        row.* = try std.fmt.allocPrint(allocator, "n{d}\t2\t{d}\t2\t3\n", .{ i, data.items.len - 3 });
        if (i == count - 9) try data.appendSlice(allocator, ">n0\nAC\n");
    }
    const path = try writeFastaArtifact(allocator, "validate-index-many", data.items);
    defer deletePair(allocator, path, ".fai");
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{path});
    for ([_]bool{ false, true }) |is_reordered| {
        errdefer std.debug.print("reordered: {}\n", .{is_reordered});
        if (is_reordered) std.mem.swap([]const u8, &rows[count - 3], &rows[count - 2]);
        try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = fai_path, .data = try std.mem.concat(allocator, u8, &rows) });
        const result = try std.process.run(allocator, io, .{ .argv = &.{ ZFASTA_BIN, "validate", "--index", path } });
        try std.testing.expect(std.mem.find(u8, result.stdout, "error [fasta.duplicate_identifier] 1 record; first at line 131985 column 2, record 65993 \"n0\": Identifier duplicates an earlier record. First defined at line 1 column 2.\n") != null);
        try std.testing.expect(std.mem.endsWith(u8, result.stdout, "; fai index: 66000 of 66000 entries matched, 1 later duplicate not indexed\n"));
    }
}

test "[cli] - [validate index]: an unordered .fai pairs repeats in the order of its rows and is checked before that" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const path = try writeFastaArtifact(allocator, "validate-index-unordered", ">a\nAC\n>b\nGTT\n>a\nT\n>c\nA\n>a\nCCCC\n");
    defer deletePair(allocator, path, ".fai");
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{path});
    const repeats = "error [fasta.duplicate_identifier] 2 records; first at line 5 column 2, record 3 \"a\": Identifier duplicates an earlier record. First defined at line 1 column 2.\n";
    const matched = "complete: examined 31 bytes, 10 lines, 5 records, 11 symbols; nucleotide alphabet chosen from 11 symbols; fai index: 5 of 5 entries matched\n";
    const first, const second, const third = .{ "a\t2\t3\t2\t3\n", "a\t1\t16\t1\t2\n", "a\t4\t26\t4\t5\n" };
    const b, const c = .{ "b\t3\t9\t3\t4\n", "c\t1\t21\t1\t2\n" };

    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = fai_path, .data = c ++ first ++ second ++ b ++ third });
    try expectCliResult(allocator, &.{ ZFASTA_BIN, "validate", "--index", path }, 1, try std.fmt.allocPrint(allocator, "INVALID {s}: 2 errors in 1 code, 0 warnings in 0 codes; 2 of 5 records with errors, 0 with warnings\n{s}{s}", .{ path, repeats, matched }), "");

    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = fai_path, .data = c ++ second ++ first ++ b ++ third });
    const swapped = try std.process.run(allocator, io, .{ .argv = &.{ ZFASTA_BIN, "validate", "--index", path } });
    try std.testing.expect(std.mem.find(u8, swapped.stdout, "error [pair.sequence_length_mismatch] 2 records; first at line 1 column 1, record 1 \"a\": Indexed sequence length differs from the FASTA. indexed_length=1 observed_length=2\n") != null);

    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = fai_path, .data = c ++ first ++ second ++ b ++ "a\t4\t26\t4\n" });
    const damaged = try std.process.run(allocator, io, .{ .argv = &.{ ZFASTA_BIN, "validate", "--index", path } });
    try std.testing.expect(std.mem.startsWith(u8, damaged.stderr, "error [index.fai.field_missing] validate: "));
    try std.testing.expect(std.mem.find(u8, damaged.stdout, "interrupted: examined 6 bytes, 2 lines, 1 record (0 completed)") != null);
}

test "[cli] - [validate index]: an index that leaves out later duplicates still matches" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const path = try writeFastaArtifact(allocator, "validate-index-omitted", ">a\nAC\n>b\nGT\n>a\nTT\n");
    defer deletePair(allocator, path, ".fai");
    {
        const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{path});
        const fai = try std.Io.Dir.cwd().createFile(io, fai_path, .{});
        defer fai.close(io);
        try std.Io.File.writeStreamingAll(fai, io, "a\t2\t3\t2\t3\nb\t2\t9\t2\t3\n");
    }
    try expectCliResult(allocator, &.{ ZFASTA_BIN, "validate", "--index", path }, 1, try std.fmt.allocPrint(allocator,
        \\INVALID {s}: 1 error in 1 code, 0 warnings in 0 codes; 1 of 3 records with errors, 0 with warnings
        \\error [fasta.duplicate_identifier] 1 record; first at line 5 column 2, record 3 "a": Identifier duplicates an earlier record. First defined at line 1 column 2.
        \\complete: examined 18 bytes, 6 lines, 3 records, 6 symbols; nucleotide alphabet chosen from 6 symbols; fai index: 2 of 2 entries matched, 1 later duplicate not indexed
        \\
    , .{path}), "");
}

test "[cli] - [validate index]: reports each difference from the index" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const cases = [_]struct { format: enum { zfi, fai } = .zfi, indexed: []const u8, fasta: []const u8, findings: []const u8, summary: []const u8 }{
        .{
            .indexed = ">a\nAC\n>b\nGT\n>a\nTT\n",
            .fasta = ">b\nAC\n>a\nGT\n>a\nTT\n",
            .findings =
            \\INVALID {s}: 2 errors in 2 codes, 0 warnings in 0 codes; 1 of 3 records with errors, 0 with warnings
            \\error [fasta.duplicate_identifier] 1 record; first at line 5 column 2, record 3 "a": Identifier duplicates an earlier record. First defined at line 3 column 2.
            \\error [pair.section_mismatch] at zfi offset 168: Index section differs from the FASTA. section=name_table
            \\
            ,
            .summary = "examined 18 bytes, 6 lines, 3 records, 6 symbols; nucleotide alphabet chosen from 6 symbols; zfi index: 3 of 3 entries matched",
        },
        .{
            .indexed = "\n>a\nACGT\n",
            .fasta = ">ab\nACGT\n",
            .findings =
            \\INVALID {s}: 2 errors in 2 codes, 0 warnings in 0 codes; 1 of 1 record with errors, 0 with warnings
            \\error [pair.header_mismatch] 1 record; first at line 1 column 1, record 1 "ab": FASTA does not have the indexed record's header at its place.
            \\error [pair.section_mismatch] at zfi offset 136: Index section differs from the FASTA. section=name_table
            \\
            ,
            .summary = "examined 9 bytes, 2 lines, 1 record, 4 symbols; nucleotide alphabet chosen from 4 symbols; zfi index: 1 of 1 entry matched",
        },
        .{
            .indexed = ">a\nACGT\n",
            .fasta = ">a\nACGG\n",
            .findings =
            \\INVALID {s}: 1 error in 1 code, 0 warnings in 0 codes; 0 of 1 record with errors, 0 with warnings
            \\error [pair.section_mismatch] at zfi offset 152: Index section differs from the FASTA. section=letters
            \\
            ,
            .summary = "examined 8 bytes, 2 lines, 1 record, 4 symbols; nucleotide alphabet chosen from 4 symbols; zfi index: 1 of 1 entry matched",
        },
        .{
            .indexed = ">a\nANCT\n",
            .fasta = ">a\nACNT\n",
            .findings =
            \\INVALID {s}: 1 error in 1 code, 0 warnings in 0 codes; 0 of 1 record with errors, 0 with warnings
            \\error [pair.section_mismatch] at zfi offset 200: Index section differs from the FASTA. section=n_runs
            \\
            ,
            .summary = "examined 8 bytes, 2 lines, 1 record, 4 symbols; nucleotide alphabet chosen from 4 symbols; zfi index: 1 of 1 entry matched",
        },
        .{
            .indexed = ">a\nAC\n>b\nGT\n>c\nT\n",
            .fasta = ">a\nAC\n>bb d\nGTTT\n",
            .findings =
            \\INVALID {s}: 4 errors in 4 codes, 0 warnings in 0 codes; 1 of 2 records with errors, 0 with warnings
            \\error [pair.record_missing_from_fasta] 1 record; first at zfi entry 3: Index entry has no FASTA record.
            \\error [pair.sequence_length_mismatch] 1 record; first at line 3 column 1, record 2 "bb": Indexed sequence length differs from the FASTA. indexed_length=2 observed_length=4
            \\error [pair.sequence_offset_mismatch] 1 record; first at line 3 column 1, record 2 "bb": Indexed sequence offset differs from the FASTA. indexed_offset=9 observed_offset=12
            \\error [pair.line_geometry_mismatch] 1 record; first at line 3 column 1, record 2 "bb": Indexed line layout differs from the FASTA. indexed_line_bases=2 indexed_line_bytes=3 indexed_layout=uniform observed_line_bases=4 observed_line_bytes=5 observed_layout=uniform
            \\
            ,
            .summary = "examined 17 bytes, 4 lines, 2 records, 6 symbols; nucleotide alphabet chosen from 6 symbols; zfi index: 2 of 3 entries matched",
        },
        .{
            .indexed = ">a\nACCC\nGGGGA\n",
            .fasta = ">a\nAC\n>b\nT\n>c\n",
            .findings =
            \\INVALID {s}: 3 errors in 3 codes, 1 warning in 1 code; 2 of 3 records with errors, 1 with warnings
            \\warning [fasta.empty_record] 1 record; first at line 5 column 1, record 3 "c": FASTA record contains no sequence symbols.
            \\error [pair.record_missing_from_index] 1 record; first at line 3 column 1, record 2 "b": FASTA record has no index entry.
            \\error [pair.sequence_length_mismatch] 1 record; first at line 1 column 1, record 1 "a": Indexed sequence length differs from the FASTA. indexed_length=9 observed_length=2
            \\error [pair.line_geometry_mismatch] 1 record; first at line 1 column 1, record 1 "a": Indexed line layout differs from the FASTA. indexed_line_bases=0 indexed_line_bytes=0 indexed_layout=side_table observed_line_bases=2 observed_line_bytes=3 observed_layout=uniform
            \\
            ,
            .summary = "examined 14 bytes, 5 lines, 3 records, 3 symbols; nucleotide alphabet chosen from 3 symbols; zfi index: 1 of 1 entry matched",
        },
        .{
            .format = .fai,
            .indexed = ">a\nAC\n>b\nGT\n>a\nTT\n",
            .fasta = ">b\nAC\n>a\nGT\n>a\nTT\n",
            .findings =
            \\INVALID {s}: 3 errors in 2 codes, 0 warnings in 0 codes; 3 of 3 records with errors, 0 with warnings
            \\error [fasta.duplicate_identifier] 1 record; first at line 5 column 2, record 3 "a": Identifier duplicates an earlier record. First defined at line 3 column 2.
            \\error [pair.sequence_offset_mismatch] 2 records; first at line 1 column 1, record 1 "b": Indexed sequence offset differs from the FASTA. indexed_offset=9 observed_offset=3
            \\
            ,
            .summary = "examined 18 bytes, 6 lines, 3 records, 6 symbols; nucleotide alphabet chosen from 6 symbols; fai index: 3 of 3 entries matched",
        },
        .{
            .format = .fai,
            .indexed = ">a\nAC\n>b\nGT\n",
            .fasta = ">a\nAC\n>c\nGT\n",
            .findings =
            \\INVALID {s}: 2 errors in 2 codes, 0 warnings in 0 codes; 1 of 2 records with errors, 0 with warnings
            \\error [pair.record_missing_from_index] 1 record; first at line 3 column 1, record 2 "c": FASTA record has no index entry.
            \\error [pair.record_missing_from_fasta] 1 record; first at fai entry 2 "b": Index entry has no FASTA record.
            \\
            ,
            .summary = "examined 12 bytes, 4 lines, 2 records, 4 symbols; nucleotide alphabet chosen from 4 symbols; fai index: 1 of 2 entries matched",
        },
        .{
            .indexed = ">a\nACGT\n>b\nG\n",
            .fasta = ">a\nACG\n>b\nGT\n",
            .findings =
            \\INVALID {s}: 5 errors in 3 codes, 0 warnings in 0 codes; 2 of 2 records with errors, 0 with warnings
            \\error [pair.sequence_length_mismatch] 2 records; first at line 1 column 1, record 1 "a": Indexed sequence length differs from the FASTA. indexed_length=4 observed_length=3
            \\error [pair.sequence_offset_mismatch] 1 record; first at line 3 column 1, record 2 "b": Indexed sequence offset differs from the FASTA. indexed_offset=11 observed_offset=10
            \\error [pair.line_geometry_mismatch] 2 records; first at line 1 column 1, record 1 "a": Indexed line layout differs from the FASTA. indexed_line_bases=4 indexed_line_bytes=5 indexed_layout=uniform observed_line_bases=3 observed_line_bytes=4 observed_layout=uniform
            \\
            ,
            .summary = "examined 13 bytes, 4 lines, 2 records, 5 symbols; nucleotide alphabet chosen from 5 symbols; zfi index: 2 of 2 entries matched",
        },
        .{
            .indexed = ">a\nACGT\nAC\n",
            .fasta = ">a\nAC\nACGT\n",
            .findings =
            \\INVALID {s}: 1 error in 1 code, 1 warning in 1 code; 1 of 1 record with errors, 1 with warnings
            \\warning [format.inconsistent_wrapping] 1 record; first at line 3 column 1, record 1 "a": Sequence line width differs from the record's wrap width. expected_width=2 actual_width=4
            \\error [pair.line_geometry_mismatch] 1 record; first at line 1 column 1, record 1 "a": Indexed line layout differs from the FASTA. indexed_line_bases=4 indexed_line_bytes=5 indexed_layout=uniform observed_line_bases=2 observed_line_bytes=3 observed_layout=side_table
            \\
            ,
            .summary = "examined 11 bytes, 3 lines, 1 record, 6 symbols; nucleotide alphabet chosen from 6 symbols; zfi index: 1 of 1 entry matched",
        },
        .{
            .indexed = ">a\nAC\nACGT\nA\n",
            .fasta = ">a\nAC\nACG\nAA\n",
            .findings =
            \\INVALID {s}: 2 errors in 2 codes, 1 warning in 1 code; 1 of 1 record with errors, 1 with warnings
            \\warning [format.inconsistent_wrapping] 1 record; first at line 3 column 1, record 1 "a": Sequence line width differs from the record's wrap width. expected_width=2 actual_width=3
            \\error [pair.section_mismatch] at zfi offset 240: Index section differs from the FASTA. section=letters
            \\error [pair.side_table_mismatch] 1 record; first at line 1 column 1, record 1 "a": Indexed side table differs from the FASTA's lines. indexed_entries=3 observed_entries=3 entry=2
            \\
            ,
            .summary = "examined 13 bytes, 4 lines, 1 record, 7 symbols; nucleotide alphabet chosen from 7 symbols; zfi index: 1 of 1 entry matched",
        },
    };
    for (cases) |case| {
        const suffix = if (case.format == .zfi) ".zfi" else ".fai";
        const path = try writeFastaArtifact(allocator, "validate-index-mismatch", case.fasta);
        defer deletePair(allocator, path, suffix);
        if (case.format == .zfi) {
            try std.testing.expectEqual(case.fasta.len, case.indexed.len);
            try writeZfi(allocator, path, case.indexed);
        } else {
            var fai = std.Io.Writer.Allocating.init(allocator);
            _ = try main.indexer.scanFaiData(allocator, case.indexed, &fai.writer);
            try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{path}), .data = fai.written() });
        }
        const expected = try std.fmt.allocPrint(allocator, "{s}complete: {s}\n", .{ try std.mem.replaceOwned(u8, allocator, case.findings, "{s}", path), case.summary });
        try expectCliResult(allocator, &.{ ZFASTA_BIN, "validate", "--index", path }, 1, expected, "");
        try expectCliResult(allocator, &.{ ZFASTA_BIN, "validate", try std.fmt.allocPrint(allocator, "--index={s}{s}", .{ path, suffix }), path }, 1, expected, "");
    }
}

test "[failure] - [validate repair]: a blocked repair reports its output as aborted on stdout and stderr" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    const input = try writeFastaArtifact(allocator, "validate-blocked-json", "junk\n>a\nACGT\n");
    defer std.Io.Dir.cwd().deleteFile(io, input) catch {};
    const output = try std.fmt.allocPrint(allocator, "{s}.out", .{input});
    defer std.Io.Dir.cwd().deleteFile(io, output) catch {};
    const result = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ ZFASTA_BIN, "validate", "--error-format=json", "--json", "--fix", "-o", output, input } });
    try std.testing.expectEqual(std.process.Child.Term{ .exited = 1 }, result.term);
    for ([_][]const u8{ result.stdout, result.stderr }) |envelope| {
        const parsed = try std.json.parseFromSlice(std.json.Value, allocator, envelope, .{});
        try std.testing.expectEqualStrings("repair.blocked", parsed.value.object.get("failure").?.object.get("primary").?.object.get("code").?.string);
        const outputs = parsed.value.object.get("outputs").?.array.items;
        const file = for (outputs) |entry| {
            if (std.mem.eql(u8, entry.object.get("destination").?.string, "file")) break entry.object;
        } else return error.TestUnexpectedResult;
        try std.testing.expectEqualStrings("aborted", file.get("state").?.string);
    }
    try std.testing.expectError(error.FileNotFound, std.Io.Dir.cwd().statFile(io, output, .{}));
}

test "[failure] - [validate repair]: a directory output fails before the scan, from a file or stdin" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const input = try writeFastaArtifact(allocator, "validate-directory-output", ">a\nAC GT\n");
    defer std.Io.Dir.cwd().deleteFile(io, input) catch {};
    const output = try std.fmt.allocPrint(allocator, "{s}.out", .{input});
    try std.Io.Dir.cwd().createDirPath(io, output);
    defer std.Io.Dir.cwd().deleteDir(io, output) catch {};
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "validate", "--fix", "-o", output, input }, .@"io.invalid_path");
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "validate", "--fix", "-o", output, "-" }, .@"io.invalid_path");
}

test "[cli] - [validate index]: a changed name table is reported at its first block that differs" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    var data: std.ArrayList(u8) = .empty;
    const count = 13_000;
    for (0..count) |i| try data.print(allocator, ">q{d}\nAC\n", .{i});
    var file = try support.ZfiFile.create(allocator, "validate-index-table", data.items);
    defer file.remove();
    const table = file.section("NAME").?;
    const start = @intFromPtr(table.ptr) - @intFromPtr(file.bytes.ptr);
    const intact = try allocator.dupe(u8, table);
    const last = (table.len - 1) / 512;
    const blocks_in_one_read = 128;
    try std.testing.expectEqual(blocks_in_one_read, last);
    for ([_][2]usize{ .{ 0, 0 }, .{ 1, 1 }, .{ 1, last }, .{ last, last } }) |blocks| {
        for (blocks) |block| {
            const slots = table[512 * block + 8 .. @min(512 * (block + 1), table.len)];
            const held = for (0..slots.len / 4) |slot| {
                if (std.mem.readInt(u32, slots[4 * slot ..][0..4], .little) != 0) break slots[4 * slot ..][0..4];
            } else unreachable;
            held[3] ^= 0x80;
            if (blocks[0] == blocks[1]) break;
        }
        for (blocks) |block| file.sealNameBlock(block);
        try file.save();
        @memcpy(table, intact);
        try expectCliResult(allocator, &.{ ZFASTA_BIN, "validate", "--index", file.fasta_path }, 1, try std.fmt.allocPrint(allocator,
            \\INVALID {s}: 1 error in 1 code, 0 warnings in 0 codes; 0 of {d} records with errors, 0 with warnings
            \\error [pair.section_mismatch] at zfi offset {d}: Index section differs from the FASTA. section=name_table
            \\complete: examined {d} bytes, {d} lines, {d} records, {d} symbols; nucleotide alphabet chosen from {d} symbols; zfi index: {d} of {d} entries matched
            \\
        , .{ file.fasta_path, count, start + 512 * blocks[0], data.items.len, 2 * count, count, 2 * count, 2 * count, count, count }), "");
    }
}

test "[property] - [validate index]: a name table needs only the first record with bases of a name, or of two names with one hash" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const one_hash = [_][]const u8{ "XDB0Y33", "ES1RJMDY" };
    try std.testing.expectEqual(std.hash.XxHash3.hash(0, one_hash[0]), std.hash.XxHash3.hash(0, one_hash[1]));
    const Kind = enum { repeated, repeated_after_empty, unnamed, unnamed_after_empty, one_hash, one_hash_repeated };
    for ([_]usize{ 40, 66_000 }) |count| {
        for (if (count == 40) std.enums.values(Kind) else &[_]Kind{ .repeated_after_empty, .unnamed_after_empty, .one_hash_repeated }) |kind| {
            errdefer std.debug.print("count={d} kind={t}\n", .{ count, kind });
            var data: std.ArrayList(u8) = .empty;
            var indexed: u32 = 0;
            var first: u32 = 0;
            for (0..count) |i| {
                const name: ?[]const u8 = if (i % 3 != 1) null else switch (kind) {
                    .repeated, .repeated_after_empty => "x",
                    .unnamed, .unnamed_after_empty => "",
                    .one_hash => if (i == 1) one_hash[0] else if (i == 25) one_hash[1] else null,
                    .one_hash_repeated => one_hash[i / 3 % 2],
                };
                if (name) |text| try data.print(allocator, ">{s}\n", .{text}) else try data.print(allocator, ">n{d}\n", .{i});
                if (i < 6 and (kind == .repeated_after_empty or kind == .unnamed_after_empty)) continue;
                try data.appendSlice(allocator, "AC\n");
                indexed += 1;
                if (name != null and first == 0) first = indexed;
            }
            var file = try support.ZfiFile.create(allocator, "validate-index-first", data.items);
            defer file.remove();
            const table = file.section("NAME").?;
            const ordinals = std.math.ceilPowerOfTwoAssert(u32, indexed + 1) - 1;
            const place = for (0..table.len / 4) |place| {
                if (place % 128 > 1 and std.mem.readInt(u32, table[4 * place ..][0..4], .little) & ordinals == first) break 4 * place;
            } else unreachable;
            for ([_]enum { intact, another_name, no_name }{ .intact, .another_name, .no_name }) |change| {
                switch (change) {
                    .intact => {},
                    .another_name => if (count == 40) {
                        table[place + 3] ^= 0x80;
                    } else continue,
                    .no_name => @memset(table[place..][0..4], 0),
                }
                file.sealNameBlock(place / 512);
                try file.save();
                for ([_][]const u8{ "", "2000", "4000000" }) |limit| {
                    if (limit.len != 0 and (count != 40 or kind == .one_hash or kind == .one_hash_repeated)) continue;
                    const options: []const []const u8 = if (limit.len == 0) &.{} else &.{ "--max-name-memory", limit };
                    const result = try std.process.run(allocator, io, .{ .argv = try std.mem.concat(allocator, []const u8, &.{ &.{ ZFASTA_BIN, "validate", "--index" }, options, &.{file.fasta_path} }) });
                    const is_stopped = limit.len == 4;
                    try std.testing.expect(std.mem.find(u8, result.stdout, if (is_stopped) "\nincomplete: examined " else "\ncomplete: examined ") != null);
                    const settles = !is_stopped and (limit.len == 0 or kind != .repeated_after_empty);
                    try std.testing.expectEqual(change != .intact and settles, std.mem.find(u8, result.stdout, "[pair.section_mismatch]") != null);
                }
            }
        }
    }
}

test "[cli] - [validate index]: an identifier too long for any index is counted and the scan goes on" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const data = try std.mem.concat(allocator, u8, &.{ ">a\nAC\n>", "N" ** 70_000, "\nAC\n>b\nGT\n" });
    const path = try writeFastaArtifact(allocator, "validate-index-long-name", data);
    defer std.Io.Dir.cwd().deleteFile(io, path) catch {};
    const fai_path = try std.fmt.allocPrint(allocator, "{s}.fai", .{path});
    try std.Io.Dir.cwd().writeFile(io, .{ .sub_path = fai_path, .data = "a\t2\t3\t2\t3\n" });
    defer std.Io.Dir.cwd().deleteFile(io, fai_path) catch {};
    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    const result = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ ZFASTA_BIN, "validate", "--json", "--index", path } });
    try std.testing.expectEqual(std.process.Child.Term{ .exited = 1 }, result.term);
    const validation = (try std.json.parseFromSlice(std.json.Value, allocator, result.stdout, .{})).value.object.get("validation").?.object;
    try std.testing.expectEqualStrings("complete", validation.get("completion").?.string);
    var seen_long = false;
    var seen_missing = false;
    for (validation.get("codes").?.array.items) |code| {
        const name = code.object.get("code").?.string;
        if (std.mem.eql(u8, name, "fasta.identifier_too_long")) seen_long = true;
        if (std.mem.eql(u8, name, "pair.record_missing_from_index")) {
            seen_missing = true;
            try std.testing.expectEqualStrings("3", code.object.get("first").?.object.get("record").?.string);
            try std.testing.expectEqualStrings("1", code.object.get("occurrences").?.string);
        }
    }
    try std.testing.expect(seen_long and seen_missing);
}

test "[cli] - [validate repair]: replacing an output keeps its permissions" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const input = try writeFastaArtifact(allocator, "validate-mode-input", ">a\nAC GT\n");
    defer std.Io.Dir.cwd().deleteFile(io, input) catch {};
    const output = try writeFastaArtifact(allocator, "validate-mode-output", "previous\n");
    defer std.Io.Dir.cwd().deleteFile(io, output) catch {};
    {
        const file = try std.Io.Dir.cwd().openFile(io, output, .{});
        defer file.close(io);
        try file.setPermissions(io, .fromMode(0o600));
    }
    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    const result = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ ZFASTA_BIN, "validate", "--fix", "-o", output, input } });
    try std.testing.expectEqual(std.process.Child.Term{ .exited = 0 }, result.term);
    try std.testing.expectEqualStrings(">a\nACGT\n", try readTestFile(allocator, output));
    try std.testing.expectEqual(@as(std.posix.mode_t, 0o600), (try std.Io.Dir.cwd().statFile(io, output, .{})).permissions.toMode() & 0o777);
}

test "[cli] - [validate index]: needs a file and a loadable index" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    try expectCliResult(allocator, &.{ ZFASTA_BIN, "validate", "--index", "-" }, 1, "", "error [usage.option_requires] validate: An option prerequisite is missing. option=index required=fasta_file\nhint: Correct the command arguments; use --help for accepted options.\n");

    const unindexed = try writeFastaArtifact(allocator, "validate-index-none", ">a\nAC\n");
    defer std.Io.Dir.cwd().deleteFile(io, unindexed) catch {};
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "validate", "--index", unindexed }, .@"index.not_found");

    const stale = try writeFastaArtifact(allocator, "validate-index-stale", ">a\nACGT\n");
    defer deletePair(allocator, stale, ".zfi");
    try writeZfi(allocator, stale, ">a\nAC\n");
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "validate", "--index", stale }, .@"index.source_size_mismatch");

    var damaged = try support.ZfiFile.create(allocator, "validate-index-damaged", ">a\nACGT\n>b\nGG\n");
    defer damaged.remove();
    damaged.section("RECS").?[16] ^= 1;
    try damaged.save();
    var threaded = std.Io.Threaded.init(allocator, .{});
    defer threaded.deinit();
    const result = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ ZFASTA_BIN, "validate", "--index", "--error-format=json", damaged.fasta_path } });
    try std.testing.expectEqual(std.process.Child.Term{ .exited = 1 }, result.term);
    try std.testing.expectEqualStrings(try std.fmt.allocPrint(allocator,
        \\INTERRUPTED {s}: no findings
        \\interrupted: examined 14 bytes, 4 lines, 2 records (1 completed), 6 symbols; nucleotide alphabet chosen from 6 symbols; zfi index: 1 of 1 entry matched
        \\
    , .{damaged.fasta_path}), result.stdout);
    try support.expectDiagnostic(allocator, result.stderr, .@"index.checksum_mismatch");
    damaged.section("RECS").?[16] ^= 1;
    for ([_]*const [4]u8{ "NAME", "LETT", "NRUN" }) |tag| {
        const section = damaged.section(tag).?;
        section[section.len - 1] ^= 1;
        try damaged.save();
        section[section.len - 1] ^= 1;
        const later = try std.process.run(allocator, threaded.io(), .{ .argv = &.{ ZFASTA_BIN, "validate", "--index", "--error-format=json", damaged.fasta_path } });
        try std.testing.expectEqual(std.process.Child.Term{ .exited = 1 }, later.term);
        try std.testing.expect(std.mem.startsWith(u8, later.stdout, "INTERRUPTED"));
        try support.expectDiagnostic(allocator, later.stderr, .@"index.checksum_mismatch");
    }
    try support.expectCliFailureCode(allocator, &.{ ZFASTA_BIN, "validate", "--index=zig-cache/test-artifacts/definitely-missing.zfi", stale }, .@"io.file_not_found");

    const hint = "\nhint: Correct the command arguments; use --help for accepted options.\n";
    try expectCliResult(allocator, &.{ ZFASTA_BIN, "validate", "--index=sample.idx", stale }, 1, "", "error [usage.invalid_option_value] validate: Invalid option value. option=index expected=index_path value=\"sample.idx\"" ++ hint);
    try expectCliResult(allocator, &.{ ZFASTA_BIN, "validate", "--index=", stale }, 1, "", "error [usage.invalid_option_value] validate: Invalid option value. option=index expected=index_path value=\"\"" ++ hint);
    try expectCliResult(allocator, &.{ ZFASTA_BIN, "validate", "--index", "--index=sample.fai", stale }, 1, "", "error [usage.repeated_option] validate: This option cannot be repeated. option=index" ++ hint);
}
