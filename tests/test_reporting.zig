//! Renderer output, byte identity, limits, and failure delivery checks.

const std = @import("std");

const diagnostics = @import("diagnostics");
const reporting = @import("reporting");

const testing = std.testing;

fn object(value: std.json.Value, name: []const u8) std.json.Value {
    return value.object.get(name).?;
}

const LONG_CAUSE = error.@"\x01\x01\x01\x01\x01\x01\x01\x01\x01\x01\x01\x01\x01\x01\x01\x01\x01\x01\x01\x01\x01\x01\x01\x01\x01\x01\x01\x01\x01\x01\x01\x01long_error_name";

fn largest(comptime T: type, preview: diagnostics.Preview) T {
    if (T == diagnostics.Preview) return preview;
    if (T == diagnostics.Cause) return .{ .zig = LONG_CAUSE };
    if (T == diagnostics.Arguments) return .initFull();
    if (T == diagnostics.Measurement) return .{ .at_least = std.math.maxInt(u128) };
    if (T == diagnostics.TempAttempts) {
        var attempts: T = .{};
        for (0..diagnostics.TEMP_ATTEMPT_LIMIT) |_| attempts.append(largest(diagnostics.TempAttempt, preview));
        attempts.truncated = true;
        return attempts;
    }
    if (T == diagnostics.Eof) return .{ .delimiter = .{ .delimiter = 255, .observed_bytes = .{ .at_least = std.math.maxInt(u128) } } };
    if (T == diagnostics.Blocker) return .{ .content_before_header = largest(diagnostics.Preamble, preview) };
    return switch (@typeInfo(T)) {
        .void => {},
        .bool => true,
        .int => |integer| if (integer.signedness == .signed) std.math.minInt(T) else std.math.maxInt(T),
        .optional => |optional| largest(optional.child, preview),
        .array => @splat(1),
        .@"enum" => |enumeration| blk: {
            comptime var longest = enumeration.fields[0];
            inline for (enumeration.fields) |member| {
                if (member.name.len > longest.name.len) longest = member;
            }
            break :blk @enumFromInt(longest.value);
        },
        .@"struct" => blk: {
            var value: T = undefined;
            inline for (std.meta.fields(T)) |member| @field(value, member.name) = largest(member.type, preview);
            break :blk value;
        },
        else => @compileError("add a bounded renderer fixture for " ++ @typeName(T)),
    };
}

const BrokenWriter = struct {
    writer: std.Io.Writer,
    calls: usize = 0,

    fn drain(writer: *std.Io.Writer, data: []const []const u8, splat: usize) std.Io.Writer.Error!usize {
        _ = data;
        _ = splat;
        const self: *BrokenWriter = @fieldParentPtr("writer", writer);
        self.calls += 1;
        return error.WriteFailed;
    }
};

test "[unit] - [reporting]: file output states distinguish abort from staging and publication" {
    inline for (.{ .not_started, .staged, .aborted, .published, .streaming, .unknown }, [_][]const u8{ "not_started", "staged", "aborted", "published", "streaming", "unknown" }) |state, expected| {
        var failure: diagnostics.Failure = undefined;
        failure.reset(.index);
        try testing.expectEqual(error.Io, failure.fail(.{ .details = .{ .@"io.write_failed" = {} }, .stage = .write }));
        failure.outputs.file.state = state;
        var buffer: [reporting.JSON_BYTES_LIMIT]u8 = undefined;
        var writer = std.Io.Writer.fixed(&buffer);
        try reporting.writeJson(&writer, &failure, .{});
        var parsed = try std.json.parseFromSlice(std.json.Value, testing.allocator, writer.buffered(), .{});
        defer parsed.deinit();
        try testing.expectEqualStrings(expected, object(object(parsed.value, "outputs").array.items[1], "state").string);
    }
}

test "[unit] - [reporting]: machine facts preserve wide values and publication state" {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    failure.sources.set(.fasta, .{ .kind = .path, .label = .{ .borrowed = "sample.fa" } });
    failure.sources.set(.zfi, .{ .kind = .path, .label = .{ .borrowed = "sample.fa" }, .suffix = .zfi });
    failure.deferFailure(.{
        .details = .{ .@"index.source_size_mismatch" = .{ .stored_bytes = 9007199254740993, .actual_bytes = 0 } },
        .stage = .parse,
        .at = .{ .source = .zfi, .location = .{ .offset = 0 } },
        .related = .{ .source = .fasta },
    });
    failure.work_complete = true;
    failure.outputs.file.state = .published;
    failure.addSecondary(.{ .details = .{ .@"io.flush_failed" = {} }, .stage = .flush, .at = .{ .source = .stderr }, .cause = .{ .native = .{ .domain = .posix_errno, .number = 32 } } });
    var buffer: [reporting.JSON_BYTES_LIMIT]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try reporting.writeJson(&writer, &failure, .{ .version = "0.3.5", .accepted = true });

    try testing.expectEqual(@as(u8, '\n'), writer.buffered()[writer.end - 1]);
    var parsed = try std.json.parseFromSlice(std.json.Value, testing.allocator, writer.buffered(), .{});
    defer parsed.deinit();
    const envelope = parsed.value;
    try testing.expect(envelope.object.get("schema_version") == null);
    try testing.expectEqualStrings("0.5.0-1", object(envelope, "catalog_revision").string);
    try testing.expectEqualStrings("0.3.5", object(object(envelope, "producer"), "version").string);
    try testing.expect(!object(envelope, "accepted").bool);
    try testing.expect(object(object(envelope, "operation"), "work_complete").bool);
    try testing.expect(!object(object(envelope, "operation"), "complete").bool);
    try testing.expect(object(envelope, "validation") == .null);
    const primary = object(object(envelope, "failure"), "primary");
    try testing.expectEqualStrings("index.source_size_mismatch", object(primary, "code").string);
    try testing.expectEqualStrings("9007199254740993", object(object(primary, "data"), "stored_bytes").string);
    try testing.expectEqualStrings("0", object(object(primary, "data"), "actual_bytes").string);
    try testing.expectEqualStrings("0", object(object(primary, "location"), "offset").string);
    try testing.expect(object(object(primary, "location"), "line") == .null);
    try testing.expectEqualStrings("published", object(object(envelope, "outputs").array.items[1], "state").string);
    const sources = object(envelope, "sources").array.items;
    try testing.expectEqual(@as(usize, 3), sources.len);
    try testing.expectEqualStrings("sample.fa.zfi", object(object(sources[1], "label"), "value").string);
    try testing.expect(object(sources[2], "kind") == .null);
    try testing.expectEqualStrings("rebuild_index", object(object(envelope, "action"), "id").string);
}

test "[edge] - [reporting]: opaque bytes and lower bounds retain their identity" {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    const preview = failure.retainPrefix("bad\xff\x00", .{ .at_least = std.math.maxInt(u64) }, 256);
    failure.sources.set(.names, .{ .kind = .path, .label = .{ .retained = preview }, .suffix = .fai });
    failure.deferFailure(.{ .details = .{ .@"request.sequence_not_found" = .{ .lookup_scope = .retained_matches, .index_source = .zfi, .identifier = preview } }, .stage = .resolve, .at = .{ .source = .names } });
    var buffer: [reporting.JSON_BYTES_LIMIT]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try reporting.writeJson(&writer, &failure, .{});
    var parsed = try std.json.parseFromSlice(std.json.Value, testing.allocator, writer.buffered(), .{});
    defer parsed.deinit();
    const label = object(object(parsed.value, "sources").array.items[1], "label");
    try testing.expectEqualStrings("base64", object(label, "encoding").string);
    try testing.expectEqualStrings("YmFk/wA=", object(label, "value").string);
    try testing.expectEqualStrings("18446744073709551619", object(label, "observed_bytes_min").string);
    try testing.expect(label.object.get("original_bytes") == null);
}

test "[unit] - [reporting]: text escapes names and supplies observed size facts" {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    failure.sources.set(.zfi, .{ .kind = .path, .label = .{ .borrowed = "a\n\xff\"\\" } });
    failure.deferFailure(.{ .details = .{ .@"index.source_size_mismatch" = .{ .stored_bytes = 35, .actual_bytes = 36 } }, .stage = .parse, .at = .{ .source = .zfi, .location = .{ .offset = 8 } } });
    var buffer: [reporting.TEXT_BYTES_LIMIT]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try reporting.writeText(&writer, &failure);
    try testing.expectEqualStrings("error [index.source_size_mismatch] get: \"a\\x0a\\xff\\\"\\\\\" offset=8: Index source size differs from the FASTA size. stored_bytes=35 actual_bytes=36\nhint: Rebuild the index after confirming the intended FASTA input.\n", writer.buffered());
}

test "[edge] - [reporting]: a long path keeps its end, in whole characters" {
    const directory = "/a/folder/with/a/long/name/caf\u{e9}/";
    const Case = struct { path: []const u8, text: []const u8, json: []const u8 };
    const cases = [_]Case{
        .{ .path = "x" ** 44, .text = "\"" ++ "x" ** 44 ++ ".zfi\"", .json = "x" ** 44 ++ ".zfi" },
        .{ .path = "y" ++ "x" ** 44, .text = "...\"" ++ "x" ** 44 ++ ".zfi\" (49 bytes)", .json = "x" ** 44 ++ ".zfi" },
        .{ .path = directory ++ "z" ** 38 ++ ".fa", .text = "...\"\\xc3\\xa9/" ++ "z" ** 38 ++ ".fa.zfi\" (78 bytes)", .json = "\u{e9}/" ++ "z" ** 38 ++ ".fa.zfi" },
        .{ .path = directory ++ "z" ** 39 ++ ".fa", .text = "...\"/" ++ "z" ** 39 ++ ".fa.zfi\" (79 bytes)", .json = "/" ++ "z" ** 39 ++ ".fa.zfi" },
        .{ .path = "\x01" ** 40, .text = "...\"" ++ "\\x01" ** 23 ++ ".zfi\" (44 bytes)", .json = "\x01" ** 40 ++ ".zfi" },
    };
    for (cases) |case| {
        var failure: diagnostics.Failure = undefined;
        failure.reset(.get);
        failure.sources.set(.zfi, .{ .kind = .path, .label = .{ .borrowed = case.path }, .suffix = .zfi });
        failure.deferFailure(.{ .details = .{ .@"index.no_records" = .{ .format = .zfi } }, .stage = .parse, .at = .{ .source = .zfi } });
        var buffer: [reporting.JSON_BYTES_LIMIT]u8 = undefined;
        var writer = std.Io.Writer.fixed(&buffer);
        try reporting.writeText(&writer, &failure);
        const start = "error [index.no_records] get: ";
        try testing.expectEqualStrings(case.text, writer.buffered()[start.len..][0..case.text.len]);
        writer.end = 0;
        try reporting.writeJson(&writer, &failure, .{});
        var parsed = try std.json.parseFromSlice(std.json.Value, testing.allocator, writer.buffered(), .{});
        defer parsed.deinit();
        const label = object(object(parsed.value, "sources").array.items[1], "label");
        try testing.expectEqualStrings(case.json, object(label, "value").string);
        try testing.expectEqual(case.path.len + 4 != case.json.len, object(label, "truncated").bool);
    }
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    diagnostics.registerTemporaryPath(&failure, .name_spool, "/first" ++ "/t" ** 60 ++ "/last", "spool.tmp");
    try testing.expectEqualStrings("t" ++ "/t" ** 24 ++ "/last/spool.tmp", failure.sourceLabel(.name_spool).?);
}

test "[unit] - [reporting]: a hint shows the command with the path as the shell needs it" {
    const Case = struct { path: []const u8, kind: diagnostics.SourceKind = .path, shown: []const u8 };
    const cases = [_]Case{
        .{ .path = "dir/genome-1.fa", .shown = "dir/genome-1.fa" },
        .{ .path = "my genome.fa", .shown = "'my genome.fa'" },
        .{ .path = "it's;rm.fa", .shown = "'it'\\''s;rm.fa'" },
        .{ .path = "$HOME/`x`.fa", .shown = "'$HOME/`x`.fa'" },
        .{ .path = "caf\u{e9}.fa", .shown = "FASTA" },
        .{ .path = "a\nb.fa", .shown = "FASTA" },
        .{ .path = "x" ** 512, .shown = "x" ** 512 },
        .{ .path = "x" ** 513, .shown = "FASTA" },
        .{ .path = "'" ** 512, .shown = "'" ++ "'\\''" ** 512 ++ "'" },
        .{ .path = "", .shown = "FASTA" },
        .{ .path = "stdin", .kind = .stream, .shown = "FASTA" },
    };
    for (cases) |case| {
        inline for (.{
            .{ diagnostics.Details{ .@"index.not_found" = .{ .zfi_source = .zfi, .fai_source = .fai } }, "Make one with: z-fasta index " },
            .{ diagnostics.Details{ .@"index.source_mtime_in_future" = .{ .source_mtime_ns = 2, .clock_ns = 1 } }, "Use a .zfi, which works with any date: z-fasta index " },
            .{ diagnostics.Details{ .@"repair.blocked" = .{ .blocker = .{ .comment_line = {} }, .repair_policy = .preserve_symbols } }, "Take the comment lines out of the records first: awk '/^>/ { r = 1 } !r || !/^;/' " },
            .{ diagnostics.Details{ .@"index.unsupported_version" = .{ .found_version = 2, .supported_version = 3 } }, "Another version of z-fasta wrote it. Make it again with: z-fasta index " },
            .{ diagnostics.Details{ .@"index.source_size_mismatch" = .{ .stored_bytes = 1, .actual_bytes = 2 } }, "If this is the right FASTA, make its index again with: z-fasta index " },
        }) |hint| {
            var failure: diagnostics.Failure = undefined;
            failure.reset(.get);
            failure.sources.set(.fasta, .{ .kind = case.kind, .label = .{ .borrowed = case.path } });
            failure.sources.set(.zfi, .{ .kind = .path, .label = .{ .borrowed = case.path }, .suffix = .zfi });
            failure.sources.set(.fai, .{ .kind = .path, .label = .{ .borrowed = case.path }, .suffix = .fai });
            failure.deferFailure(.{ .details = hint[0], .stage = .open });
            var buffer: [reporting.TEXT_BYTES_LIMIT]u8 = undefined;
            const line = try hintOf(&failure, &buffer);
            try testing.expect(std.mem.startsWith(u8, line, hint[1]));
            try testing.expectEqualStrings(case.shown, line[hint[1].len..]);
        }
    }
}

test "[unit] - [reporting]: a common mistake has a hint of its own" {
    const Case = struct { details: diagnostics.Details, hint: []const u8, path: []const u8 = "a.fa" };
    const cases = [_]Case{
        .{ .details = .{ .@"io.file_not_found" = {} }, .hint = "Check the name and the folder." },
        .{ .details = .{ .@"io.invalid_path" = .{ .reason = .directory } }, .hint = "Name a file, not a folder." },
        .{ .details = .{ .@"io.invalid_path" = .{ .reason = .not_regular_file } }, .hint = "Name a file on disk. Only validate and stats read a pipe." },
        .{ .details = .{ .@"io.invalid_path" = .{ .reason = .too_long } }, .hint = "Look at the file and the cause named above." },
        .{ .details = .{ .@"input.unsupported_format" = .{ .detected = .gzip } }, .hint = "Decompress it first: gunzip -k a.fa.gz", .path = "a.fa.gz" },
        .{ .details = .{ .@"input.unsupported_format" = .{ .detected = .gzip } }, .hint = "Decompress it first, for example with gunzip." },
        .{ .details = .{ .@"index.initial_header_required" = .{ .byte = '@' } }, .hint = "A FASTA starts with '>'. This file starts with '@', as FASTQ does." },
        .{ .details = .{ .@"index.initial_header_required" = .{ .byte = 0xEF } }, .hint = "Make a copy without the byte-order mark: z-fasta validate --fix -o clean.fa a.fa" },
        .{ .details = .{ .@"index.initial_header_required" = .{ .byte = 'L' } }, .hint = "A FASTA starts with '>', and this file does not." },
        .{ .details = .{ .@"index.no_indexable_records" = {} }, .hint = "No header has sequence after it. If the lines end in CR alone, change that first: tr '\\r' '\\n' < a.fa" },
        .{ .details = .{ .@"index.sequence_line_too_long" = .{ .field = .line_bases, .observed = .{ .exact = 1 << 32 }, .limit = (1 << 32) - 1, .width_role = .index_geometry, .format = .zfi } }, .hint = "Wrap the lines first: z-fasta validate --fix -o wrapped.fa a.fa" },
        .{ .details = .{ .@"fasta.no_records" = {} }, .hint = "The file has no line that starts with '>'." },
        .{ .details = .{ .@"request.end_before_start" = .{ .start = 5, .end = 2 } }, .hint = "Give the smaller number first." },
        .{ .details = .{ .@"usage.unknown_command" = .{} }, .hint = "The commands are index, get, stats, and validate." },
        .{ .details = .{ .@"usage.missing_argument" = .{ .argument = .request_source } }, .hint = "Say what to get: names or regions, --names FILE, or --bed FILE." },
        .{ .details = .{ .@"usage.missing_argument" = .{ .argument = .fasta_path } }, .hint = "Correct the command arguments; use --help for accepted options." },
        .{ .details = .{ .@"usage.option_requires" = .{ .option = .fix, .required = .output } }, .hint = "Name the copy, as in --fix -o clean.fa." },
        .{ .details = .{ .@"usage.invalid_option_value" = .{ .option = .sequence_type, .expected = .sequence_type } }, .hint = "Use auto, dna, rna, protein, or any." },
        .{ .details = .{ .@"repair.output_is_input" = .{ .input = .fasta, .output = .output, .comparison = .lexical_path } }, .hint = "Give the copy another name." },
        .{ .details = .{ .@"repair.blocked" = .{ .blocker = .{ .sequence_header_marker = {} }, .repair_policy = .preserve_symbols } }, .hint = "If a header is joined to the line before it, give it a line of its own: awk '!/^>/ { gsub(/>/, \"\\n>\") } 1' a.fa" },
    };
    for (cases) |case| {
        errdefer std.debug.print("{s}\n", .{@tagName(case.details)});
        var failure: diagnostics.Failure = undefined;
        failure.reset(.index);
        failure.sources.set(.fasta, .{ .kind = .path, .label = .{ .borrowed = case.path } });
        failure.deferFailure(.{ .details = case.details, .stage = .open });
        var buffer: [reporting.TEXT_BYTES_LIMIT]u8 = undefined;
        try testing.expectEqualStrings(case.hint, try hintOf(&failure, &buffer));
    }
}

test "[unit] - [reporting]: a hint names no command for an index that z-fasta index would not write" {
    for ([_]diagnostics.SourceId{ .zfi, .fai }) |named| {
        for ([_]diagnostics.Details{
            .{ .@"index.unsupported_version" = .{ .found_version = 2, .supported_version = 3 } },
            .{ .@"index.source_size_mismatch" = .{ .stored_bytes = 1, .actual_bytes = 2 } },
        }) |details| {
            var failure: diagnostics.Failure = undefined;
            failure.reset(.validate);
            failure.sources.set(.fasta, .{ .kind = .path, .label = .{ .borrowed = "a.fa" } });
            failure.sources.set(.zfi, .{ .kind = .path, .label = .{ .borrowed = "a.fa" }, .suffix = if (named == .zfi) .none else .zfi });
            failure.sources.set(.fai, .{ .kind = .path, .label = .{ .borrowed = "a.fa" }, .suffix = if (named == .fai) .none else .fai });
            failure.deferFailure(.{ .details = details, .stage = .open });
            var buffer: [reporting.TEXT_BYTES_LIMIT]u8 = undefined;
            try testing.expectEqualStrings("Rebuild the index after confirming the intended FASTA input.", try hintOf(&failure, &buffer));
        }
    }
}

fn hintOf(failure: *const diagnostics.Failure, buffer: []u8) ![]const u8 {
    var writer = std.Io.Writer.fixed(buffer);
    try reporting.writeText(&writer, failure);
    const text = writer.buffered();
    return text[std.mem.find(u8, text, "\nhint: ").? + "\nhint: ".len .. text.len - 1];
}

test "[unit] - [reporting]: requested metrics stay strings and acceptance is supplied by the caller" {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    failure.succeed();
    var buffer: [reporting.JSON_BYTES_LIMIT]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try reporting.writeJson(&writer, &failure, .{ .accepted = true, .metrics = .{ .region_count = 1, .total_bases = 0, .elapsed_ns = std.math.maxInt(u64) } });
    var parsed = try std.json.parseFromSlice(std.json.Value, testing.allocator, writer.buffered(), .{});
    defer parsed.deinit();
    try testing.expectEqualStrings("summary", object(parsed.value, "kind").string);
    try testing.expect(object(parsed.value, "accepted").bool);
    try testing.expect(object(parsed.value, "failure") == .null);
    const metrics = object(parsed.value, "metrics");
    try testing.expectEqualStrings("1", object(metrics, "region_count").string);
    try testing.expectEqualStrings("0", object(metrics, "total_bases").string);
    try testing.expectEqualStrings("18446744073709551615", object(metrics, "elapsed_ns").string);
    writer.end = 0;
    try reporting.writeJson(&writer, &failure, .{});
    var rejected = try std.json.parseFromSlice(std.json.Value, testing.allocator, writer.buffered(), .{});
    defer rejected.deinit();
    try testing.expect(!object(rejected.value, "accepted").bool);
}

test "[property] - [reporting]: every code fits both budgets with full sources and secondaries" {
    @setEvalBranchQuota(100000);
    var failure: diagnostics.Failure = undefined;
    var preview_bytes: [diagnostics.PREVIEW_BYTES]u8 = @splat(1);
    var json_buffer: [reporting.JSON_BYTES_LIMIT]u8 = undefined;
    var text_buffer: [reporting.TEXT_BYTES_LIMIT]u8 = undefined;
    inline for (std.meta.fields(diagnostics.Details)) |member| {
        failure.reset(.validate);
        const preview = failure.retainPrefix(&preview_bytes, .{ .exact = std.math.maxInt(u64) }, 256);
        for (std.enums.values(diagnostics.SourceId)) |id| {
            failure.sources.set(id, .{ .kind = .path, .label = .{ .retained = preview }, .suffix = .zfi });
        }
        const reference = largest(diagnostics.Reference, preview);
        const diagnostic: diagnostics.Diagnostic = .{
            .details = @unionInit(diagnostics.Details, member.name, largest(member.type, preview)),
            .stage = .compare_source,
            .at = reference,
            .related = reference,
            .cause = .{ .zig = LONG_CAUSE },
        };
        failure.deferFailure(diagnostic);
        failure.addSecondary(diagnostic);
        failure.addSecondary(diagnostic);
        failure.addSecondary(diagnostic);
        failure.outputs = largest(diagnostics.Outputs, preview);
        var json_writer = std.Io.Writer.fixed(&json_buffer);
        try reporting.writeJson(&json_writer, &failure, .{ .version = "12345678901234567890123456789012", .metrics = largest(reporting.GetMetrics, preview) });
        var parsed = try std.json.parseFromSlice(std.json.Value, testing.allocator, json_writer.buffered(), .{});
        defer parsed.deinit();
        const primary = object(object(parsed.value, "failure"), "primary");
        try testing.expectEqualStrings(member.name, object(primary, "code").string);
        try testing.expectEqual(std.enums.values(diagnostics.SourceId).len, object(parsed.value, "sources").array.items.len);
        try testing.expect(object(object(parsed.value, "failure"), "secondary_truncated").bool);
        var text_writer = std.Io.Writer.fixed(&text_buffer);
        reporting.writeText(&text_writer, &failure) catch |err| {
            std.debug.print("text budget exceeded for {s}\n", .{member.name});
            return err;
        };
        for (text_writer.buffered()) |byte| try testing.expect(byte == '\n' or (byte >= 32 and byte < 127));
        try testing.expect(std.mem.indexOf(u8, text_writer.buffered(), " ;") == null);
    }
}

test "[edge] - [reporting]: typed exceptional encodings retain read kind and blocker facts" {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.validate);
    failure.deferFailure(.{ .details = .{ .@"io.unexpected_eof" = .{ .delimiter = .{ .delimiter = 9, .observed_bytes = .{ .at_least = 9007199254740993 } } } }, .stage = .read });
    failure.addSecondary(.{ .details = .{ .@"index.unsupported_version" = .{ .found_version = 2, .supported_version = 1 } }, .stage = .parse });
    failure.addSecondary(.{ .details = .{ .@"repair.blocked" = .{ .blocker = .{ .content_before_header = .{ .content_bytes = .{ .at_least = 9007199254740993 } } }, .repair_policy = .preserve_symbols } }, .stage = .scan });
    var buffer: [reporting.JSON_BYTES_LIMIT]u8 = undefined;
    var writer = std.Io.Writer.fixed(&buffer);
    try reporting.writeJson(&writer, &failure, .{});
    var parsed = try std.json.parseFromSlice(std.json.Value, testing.allocator, writer.buffered(), .{});
    defer parsed.deinit();
    const result = object(parsed.value, "failure");
    const eof = object(object(result, "primary"), "data");
    try testing.expectEqualStrings("delimiter", object(eof, "read_kind").string);
    try testing.expectEqual(@as(i64, 9), object(eof, "delimiter").integer);
    try testing.expectEqualStrings("9007199254740993", object(eof, "observed_bytes_min").string);
    const version = object(object(result, "secondary").array.items[0], "data");
    try testing.expectEqual(@as(i64, 1), object(version, "supported_versions").array.items[0].integer);
    const repair = object(object(result, "secondary").array.items[1], "data");
    try testing.expectEqualStrings("fasta.content_before_header", object(repair, "reason_code").string);
    try testing.expectEqualStrings("9007199254740993", object(object(repair, "blocker"), "content_bytes_min").string);
    try testing.expectEqualStrings("preserve_symbols", object(repair, "repair_policy").string);
}

test "[failure] - [reporting]: writes and late flush fail once without changing the original result" {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    failure.deferFailure(.{ .details = .{ .@"resource.out_of_memory" = .{ .allocation_role = .records } }, .stage = .allocate });
    var small: [8]u8 = undefined;
    var broken: BrokenWriter = .{ .writer = .{ .buffer = &small, .vtable = &.{ .drain = BrokenWriter.drain } } };
    try testing.expectError(error.WriteFailed, reporting.writeJson(&broken.writer, &failure, .{}));
    try testing.expectEqual(@as(usize, 1), broken.calls);
    try testing.expect(broken.writer.end > 0);
    broken.calls = 0;
    broken.writer.end = 0;
    try testing.expectError(error.WriteFailed, reporting.writeText(&broken.writer, &failure));
    try testing.expectEqual(@as(usize, 1), broken.calls);

    var buffer: [reporting.JSON_BYTES_LIMIT]u8 = undefined;
    broken = .{ .writer = .{ .buffer = &buffer, .vtable = &.{ .drain = BrokenWriter.drain } } };
    try reporting.writeJson(&broken.writer, &failure, .{});
    try testing.expectEqual(@as(usize, 0), broken.calls);
    try testing.expectError(error.WriteFailed, broken.writer.flush());
    try testing.expectEqual(@as(usize, 1), broken.calls);
    try testing.expect(failure.primary().?.code() == .@"resource.out_of_memory");
    try testing.expect(failure.secondary_len == 0 and !failure.complete);
}

test "[edge] - [reporting]: bootstrap messages fit fixed storage and return broken delivery" {
    for (std.enums.values(reporting.Bootstrap)) |reason| {
        var buffer: [256]u8 = undefined;
        var writer = std.Io.Writer.fixed(&buffer);
        try reporting.writeBootstrap(&writer, reason);
        try testing.expect(writer.end > 0);
        var tiny: [1]u8 = undefined;
        var broken = std.Io.Writer.fixed(&tiny);
        try testing.expectError(error.WriteFailed, reporting.writeBootstrap(&broken, reason));
    }
}

test "[edge] - [reporting]: UTF-8 and invalid bytes remain distinct with disabled previews" {
    var failure: diagnostics.Failure = undefined;
    var buffer: [reporting.JSON_BYTES_LIMIT]u8 = undefined;
    for ([_][]const u8{ "bad\xc3\xbf\n", "bad\xff\n", "" }, [_][]const u8{ "utf8", "base64", "utf8" }, [_][]const u8{ "bad\xc3\xbf\n", "YmFk/wo=", "" }) |bytes, encoding, expected| {
        failure.reset(.validate);
        const preview = failure.retain(bytes, 256);
        failure.deferFailure(.{ .details = .{ .@"fasta.duplicate_identifier" = .{ .identifier = preview } }, .stage = .scan });
        var writer = std.Io.Writer.fixed(&buffer);
        try reporting.writeJson(&writer, &failure, .{});
        var parsed = try std.json.parseFromSlice(std.json.Value, testing.allocator, writer.buffered(), .{});
        defer parsed.deinit();
        const identifier = object(object(object(object(parsed.value, "failure"), "primary"), "data"), "identifier");
        try testing.expectEqualStrings(encoding, object(identifier, "encoding").string);
        try testing.expectEqualStrings(expected, object(identifier, "value").string);
        try testing.expect(!object(identifier, "truncated").bool);
    }
    failure.reset(.validate);
    const disabled = failure.retainPrefix("", .{ .exact = 9007199254740993 }, 0);
    failure.deferFailure(.{ .details = .{ .@"fasta.duplicate_identifier" = .{ .identifier = disabled } }, .stage = .scan });
    var writer = std.Io.Writer.fixed(&buffer);
    try reporting.writeJson(&writer, &failure, .{});
    var parsed = try std.json.parseFromSlice(std.json.Value, testing.allocator, writer.buffered(), .{});
    defer parsed.deinit();
    const identifier = object(object(object(object(parsed.value, "failure"), "primary"), "data"), "identifier");
    try testing.expectEqualStrings("", object(identifier, "value").string);
    try testing.expectEqualStrings("9007199254740993", object(identifier, "original_bytes").string);
    try testing.expect(object(identifier, "truncated").bool);
}
