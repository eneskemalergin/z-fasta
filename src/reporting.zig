//! Renders a `Failure` as text or as one NDJSON object, and a validation report inside that
//! object or as text. Never allocates or flushes; a failed write is returned and the original
//! failure is left unchanged. Opaque bytes are escaped: `"` and `\` take a backslash, other
//! printable ASCII stays, and every other byte becomes `\xHH`. A producer `version` must be
//! trusted UTF-8 of at most 32 bytes.

const std = @import("std");
const diagnostics = @import("diagnostics");

pub const TEXT_BYTES_LIMIT = 4096;
pub const JSON_BYTES_LIMIT = 16384;

pub const GetMetrics = struct { region_count: u64, total_bases: u64, elapsed_ns: u64 };

pub const Options = struct {
    version: ?[]const u8 = null,
    accepted: bool = false,
    metrics: ?GetMetrics = null,
    validation: ?*const Validation = null,
    stats: ?Body = null,
};

pub const Body = struct {
    context: *const anyopaque,
    write: *const fn (*const anyopaque, *std.json.Stringify) std.Io.Writer.Error!void,
};

pub const Validation = struct {
    completion: Completion,
    strict: bool,
    alphabet: diagnostics.AlphabetPolicy,
    max_header_bytes: u64,
    convention: ?diagnostics.Convention,
    examined: Examined,
    records_with_errors: u64,
    records_with_warnings: u64,
    findings: []const Finding,
    invalid_symbols: *const [256]u64,
    name_budget_stop: ?BudgetStop = null,
    index: ?IndexComparison = null,
    copy: ?Copy = null,

    pub const Completion = enum { complete, incomplete, interrupted };
    pub const Outcome = enum { clean, warnings, invalid, incomplete };
    pub const CheckState = enum { passed, warnings, failed, incomplete };
    const CHECKS = [_]diagnostics.Category{ .structure, .identifiers, .alphabet, .format };
    pub const Examined = struct { bytes: u64 = 0, lines: u64 = 0, records: u64 = 0, records_completed: u64 = 0, symbols: u64 = 0 };
    const Totals = struct { errors: u64 = 0, warnings: u64 = 0 };
    pub const BudgetStop = struct { budget_bytes: u64, stopped_at_record: u64 };
    pub const IndexComparison = struct { format: diagnostics.Format, entries: u64, matched: u64, omitted_duplicates: u64 };
    pub const Copy = struct {
        wrap_width: u64,
        records_rewrapped: u64 = 0,
        crlf_lines_changed: u64 = 0,
        blank_lines_removed: u64 = 0,
        lines_stripped_of_whitespace: u64 = 0,
        byte_order_mark_removed: bool = false,
        final_newline_added: bool = false,
    };

    pub fn codes(self: *const Validation, severity: diagnostics.Severity) u64 {
        var count: u64 = 0;
        for (self.findings) |finding| {
            if (finding.occurrences != 0 and diagnostics.metadata(finding.code).severity == severity) count += 1;
        }
        return count;
    }

    pub fn totals(self: *const Validation, category: ?diagnostics.Category) Totals {
        var result: Totals = .{};
        for (self.findings) |finding| {
            const metadata = diagnostics.metadata(finding.code);
            if (category != null and metadata.category != category.?) continue;
            switch (metadata.severity) {
                .@"error" => result.errors += finding.occurrences,
                .warning => result.warnings += finding.occurrences,
            }
        }
        return result;
    }

    pub fn outcome(self: *const Validation) Outcome {
        const all = self.totals(null);
        if (all.errors != 0) return .invalid;
        if (self.completion != .complete) return .incomplete;
        return if (all.warnings != 0) .warnings else .clean;
    }

    pub fn check(self: *const Validation, category: diagnostics.Category) CheckState {
        if (self.completion == .interrupted) return .incomplete;
        if (category == .identifiers and self.name_budget_stop != null) return .incomplete;
        const found = self.totals(category);
        if (found.errors != 0) return .failed;
        return if (found.warnings != 0) .warnings else .passed;
    }
};

pub const Finding = struct {
    code: diagnostics.Code,
    occurrences: u64 = 0,
    records: u64 = 0,
    first: ?Occurrence = null,
};

pub const Occurrence = struct {
    details: diagnostics.Details,
    at: diagnostics.Reference,
    related: ?diagnostics.Reference = null,
    identifier: ?Identifier = null,
};

pub const Identifier = struct {
    bytes: [diagnostics.PREVIEW_BYTES]u8,
    len: u16,
    original_bytes: u64,

    pub fn init(identifier: []const u8) Identifier {
        var value: Identifier = .{ .bytes = undefined, .len = @intCast(@min(identifier.len, diagnostics.PREVIEW_BYTES)), .original_bytes = identifier.len };
        @memcpy(value.bytes[0..value.len], identifier[0..value.len]);
        return value;
    }

    pub fn slice(self: *const Identifier) []const u8 {
        return self.bytes[0..self.len];
    }
};

pub const Bootstrap = enum { argv_oom, invalid_format };

pub fn writeBootstrap(writer: *std.Io.Writer, reason: Bootstrap) std.Io.Writer.Error!void {
    const code: diagnostics.Code = switch (reason) {
        .argv_oom => .@"resource.out_of_memory",
        .invalid_format => .@"usage.invalid_option_value",
    };
    try writer.print("error [{s}]: {s}\n", .{ @tagName(code), switch (reason) {
        .argv_oom => "Out of memory while reading command arguments.",
        .invalid_format => "Use --error-format=text or --error-format=json.",
    } });
}

pub fn writeJson(writer: *std.Io.Writer, failure: *const diagnostics.Failure, options: Options) std.Io.Writer.Error!void {
    if (options.version) |version| {
        std.debug.assert(version.len <= 32 and std.unicode.utf8ValidateSlice(version));
    }
    var json: std.json.Stringify = .{ .writer = writer };
    try json.beginObject();
    try field(&json, "catalog_revision", "0.5.0-1");
    try json.objectField("producer");
    try json.beginObject();
    try field(&json, "name", "z-fasta");
    try field(&json, "version", options.version);
    try json.endObject();
    try field(&json, "kind", if (failure.has_primary) "failure" else "summary");
    try json.objectField("operation");
    try json.beginObject();
    try field(&json, "name", @tagName(failure.operation));
    try field(&json, "complete", failure.complete);
    try field(&json, "work_complete", failure.work_complete);
    try json.endObject();
    try field(&json, "accepted", options.accepted and failure.complete and !failure.has_primary);
    try json.objectField("validation");
    if (options.validation) |validation| try jsonValidation(&json, failure, validation) else try json.write(null);
    if (options.stats) |stats| {
        try json.objectField("stats");
        try stats.write(stats.context, &json);
    }
    try json.objectField("sources");
    try json.beginArray();
    const sources = sourceMask(failure);
    for (std.enums.values(diagnostics.SourceId)) |id| {
        if (sources & (@as(u16, 1) << @intFromEnum(id)) == 0) continue;
        try json.beginObject();
        try field(&json, "id", @tagName(id));
        if (failure.sources.get(id)) |source| {
            try field(&json, "kind", @tagName(source.kind));
            try json.objectField("label");
            var label_buffer: [SOURCE_LABEL_BYTES]u8 = undefined;
            const label = sourceLabel(failure, id, &label_buffer);
            try writeOpaque(&json, label.bytes, label.original, label.lower_bound, label.truncated);
        } else {
            try field(&json, "kind", null);
            try field(&json, "label", null);
        }
        try json.endObject();
    }
    try json.endArray();
    try json.objectField("failure");
    if (failure.primary()) |primary| {
        try json.beginObject();
        try json.objectField("primary");
        try jsonDiagnostic(&json, failure, primary);
        try json.objectField("secondary");
        try json.beginArray();
        for (failure.secondaryItems()) |secondary| try jsonDiagnostic(&json, failure, &secondary);
        try json.endArray();
        try field(&json, "secondary_truncated", failure.secondary_truncated);
        try json.endObject();
    } else try json.write(null);
    try json.objectField("outputs");
    try json.beginArray();
    inline for (std.meta.fields(diagnostics.Outputs)) |output| {
        try json.beginObject();
        try field(&json, "destination", output.name);
        try jsonStructFields(&json, failure, @field(failure.outputs, output.name));
        try json.endObject();
    }
    try json.endArray();
    try json.objectField("metrics");
    if (options.metrics) |metrics| try jsonValue(&json, failure, metrics) else try json.write(null);
    try json.objectField("action");
    if (failure.primary()) |primary| {
        try json.beginObject();
        try field(&json, "id", @tagName(diagnostics.metadata(primary.code()).action));
        try jsonField(&json, failure, "source", actionSource(primary));
        try json.endObject();
    } else try json.write(null);
    try json.endObject();
    try writer.writeByte('\n');
}

pub fn writeText(writer: *std.Io.Writer, failure: *const diagnostics.Failure) std.Io.Writer.Error!void {
    const primary = failure.primary() orelse return;
    try textDiagnostic(writer, failure, primary, "error");
    for (failure.secondaryItems()) |secondary| try textDiagnostic(writer, failure, &secondary, "secondary");
    if (failure.secondary_truncated) try writer.writeAll("Further secondary failures were omitted.\n");
    try writer.writeAll("hint: ");
    try textHint(writer, failure, primary);
    try writer.writeByte('\n');
}

pub fn writeValidationText(writer: *std.Io.Writer, failure: *const diagnostics.Failure, validation: *const Validation) std.Io.Writer.Error!void {
    const all = validation.totals(null);
    try writer.writeAll(switch (validation.outcome()) {
        .incomplete => if (validation.completion == .interrupted) "INTERRUPTED " else "INCOMPLETE ",
        .invalid => "INVALID ",
        .warnings => "WARNINGS ",
        .clean => "OK ",
    });
    try writeEscapedBytes(writer, failure.sourceLabel(.fasta) orelse "input");
    if (all.errors + all.warnings == 0) {
        try writer.writeAll(": no findings\n");
    } else {
        const error_codes = validation.codes(.@"error");
        const warning_codes = validation.codes(.warning);
        try writer.print(": {d} error{s} in {d} code{s}, {d} warning{s} in {d} code{s}; {d} of {d} record{s} with errors, {d} with warnings\n", .{ all.errors, plural(all.errors), error_codes, plural(error_codes), all.warnings, plural(all.warnings), warning_codes, plural(warning_codes), validation.records_with_errors, validation.examined.records, plural(validation.examined.records), validation.records_with_warnings });
    }
    for (validation.findings) |finding| {
        if (finding.occurrences != 0) try textFinding(writer, failure, finding);
    }
    const examined = validation.examined;
    try writer.print("{s}: examined {d} byte{s}, {d} line{s}, {d} record{s}", .{ @tagName(validation.completion), examined.bytes, plural(examined.bytes), examined.lines, plural(examined.lines), examined.records, plural(examined.records) });
    if (examined.records_completed != examined.records) try writer.print(" ({d} completed)", .{examined.records_completed});
    try writer.print(", {d} symbol{s}; ", .{ examined.symbols, plural(examined.symbols) });
    if (validation.alphabet.sample) |sample| {
        try writer.print("{s} alphabet chosen from {d} symbol{s}", .{ @tagName(validation.alphabet.alphabet), sample.symbols, plural(sample.symbols) });
    } else try writer.print("{s} alphabet", .{@tagName(validation.alphabet.alphabet)});
    if (validation.name_budget_stop) |stop| try writer.print("; duplicate check stopped at record {d} at its {d}-byte name budget", .{ stop.stopped_at_record, stop.budget_bytes });
    if (validation.index) |index| {
        try writer.print("; {s} index: {d} of {d} entr{s} matched", .{ @tagName(index.format), index.matched, index.entries, if (index.entries == 1) "y" else "ies" });
        if (index.omitted_duplicates != 0) try writer.print(", {d} later duplicate{s} not indexed", .{ index.omitted_duplicates, plural(index.omitted_duplicates) });
    }
    try writer.writeByte('\n');
    if (validation.copy) |*copy| try textCopy(writer, copy);
}

fn textCopy(writer: *std.Io.Writer, copy: *const Validation.Copy) std.Io.Writer.Error!void {
    try writer.writeAll("copy wrapped at ");
    try writer.printInt(copy.wrap_width, 10, .lower, .{});
    var separator: []const u8 = ": ";
    for ([_]struct { u64, []const u8, []const u8 }{
        .{ copy.records_rewrapped, "record", "rewrapped" },
        .{ copy.crlf_lines_changed, "line", "changed from CRLF to LF" },
        .{ copy.blank_lines_removed, "blank line", "removed" },
        .{ copy.lines_stripped_of_whitespace, "line", "stripped of whitespace" },
    }) |change| {
        const count, const what, const done = change;
        if (count == 0) continue;
        try writer.writeAll(separator);
        try writer.printInt(count, 10, .lower, .{});
        for ([_][]const u8{ " ", what, plural(count), " ", done }) |word| try writer.writeAll(word);
        separator = ", ";
    }
    for ([_]bool{ copy.byte_order_mark_removed, copy.final_newline_added }, [_][]const u8{ "byte-order mark removed", "final newline added" }) |happened, change| {
        if (!happened) continue;
        try writer.writeAll(separator);
        try writer.writeAll(change);
        separator = ", ";
    }
    try writer.writeAll(if (separator[0] == ':') ": no changes\n" else "\n");
}

fn escapedLen(byte: u8) usize {
    return switch (byte) {
        '"', '\\' => 2,
        0x20...0x21, 0x23...0x5b, 0x5d...0x7e => 1,
        else => 4,
    };
}

pub fn writeEscapedBytes(writer: *std.Io.Writer, bytes: []const u8) std.Io.Writer.Error!void {
    for (bytes) |byte| switch (escapedLen(byte)) {
        1 => try writer.writeByte(byte),
        2 => {
            try writer.writeByte('\\');
            try writer.writeByte(byte);
        },
        else => try writer.print("\\x{x:0>2}", .{byte}),
    };
}

const SOURCE_LABEL_BYTES = 48;
const COMMAND_PATH_BYTES = 512;
const CAUSE_PREFIX_BYTES = 32;

fn field(json: *std.json.Stringify, name: []const u8, value: anytype) std.Io.Writer.Error!void {
    try json.objectField(name);
    try json.write(value);
}

fn jsonField(json: *std.json.Stringify, failure: *const diagnostics.Failure, comptime name: []const u8, value: anytype) std.Io.Writer.Error!void {
    if (@TypeOf(value) == ?diagnostics.Measurement) {
        if (value) |present| try jsonField(json, failure, name, present) else try field(json, name, null);
    } else if (@TypeOf(value) == u32 and std.mem.eql(u8, name, "symbols")) {
        try jsonField(json, failure, name, @as(u64, value));
    } else if (@TypeOf(value) == diagnostics.Measurement) {
        switch (value) {
            .exact => |number| {
                try jsonNamedValue(json, failure, name, number);
            },
            .at_least => |number| {
                try jsonNamedValue(json, failure, name ++ "_min", number);
            },
        }
    } else {
        try jsonNamedValue(json, failure, name, value);
    }
}

fn jsonNamedValue(json: *std.json.Stringify, failure: *const diagnostics.Failure, name: []const u8, value: anytype) std.Io.Writer.Error!void {
    try json.objectField(name);
    try jsonValue(json, failure, value);
}

fn jsonStructFields(json: *std.json.Stringify, failure: *const diagnostics.Failure, value: anytype) std.Io.Writer.Error!void {
    inline for (std.meta.fields(@TypeOf(value))) |member| {
        if (!std.mem.eql(u8, member.name, "reserved")) {
            try jsonField(json, failure, member.name, @field(value, member.name));
        }
    }
}

fn jsonValue(json: *std.json.Stringify, failure: *const diagnostics.Failure, value: anytype) std.Io.Writer.Error!void {
    const T = @TypeOf(value);
    if (T == diagnostics.Preview) {
        try writeOpaque(json, failure.preview(value), value.original_bytes, value.length_kind == .at_least, value.truncated);
    } else if (T == diagnostics.Cause) {
        try json.beginObject();
        switch (value) {
            .zig => |err| {
                try field(json, "domain", "zig");
                try json.objectField("name");
                const name = @errorName(err);
                try writeOpaque(json, name[0..@min(name.len, CAUSE_PREFIX_BYTES)], name.len, false, name.len > CAUSE_PREFIX_BYTES);
            },
            .native => |native| {
                try field(json, "domain", @tagName(native.domain));
                try field(json, "number", native.number);
            },
        }
        try json.endObject();
    } else if (T == diagnostics.Arguments) {
        try json.beginArray();
        for (std.enums.values(diagnostics.Argument)) |argument| {
            if (value.contains(argument)) try json.write(@tagName(argument));
        }
        try json.endArray();
    } else if (T == diagnostics.TempAttempts) {
        try json.beginObject();
        try json.objectField("entries");
        try json.beginArray();
        for (value.items()) |attempt| try jsonValue(json, failure, attempt);
        try json.endArray();
        try field(json, "truncated", value.truncated);
        try json.endObject();
    } else if (T == diagnostics.Eof) {
        try json.beginObject();
        try field(json, "read_kind", @tagName(value));
        switch (value) {
            inline else => |facts| try jsonStructFields(json, failure, facts),
        }
        try json.endObject();
    } else if (T == diagnostics.Version) {
        try json.beginObject();
        try field(json, "found_version", value.found_version);
        try json.objectField("supported_versions");
        try json.beginArray();
        try json.write(value.supported_version);
        try json.endArray();
        try json.endObject();
    } else if (T == diagnostics.IndexDiscovery) {
        try json.beginObject();
        try field(json, "attempted_formats", [_][]const u8{ "zfi", "fai" });
        try json.objectField("attempted_sources");
        try json.write([_]diagnostics.SourceId{ value.zfi_source, value.fai_source });
        try json.endObject();
    } else if (T == diagnostics.RepairBlock) {
        try json.beginObject();
        try field(json, "reason_code", @tagName(value.blocker.code()));
        try json.objectField("blocker");
        switch (value.blocker) {
            inline else => |facts| try jsonValue(json, failure, facts),
        }
        try field(json, "repair_policy", @tagName(value.repair_policy));
        try json.endObject();
    } else if (T == diagnostics.Measurement) {
        try json.beginObject();
        switch (value) {
            .exact => |number| try jsonField(json, failure, "exact", number),
            .at_least => |number| try jsonField(json, failure, "at_least", number),
        }
        try json.endObject();
    } else switch (@typeInfo(T)) {
        .void => {
            try json.beginObject();
            try json.endObject();
        },
        .int => |integer| {
            if (integer.bits > 32) {
                var buffer: [40]u8 = undefined;
                try json.write(std.fmt.bufPrint(&buffer, "{d}", .{value}) catch unreachable);
            } else try json.write(value);
        },
        .optional => if (value) |present| try jsonValue(json, failure, present) else try json.write(null),
        .@"struct" => {
            try json.beginObject();
            try jsonStructFields(json, failure, value);
            try json.endObject();
        },
        .array => |array| {
            if (array.child != u8) @compileError("diagnostic arrays must declare their encoding");
            try writeOpaque(json, &value, value.len, false, false);
        },
        .@"enum", .bool => try json.write(value),
        else => @compileError("diagnostic type requires an explicit JSON encoding: " ++ @typeName(T)),
    }
}

pub fn writeIdentifier(json: *std.json.Stringify, bytes: []const u8) std.Io.Writer.Error!void {
    const shown = bytes[0..@min(bytes.len, diagnostics.PREVIEW_BYTES)];
    return writeOpaque(json, shown, bytes.len, false, shown.len != bytes.len);
}

fn writeOpaque(json: *std.json.Stringify, bytes: []const u8, original: u128, lower_bound: bool, truncated: bool) std.Io.Writer.Error!void {
    std.debug.assert(bytes.len <= diagnostics.PREVIEW_BYTES);
    const utf8 = std.unicode.utf8ValidateSlice(bytes);
    try json.beginObject();
    try field(json, "encoding", if (utf8) "utf8" else "base64");
    try json.objectField("value");
    if (utf8) {
        try json.write(bytes);
    } else {
        var buffer: [std.base64.standard.Encoder.calcSize(diagnostics.PREVIEW_BYTES)]u8 = undefined;
        try json.write(std.base64.standard.Encoder.encode(&buffer, bytes));
    }
    try field(json, "truncated", truncated);
    try json.objectField(if (lower_bound) "observed_bytes_min" else "original_bytes");
    var number: [39]u8 = undefined;
    try json.write(std.fmt.bufPrint(&number, "{d}", .{original}) catch unreachable);
    try json.endObject();
}

fn jsonValidation(json: *std.json.Stringify, failure: *const diagnostics.Failure, validation: *const Validation) std.Io.Writer.Error!void {
    try json.beginObject();
    try field(json, "outcome", @tagName(validation.outcome()));
    try field(json, "completion", @tagName(validation.completion));
    try json.objectField("policy");
    try json.beginObject();
    try field(json, "strict", validation.strict);
    try jsonNamedValue(json, failure, "alphabet", validation.alphabet);
    try jsonNamedValue(json, failure, "max_header_bytes", validation.max_header_bytes);
    try jsonNamedValue(json, failure, "header_convention", validation.convention);
    try json.endObject();
    try json.objectField("checks");
    try json.beginObject();
    inline for (Validation.CHECKS) |category| try field(json, @tagName(category), @tagName(validation.check(category)));
    if (validation.index != null) try field(json, "index_match", @tagName(validation.check(.index_match)));
    try json.endObject();
    try jsonNamedValue(json, failure, "examined", validation.examined);
    const all = validation.totals(null);
    try json.objectField("findings");
    try json.beginObject();
    try jsonNamedValue(json, failure, "errors", all.errors);
    try jsonNamedValue(json, failure, "warnings", all.warnings);
    try jsonNamedValue(json, failure, "error_codes", validation.codes(.@"error"));
    try jsonNamedValue(json, failure, "warning_codes", validation.codes(.warning));
    try json.endObject();
    try json.objectField("categories");
    try json.beginObject();
    inline for (Validation.CHECKS) |category| try jsonNamedValue(json, failure, @tagName(category), validation.totals(category));
    if (validation.index != null) try jsonNamedValue(json, failure, "index_match", validation.totals(.index_match));
    try json.endObject();
    try jsonNamedValue(json, failure, "name_budget", validation.name_budget_stop);
    try jsonNamedValue(json, failure, "index", validation.index);
    try jsonNamedValue(json, failure, "copy", validation.copy);
    try jsonNamedValue(json, failure, "records_with_errors", validation.records_with_errors);
    try jsonNamedValue(json, failure, "records_with_warnings", validation.records_with_warnings);
    try json.objectField("codes");
    try json.beginArray();
    for (validation.findings) |finding| {
        if (finding.occurrences == 0) continue;
        const metadata = diagnostics.metadata(finding.code);
        try json.beginObject();
        try field(json, "code", metadata.name);
        try field(json, "category", @tagName(metadata.category));
        try field(json, "severity", @tagName(metadata.severity));
        try field(json, "unit", @tagName(metadata.unit));
        try jsonNamedValue(json, failure, "occurrences", finding.occurrences);
        try jsonNamedValue(json, failure, "records", finding.records);
        try json.objectField("first");
        if (finding.first) |first| {
            try json.beginObject();
            try jsonStructFields(json, failure, first.at.location);
            try jsonNamedValue(json, failure, "record", first.at.record);
            try json.objectField("identifier");
            if (first.identifier) |identifier| {
                try writeOpaque(json, identifier.slice(), identifier.original_bytes, false, identifier.len != identifier.original_bytes);
            } else try json.write(null);
            try json.objectField("related");
            if (first.related) |related| {
                try json.beginObject();
                try jsonStructFields(json, failure, related.location);
                try jsonNamedValue(json, failure, "record", related.record);
                try json.endObject();
            } else try json.write(null);
            try json.objectField("data");
            if (first.details == .@"fasta.duplicate_identifier") {
                try json.beginObject();
                try json.objectField("identifier");
                if (first.identifier) |identifier| {
                    try writeOpaque(json, identifier.slice(), identifier.original_bytes, false, identifier.len != identifier.original_bytes);
                } else try json.write(null);
                try json.endObject();
            } else try jsonDetails(json, failure, first.details);
            try json.endObject();
        } else try json.write(null);
        try json.endObject();
    }
    try json.endArray();
    try json.objectField("invalid_symbols");
    try json.beginArray();
    for (validation.invalid_symbols, 0..) |count, byte| {
        if (count == 0) continue;
        try json.beginObject();
        try field(json, "byte", @as(u8, @intCast(byte)));
        try jsonNamedValue(json, failure, "occurrences", count);
        try json.endObject();
    }
    try json.endArray();
    try json.endObject();
}

fn jsonReference(json: *std.json.Stringify, failure: *const diagnostics.Failure, reference: diagnostics.Reference) std.Io.Writer.Error!void {
    try json.beginObject();
    try jsonStructFields(json, failure, reference);
    try json.endObject();
}

fn jsonDiagnostic(json: *std.json.Stringify, failure: *const diagnostics.Failure, diagnostic: *const diagnostics.Diagnostic) std.Io.Writer.Error!void {
    const metadata = diagnostics.metadata(diagnostic.code());
    try json.beginObject();
    try field(json, "code", metadata.name);
    try field(json, "category", @tagName(metadata.category));
    try field(json, "severity", "error");
    try field(json, "kind", @tagName(metadata.kind));
    try field(json, "unit", @tagName(metadata.unit));
    try field(json, "stage", @tagName(diagnostic.stage));
    try jsonStructFields(json, failure, diagnostic.at);
    try json.objectField("related");
    try json.beginArray();
    if (diagnostic.related) |related| try jsonReference(json, failure, related);
    try json.endArray();
    try jsonField(json, failure, "cause", diagnostic.cause);
    try json.objectField("data");
    try jsonDetails(json, failure, diagnostic.details);
    try json.endObject();
}

fn jsonDetails(json: *std.json.Stringify, failure: *const diagnostics.Failure, details: diagnostics.Details) std.Io.Writer.Error!void {
    switch (details) {
        inline else => |facts| try jsonValue(json, failure, facts),
    }
}

const Label = struct { bytes: []const u8, original: u128, lower_bound: bool, truncated: bool };

fn sourceLabel(failure: *const diagnostics.Failure, id: diagnostics.SourceId, buffer: *[SOURCE_LABEL_BYTES]u8) Label {
    const source = failure.sources.get(id).?;
    const bytes = failure.sourceLabel(id).?;
    const original: u128 = switch (source.label) {
        .borrowed => bytes.len,
        .retained => |preview| preview.original_bytes,
    };
    const lower_bound = source.label == .retained and source.label.retained.length_kind == .at_least;
    const suffix = switch (source.suffix) {
        .none => "",
        .zfi => ".zfi",
        .fai => ".fai",
    };
    const shown_suffix = if (lower_bound) "" else suffix;
    var start = bytes.len -| (buffer.len - shown_suffix.len);
    if (start != 0) while (start < bytes.len and bytes[start] & 0xC0 == 0x80) : (start += 1) {};
    const end = bytes[start..];
    const count = end.len + shown_suffix.len;
    @memcpy(buffer[0..end.len], end);
    @memcpy(buffer[end.len..][0..shown_suffix.len], shown_suffix);
    const total = original + suffix.len;
    return .{ .bytes = buffer[0..count], .original = total, .lower_bound = lower_bound, .truncated = lower_bound or count != total };
}

fn referenceMask(reference: diagnostics.Reference) u16 {
    return if (reference.source) |id| @as(u16, 1) << @intFromEnum(id) else 0;
}

fn diagnosticMask(diagnostic: *const diagnostics.Diagnostic) u16 {
    var mask = referenceMask(diagnostic.at);
    if (diagnostic.related) |related| mask |= referenceMask(related);
    switch (diagnostic.details) {
        .@"index.not_found" => |facts| mask |= (@as(u16, 1) << @intFromEnum(facts.zfi_source)) | (@as(u16, 1) << @intFromEnum(facts.fai_source)),
        .@"request.sequence_not_found" => |facts| mask |= @as(u16, 1) << @intFromEnum(facts.index_source),
        .@"io.cleanup_failed" => |facts| mask |= @as(u16, 1) << @intFromEnum(facts.resource_role),
        .@"repair.output_is_input" => |facts| mask |= (@as(u16, 1) << @intFromEnum(facts.input)) | (@as(u16, 1) << @intFromEnum(facts.output)),
        .@"repair.output_identity_unknown" => |facts| mask |= (@as(u16, 1) << @intFromEnum(facts.input)) | (@as(u16, 1) << @intFromEnum(facts.output)),
        else => {},
    }
    if (actionSource(diagnostic)) |id| mask |= @as(u16, 1) << @intFromEnum(id);
    return mask;
}

fn sourceMask(failure: *const diagnostics.Failure) u16 {
    var mask = failure.sources.registered;
    if (failure.primary()) |primary| mask |= diagnosticMask(primary);
    for (failure.secondaryItems()) |secondary| mask |= diagnosticMask(&secondary);
    return mask;
}

fn actionSource(diagnostic: *const diagnostics.Diagnostic) ?diagnostics.SourceId {
    return switch (diagnostics.metadata(diagnostic.code()).action) {
        .make_index, .rebuild_index => .fasta,
        else => diagnostic.at.source,
    };
}

fn escaped(writer: *std.Io.Writer, bytes: []const u8) std.Io.Writer.Error!void {
    try writer.writeByte('"');
    try writeEscapedBytes(writer, bytes);
    try writer.writeByte('"');
}

fn textOpaque(writer: *std.Io.Writer, bytes: []const u8, original: u128, lower_bound: bool, truncated: bool) std.Io.Writer.Error!void {
    try escaped(writer, bytes);
    if (truncated) try writer.print(" ({s}{d} bytes)", .{ if (lower_bound) "at least " else "", original });
}

fn escapedPrefix(bytes: []const u8, width: usize) []const u8 {
    var escaped_bytes: usize = 0;
    for (bytes, 0..) |byte, index| {
        const cost = escapedLen(byte);
        if (escaped_bytes + cost > width) return bytes[0..index];
        escaped_bytes += cost;
    }
    return bytes;
}

fn escapedSuffix(bytes: []const u8, width: usize) []const u8 {
    var escaped_bytes: usize = 0;
    var start = bytes.len;
    while (start != 0) : (start -= 1) {
        escaped_bytes += escapedLen(bytes[start - 1]);
        if (escaped_bytes > width) break;
    }
    return bytes[start..];
}

fn textValue(writer: *std.Io.Writer, failure: *const diagnostics.Failure, value: anytype) std.Io.Writer.Error!void {
    const T = @TypeOf(value);
    if (T == diagnostics.Preview) {
        const bytes = failure.preview(value);
        const count = @min(bytes.len, 32);
        try textOpaque(writer, bytes[0..count], value.original_bytes, value.length_kind == .at_least, value.truncated or count != bytes.len);
    } else if (T == diagnostics.Cause) {
        switch (value) {
            .zig => |err| {
                const name = @errorName(err);
                const prefix = escapedPrefix(name[0..@min(name.len, CAUSE_PREFIX_BYTES)], CAUSE_PREFIX_BYTES);
                try textOpaque(writer, prefix, name.len, false, prefix.len != name.len);
            },
            .native => |native| try writer.print("{s}:{d}", .{ @tagName(native.domain), native.number }),
        }
    } else if (T == diagnostics.Arguments) {
        var separator: []const u8 = "";
        for (std.enums.values(diagnostics.Argument)) |argument| {
            if (value.contains(argument)) {
                try writer.print("{s}{s}", .{ separator, @tagName(argument) });
                separator = ",";
            }
        }
    } else if (T == diagnostics.TempAttempts) {
        for (value.items()) |attempt| {
            try writer.writeByte('(');
            try textValue(writer, failure, attempt);
            try writer.writeByte(')');
        }
        if (value.truncated) try writer.writeAll(" (further attempts omitted)");
    } else if (T == diagnostics.Measurement) {
        switch (value) {
            .exact => |number| try writer.print("{d}", .{number}),
            .at_least => |number| try writer.print("at least {d}", .{number}),
        }
    } else if (T == diagnostics.RepairBlock) {
        try writer.print("reason_code={s}", .{@tagName(value.blocker.code())});
        switch (value.blocker) {
            inline else => |facts| if (@TypeOf(facts) != void) {
                try writer.writeByte(' ');
                try textValue(writer, failure, facts);
            },
        }
        try writer.print(" repair_policy={s}", .{@tagName(value.repair_policy)});
    } else switch (@typeInfo(T)) {
        .void => {},
        .int => try writer.print("{d}", .{value}),
        .bool => try writer.writeAll(if (value) "true" else "false"),
        .@"enum" => try writer.writeAll(@tagName(value)),
        .optional => if (value) |present| try textValue(writer, failure, present) else try writer.writeAll("unknown"),
        .@"union" => switch (value) {
            inline else => |facts, tag| {
                try writer.print("{s} ", .{@tagName(tag)});
                try textValue(writer, failure, facts);
            },
        },
        .@"struct" => {
            var separator: []const u8 = "";
            inline for (std.meta.fields(T)) |member| {
                if (!std.mem.eql(u8, member.name, "reserved")) {
                    try writer.print("{s}{s}=", .{ separator, member.name });
                    if (comptime std.mem.eql(u8, member.name, "byte") or std.mem.eql(u8, member.name, "delimiter") or std.mem.eql(u8, member.name, "flags") or std.mem.eql(u8, member.name, "required_flag")) {
                        try writer.print("0x{x:0>2}", .{@field(value, member.name)});
                    } else try textValue(writer, failure, @field(value, member.name));
                    separator = " ";
                }
            }
        },
        .array => try escaped(writer, &value),
        else => @compileError("diagnostic type requires an explicit text encoding"),
    }
}

fn textReference(writer: *std.Io.Writer, failure: *const diagnostics.Failure, reference: diagnostics.Reference) std.Io.Writer.Error!void {
    if (reference.source) |id| {
        if (failure.sources.get(id) != null) {
            var buffer: [SOURCE_LABEL_BYTES]u8 = undefined;
            const label = sourceLabel(failure, id, &buffer);
            const shown = escapedSuffix(label.bytes, 2 * SOURCE_LABEL_BYTES);
            const shortened = label.truncated or shown.len != label.bytes.len;
            if (shortened) try writer.writeAll("...");
            try textOpaque(writer, shown, label.original, label.lower_bound, shortened);
        } else try writer.writeAll(@tagName(id));
    }
    if (reference.location.line) |line| try writer.print(":{d}", .{line});
    if (reference.location.column) |column| try writer.print(" column={d}", .{column});
    if (reference.location.offset) |offset| try writer.print(" offset={d}", .{offset});
    if (reference.record) |record| try writer.print(" record={d}", .{record});
    if (reference.request) |request| try writer.print(" request={d}", .{request});
}

fn textDiagnostic(writer: *std.Io.Writer, failure: *const diagnostics.Failure, diagnostic: *const diagnostics.Diagnostic, prefix: []const u8) std.Io.Writer.Error!void {
    try writer.print("{s} [{s}] {s}: ", .{ prefix, @tagName(diagnostic.code()), @tagName(failure.operation) });
    if (referenceMask(diagnostic.at) != 0 or diagnostic.at.location.offset != null or diagnostic.at.location.line != null or diagnostic.at.location.column != null or diagnostic.at.record != null or diagnostic.at.request != null) {
        try textReference(writer, failure, diagnostic.at);
        try writer.writeAll(": ");
    }
    try writer.writeAll(message(diagnostic.code()));
    try textDetails(writer, failure, diagnostic.details);
    var separator: []const u8 = if (hasFacts(diagnostic.details)) "; " else " ";
    if (diagnostic.related) |related| {
        try writer.print("{s}related: ", .{separator});
        try textReference(writer, failure, related);
        separator = "; ";
    }
    if (diagnostic.cause) |cause| {
        try writer.print("{s}cause=", .{separator});
        try textValue(writer, failure, cause);
    }
    try writer.writeByte('\n');
}

fn plural(count: u64) []const u8 {
    return if (count == 1) "" else "s";
}

fn textLocation(writer: *std.Io.Writer, reference: diagnostics.Reference) std.Io.Writer.Error!void {
    if (reference.location.line) |line| try writer.print("line {d}", .{line});
    if (reference.location.column) |column| try writer.print(" column {d}", .{column});
}

fn textFinding(writer: *std.Io.Writer, failure: *const diagnostics.Failure, finding: Finding) std.Io.Writer.Error!void {
    const metadata = diagnostics.metadata(finding.code);
    try writer.print("{s} [{s}]", .{ @tagName(metadata.severity), metadata.name });
    if (metadata.unit != .file) {
        try writer.print(" {d} {s}{s}", .{ finding.occurrences, @tagName(metadata.unit), plural(finding.occurrences) });
        if (metadata.unit != .record and finding.records != 0) try writer.print(" in {d} record{s}", .{ finding.records, plural(finding.records) });
    }
    const first = finding.first orelse {
        try writer.print(": {s}\n", .{message(finding.code)});
        return;
    };
    if (first.at.location.line != null) {
        try writer.writeAll(if (metadata.unit == .file) " at " else "; first at ");
        try textLocation(writer, first.at);
    }
    if (first.at.source == .zfi or first.at.source == .fai) {
        const index = @tagName(first.at.source.?);
        if (first.at.record) |record| try writer.print("; first at {s} entry {d}", .{ index, record }) else try writer.print(" at {s} offset {d}", .{ index, first.at.location.offset.? });
    } else if (first.at.record) |record| try writer.print(", record {d}", .{record});
    if (first.identifier) |identifier| {
        try writer.writeByte(' ');
        const shown = identifier.slice()[0..@min(identifier.len, 32)];
        try textOpaque(writer, shown, identifier.original_bytes, false, shown.len != identifier.original_bytes);
    }
    try writer.print(": {s}", .{message(finding.code)});
    switch (first.details) {
        .@"fasta.duplicate_identifier" => {},
        .@"sequence.invalid_symbol" => |facts| try writer.print(" byte=0x{x:0>2}", .{facts.byte}),
        else => try textDetails(writer, failure, first.details),
    }
    if (first.related) |related| {
        try writer.writeAll(" First defined at ");
        try textLocation(writer, related);
        try writer.writeByte('.');
    }
    try writer.writeByte('\n');
}

fn hasFacts(details: diagnostics.Details) bool {
    return switch (details) {
        inline else => |facts| @TypeOf(facts) != void,
    };
}

fn textDetails(writer: *std.Io.Writer, failure: *const diagnostics.Failure, details: diagnostics.Details) std.Io.Writer.Error!void {
    switch (details) {
        inline else => |facts| {
            if (@TypeOf(facts) != void) {
                try writer.writeByte(' ');
                try textValue(writer, failure, facts);
            }
        },
    }
}

fn textHint(writer: *std.Io.Writer, failure: *const diagnostics.Failure, primary: *const diagnostics.Diagnostic) std.Io.Writer.Error!void {
    try writer.writeAll(switch (primary.details) {
        .@"index.not_found" => "Make one with: z-fasta index ",
        .@"index.source_mtime_in_future" => "Use a .zfi, which works with any date: z-fasta index ",
        .@"fasta.sequence_header_marker" => "A header may be joined to the line before it. See where with: z-fasta validate ",
        .@"fasta.sequence_control_byte", .@"fasta.header_control_byte" => return writer.writeAll("Zero bytes are what an unfinished download or copy leaves behind. Get the file again."),
        .@"io.file_not_found" => return writer.writeAll("Check the name and the folder."),
        .@"io.invalid_path" => |facts| return writer.writeAll(switch (facts.reason) {
            .directory => "Name a file, not a folder.",
            .not_regular_file => "Name a file on disk. Only validate and stats read a pipe.",
            else => actionText(.inspect_io),
        }),
        .@"input.unsupported_format" => if (isGzipName(failure)) "Decompress it first: gunzip -k " else return writer.writeAll("Decompress it first, for example with gunzip."),
        .@"index.initial_header_required" => |facts| switch (facts.byte) {
            '@' => return writer.writeAll("A FASTA starts with '>'. This file starts with '@', as FASTQ does."),
            0xEF => "Make a copy without the byte-order mark: z-fasta validate --fix -o clean.fa ",
            else => return writer.writeAll("A FASTA starts with '>', and this file does not."),
        },
        .@"index.no_indexable_records" => "No header has sequence after it. If the lines end in CR alone, change that first: tr '\\r' '\\n' < ",
        .@"index.sequence_line_too_long" => "Wrap the lines first: z-fasta validate --fix -o wrapped.fa ",
        .@"fasta.no_records" => return writer.writeAll("The file has no line that starts with '>'."),
        .@"request.sequence_not_found" => "Names are compared exactly, up to the first space. See some with: grep -m 3 '^>' ",
        .@"request.commas_in_region" => return writer.writeAll("Write the numbers without commas, as in chr1:1000-2000."),
        .@"request.start_before_one" => return writer.writeAll("Positions count from 1. Only a BED file counts from 0."),
        .@"request.end_before_start" => return writer.writeAll("Give the smaller number first."),
        .@"request.start_after_sequence" => return writer.writeAll("Choose a start inside the record."),
        .@"request.bed.not_tab_separated" => return writer.writeAll("Separate the fields of each row with one tab."),
        .@"request.bed.invalid_interval" => return writer.writeAll("A BED interval stops before its end, so the end has to be the larger number."),
        .@"usage.command_required", .@"usage.unknown_command" => return writer.writeAll("The commands are index, get, stats, and validate."),
        .@"usage.missing_argument" => |facts| return writer.writeAll(if (facts.argument == .request_source) "Say what to get: names or regions, --names FILE, or --bed FILE." else actionText(.correct_arguments)),
        .@"usage.option_requires" => |facts| if (facts.required == .nucleotides)
            "Contigs are pieces of DNA or RNA, and this file holds other symbols. See what it holds with: z-fasta validate "
        else
            return writer.writeAll(if (facts.option == .fix) "Name the copy, as in --fix -o clean.fa." else actionText(.correct_arguments)),
        .@"usage.invalid_option_value" => |facts| return writer.writeAll(switch (facts.expected) {
            .sequence_type => "Use auto, dna, rna, protein, or any.",
            .schema => "Use uniprot or refseq.",
            else => actionText(.correct_arguments),
        }),
        .@"resource.capacity_limit_exceeded" => |facts| return writer.writeAll(if (facts.capacity_role == .positional_requests) "For more, use a list: --names FILE or --bed FILE." else actionText(.check_capacity)),
        .@"repair.output_is_input" => return writer.writeAll("Give the copy another name."),
        .@"repair.blocked" => |facts| switch (facts.blocker) {
            .comment_line => "Take the comment lines out of the records first: awk '/^>/ { r = 1 } !r || !/^;/' ",
            .sequence_header_marker => "If a header is joined to the line before it, give it a line of its own: awk '!/^>/ { gsub(/>/, \"\\n>\") } 1' ",
            else => return writer.writeAll(actionText(.resolve_blocker)),
        },
        else => |details| hint: {
            const action = diagnostics.metadata(details).action;
            if (action != .rebuild_index or !indexIsBesideFasta(failure)) return writer.writeAll(actionText(action));
            break :hint if (details == .@"index.unsupported_version")
                "Another version of z-fasta wrote it. Make it again with: z-fasta index "
            else
                "If this is the right FASTA, make its index again with: z-fasta index ";
        },
    });
    return writeCommandPath(writer, commandPath(failure, .fasta));
}

pub fn writeCommandPath(writer: *std.Io.Writer, fasta_path: ?[]const u8) std.Io.Writer.Error!void {
    const path = if (fasta_path) |given| typable(given) else null;
    return writeQuoted(writer, path orelse return writer.writeAll("FASTA"));
}

fn writeQuoted(writer: *std.Io.Writer, path: []const u8) std.Io.Writer.Error!void {
    const is_plain = for (path) |byte| {
        if (!std.ascii.isAlphanumeric(byte) and std.mem.findScalar(u8, "_./+=:@%,-", byte) == null) break false;
    } else true;
    if (is_plain) return writer.writeAll(path);
    try writer.writeByte('\'');
    for (path) |byte| if (byte == '\'') try writer.writeAll("'\\''") else try writer.writeByte(byte);
    try writer.writeByte('\'');
}

fn isGzipName(failure: *const diagnostics.Failure) bool {
    return std.mem.endsWith(u8, commandPath(failure, .fasta) orelse return false, ".gz");
}

fn indexIsBesideFasta(failure: *const diagnostics.Failure) bool {
    for ([_]diagnostics.SourceId{ .zfi, .fai }) |id| {
        const source = failure.sources.get(id) orelse return false;
        if (source.suffix == .none) return false;
    }
    return true;
}

fn commandPath(failure: *const diagnostics.Failure, id: diagnostics.SourceId) ?[]const u8 {
    const source = failure.sources.get(id) orelse return null;
    return if (source.kind == .path and source.label == .borrowed) typable(source.label.borrowed) else null;
}

fn typable(path: []const u8) ?[]const u8 {
    if (path.len == 0 or path.len > COMMAND_PATH_BYTES) return null;
    for (path) |byte| if (byte < ' ' or byte > '~') return null;
    return path;
}

fn actionText(action: diagnostics.Action) []const u8 {
    return switch (action) {
        .correct_arguments => "Correct the command arguments; use --help for accepted options.",
        .inspect_io => "Look at the file and the cause named above.",
        .check_memory => "Check available memory for the named allocation.",
        .check_capacity => "Reduce the requested size or use a host with sufficient capacity.",
        .check_counts => "Check the reported counter and its numeric limit.",
        .check_source => "Confirm the intended input has finished changing before retrying.",
        .correct_data => "Correct the file at the place named above.",
        .select_index_format => "Use ZFI for sequence layout that FAI cannot represent.",
        .make_index => "Make an index with z-fasta index.",
        .rebuild_index => "Rebuild the index after confirming the intended FASTA input.",
        .correct_request => "Correct the request named above.",
        .select_transform => "Select a transform appropriate for the sampled sequence type.",
        .select_output => "Choose a checked output path distinct from the input.",
        .resolve_blocker => "Correct the file at the place named above first.",
        .report_defect => "Report the named internal check and diagnostic facts.",
    };
}

fn message(code: diagnostics.Code) []const u8 {
    return switch (code) {
        .@"usage.command_required" => "A command is required.",
        .@"usage.unknown_command" => "Unknown command.",
        .@"usage.unknown_option" => "Unknown option.",
        .@"usage.missing_argument" => "A required argument is missing.",
        .@"usage.extra_argument" => "Too many arguments.",
        .@"usage.missing_option_value" => "A required option value is missing.",
        .@"usage.repeated_option" => "This option cannot be repeated.",
        .@"usage.conflicting_options" => "Selected options conflict.",
        .@"usage.option_requires" => "An option prerequisite is missing.",
        .@"usage.invalid_option_value" => "Invalid option value.",
        .@"io.file_not_found" => "Required file was not found.",
        .@"io.access_denied" => "Access was denied.",
        .@"io.invalid_path" => "The selected path is invalid.",
        .@"io.open_failed" => "Could not open the required input.",
        .@"io.stat_failed" => "Could not read required file metadata.",
        .@"io.read_failed" => "Could not read the required input.",
        .@"io.unexpected_eof" => "Required input ended early.",
        .@"io.map_failed" => "Could not map the required input.",
        .@"io.create_failed" => "Could not create the output.",
        .@"io.write_failed" => "Could not write the output.",
        .@"io.flush_failed" => "Could not flush the output.",
        .@"io.publish_failed" => "Could not publish the completed output file.",
        .@"io.temp_unavailable" => "No usable temporary file is available.",
        .@"io.cleanup_failed" => "Could not remove the temporary resource.",
        .@"resource.out_of_memory" => "Out of memory while allocating required storage.",
        .@"resource.capacity_limit_exceeded" => "Requested storage exceeds supported capacity.",
        .@"resource.count_overflow" => "An exact counter exceeds its numeric limit.",
        .@"resource.line_buffer_exceeded" => "Input line exceeds the reader limit.",
        .@"input.changed" => "Input changed during the operation.",
        .@"input.unsupported_format" => "Input uses a compressed format that is not accepted here.",
        .@"fasta.no_records" => "No FASTA records were found.",
        .@"fasta.content_before_header" => "Content appears before the first FASTA header.",
        .@"fasta.leading_comment" => "Line above the first header is a ';' comment, which some tools refuse.",
        .@"fasta.comment_line" => "Line is a ';' comment, which most tools refuse or read as sequence.",
        .@"fasta.header_control_byte" => "Header contains a prohibited control byte.",
        .@"fasta.sequence_header_marker" => "Sequence line contains '>', which starts a header at a line start.",
        .@"fasta.sequence_comment_marker" => "Sequence line contains ';', which starts a comment at a line start.",
        .@"fasta.sequence_control_byte" => "Sequence contains a prohibited control byte.",
        .@"fasta.empty_record" => "FASTA record contains no sequence symbols.",
        .@"fasta.empty_identifier" => "Header has an empty identifier.",
        .@"fasta.duplicate_identifier" => "Identifier duplicates an earlier record.",
        .@"fasta.identifier_too_long" => "Identifier is longer than an index can hold.",
        .@"fasta.long_header" => "Header exceeds the selected length limit.",
        .@"header.convention_mismatch" => "Header does not match the selected convention.",
        .@"sequence.invalid_symbol" => "Sequence byte is outside the selected alphabet.",
        .@"format.sequence_whitespace" => "Sequence line contains whitespace.",
        .@"format.blank_sequence_line" => "Blank line occurs inside a FASTA record.",
        .@"format.inconsistent_wrapping" => "Sequence line width differs from the record's wrap width.",
        .@"format.leading_bom" => "File starts with a UTF-8 BOM.",
        .@"format.missing_terminal_newline" => "Nonempty file has no terminal newline.",
        .@"format.mixed_line_endings" => "File mixes LF and CRLF line endings.",
        .@"index.initial_header_required" => "Indexing requires a FASTA header on the first line that is neither blank nor a ';' comment.",
        .@"index.no_indexable_records" => "Every record is empty.",
        .@"index.identifier_too_long" => "Identifier exceeds the selected index limit.",
        .@"index.sequence_line_too_long" => "Sequence line exceeds its width limit.",
        .@"index.record_count_limit_exceeded" => "Record count exceeds the selected index limit.",
        .@"index.source_timestamp_out_of_range" => "Source timestamp is outside the ZFI range.",
        .@"index.nonuniform_fai" => "Record has a nonuniform layout that FAI cannot represent.",
        .@"index.not_found" => "No index was found for the FASTA input.",
        .@"index.no_records" => "Index contains no records.",
        .@"index.invalid_magic" => "Index signature does not match the expected magic.",
        .@"index.unsupported_version" => "ZFI version is unsupported.",
        .@"index.truncated" => "A required index section extends beyond available bytes.",
        .@"index.checksum_mismatch" => "Index section does not match its check, so the file is damaged.",
        .@"index.zero_sequence_length" => "Indexed record has zero sequence length.",
        .@"index.invalid_line_geometry" => "Uniform line geometry is invalid.",
        .@"index.sequence_offset_out_of_bounds" => "Sequence offset is outside the source byte bound.",
        .@"index.sequence_span_out_of_bounds" => "Indexed sequence extends beyond the source byte bound.",
        .@"index.fai.field_missing" => "A required FAI field is missing or empty.",
        .@"index.fai.invalid_integer" => "FAI field must contain unsigned decimal digits.",
        .@"index.fai.integer_out_of_range" => "FAI integer exceeds its accepted range.",
        .@"index.side_table_invalid" => "Side-table entry does not fit the record or the FASTA.",
        .@"index.older_than_source" => "Index modification time is earlier than the FASTA time.",
        .@"index.source_mtime_in_future" => "FASTA is dated in the future, so every new FAI counts as older than it.",
        .@"index.source_size_mismatch" => "Index source size differs from the FASTA size.",
        .@"index.source_mtime_mismatch" => "Index source timestamp differs from the FASTA time.",
        .@"pair.header_mismatch" => "FASTA does not have the indexed record's header at its place.",
        .@"pair.section_mismatch" => "Index section differs from the FASTA.",
        .@"pair.region_length_mismatch" => "Selected region yielded fewer symbols than requested.",
        .@"pair.total_length_mismatch" => "Observed composition total differs from the indexed total.",
        .@"pair.record_missing_from_index" => "FASTA record has no index entry.",
        .@"pair.record_missing_from_fasta" => "Index entry has no FASTA record.",
        .@"pair.sequence_length_mismatch" => "Indexed sequence length differs from the FASTA.",
        .@"pair.sequence_offset_mismatch" => "Indexed sequence offset differs from the FASTA.",
        .@"pair.line_geometry_mismatch" => "Indexed line layout differs from the FASTA.",
        .@"pair.side_table_mismatch" => "Indexed side table differs from the FASTA's lines.",
        .@"request.no_regions" => "No executable requests were found.",
        .@"request.sequence_not_found" => "Sequence was not found in the selected lookup.",
        .@"request.commas_in_region" => "Region has commas in its numbers.",
        .@"request.start_before_one" => "Inclusive request start must be at least one.",
        .@"request.start_after_sequence" => "Request start exceeds the indexed sequence length.",
        .@"request.end_before_start" => "Request end is before its start.",
        .@"request.end_after_sequence" => "Request end exceeds the indexed sequence length.",
        .@"request.ordinal_out_of_range" => "Record ordinal is outside the open index.",
        .@"request.output_buffer_too_small" => "Output requires more bytes than the destination holds.",
        .@"request.identifier_too_long" => "Request identifier exceeds its byte limit.",
        .@"request.bed.not_tab_separated" => "BED row has spaces where it needs tabs.",
        .@"request.bed.field_missing" => "A required BED field is missing or empty.",
        .@"request.bed.invalid_coordinate" => "BED coordinate must contain unsigned decimal digits.",
        .@"request.bed.coordinate_out_of_range" => "BED coordinate exceeds its accepted range.",
        .@"request.bed.invalid_interval" => "BED end must be greater than start.",
        .@"request.bed.invalid_strand" => "Selected BED strand is invalid.",
        .@"transform.complement_on_protein" => "Cannot complement the sampled protein sequence.",
        .@"repair.output_is_input" => "Rewrite output resolves to the input.",
        .@"repair.output_identity_unknown" => "Could not establish a distinct rewrite output.",
        .@"repair.blocked" => "Rewrite is blocked by the reported data condition.",
        .@"internal.consistency_failed" => "An internal consistency check failed.",
    };
}
