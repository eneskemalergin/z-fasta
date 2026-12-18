//! Parses BED rows for `get --bed`: zero-based half-open in, one-based inclusive out.
//! Comment, `track`, and `browser` rows are skipped. The chrom slice borrows the input line.
//! `--names` and `--bed` lines drop one terminal CR, and a blank or `#` line holds no request.
//! Every decimal, coordinate or numeric option, is ASCII digits only: no sign, `_`, or empty field.

const std = @import("std");
const diagnostics = @import("diagnostics");

pub const Strand = enum {
    forward,
    reverse,
    invalid,
};

pub const Region = struct {
    chrom: []const u8,
    start_1based: u64,
    end_1based: u64,
    strand: Strand,
};

pub const ParseResult = union(enum) {
    skip,
    region: Region,
};

pub inline fn parseBedLine(
    line: []const u8,
    honor_strand: bool,
    at: *const diagnostics.Reference,
    failure: *diagnostics.Failure,
) diagnostics.Error!ParseResult {
    const diag = BedDiagnostics{ .failure = failure, .at = at };
    const parsed = try parseLine(line, diag);
    if (honor_strand and parsed == .region and parsed.region.strand == .invalid) {
        var fields = std.mem.splitScalar(u8, requestLine(line).?, '\t');
        for (0..5) |_| _ = fields.next();
        const field = fields.next().?;
        return diag.fail(.{ .@"request.bed.invalid_strand" = .{ .strand = diag.preview(field) } }, @intFromPtr(field.ptr) - @intFromPtr(line.ptr));
    }
    return parsed;
}

fn parseStrand(field: []const u8) Strand {
    if (field.len == 0) return .forward;
    if (field.len != 1) return .invalid;

    return switch (field[0]) {
        '+', '.' => .forward,
        '-' => .reverse,
        else => .invalid,
    };
}

const BedDiagnostics = struct {
    failure: *diagnostics.Failure,
    at: *const diagnostics.Reference,

    fn fail(self: @This(), details: diagnostics.Details, field_start: usize) diagnostics.Error {
        @branchHint(.cold);
        var at = self.at.*;
        if (at.location.offset) |offset| {
            at.location.offset = std.math.add(u64, offset, field_start) catch null;
        }
        at.location.column = std.math.add(u64, at.location.column orelse 1, field_start) catch null;
        return self.failure.fail(.{ .details = details, .stage = .parse, .at = at });
    }

    fn missing(self: @This(), field: diagnostics.BedField, column_number: u8, field_start: usize) diagnostics.Error {
        return self.fail(.{ .@"request.bed.field_missing" = .{ .field = field, .column_number = column_number } }, field_start);
    }

    fn preview(self: @This(), bytes: []const u8) ?diagnostics.Preview {
        return self.failure.retain(bytes, 32);
    }
};

pub const Coordinate = union(enum) { value: u64, invalid, out_of_range };

pub fn parseCoordinate(field: []const u8) Coordinate {
    if (field.len == 0) return .invalid;
    var value: u64 = 0;
    for (field, 0..) |byte, i| {
        if (byte < '0' or byte > '9') return .invalid;
        value = std.math.mul(u64, value, 10) catch return rejectedCoordinate(field[i..]);
        value = std.math.add(u64, value, byte - '0') catch return rejectedCoordinate(field[i..]);
    }
    return .{ .value = value };
}

fn rejectedCoordinate(remaining: []const u8) Coordinate {
    for (remaining) |byte| if (byte < '0' or byte > '9') return .invalid;
    return .out_of_range;
}

inline fn checkedCoordinate(coordinate: Coordinate, field: []const u8, kind: diagnostics.BedCoordinate, field_start: usize, diag: BedDiagnostics) diagnostics.Error!u64 {
    return switch (coordinate) {
        .value => |value| value,
        .invalid => diag.fail(.{ .@"request.bed.invalid_coordinate" = .{
            .field = kind,
            .coordinate_system = .zero_based_half_open,
            .value = diag.preview(field),
        } }, field_start),
        .out_of_range => diag.fail(.{ .@"request.bed.coordinate_out_of_range" = .{
            .field = kind,
            .max_value = std.math.maxInt(u64),
            .coordinate_system = .zero_based_half_open,
            .value = diag.preview(field),
        } }, field_start),
    };
}

inline fn parseLine(line: []const u8, diag: BedDiagnostics) diagnostics.Error!ParseResult {
    const row = requestLine(line) orelse return .skip;
    const chrom_end = std.mem.findScalar(u8, row, '\t') orelse {
        if (std.mem.findScalar(u8, row, ' ')) |space| return diag.fail(.{ .@"request.bed.not_tab_separated" = {} }, space);
        return diag.missing(.start, 2, row.len);
    };
    if (chrom_end == 0) return diag.missing(.chrom, 1, 0);

    const start_pos = chrom_end + 1;
    const start_end, const start_value = readCoordinate(row, start_pos);
    if (start_end == start_pos) return diag.missing(.start, 2, start_pos);
    if (start_end == row.len) return diag.missing(.end, 3, row.len);
    const end_pos = start_end + 1;
    const end_end, const end_value = readCoordinate(row, end_pos);
    if (end_end == end_pos) return diag.missing(.end, 3, end_pos);

    const start_0based = try checkedCoordinate(start_value, row[start_pos..start_end], .start, start_pos, diag);
    const end_0based = try checkedCoordinate(end_value, row[end_pos..end_end], .end, end_pos, diag);
    if (end_0based <= start_0based) return diag.fail(.{ .@"request.bed.invalid_interval" = .{
        .start = start_0based,
        .end = end_0based,
        .coordinate_system = .zero_based_half_open,
    } }, start_pos);

    var others = std.mem.splitScalar(u8, row[@min(end_end + 1, row.len)..], '\t');
    for (0..2) |_| _ = others.next();
    return .{ .region = .{
        .chrom = row[0..chrom_end],
        .start_1based = start_0based + 1,
        .end_1based = end_0based,
        .strand = parseStrand(others.next() orelse ""),
    } };
}

inline fn readCoordinate(row: []const u8, start: usize) struct { usize, Coordinate } {
    var value: u64 = 0;
    var i = start;
    while (i < row.len and i - start < 19 and row[i] -% '0' <= 9) : (i += 1) value = value * 10 + (row[i] - '0');
    if (i == row.len or row[i] == '\t') return .{ i, .{ .value = value } };
    const end = std.mem.findScalarPos(u8, row, i, '\t') orelse row.len;
    return .{ end, parseCoordinate(row[start..end]) };
}

pub fn requestText(line: []const u8) ?[]const u8 {
    const trimmed = if (line.len > 0 and line[line.len - 1] == '\r') line[0 .. line.len - 1] else line;
    if (trimmed.len == 0 or trimmed[0] == '#') return null;
    return trimmed;
}

fn requestLine(line: []const u8) ?[]const u8 {
    const trimmed = requestText(line) orelse return null;
    for ([_][]const u8{ "track", "browser" }) |word| {
        if (std.mem.startsWith(u8, trimmed, word) and (trimmed.len == word.len or trimmed[word.len] == ' ')) return null;
    }
    return trimmed;
}
