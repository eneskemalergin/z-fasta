//! What FASTA bytes mean. A base is any byte above ASCII space; sequence lines may hold others,
//! which are skipped. An identifier ends at the first space, tab, CR, or LF. The complement keeps
//! case, maps U to A one way, and passes other bytes; `reverseInto` needs a `dst` apart from `src`.
//! `LetterCounter` folds case, counts four nucleotides per pass until another letter shows up, then
//! the symbols met so far, and lists runs of N only for nucleotides; a drain may miss runs under
//! its `shortest`. `RecordReader` streams records by `index`'s rules into storage of the caller,
//! lent until the next call. `SourceDedupWith` keeps a fingerprint and an offset per name and reads
//! the source on a match; `PackedNamesWith` copies names; `HashedNames` keeps hashes, 8 MiB in
//! memory and more in a temporary file. `scanRecords` runs `index`'s scanner over a reader; a record
//! borrows it until the next, and has only a length without `measures_lines`.

const std = @import("std");

const diagnostics = @import("diagnostics");
const platform = @import("platform.zig");

pub const SequenceType = enum { nucleotide, protein };

pub fn isBase(byte: u8) bool {
    return byte > ' ';
}

pub fn isNameDelimiter(byte: u8) bool {
    return switch (byte) {
        ' ', '\t', '\r', '\n' => true,
        else => false,
    };
}

pub fn countBases(data: []const u8) u64 {
    return data.len - countWhitespace(SIMD_CHUNK_SIZE, data);
}

pub fn countBasesInLineSlice(data: []const u8, start: usize, end: usize) u32 {
    if (start >= end) return 0;
    if (!lineSliceHasWhitespace(data, start, end)) {
        return @intCast(end - start);
    }
    return @intCast(countBases(data[start..end]));
}

fn countWhitespace(comptime vector_len: usize, data: []const u8) align(64) usize {
    return countVectorized(vector_len, data, isWhitespace);
}

fn isZero(comptime Vec: type, bytes: Vec) @Vector(@typeInfo(Vec).vector.len, bool) {
    return bytes == @as(Vec, @splat(0));
}

fn isWhitespace(comptime Vec: type, bytes: Vec) @Vector(@typeInfo(Vec).vector.len, bool) {
    return bytes <= @as(Vec, @splat(' '));
}

pub fn findNameDelimiter(data: []const u8, start: usize) usize {
    const width = 16;
    const Vec = @Vector(width, u8);
    var position = start;
    while (data.len - position >= width) : (position += width) {
        const bytes: Vec = data[position..][0..width].*;
        const separators: u16 = @bitCast((bytes == @as(Vec, @splat(' '))) |
            (bytes == @as(Vec, @splat('\t'))) |
            (bytes == @as(Vec, @splat('\r'))) |
            (bytes == @as(Vec, @splat('\n'))));
        if (separators != 0) return position + @ctz(separators);
    }
    while (position < data.len) : (position += 1) {
        if (isNameDelimiter(data[position])) return position;
    }
    return position;
}

pub fn hasControlInHeader(data: []const u8) bool {
    return anyVectorized(DENSE_VECTOR_LEN, data, isControlInHeader);
}

fn isControlInHeader(comptime Vec: type, bytes: Vec) @Vector(@typeInfo(Vec).vector.len, bool) {
    return (bytes < @as(Vec, @splat(' '))) & (bytes != @as(Vec, @splat('\t')));
}

pub const Bases = struct {
    pub const countOutside = countWhitespace;

    pub fn anyOutside(comptime vector_len: usize, data: []const u8) bool {
        return anyVectorized(vector_len, data, isWhitespace);
    }
};

fn holdsOnlySequence(lines: []const u8, line_count: usize) align(64) bool {
    return countVectorized(SIMD_CHUNK_SIZE, lines, isBelowLetters) == line_count or countOutsideWith(SIMD_CHUNK_SIZE, lines, isSequenceBase) == line_count;
}

fn isBelowLetters(comptime Vec: type, bytes: Vec) @Vector(@typeInfo(Vec).vector.len, bool) {
    return bytes < @as(Vec, @splat('A'));
}

fn isSequenceBase(comptime Vec: type, bytes: Vec) @Vector(@typeInfo(Vec).vector.len, bool) {
    return (bytes > @as(Vec, @splat(' '))) & (bytes != @as(Vec, @splat('>')));
}

pub const UnmarkedBases = struct {
    pub fn countOutside(comptime vector_len: usize, data: []const u8) usize {
        return countOutsideWith(vector_len, data, isUnmarked);
    }

    pub fn anyOutside(comptime vector_len: usize, data: []const u8) bool {
        return anyOutsideWith(vector_len, data, isUnmarked);
    }

    pub fn firstOutside(comptime vector_len: usize, data: []const u8, start: usize) usize {
        return firstOutsideWith(vector_len, data, start, isUnmarked);
    }

    fn isUnmarked(comptime Vec: type, bytes: Vec) @Vector(@typeInfo(Vec).vector.len, bool) {
        return (bytes > @as(Vec, @splat(' '))) & (bytes != @as(Vec, @splat('>'))) & (bytes != @as(Vec, @splat(';')));
    }
};

pub const NUCLEOTIDE_SYMBOLS = "ACGTUNRYWSMKHBVDacgtunrywsmkhbvd";
pub const DNA_SYMBOLS = "ACGTNRYWSMKHBVDacgtnrywsmkhbvd";
pub const RNA_SYMBOLS = "ACGUNRYWSMKHBVDacgunrywsmkhbvd";
pub const PROTEIN_SYMBOLS = "ABCDEFGHIJKLMNOPQRSTUVWXYZ*-abcdefghijklmnopqrstuvwxyz";

fn PlainLetters(comptime letters: []const u8) type {
    return struct {
        pub fn countOutside(comptime vector_len: usize, data: []const u8) usize {
            return countOutsideWith(vector_len, data, isPlain);
        }

        pub fn anyOutside(comptime vector_len: usize, data: []const u8) bool {
            return anyOutsideWith(vector_len, data, isPlain);
        }

        pub fn firstOutside(comptime vector_len: usize, data: []const u8, start: usize) usize {
            return firstOutsideWith(vector_len, data, start, isPlain);
        }

        fn isPlain(comptime Vec: type, bytes: Vec) @Vector(@typeInfo(Vec).vector.len, bool) {
            const folded = bytes | @as(Vec, @splat(0x20));
            var inside: @Vector(@typeInfo(Vec).vector.len, bool) = @splat(false);
            inline for (letters) |letter| inside = inside | (folded == @as(Vec, @splat(letter)));
            return inside;
        }
    };
}

pub const PlainNucleotides = PlainLetters("acgtun");
pub const PlainDna = PlainLetters("acgtn");
pub const PlainRna = PlainLetters("acgun");

pub const ProteinSymbols = struct {
    pub fn countOutside(comptime vector_len: usize, data: []const u8) usize {
        return countOutsideWith(vector_len, data, isProteinSymbol);
    }

    pub fn anyOutside(comptime vector_len: usize, data: []const u8) bool {
        return anyOutsideWith(vector_len, data, isProteinSymbol);
    }

    pub fn firstOutside(comptime vector_len: usize, data: []const u8, start: usize) usize {
        return firstOutsideWith(vector_len, data, start, isProteinSymbol);
    }

    fn isProteinSymbol(comptime Vec: type, bytes: Vec) @Vector(@typeInfo(Vec).vector.len, bool) {
        const folded = bytes | @as(Vec, @splat(0x20));
        const letter = (folded >= @as(Vec, @splat('a'))) & (folded <= @as(Vec, @splat('z')));
        return letter | (bytes == @as(Vec, @splat('*'))) | (bytes == @as(Vec, @splat('-')));
    }
};

fn isDenseLineGeometry(line_bases: u32, line_bytes: u32) bool {
    if (line_bases == 0 or line_bytes <= line_bases) return false;
    const sep_len = line_bytes - line_bases;
    return sep_len == 1 or sep_len == 2;
}

pub const DenseRun = struct {
    lines: usize,
    block_lines: u16,

    fn growBlocks(self: *DenseRun) void {
        if (self.block_lines < DENSE_BLOCK_LINES and self.lines >= 2 * @as(usize, self.block_lines)) self.block_lines *= 2;
    }
};

pub fn countDenseLines(comptime Symbols: type, data: []const u8, start: usize, line_bases: u32, line_bytes: u32, block_lines: u16) DenseRun {
    return countDenseLinesWith(DENSE_VECTOR_LEN, Symbols, data, start, line_bases, line_bytes, block_lines);
}

pub fn detectType(counts: *const [256]u64, total: u64) SequenceType {
    var nucleotides: u64 = 0;
    for (IUPAC_NUCLEOTIDE_LETTERS) |letter| nucleotides += counts[letter] + counts[std.ascii.toLower(letter)];
    return typeFromCounts(nucleotides, total);
}

pub fn detectSequenceType(counts: *const [256]u64, total: u64) SequenceType {
    return detectType(counts, total -| (counts['-'] + counts['*']));
}

pub fn typeFromCounts(nucleotides: u64, total: u64) SequenceType {
    if (total == 0) return .nucleotide;
    return if (@as(u128, nucleotides) * 10 > @as(u128, total) * 9) .nucleotide else .protein;
}

pub fn isIupacNucleotide(byte: u8) bool {
    return IUPAC_NUCLEOTIDE_TABLE[byte];
}

const IUPAC_NUCLEOTIDE_LETTERS = "ACGTRYSWKMBDHVNU";
const IUPAC_NUCLEOTIDE_TABLE: [256]bool = blk: {
    var table = [_]bool{false} ** 256;
    for (IUPAC_NUCLEOTIDE_LETTERS) |letter| {
        table[letter] = true;
        table[std.ascii.toLower(letter)] = true;
    }
    break :blk table;
};

pub fn complement(byte: u8) u8 {
    return IUPAC_COMPLEMENT_TABLE[byte];
}

const Block = @Vector(32, u8);

fn complementBlock(block: Block) Block {
    const upper = block & @as(Block, @splat(0xDF));
    const at = (upper == @as(Block, @splat('A'))) | (upper == @as(Block, @splat('T')));
    const cg = (upper == @as(Block, @splat('C'))) | (upper == @as(Block, @splat('G')));
    const plain = at | cg | (upper == @as(Block, @splat('N'))) | (block < @as(Block, @splat('A')));
    if (@reduce(.And, plain)) {
        const flip = @select(u8, at, @as(Block, @splat('A' ^ 'T')), @select(u8, cg, @as(Block, @splat('C' ^ 'G')), @as(Block, @splat(0))));
        return block ^ flip;
    }
    var swapped = upper;
    inline for (.{ "AT", "TA", "CG", "GC", "RY", "YR", "KM", "MK", "BV", "VB", "DH", "HD", "UA" }) |pair| {
        swapped = @select(u8, upper == @as(Block, @splat(pair[0])), @as(Block, @splat(pair[1])), swapped);
    }
    const letter = (upper >= @as(Block, @splat('A'))) & (upper <= @as(Block, @splat('Z')));
    return @select(u8, letter, swapped | (block & @as(Block, @splat(0x20))), block);
}

fn reverseBlock(block: Block) Block {
    const order = comptime blk: {
        var indices: [32]i32 = undefined;
        for (&indices, 0..) |*index, i| index.* = 31 - @as(i32, @intCast(i));
        break :blk indices;
    };
    return @shuffle(u8, block, undefined, order);
}

pub fn complementInto(dst: []u8, src: []const u8) void {
    std.debug.assert(dst.len == src.len);
    var i: usize = 0;
    while (src.len - i >= 32) : (i += 32) {
        dst[i..][0..32].* = complementBlock(src[i..][0..32].*);
    }
    while (i < src.len) : (i += 1) {
        dst[i] = IUPAC_COMPLEMENT_TABLE[src[i]];
    }
}

pub fn reverseInto(dst: []u8, src: []const u8, do_complement: bool) void {
    std.debug.assert(dst.len == src.len);
    var i: usize = 0;
    while (src.len - i >= 32) : (i += 32) {
        const block = reverseBlock(src[src.len - i - 32 ..][0..32].*);
        dst[i..][0..32].* = if (do_complement) complementBlock(block) else block;
    }
    while (i < src.len) : (i += 1) {
        const byte = src[src.len - 1 - i];
        dst[i] = if (do_complement) IUPAC_COMPLEMENT_TABLE[byte] else byte;
    }
}

pub const NRun = extern struct { start: u64, record: u32, length: u32 };

pub const Foreign = struct { kind: SequenceType, symbols: u64 };

pub const Letters = struct {
    counts: [256]u64 = @splat(0),
    lowercase: u64 = 0,

    pub fn total(self: *const Letters) u64 {
        var sum: u64 = 0;
        for (self.counts) |count| sum += count;
        return sum;
    }

    pub fn foreign(self: *const Letters) Foreign {
        const total_symbols = self.total();
        const kind = detectSequenceType(&self.counts, total_symbols);
        var known = self.counts['-'] + self.counts['*'];
        switch (kind) {
            .nucleotide => for (IUPAC_NUCLEOTIDE_LETTERS) |letter| {
                known += self.counts[letter];
            },
            .protein => for (self.counts['A' .. 'Z' + 1]) |count| {
                known += count;
            },
        }
        return .{ .kind = kind, .symbols = total_symbols - known };
    }

    pub fn onlyNucleotides(self: *const Letters) bool {
        for (self.counts, 0..) |count, symbol| if (count != 0 and !isNucleotideOrGap(@intCast(symbol))) return false;
        return true;
    }
};

fn isNucleotideOrGap(symbol: u8) bool {
    return isIupacNucleotide(symbol) or symbol == '-' or symbol == '*';
}

pub const LetterCounter = struct {
    allocator: std.mem.Allocator,
    letters: Letters = .{},
    n_runs: ?std.ArrayList(NRun) = null,
    drain: ?Drain = null,
    record: u32 = 0,
    expects_nucleotides: bool = true,
    soft_masked: bool = false,
    thymine: u8 = 'T',
    known: [KNOWN_LIMIT]u8 = @splat(0),
    known_count: usize = 0,
    blocks: usize = 0,
    staged_bases: u64 = 0,
    staged_len: usize = 0,
    staged: [BLOCK_BYTES]u8 = undefined,

    pub const Drain = struct { context: *anyopaque, shortest: u32, take: *const fn (*anyopaque, []const NRun) error{OutOfMemory}!void };

    pub const N_RUNS_LIMIT = 1 << 18;
    const DRAINED_RUNS = 1 << 12;
    const BLOCK_BYTES = 255 * SIMD_CHUNK_SIZE;
    const STAGED_BELOW_BYTES = 1024;
    const GROUP = 5;
    const KNOWN_LIMIT = 6 * GROUP;

    pub fn deinit(self: *LetterCounter) void {
        if (self.n_runs) |*runs| runs.deinit(self.allocator);
        self.n_runs = null;
    }

    pub fn add(self: *LetterCounter, bytes: []const u8, bases: u64, start: u64) error{OutOfMemory}!void {
        if (bytes.len >= STAGED_BELOW_BYTES) return std.debug.assert(try self.addBlock(bytes, bases, start));
        if (bytes.len > self.staged.len - self.staged_len) self.countStaged();
        @memcpy(self.staged[self.staged_len..][0..bytes.len], bytes);
        self.staged_len += bytes.len;
        self.staged_bases += bases;
        if (self.n_runs != null and anyVectorized(SIMD_CHUNK_SIZE, bytes, isN)) try self.addRuns(bytes, start);
    }

    pub fn addIfDense(self: *LetterCounter, bytes: []const u8, bases: u64, start: u64) error{OutOfMemory}!bool {
        if (bytes.len >= STAGED_BELOW_BYTES) return self.addBlock(bytes, bases, start);
        if (countBases(bytes) != bases) return false;
        try self.add(bytes, bases, start);
        return true;
    }

    pub fn addDenseLines(self: *LetterCounter, data: []const u8, line_bases: u32, line_bytes: u32, first_block_lines: u16, start: u64) error{OutOfMemory}!DenseRun {
        var run = DenseRun{ .lines = 0, .block_lines = first_block_lines };
        if (!isDenseLineGeometry(line_bases, line_bytes)) return run;
        while (true) {
            const rest = data[run.lines * line_bytes ..];
            const wanted: usize = @min(rest.len / line_bytes, run.block_lines);
            const first_base = start + run.lines * line_bases;
            const lines = rest[0 .. wanted * line_bytes];
            const last_line_fits = lines.len >= STAGED_BELOW_BYTES and separatedLines(lines[lines.len - line_bytes ..], line_bases, line_bytes) != 0;
            if (last_line_fits and try self.addNucleotideLines(lines, line_bases, line_bytes, first_base)) {
                run.lines += wanted;
                run.growBlocks();
                continue;
            }
            const separated = separatedLines(lines, line_bases, line_bytes);
            if (last_line_fits and separated != wanted) run.block_lines = 1;
            if (separated == 0) return run;
            const block = lines[0 .. separated * line_bytes];
            if (!try self.addIfDense(block, separated * line_bases, first_base)) {
                const dense = denseLinesBeforeOutside(DENSE_VECTOR_LEN, Bases, block, separated, line_bases, line_bytes);
                try self.add(block[0 .. dense * line_bytes], dense * line_bases, first_base);
                return .{ .lines = run.lines + dense, .block_lines = 1 };
            }
            run.lines += separated;
            if (separated != wanted) return run;
            run.growBlocks();
        }
    }

    pub fn finish(self: *LetterCounter) *const Letters {
        self.countStaged();
        const counts = &self.letters.counts;
        for ('a'..'z' + 1) |lower| {
            counts[std.ascii.toUpper(@intCast(lower))] += counts[lower];
            self.letters.lowercase += counts[lower];
            counts[lower] = 0;
        }
        return &self.letters;
    }

    fn addNucleotideLines(self: *LetterCounter, block: []const u8, line_bases: usize, line_bytes: usize, start: u64) error{OutOfMemory}!bool {
        if (!self.expects_nucleotides) return false;
        const n_before = self.countOfN();
        const bases = block.len / line_bytes * line_bases;
        if (!self.countNucleotides(block, bases, .of(block, line_bases, line_bytes))) {
            self.expects_nucleotides = true;
            return false;
        }
        try self.addNewRuns(n_before, block, bases, start);
        return true;
    }

    fn addBlock(self: *LetterCounter, bytes: []const u8, bases: u64, start: u64) error{OutOfMemory}!bool {
        const n_before = self.countOfN();
        const expected_nucleotides = self.expects_nucleotides;
        if (!expected_nucleotides or !self.countNucleotides(bytes, bases, .none)) {
            if (countBases(bytes) != bases) {
                self.expects_nucleotides = expected_nucleotides;
                return false;
            }
            self.countBySymbol(bytes);
        }
        try self.addNewRuns(n_before, bytes, bases, start);
        return true;
    }

    fn countStaged(self: *LetterCounter) void {
        const bytes = self.staged[0..self.staged_len];
        if (!self.expects_nucleotides or !self.countNucleotides(bytes, self.staged_bases, .none)) self.countBySymbol(bytes);
        self.staged_len = 0;
        self.staged_bases = 0;
    }

    fn countOfN(self: *const LetterCounter) u64 {
        return self.letters.counts['N'] + self.letters.counts['n'];
    }

    fn countNucleotides(self: *LetterCounter, bytes: []const u8, bases: u64, line_ends: LineEnds) bool {
        const four = [4]u8{ 'A', 'C', 'G', self.thymine };
        if (!self.soft_masked) {
            var ends = line_ends;
            const found = countEach(4, bytes, SameByte(4).of(four), &ends);
            if (!ends.match()) return false;
            const rest = bases - sumOf(&found);
            if (rest == 0 or countVectorized(SIMD_CHUNK_SIZE, bytes, isUpperN) == rest) {
                self.take(four, &found, rest, 0);
                return true;
            }
        }
        var ends = line_ends;
        const found = countEach(5, bytes, FoldedNucleotides.of(four), &ends);
        if (!ends.match()) return false;
        const rest = bases - sumOf(found[0..4]);
        const n = if (rest == 0) 0 else countVectorized(SIMD_CHUNK_SIZE, bytes, isN);
        if (n == rest) {
            self.soft_masked = found[4] != 0;
            self.take(four, found[0..4], n, found[4]);
            return true;
        }
        const other: u8 = if (self.thymine == 'T') 'U' else 'T';
        const others = countEach(5, bytes, FoldedNucleotides.of(.{ 'A', 'C', 'G', other }), &ends)[3];
        if (found[3] == 0 and n + others == rest) {
            self.thymine = other;
            return self.countNucleotides(bytes, bases, .none);
        }
        self.expects_nucleotides = (bases - rest + n) * 8 >= bases * 7;
        return false;
    }

    fn take(self: *LetterCounter, four: [4]u8, found: *const [4]u64, n: u64, lowercase: u64) void {
        for (four, found) |letter, count| self.letters.counts[letter] += count;
        self.letters.counts['N'] += n;
        self.letters.lowercase += lowercase;
    }

    fn countBySymbol(self: *LetterCounter, bytes: []const u8) void {
        var blocks = std.mem.window(u8, bytes, BLOCK_BYTES, BLOCK_BYTES);
        while (blocks.next()) |block| {
            var left = countBases(block);
            var first: usize = 0;
            while (left != 0 and first < self.known_count) : (first += GROUP) {
                const symbols = self.known[first..][0..GROUP];
                var no_lines: LineEnds = .none;
                const found = countEach(GROUP, block, SameByte(GROUP).of(symbols.*), &no_lines);
                const count = @min(GROUP, self.known_count - first);
                for (symbols[0..count], found[0..count]) |symbol, n| {
                    self.letters.counts[symbol] += n;
                    left -= n;
                }
            }
            if (left != 0) self.meetSymbols(block);
            self.blocks += 1;
            if (left != 0 or std.math.isPowerOfTwo(self.blocks)) std.sort.insertion(u8, self.known[0..self.known_count], @as(*const [256]u64, &self.letters.counts), isMoreFrequent);
        }
    }

    fn meetSymbols(self: *LetterCounter, block: []const u8) void {
        @branchHint(.unlikely);
        var found: [256]u64 = @splat(0);
        for (block) |byte| found[byte] += 1;
        const known = self.known_count;
        for (found['!'..], '!'..) |n, code| {
            const symbol: u8 = @intCast(code);
            if (n == 0 or std.mem.findScalar(u8, self.known[0..known], symbol) != null) continue;
            self.letters.counts[symbol] += n;
            if (!isNucleotideOrGap(symbol)) self.deinit();
            if (self.known_count == KNOWN_LIMIT) continue;
            self.known[self.known_count] = symbol;
            self.known_count += 1;
        }
    }

    fn isMoreFrequent(counts: *const [256]u64, a: u8, b: u8) bool {
        return counts[a] > counts[b];
    }

    fn addNewRuns(self: *LetterCounter, n_before: u64, bytes: []const u8, bases: u64, start: u64) error{OutOfMemory}!void {
        const n = self.countOfN() - n_before;
        if (n == 0 or self.n_runs == null) return;
        if (n == bases) return self.addRun(start, n);
        try self.addRuns(bytes, start);
    }

    fn addRuns(self: *LetterCounter, bytes: []const u8, start: u64) error{OutOfMemory}!void {
        var base = start;
        var blocks = std.mem.window(u8, bytes, 64, 64);
        while (blocks.next()) |block| {
            var padded: [64]u8 = @splat(' ');
            if (block.len < 64) @memcpy(padded[0..block.len], block);
            const lanes: @Vector(64, u8) = if (block.len < 64) padded else block[0..64].*;
            const n: u64 = @bitCast((lanes | @as(@Vector(64, u8), @splat(0x20))) == @as(@Vector(64, u8), @splat('n')));
            var bases: u64 = @bitCast(lanes > @as(@Vector(64, u8), @splat(' ')));
            if (n == 0 or (self.drain != null and isBetweenBases(n, bases) and !mayHoldRun(n | ~bases, self.drain.?.shortest))) {
                base += @popCount(bases);
                continue;
            }
            while (bases != 0) {
                const piece = lowestOnes(bases);
                var found = (n & piece) >> @intCast(@ctz(bases));
                while (found != 0) {
                    const run = lowestOnes(found);
                    try self.addRun(base + @ctz(found), @popCount(run));
                    found &= ~run;
                }
                base += @popCount(piece);
                bases &= ~piece;
            }
        }
    }

    fn isBetweenBases(n: u64, bases: u64) bool {
        const other = bases & ~n;
        return other != 0 and @ctz(other) == @ctz(bases) and @clz(other) == @clz(bases);
    }

    fn mayHoldRun(mask: u64, length: u32) bool {
        var starts = mask;
        var covered: u32 = 1;
        while (covered < length and starts != 0) {
            const step = @min(covered, length - covered);
            starts &= starts >> @intCast(step);
            covered += step;
        }
        return starts != 0;
    }

    fn lowestOnes(mask: u64) u64 {
        return mask & ~(mask +% (mask & -%mask));
    }

    fn addRun(self: *LetterCounter, start: u64, length: u64) error{OutOfMemory}!void {
        const runs = if (self.n_runs) |*runs| runs else return;
        if (length == 0) return;
        if (runs.items.len != 0) {
            const last = &runs.items[runs.items.len - 1];
            if (last.record == self.record and last.start + last.length == start and length <= std.math.maxInt(u32) - last.length) {
                last.length += @intCast(length);
                return;
            }
        }
        if (self.drain) |drain| {
            if (runs.items.len == DRAINED_RUNS) {
                try drain.take(drain.context, runs.items);
                runs.clearRetainingCapacity();
            }
        } else if (runs.items.len == N_RUNS_LIMIT) return self.deinit();
        try runs.append(self.allocator, .{ .start = start, .record = self.record, .length = @intCast(length) });
    }
};

fn sumOf(counts: []const u64) u64 {
    var sum: u64 = 0;
    for (counts) |count| sum += count;
    return sum;
}

const LineEnds = struct {
    block: []const u8,
    next: usize = 0,
    line_bytes: usize = 0,
    mask: u16 = 0,
    odd: u16 = 0,

    const none = LineEnds{ .block = "" };

    fn of(block: []const u8, line_bases: usize, line_bytes: usize) LineEnds {
        return .{ .block = block, .next = line_bytes - 2, .line_bytes = line_bytes, .mask = if (line_bytes - line_bases == 2) 0xFFFF else 0xFF00 };
    }

    fn step(self: *LineEnds) void {
        if (self.next >= self.block.len) return;
        self.odd |= (std.mem.readInt(u16, self.block[self.next..][0..2], .little) ^ std.mem.readInt(u16, "\r\n", .little)) & self.mask;
        self.next += self.line_bytes;
    }

    fn match(self: *LineEnds) bool {
        while (self.next < self.block.len) self.step();
        return self.odd == 0;
    }
};

fn isUpperN(comptime Vec: type, bytes: Vec) @Vector(@typeInfo(Vec).vector.len, bool) {
    return bytes == @as(Vec, @splat('N'));
}

fn isN(comptime Vec: type, bytes: Vec) @Vector(@typeInfo(Vec).vector.len, bool) {
    return (bytes | @as(Vec, @splat(0x20))) == @as(Vec, @splat('n'));
}

fn SameByte(comptime n: usize) type {
    return struct {
        wanted: [n]SimdVec,

        fn of(symbols: [n]u8) @This() {
            var wanted: [n]SimdVec = undefined;
            for (&wanted, symbols) |*vector, symbol| vector.* = @splat(symbol);
            return .{ .wanted = wanted };
        }

        fn match(self: *const @This(), bytes: SimdVec) [n]@Vector(SIMD_CHUNK_SIZE, bool) {
            var hits: [n]@Vector(SIMD_CHUNK_SIZE, bool) = undefined;
            inline for (0..n) |k| hits[k] = bytes == self.wanted[k];
            return hits;
        }
    };
}

const FoldedNucleotides = struct {
    lower: SameByte(4),

    fn of(four: [4]u8) FoldedNucleotides {
        var lower = four;
        for (&lower) |*letter| letter.* |= 0x20;
        return .{ .lower = .of(lower) };
    }

    fn match(self: *const FoldedNucleotides, bytes: SimdVec) [5]@Vector(SIMD_CHUNK_SIZE, bool) {
        return self.lower.match(bytes | @as(SimdVec, @splat(0x20))) ++ .{bytes >= @as(SimdVec, @splat('a'))};
    }
};

fn countEach(comptime n: usize, data: []const u8, matcher: anytype, line_ends: *LineEnds) [n]u64 {
    const PAIR = 2 * SIMD_CHUNK_SIZE;
    var totals: [n]u64 = @splat(0);
    var ends = line_ends.*;
    var pos: usize = 0;
    while (true) {
        var lanes: [n]SimdVec = @splat(@splat(0));
        for (0..@min((data.len - pos) / PAIR, 126)) |_| {
            inline for (0..2) |half| addHits(n, &lanes, matcher.match(data[pos + half * SIMD_CHUNK_SIZE ..][0..SIMD_CHUNK_SIZE].*));
            pos += PAIR;
            ends.step();
        }
        const rest = data.len - pos;
        if (rest < PAIR) {
            if (rest >= SIMD_CHUNK_SIZE) addHits(n, &lanes, matcher.match(data[pos..][0..SIMD_CHUNK_SIZE].*));
            if (rest % SIMD_CHUNK_SIZE != 0) addHits(n, &lanes, matcher.match(lastBytes(data, rest % SIMD_CHUNK_SIZE)));
        }
        for (&totals, lanes) |*total, lane| total.* += @reduce(.Add, @as(@Vector(SIMD_CHUNK_SIZE, u16), lane));
        if (rest < PAIR) break;
    }
    line_ends.* = ends;
    return totals;
}

fn addHits(comptime n: usize, lanes: *[n]SimdVec, hits: [n]@Vector(SIMD_CHUNK_SIZE, bool)) void {
    inline for (0..n) |k| lanes[k] +%= @select(u8, hits[k], @as(SimdVec, @splat(1)), @as(SimdVec, @splat(0)));
}

fn lastBytes(data: []const u8, count: usize) SimdVec {
    if (data.len < SIMD_CHUNK_SIZE) {
        var padded = [_]u8{0} ** SIMD_CHUNK_SIZE;
        @memcpy(padded[0..count], data[data.len - count ..]);
        return padded;
    }
    const last: SimdVec = data[data.len - SIMD_CHUNK_SIZE ..][0..SIMD_CHUNK_SIZE].*;
    const wanted = std.simd.iota(u8, SIMD_CHUNK_SIZE) >= @as(SimdVec, @splat(@intCast(SIMD_CHUNK_SIZE - count)));
    return @select(u8, wanted, last, @as(SimdVec, @splat(0)));
}

pub const RecordReader = struct {
    source: *std.Io.Reader,
    storage: []u8,
    failure: *diagnostics.Failure,
    state: enum { start, comment, header, done } = .start,
    failed: ?diagnostics.Error = null,
    offset: u64 = 0,
    header_offset: u64 = 0,
    headers: u64 = 0,
    byte: [1]u8 = undefined,
    byte_held: bool = false,
    preamble_line: u64 = 1,
    preamble_line_start: u64 = 0,

    pub const Record = struct {
        id: []const u8,
        description: []const u8,
        sequence: []const u8,
    };

    pub fn init(source: *std.Io.Reader, storage: []u8, failure: *diagnostics.Failure) RecordReader {
        failure.reset(.index);
        return .{ .source = source, .storage = storage, .failure = failure };
    }

    pub fn next(self: *RecordReader) diagnostics.Error!?Record {
        if (self.failed) |err| return err;
        return self.readRecord() catch |err| {
            self.failed = err;
            return err;
        };
    }

    fn readRecord(self: *RecordReader) diagnostics.Error!?Record {
        while (true) {
            switch (self.state) {
                .done => return null,
                .header => {},
                .comment => {
                    const bytes = try self.window();
                    if (bytes.len == 0) {
                        self.finish();
                        return null;
                    }
                    const line_end = findLineFeed(bytes, 0, bytes.len);
                    if (line_end != bytes.len) self.state = .start;
                    if (line_end != 0) self.consume(line_end);
                    continue;
                },
                .start => {
                    const bytes = try self.window();
                    if (bytes.len == 0) {
                        self.finish();
                        return null;
                    }
                    if (self.offset == 0) if (diagnostics.compressedInput(bytes)) |found| return self.failure.fail(found);
                    switch (bytes[0]) {
                        '>' => if (self.offset == self.preamble_line_start) self.startHeader() else return self.contentBeforeHeader(),
                        ';' => if (self.offset == self.preamble_line_start) {
                            self.state = .comment;
                            continue;
                        } else return self.contentBeforeHeader(),
                        ' ', '\t', '\r' => {
                            self.consume(1);
                            continue;
                        },
                        '\n' => {
                            self.consume(1);
                            self.preamble_line += 1;
                            self.preamble_line_start = self.offset;
                            continue;
                        },
                        else => return self.contentBeforeHeader(),
                    }
                },
            }
            const header_len = try self.readHeader();
            const end = try self.readSequence(header_len);
            if (end > header_len) return makeRecord(self.storage[0..header_len], self.storage[header_len..end]);
        }
    }

    fn readHeader(self: *RecordReader) diagnostics.Error!usize {
        var len: usize = 0;
        while (true) {
            const bytes = try self.window();
            if (bytes.len == 0) return len;
            const line_end = std.mem.indexOfScalar(u8, bytes, '\n');
            const piece = bytes[0 .. line_end orelse bytes.len];
            len = try self.append(len, piece);
            self.consume(piece.len + @intFromBool(line_end != null));
            if (line_end != null) return len;
        }
    }

    fn readSequence(self: *RecordReader, start: usize) diagnostics.Error!usize {
        var len = start;
        var line_start = true;
        while (true) {
            const bytes = try self.window();
            if (bytes.len == 0) {
                self.finish();
                return len;
            }
            const header = findHeader(bytes, line_start);
            if (header == 0) {
                self.startHeader();
                return len;
            }
            const segment = bytes[0 .. header orelse bytes.len];
            len = try self.appendBases(len, segment);
            line_start = segment[segment.len - 1] == '\n';
            self.consume(segment.len);
        }
    }

    fn appendBases(self: *RecordReader, start: usize, segment: []const u8) diagnostics.Error!usize {
        var out = start;
        var in: usize = 0;
        while (segment.len - in >= 2 * SIMD_CHUNK_SIZE and self.storage.len - out >= 2 * SIMD_CHUNK_SIZE) : (in += SIMD_CHUNK_SIZE) {
            const chunk: SimdVec = segment[in..][0..SIMD_CHUNK_SIZE].*;
            const lanes: @Vector(SIMD_CHUNK_SIZE, u1) = @bitCast(chunk > @as(SimdVec, @splat(' ')));
            var bases: u64 = @as(u32, @bitCast(lanes));
            while (bases != 0) {
                const run_start = @ctz(bases);
                const run_len = @ctz(~(bases >> @intCast(run_start)));
                self.storage[out..][0..SIMD_CHUNK_SIZE].* = segment[in + run_start ..][0..SIMD_CHUNK_SIZE].*;
                out += run_len;
                bases &= ~((@as(u64, 1) << @intCast(run_start + run_len)) - 1);
            }
        }
        for (segment[in..], in..) |byte, at| {
            if (!isBase(byte)) continue;
            if (out == self.storage.len) return self.tooLarge(@as(u64, out) + countBases(segment[at..]));
            self.storage[out] = byte;
            out += 1;
        }
        return out;
    }

    fn append(self: *RecordReader, len: usize, bytes: []const u8) diagnostics.Error!usize {
        if (bytes.len > self.storage.len - len) return self.tooLarge(@as(u64, len) + bytes.len);
        @memcpy(self.storage[len..][0..bytes.len], bytes);
        return len + bytes.len;
    }

    fn window(self: *RecordReader) diagnostics.Error![]const u8 {
        if (self.source.buffer.len != 0) {
            return self.source.peekGreedy(1) catch |err| switch (err) {
                error.EndOfStream => return &.{},
                error.ReadFailed => return self.readFailed(err),
            };
        }
        if (!self.byte_held) {
            const count = self.source.readSliceShort(&self.byte) catch |err| return self.readFailed(err);
            if (count == 0) return &.{};
            self.byte_held = true;
        }
        return &self.byte;
    }

    fn consume(self: *RecordReader, count: usize) void {
        if (self.source.buffer.len != 0) {
            self.source.toss(count);
        } else {
            std.debug.assert(count == 1);
            self.byte_held = false;
        }
        self.offset +|= count;
    }

    fn contentBeforeHeader(self: *RecordReader) diagnostics.Error {
        @branchHint(.cold);
        return self.failure.fail(.{
            .details = .{ .@"fasta.content_before_header" = .{ .content_bytes = .{ .at_least = 1 } } },
            .stage = .scan,
            .at = .{ .source = .fasta, .location = .{ .offset = self.preamble_line_start, .line = self.preamble_line, .column = 1 } },
        });
    }

    fn startHeader(self: *RecordReader) void {
        self.header_offset = self.offset;
        self.headers +|= 1;
        self.consume(1);
        self.state = .header;
    }

    fn finish(self: *RecordReader) void {
        self.state = .done;
        self.failure.succeed();
    }

    fn reference(self: *const RecordReader, offset: u64) diagnostics.Reference {
        return .{ .source = .fasta, .location = .{ .offset = offset }, .record = if (self.headers == 0) null else self.headers };
    }

    fn tooLarge(self: *RecordReader, required: u64) diagnostics.Error {
        @branchHint(.cold);
        return self.failure.fail(.{
            .details = .{ .@"resource.line_buffer_exceeded" = .{ .buffer_bytes = self.storage.len, .observed_bytes = .{ .at_least = required } } },
            .stage = .read,
            .at = self.reference(self.header_offset),
        });
    }

    fn readFailed(self: *RecordReader, err: anyerror) diagnostics.Error {
        @branchHint(.cold);
        return self.failure.fail(.{
            .details = diagnostics.readFailure(1, null),
            .stage = .read,
            .at = self.reference(self.offset),
            .cause = .{ .zig = err },
        });
    }

    fn makeRecord(header: []const u8, sequence: []const u8) Record {
        const id_end = findNameDelimiter(header, 0);
        return .{
            .id = header[0..id_end],
            .description = std.mem.trim(u8, header[id_end..], " \t\r"),
            .sequence = sequence,
        };
    }
};

pub const LineRun = extern struct {
    base_start: u64,
    byte_offset: u64,
    line_bytes: u32,
    line_bases: u32,
};

pub const ScannedRecord = struct {
    name: []const u8,
    header_offset: u64,
    reference: *const diagnostics.Reference,
    seq_offset: u64,
    seq_len: u64,
    line_bases: u32,
    line_bytes: u32,
    uses_uniform_formula: bool,
    side_table: []const LineRun = &.{},
    nonuniform_reason: diagnostics.NonuniformReason = .nonuniform_layout,
    nonuniform_line: ?diagnostics.Geometry = null,
};

pub fn RecordScannerWith(comptime Diag: type) type {
    return struct {
        const Self = @This();

        fn lineLimit(diag: Diag, field: diagnostics.IndexField, observed: u64, width_role: diagnostics.LineWidthRole) diagnostics.Error {
            return diag.fail(.{ .@"index.sequence_line_too_long" = .{ .field = field, .observed = .{ .exact = observed }, .limit = std.math.maxInt(u32), .width_role = width_role, .format = diag.format } }, .scan, .fasta, null);
        }

        fn identifierTooLong(diag: Diag, observed: u128, limit: usize) diagnostics.Error {
            return diag.fail(.{ .@"index.identifier_too_long" = .{ .observed_bytes = .{ .at_least = observed }, .limit_bytes = limit, .format = diag.format } }, .scan, .fasta, null);
        }

        diag: Diag,
        allocator: std.mem.Allocator,
        collect_side_tables: bool = false,
        letters: ?*LetterCounter = null,
        skip_long_names: bool = false,
        refuse_damage: bool = false,
        measures_lines: bool = true,
        name_too_long: bool = false,
        active: bool = false,
        in_header: bool = false,
        parsing_name: bool = false,
        at_line_start: bool = true,
        header_start_offset: u64 = 0,
        source_record: u64 = 0,
        expected_record_bytes: usize = WHOLE_RECORD_BYTES,
        source_reference: diagnostics.Reference = .{ .source = .fasta },
        name: std.ArrayList(u8) = .empty,
        seq_offset: u64 = 0,
        seq_offset_set: bool = false,
        line_builder: LineMetricsBuilder = .{},
        dense_block_lines: u16 = DENSE_BLOCK_LINES,
        in_pending_line: bool = false,
        pending_line_bases: u32 = 0,
        pending_line_bytes: u32 = 0,
        pending_pre_lf_bytes: u32 = 0,
        pending_pre_lf_ends_with_cr: bool = false,
        pending_line_file_offset: u64 = 0,
        side_table: std.ArrayList(LineRun) = .empty,
        side_table_bases: u64 = 0,
        side_table_end: u64 = 0,
        side_table_active: bool = false,
        first_uniform_line: ?SideLine = null,
        deferred_short_tail: ?SideLine = null,

        const SideLine = struct { bases: u32, bytes: u32, offset: u64 };

        fn recordDiagnostics(self: *const Self) Diag {
            var diag = self.diag;
            diag.at.location.offset = self.header_start_offset;
            diag.at.record = if (self.source_record == 0) null else self.source_record;
            return diag;
        }

        fn activateSideTable(self: *Self, uniform_lines: u64) !void {
            if (self.side_table_active) return;
            self.side_table_active = true;
            if (uniform_lines == 0) return;
            const first = self.first_uniform_line orelse return self.recordDiagnostics().consistency(.missing_side_table);
            try self.appendLines(first, uniform_lines);
        }

        fn checkZeroBytes(self: *const Self, comptime code: diagnostics.Code, bytes: []const u8, offset: u64) !void {
            if (!self.refuse_damage or !anyVectorized(SIMD_CHUNK_SIZE, bytes, isZero)) return;
            return self.damaged(@unionInit(diagnostics.Details, @tagName(code), .{ .byte = 0, .grammar = .controls_except_tab }), offset + std.mem.findScalar(u8, bytes, 0).?);
        }

        fn checkHeaderMark(self: *const Self, bytes: []const u8, offset: u64) !void {
            if (!self.refuse_damage or self.letters != null) return;
            const at = std.mem.findScalar(u8, bytes, '>') orelse return;
            return self.damaged(.{ .@"fasta.sequence_header_marker" = {} }, offset + at);
        }

        fn damaged(self: *const Self, details: diagnostics.Details, offset: u64) diagnostics.Error {
            @branchHint(.cold);
            var diag = self.recordDiagnostics();
            diag.at.location.offset = offset;
            return diag.fail(details, .scan, .fasta, null);
        }

        fn countLetters(self: *const Self, bytes: []const u8, bases: u64, start: u64) !void {
            const letters = self.letters orelse return;
            letters.add(bytes, bases, start) catch return self.recordDiagnostics().oom(.n_runs, null);
        }

        fn denseLines(self: *Self, data: []const u8, line_bases: u32, line_bytes: u32, offset: u64) !usize {
            const run = if (self.letters) |letters|
                letters.addDenseLines(data, line_bases, line_bytes, self.dense_block_lines, self.line_builder.metrics.seq_len) catch return self.recordDiagnostics().oom(.n_runs, null)
            else
                countDenseLines(Bases, data, 0, line_bases, line_bytes, self.dense_block_lines);
            self.dense_block_lines = run.block_lines;
            if (self.line_builder.metrics.seq_len < WHOLE_RECORD_BYTES) try self.checkHeaderMark(data[0 .. run.lines * line_bytes], offset);
            return run.lines;
        }

        fn startHeader(self: *Self, header_start_offset: u64) !void {
            self.active = true;
            self.in_header = true;
            self.parsing_name = true;
            self.at_line_start = false;
            self.header_start_offset = header_start_offset;
            self.source_record += 1;
            self.source_reference.location.offset = header_start_offset;
            self.source_reference.record = self.source_record;
            self.name.clearRetainingCapacity();
            self.name_too_long = false;
            self.seq_offset = 0;
            self.seq_offset_set = false;
            self.line_builder = .{};
            self.clearPendingLine();
            self.pending_line_file_offset = 0;
            self.side_table_bases = 0;
            self.side_table_end = 0;
            self.side_table.clearRetainingCapacity();
            self.side_table_active = false;
            self.first_uniform_line = null;
            self.deferred_short_tail = null;
        }

        fn appendLines(self: *Self, line: SideLine, count: u64) !void {
            const continues = if (self.side_table.getLastOrNull()) |run|
                line.offset == self.side_table_end and line.bases == run.line_bases and line.bytes == run.line_bytes
            else
                false;
            if (!continues) self.side_table.append(self.allocator, .{
                .base_start = self.side_table_bases,
                .byte_offset = line.offset,
                .line_bytes = line.bytes,
                .line_bases = line.bases,
            }) catch return self.recordDiagnostics().oom(.side_tables, @sizeOf(LineRun));
            self.side_table_bases += count * line.bases;
            self.side_table_end = line.offset + count * line.bytes;
        }

        fn recordSequenceLine(
            self: *Self,
            bases: u32,
            actual_bytes: u32,
            has_lf: bool,
            content_len: u32,
            line_file_offset: u64,
        ) !void {
            self.line_builder.ingestLine(bases, actual_bytes, has_lf, content_len);

            if (!self.collect_side_tables) return;

            if (bases == 0) return;

            const metrics = self.line_builder.metrics;
            const matches_stride = metrics.line_bases > 0 and
                bases == metrics.line_bases and
                actual_bytes == self.line_builder.first_actual_bytes;
            const dense = metrics.first_content_dense and isDenseLineGeometry(metrics.line_bases, metrics.line_bytes);
            const can_use_formula = metrics.is_uniform_width and matches_stride and dense;

            const line = SideLine{ .bases = bases, .bytes = actual_bytes, .offset = line_file_offset };
            if (can_use_formula) {
                if (metrics.line_count == 1) self.first_uniform_line = line;
                return;
            }

            if (self.deferred_short_tail) |short| {
                self.deferred_short_tail = null;
                try self.activateSideTable(metrics.line_count - 2);
                try self.appendLines(short, 1);
                try self.appendLines(line, 1);
                return;
            }

            const short_ok_if_final = metrics.is_uniform_width and
                metrics.line_bases > 0 and
                dense and
                bases <= metrics.line_bases and
                content_len <= self.line_builder.first_content_len and
                actual_bytes <= self.line_builder.first_actual_bytes + 1;
            if (short_ok_if_final) {
                self.deferred_short_tail = line;
                return;
            }

            try self.activateSideTable(metrics.line_count - 1);
            try self.appendLines(line, 1);
        }

        fn noteSeqOffset(self: *Self, line_file_offset: u64) void {
            if (self.seq_offset_set) return;
            self.seq_offset = line_file_offset;
            self.seq_offset_set = true;
        }

        fn strideEligible(self: *const Self) bool {
            if (!self.active or self.in_header or self.in_pending_line) return false;
            if (self.side_table_active or self.deferred_short_tail != null) return false;
            if (self.line_builder.blank_after_bases) return false;
            const m = self.line_builder.metrics;
            if (m.line_count == 0 or !m.is_uniform_width) return false;
            if (!m.first_content_dense or !isDenseLineGeometry(m.line_bases, m.line_bytes)) return false;
            if (self.line_builder.first_actual_bytes != m.line_bytes) return false;
            if (self.line_builder.have_pending and
                (self.line_builder.pending_bases != m.line_bases or
                    self.line_builder.pending_actual_bytes != self.line_builder.first_actual_bytes))
            {
                return false;
            }
            return true;
        }

        fn ingestStrideRun(self: *Self, n_lines: u64) void {
            std.debug.assert(n_lines >= 1);
            std.debug.assert(self.line_builder.metrics.line_count >= 1);
            const bases = self.line_builder.metrics.line_bases;
            const line_bytes = self.line_builder.metrics.line_bytes;
            self.line_builder.metrics.seq_len += n_lines * @as(u64, bases);
            self.line_builder.metrics.line_count += n_lines;
            self.line_builder.pending_bases = bases;
            self.line_builder.pending_actual_bytes = line_bytes;
            self.line_builder.pending_content_len = self.line_builder.first_content_len;
            self.line_builder.pending_has_lf = true;
            self.line_builder.have_pending = true;
            self.at_line_start = true;
        }

        fn extendLastRun(self: *Self, data: []const u8, offset: u64) !usize {
            const run = self.side_table.getLastOrNull() orelse return 0;
            if (offset != self.side_table_end or self.side_table_bases - run.base_start < 2 * @as(u64, run.line_bases)) return 0;
            const lines = try self.denseLines(data, run.line_bases, run.line_bytes, offset);
            if (lines == 0) return 0;
            try self.appendLines(.{ .bases = run.line_bases, .bytes = run.line_bytes, .offset = offset }, lines);
            self.line_builder.metrics.seq_len += lines * @as(u64, run.line_bases);
            self.line_builder.metrics.line_count += lines;
            self.line_builder.blank_after_bases = false;
            return lines * @as(usize, run.line_bytes);
        }

        fn ingestSequenceLine(
            self: *Self,
            data: []const u8,
            line_start: usize,
            line_end: usize,
            has_lf: bool,
            line_file_offset: u64,
        ) !void {
            var content_end = line_end;
            if (content_end > line_start and data[content_end - 1] == '\r') {
                content_end -= 1;
            }

            const actual_bytes: u32 = @intCast((if (has_lf) line_end + 1 else line_end) - line_start);
            const content_len: u32 = @intCast(content_end - line_start);
            const bases = countBasesInLineSlice(data, line_start, content_end);
            if (bases != content_len) {
                var end = content_end;
                while (end > line_start and (data[end - 1] == ' ' or data[end - 1] == '\t')) end -= 1;
                if (bases != end - line_start) try self.checkZeroBytes(.@"fasta.sequence_control_byte", data[line_start..end], line_file_offset);
            }
            try self.checkHeaderMark(data[line_start..content_end], line_file_offset);
            try self.countLetters(data[line_start..content_end], bases, self.line_builder.metrics.seq_len);
            if (bases > 0) self.noteSeqOffset(line_file_offset);

            try self.recordSequenceLine(bases, actual_bytes, has_lf, content_len, line_file_offset);
            self.at_line_start = has_lf;
            self.clearPendingLine();
        }

        fn measuresLine(self: *const Self, data: []const u8) bool {
            if (self.measures_lines) return true;
            if (self.line_builder.metrics.line_count != 0 or !self.at_line_start) return false;
            const near = data[0..@min(data.len, LONG_LINE_BYTES)];
            return findLineFeed(near, 0, near.len) != near.len and std.mem.findScalarPos(u8, near, 1, '>') == null;
        }

        fn takeSequence(self: *Self, data: []const u8, offset: u64) !usize {
            const line_end = findLineFeed(data, 0, data.len);
            const is_line = !self.at_line_start or line_end >= LONG_LINE_BYTES;
            const taken = data[0..if (is_line) @min(line_end + 1, data.len) else std.mem.findScalarPos(u8, data, 1, '>') orelse data.len];
            const start = self.line_builder.metrics.seq_len;
            self.at_line_start = taken[taken.len - 1] == '\n';
            var bases: u64 = std.mem.trimEnd(u8, taken, "\r\n").len;
            const only_bases = is_line and (self.letters.?.addIfDense(taken, bases, start) catch return self.recordDiagnostics().oom(.n_runs, null));
            if (!only_bases) {
                bases = countBases(taken);
                if (bases != taken.len) try self.checkZeroBytes(.@"fasta.sequence_control_byte", taken, offset);
                try self.countLetters(taken, bases, start);
            }
            self.line_builder.metrics.seq_len += bases;
            return taken.len;
        }

        fn clearPendingLine(self: *Self) void {
            self.in_pending_line = false;
            self.pending_line_bases = 0;
            self.pending_line_bytes = 0;
            self.pending_pre_lf_bytes = 0;
            self.pending_pre_lf_ends_with_cr = false;
        }

        fn appendPendingFragment(self: *Self, fragment: []const u8, fragment_file_offset: u64) !void {
            if (!self.in_pending_line) {
                self.clearPendingLine();
                self.in_pending_line = true;
                self.pending_line_file_offset = fragment_file_offset;
            }
            const start = self.line_builder.metrics.seq_len + self.pending_line_bases;
            const only_bases = if (self.letters) |letters|
                letters.addIfDense(fragment, fragment.len, start) catch return self.recordDiagnostics().oom(.n_runs, null)
            else
                false;
            const fragment_bases: u32 = if (only_bases) @intCast(fragment.len) else countBasesInLineSlice(fragment, 0, fragment.len);
            if (fragment_bases != fragment.len) try self.checkZeroBytes(.@"fasta.sequence_control_byte", fragment, fragment_file_offset);
            try self.checkHeaderMark(fragment, fragment_file_offset);
            if (!only_bases) try self.countLetters(fragment, fragment_bases, start);
            var diag = self.recordDiagnostics();
            diag.at.location.offset = self.pending_line_file_offset;
            const next_bases = std.math.add(u32, self.pending_line_bases, fragment_bases) catch
                return lineLimit(diag, .line_bases, @as(u64, self.pending_line_bases) + fragment_bases, .index_geometry);
            const next_bytes = std.math.add(u32, self.pending_line_bytes, @intCast(fragment.len)) catch
                return lineLimit(diag, .line_bytes, @as(u64, self.pending_line_bytes) + fragment.len, .index_geometry);
            self.pending_line_bases = next_bases;
            self.pending_line_bytes = next_bytes;
            self.pending_pre_lf_bytes = next_bytes;
            if (fragment.len > 0) {
                self.pending_pre_lf_ends_with_cr = fragment[fragment.len - 1] == '\r';
            }
        }

        fn commitPendingLine(self: *Self, has_lf: bool) !void {
            if (!self.in_pending_line and self.pending_line_bytes == 0) return;
            var diag = self.recordDiagnostics();
            diag.at.location.offset = self.pending_line_file_offset;
            if (!has_lf and self.pending_line_bytes == std.math.maxInt(u32)) {
                return lineLimit(diag, .line_bytes, @as(u64, self.pending_line_bytes) + 1, .synthetic_separator);
            }
            if (self.pending_line_bases > 0) self.noteSeqOffset(self.pending_line_file_offset);
            var content_len = if (has_lf) self.pending_pre_lf_bytes else self.pending_line_bytes;
            if (content_len > 0 and self.pending_pre_lf_ends_with_cr) {
                content_len -= 1;
            }
            try self.recordSequenceLine(
                self.pending_line_bases,
                self.pending_line_bytes,
                has_lf,
                content_len,
                self.pending_line_file_offset,
            );
            self.at_line_start = has_lf;
            self.clearPendingLine();
        }

        fn finalizeHeader(self: *Self) void {
            self.in_header = false;
            self.at_line_start = true;
        }

        pub fn emitRecord(self: *Self, ctx: anytype, comptime emit: fn (@TypeOf(ctx), ScannedRecord) anyerror!void) !void {
            try self.commitPendingLine(false);
            const metrics = self.line_builder.finish();
            const seq_info = sequenceLengthInfoFromMetrics(metrics);
            if (seq_info.seq_len == 0) {
                self.deferred_short_tail = null;
                return;
            }

            if (!seq_info.uses_uniform_formula and self.collect_side_tables and !self.side_table_active) {
                if (self.deferred_short_tail) |short| {
                    try self.activateSideTable(metrics.line_count - 1);
                    try self.appendLines(short, 1);
                } else {
                    try self.activateSideTable(metrics.line_count);
                }
            }
            self.deferred_short_tail = null;
            if (self.name_too_long) return;
            defer self.finishRecord();
            try emit(ctx, .{
                .name = self.name.items,
                .header_offset = self.header_start_offset,
                .reference = &self.source_reference,
                .seq_offset = self.seq_offset,
                .seq_len = seq_info.seq_len,
                .line_bases = metrics.line_bases,
                .line_bytes = metrics.line_bytes,
                .uses_uniform_formula = seq_info.uses_uniform_formula,
                .side_table = self.side_table.items,
                .nonuniform_reason = if (!metrics.first_content_dense) .sequence_whitespace else self.line_builder.nonuniform_reason,
                .nonuniform_line = if (!metrics.first_content_dense) null else self.line_builder.nonuniform_line,
            });
        }

        fn finishRecord(self: *Self) void {
            if (self.letters) |letters| letters.record +%= 1;
        }

        fn takeWholeRecord(
            self: *Self,
            data: []const u8,
            header: usize,
            file_offset: u64,
            max_name_len: ?usize,
            ctx: anytype,
            comptime emit: fn (@TypeOf(ctx), ScannedRecord) anyerror!void,
        ) !?usize {
            const window = data[0..@min(data.len, header + WHOLE_RECORD_BYTES)];
            const expected = header + self.expected_record_bytes;
            var limit = if (expected < window.len and window[expected] == '>' and window[expected - 1] == '\n') expected else window.len;
            while (true) {
                const record = wholeRecord(window, header, limit) catch |err| {
                    if (err == error.Uneven) return null;
                    limit = crossedHeader(window[0..limit], header) orelse return null;
                    continue;
                };
                const name = data[header + 1 .. record.name_end];
                if (max_name_len) |max| if (name.len > max) return null;
                const dense = if (self.letters) |letters|
                    letters.addIfDense(record.sequence, record.bases, 0) catch return self.recordDiagnostics().oom(.n_runs, null)
                else
                    holdsOnlySequence(record.sequence, record.sequence.len - record.bases);
                if (!dense) {
                    limit = crossedHeader(window[0..record.next_header], header) orelse return null;
                    continue;
                }
                defer self.finishRecord();
                self.expected_record_bytes = if (limit == window.len) WHOLE_RECORD_BYTES else record.next_header - header;
                self.source_record += 1;
                self.header_start_offset = file_offset + header;
                self.source_reference.location.offset = self.header_start_offset;
                self.source_reference.record = self.source_record;
                try emit(ctx, .{
                    .name = name,
                    .header_offset = self.header_start_offset,
                    .reference = &self.source_reference,
                    .seq_offset = file_offset + record.sequence_start,
                    .seq_len = record.bases,
                    .line_bases = record.line_bases,
                    .line_bytes = record.line_bases + 1,
                    .uses_uniform_formula = true,
                });
                return record.next_header;
            }
        }

        pub fn processChunk(
            state: *Self,
            data: []const u8,
            file_offset: u64,
            max_name_len: ?usize,
            ctx: anytype,
            comptime emit: fn (@TypeOf(ctx), ScannedRecord) anyerror!void,
        ) !void {
            var i: usize = 0;

            if (state.in_pending_line) {
                const nl = findLineFeed(data, 0, data.len);
                if (nl >= data.len) {
                    try state.appendPendingFragment(data, file_offset);
                    return;
                }

                try state.appendPendingFragment(data[0..nl], file_offset);
                state.pending_line_bytes = std.math.add(u32, state.pending_line_bytes, 1) catch {
                    var diag = state.recordDiagnostics();
                    diag.at.location.offset = state.pending_line_file_offset;
                    return lineLimit(diag, .line_bytes, @as(u64, state.pending_line_bytes) + 1, .index_geometry);
                };
                try state.commitPendingLine(true);
                i = nl + 1;
            }

            while (i < data.len) {
                const byte_offset = file_offset + @as(u64, @intCast(i));
                const byte = data[i];

                if (state.at_line_start and byte == '>') {
                    if (state.active) {
                        try state.emitRecord(ctx, emit);
                        state.active = false;
                    }
                    if (byte_offset - state.header_start_offset <= WHOLE_RECORD_BYTES) {
                        if (try state.takeWholeRecord(data, i, file_offset, max_name_len, ctx, emit)) |next_header| {
                            i = next_header;
                            continue;
                        }
                    }
                    try state.startHeader(byte_offset);
                    i += 1;
                    continue;
                }

                if (state.in_header) {
                    if (state.parsing_name) {
                        const name_end = findNameDelimiter(data, i);

                        const fragment = data[i..name_end];
                        try state.checkZeroBytes(.@"fasta.header_control_byte", fragment, byte_offset);
                        if (max_name_len) |limit| {
                            if (state.name_too_long or state.name.items.len > limit or fragment.len > limit - state.name.items.len) {
                                if (!state.skip_long_names) return identifierTooLong(state.recordDiagnostics(), @as(u128, state.name.items.len) + fragment.len, limit);
                                state.name_too_long = true;
                            }
                        }
                        if (!state.name_too_long) state.name.appendSlice(state.allocator, fragment) catch return state.recordDiagnostics().oom(.names, fragment.len);
                        i = name_end;
                        if (i >= data.len) return;
                        if (data[i] == '\n') {
                            state.finalizeHeader();
                            i += 1;
                            continue;
                        }
                        state.parsing_name = false;
                    }

                    const header_end = findLineFeed(data, i, data.len);
                    try state.checkZeroBytes(.@"fasta.header_control_byte", data[i..header_end], file_offset + i);
                    if (header_end >= data.len) return;
                    state.finalizeHeader();
                    i = header_end + 1;
                    continue;
                }

                if (!state.active) {
                    state.at_line_start = byte == '\n';
                    i += 1;
                    continue;
                }

                if (state.at_line_start and state.strideEligible()) {
                    const line_bases = state.line_builder.metrics.line_bases;
                    const line_bytes = state.line_builder.metrics.line_bytes;
                    const run_lines = try state.denseLines(data[i..], line_bases, line_bytes, byte_offset);
                    if (run_lines > 0) {
                        state.ingestStrideRun(run_lines);
                        i += run_lines * @as(usize, line_bytes);
                    }
                    if (i >= data.len) return;
                    if (data[i] == '>') continue;
                    if (state.measures_lines and data.len - i < line_bytes) {
                        if (findLineFeed(data, i, data.len) >= data.len) {
                            try state.appendPendingFragment(
                                data[i..],
                                file_offset + @as(u64, @intCast(i)),
                            );
                            return;
                        }
                    }
                }

                if (state.at_line_start) {
                    const taken = try state.extendLastRun(data[i..], file_offset + i);
                    if (taken != 0) {
                        i += taken;
                        continue;
                    }
                }

                if (!state.measuresLine(data[i..])) {
                    i += try state.takeSequence(data[i..], file_offset + i);
                    continue;
                }

                const line_start = i;
                const nl = findLineFeed(data, i, data.len);
                if (nl >= data.len) {
                    try state.appendPendingFragment(
                        data[line_start..],
                        file_offset + @as(u64, @intCast(line_start)),
                    );
                    return;
                }

                try state.ingestSequenceLine(
                    data,
                    line_start,
                    nl,
                    true,
                    file_offset + @as(u64, @intCast(line_start)),
                );
                i = nl + 1;
            }
        }
    };
}

pub const ScanOptions = struct {
    collect_side_tables: bool = false,
    require_initial_header: bool = false,
    letters: ?*LetterCounter = null,
    refuse_damage: bool = false,
    measures_lines: bool = true,
    failure: *diagnostics.Failure,
};

const ScanReference = struct {
    source: ?diagnostics.SourceId = null,
    location: struct { offset: ?u64 = null } = .{},
    record: ?u64 = null,

    fn reference(self: @This()) diagnostics.Reference {
        return .{ .source = self.source, .location = .{ .offset = self.location.offset }, .record = self.record };
    }
};

pub const ScanDiagnostics = struct {
    failure: *diagnostics.Failure,
    format: diagnostics.Format = .zfi,
    deferred: bool = false,
    at: ScanReference = .{ .source = .fasta },

    pub fn forRecord(self: @This(), record: ScannedRecord) @This() {
        var diag = self;
        diag.at = .{ .source = .fasta, .location = .{ .offset = record.header_offset }, .record = record.reference.record };
        return diag;
    }

    pub fn failReadAt(self: @This(), source: diagnostics.SourceId, offset: u64, requested: u64, received: ?u64, cause: ?anyerror) diagnostics.Error {
        @branchHint(.cold);
        var diag = self;
        diag.at = .{ .source = source, .location = .{ .offset = offset } };
        return diag.fail(diagnostics.readFailure(requested, received), .read, source, cause);
    }

    pub fn fail(self: @This(), details: diagnostics.Details, stage: diagnostics.Stage, source: diagnostics.SourceId, cause: ?anyerror) diagnostics.Error {
        @branchHint(.cold);
        const failure = self.failure;
        var at = self.at;
        if (at.source != source) at = .{};
        at.source = source;
        const diagnostic = diagnostics.Diagnostic{ .details = details, .stage = stage, .at = at.reference(), .cause = if (cause) |err| .{ .zig = err } else null };
        if (self.deferred) {
            failure.deferFailure(diagnostic);
            return diagnostics.metadata(diagnostic.code()).returned_error;
        }
        return failure.fail(diagnostic);
    }

    pub fn oom(self: @This(), role: diagnostics.AllocationRole, bytes: ?u64) error{OutOfMemory} {
        @branchHint(.cold);
        switch (self.failure.fail(.{ .details = .{ .@"resource.out_of_memory" = .{ .allocation_role = role, .requested_bytes = bytes } }, .stage = .allocate, .at = self.at.reference(), .cause = .{ .zig = error.OutOfMemory } })) {
            else => {},
        }
        return error.OutOfMemory;
    }

    pub fn capacity(self: @This(), role: diagnostics.CapacityRole, limit: u128, required: u128) diagnostics.Error {
        @branchHint(.cold);
        return self.fail(.{ .@"resource.capacity_limit_exceeded" = .{ .capacity_role = role, .limit = limit, .required = .{ .exact = required } } }, .allocate, self.at.source orelse .fasta, null);
    }

    pub fn consistency(self: @This(), check: diagnostics.Check) diagnostics.Error {
        @branchHint(.cold);
        return self.fail(.{ .@"internal.consistency_failed" = .{ .component = .indexer, .check = check } }, .scan, self.at.source orelse .fasta, null);
    }

    pub fn recordLimit(self: @This(), count: u64) diagnostics.Error {
        return self.fail(.{ .@"index.record_count_limit_exceeded" = .{ .record_count = .{ .exact = count }, .max_records = std.math.maxInt(u32), .format = self.format } }, .scan, .fasta, null);
    }
};

const RecordScanner = RecordScannerWith(ScanDiagnostics);

fn CountedEmitter(comptime Ctx: type, comptime emitRecord: fn (Ctx, ScannedRecord) anyerror!void) type {
    return struct {
        ctx: Ctx,
        record_count: *u32,
        diag: ScanDiagnostics,

        fn emit(self: *@This(), record: ScannedRecord) anyerror!void {
            if (self.record_count.* == std.math.maxInt(u32)) {
                @branchHint(.cold);
                return self.diag.forRecord(record).recordLimit(@as(u64, self.record_count.*) + 1);
            }
            try emitRecord(self.ctx, record);
            self.record_count.* += 1;
        }
    };
}

pub fn checkBufferSize(len: usize, failure: *diagnostics.Failure) !void {
    if (len == 0 or len > std.math.maxInt(u32)) {
        @branchHint(.cold);
        const diag = ScanDiagnostics{ .failure = failure };
        if (len == 0) return diag.fail(.{ .@"usage.invalid_option_value" = .{ .option = .read_buffer, .expected = .nonempty_buffer } }, .scan, .fasta, null);
        return diag.capacity(.reader_buffer, std.math.maxInt(u32), len);
    }
}

pub fn scanRecords(
    allocator: std.mem.Allocator,
    reader: *std.Io.Reader,
    read_buf: []u8,
    options: ScanOptions,
    ctx: anytype,
    comptime emitRecord: fn (@TypeOf(ctx), ScannedRecord) anyerror!void,
) !u32 {
    try checkBufferSize(read_buf.len, options.failure);
    var state = RecordScanner{
        .allocator = allocator,
        .collect_side_tables = options.collect_side_tables,
        .letters = options.letters,
        .refuse_damage = options.refuse_damage,
        .measures_lines = options.measures_lines,
        .diag = .{ .failure = options.failure, .format = if (options.collect_side_tables) .zfi else .fai },
    };
    defer state.name.deinit(allocator);
    defer if (options.collect_side_tables) state.side_table.deinit(allocator);
    var record_count: u32 = 0;
    var emitter = CountedEmitter(@TypeOf(ctx), emitRecord){ .ctx = ctx, .record_count = &record_count, .diag = state.diag };
    const max_name_len: usize = MAX_NAME_BYTES;
    var file_offset: u64 = 0;
    var preamble = options.require_initial_header;
    var preamble_line_start: u64 = 0;
    var in_comment = false;

    while (true) {
        var read_diag = state.diag;
        read_diag.at = .{ .source = .fasta, .location = .{ .offset = file_offset } };
        const n = reader.readSliceShort(read_buf) catch |err| return read_diag.fail(diagnostics.readFailure(read_buf.len, null), .read, .fasta, err);
        if (n == 0) break;
        if (file_offset == 0) if (diagnostics.compressedInput(read_buf[0..n])) |found| return read_diag.fail(found.details, found.stage, .fasta, null);
        if (preamble) {
            for (read_buf[0..n], 0..) |byte, i| {
                const at = file_offset + i;
                if (in_comment and byte != '\n') continue;
                switch (byte) {
                    ' ', '\t', '\r' => {},
                    '\n' => {
                        preamble_line_start = at + 1;
                        in_comment = false;
                    },
                    else => {
                        if (byte == '>' and at == preamble_line_start) {
                            preamble = false;
                            break;
                        }
                        in_comment = byte == ';' and at == preamble_line_start;
                        if (in_comment) continue;
                        read_diag.at.location.offset = at;
                        return read_diag.fail(.{ .@"index.initial_header_required" = .{ .byte = byte, .required_offset = preamble_line_start } }, .scan, .fasta, null);
                    },
                }
            }
        }
        const next_offset = std.math.add(u64, file_offset, n) catch return read_diag.fail(.{ .@"resource.count_overflow" = .{ .counter = .source_bytes, .max_value = std.math.maxInt(u64), .current = file_offset, .increment = n } }, .scan, .fasta, null);
        try state.processChunk(read_buf[0..n], file_offset, max_name_len, &emitter, @TypeOf(emitter).emit);
        file_offset = next_offset;
    }

    if (preamble) return state.diag.fail(.{ .@"fasta.no_records" = {} }, .scan, .fasta, null);

    if (state.active) {
        try state.emitRecord(&emitter, @TypeOf(emitter).emit);
    }

    return record_count;
}

const LONG_LINE_BYTES = 4096;

const WHOLE_RECORD_BYTES = 16 * 1024;
const WHOLE_RECORD_HEADER_BYTES = 512;

const WholeRecord = struct { name_end: usize, sequence_start: usize, sequence: []const u8, next_header: usize, bases: u64, line_bases: u32 };

fn wholeRecord(window: []const u8, header: usize, limit: usize) error{ Uneven, CutOff }!WholeRecord {
    const name_end = findNameDelimiter(window, header + 1);
    const sequence_start = findLineFeed(window, name_end, window.len) + 1;
    if (sequence_start - header > WHOLE_RECORD_HEADER_BYTES or sequence_start >= window.len or !isBase(window[sequence_start]) or window[sequence_start] == '>') return error.Uneven;
    const first_line_end = findLineFeed(window, sequence_start, window.len);
    if (!isBase(window[first_line_end - 1])) return error.Uneven;
    const line_bases = first_line_end - sequence_start;
    var full_lines_end = first_line_end + 1;
    while (full_lines_end + line_bases < limit and window[full_lines_end + line_bases] == '\n' and window[full_lines_end] != '>') full_lines_end += line_bases + 1;
    if (full_lines_end >= window.len) return error.CutOff;
    var lines = (full_lines_end - sequence_start) / (line_bases + 1);
    var sequence_end = full_lines_end;
    if (window[full_lines_end] != '>' and window[full_lines_end] != '\n') {
        const short_line_end = findLineFeed(window, full_lines_end, window.len);
        if (short_line_end == window.len) return error.CutOff;
        if (short_line_end - full_lines_end >= line_bases) return error.Uneven;
        sequence_end = short_line_end + 1;
        lines += 1;
    }
    var next_header = sequence_end;
    while (next_header < window.len and window[next_header] == '\n') next_header += 1;
    if (next_header >= window.len) return error.CutOff;
    if (window[next_header] != '>') return error.Uneven;
    const sequence = window[sequence_start..sequence_end];
    return .{ .name_end = name_end, .sequence_start = sequence_start, .sequence = sequence, .next_header = next_header, .bases = sequence.len - lines, .line_bases = @intCast(line_bases) };
}

fn crossedHeader(lines: []const u8, header: usize) ?usize {
    @branchHint(.cold);
    return header + 1 + (findHeader(lines[header + 1 ..], false) orelse return null);
}

fn findHeader(bytes: []const u8, line_start: bool) ?usize {
    if (line_start and bytes[0] == '>') return 0;
    var from: usize = 0;
    while (std.mem.indexOfScalarPos(u8, bytes, from, '>')) |at| : (from = at + 1) {
        if (at > 0 and bytes[at - 1] == '\n') return at;
    }
    return null;
}

const LineMetrics = struct {
    seq_len: u64 = 0,
    line_bases: u32 = 0,
    line_bytes: u32 = 0,
    is_uniform_width: bool = true,
    line_count: u64 = 0,
    first_content_dense: bool = false,
};

const SequenceLengthInfo = struct {
    seq_len: u64,
    uses_uniform_formula: bool,
};

fn findLineFeed(data: []const u8, start: usize, end: usize) usize {
    var position = start;
    inline for (.{ 4 * SIMD_CHUNK_SIZE, SIMD_CHUNK_SIZE }) |width| {
        const Bytes = @Vector(width, u8);
        while (end - position >= width) : (position += width) {
            const line_feeds: std.meta.Int(.unsigned, width) = @bitCast(@as(Bytes, data[position..][0..width].*) == @as(Bytes, @splat('\n')));
            if (line_feeds != 0) return position + @ctz(line_feeds);
        }
    }
    while (position < end and data[position] != '\n') position += 1;
    return position;
}

const LineMetricsBuilder = struct {
    metrics: LineMetrics = .{},
    nonuniform_reason: diagnostics.NonuniformReason = .nonuniform_layout,
    nonuniform_line: ?diagnostics.Geometry = null,
    first_actual_bytes: u32 = 0,
    first_content_len: u32 = 0,
    pending_bases: u32 = 0,
    pending_actual_bytes: u32 = 0,
    pending_content_len: u32 = 0,
    pending_has_lf: bool = false,
    have_pending: bool = false,
    blank_after_bases: bool = false,
    blank_bytes: u32 = 0,

    fn markNonuniform(self: *LineMetricsBuilder, reason: diagnostics.NonuniformReason, bases: u32, actual_bytes: u32, has_lf: bool) void {
        @branchHint(.cold);
        if (self.metrics.is_uniform_width) {
            self.nonuniform_reason = reason;
            self.nonuniform_line = .{ .line_bases = bases, .line_bytes = if (has_lf) actual_bytes else @as(u64, actual_bytes) + 1 };
        }
        self.metrics.is_uniform_width = false;
    }

    fn ingestLine(self: *LineMetricsBuilder, bases: u32, actual_bytes: u32, has_lf: bool, content_len: u32) void {
        if (bases == 0) {
            if (self.metrics.line_count > 0 and !self.blank_after_bases) {
                self.blank_after_bases = true;
                self.blank_bytes = actual_bytes;
            }
            return;
        }
        if (self.metrics.line_count > 1 and self.have_pending) {
            if (self.pending_bases != self.metrics.line_bases or
                self.pending_actual_bytes != self.first_actual_bytes)
            {
                const reason: diagnostics.NonuniformReason = if (self.pending_bases < self.metrics.line_bases) .interior_short_line else if (self.pending_bases > self.metrics.line_bases) .wider_line else .mixed_line_endings;
                self.markNonuniform(reason, self.pending_bases, self.pending_actual_bytes, self.pending_has_lf);
            }
        }
        if (self.blank_after_bases) {
            self.markNonuniform(.interior_blank_line, 0, self.blank_bytes, true);
            self.blank_after_bases = false;
        }
        self.metrics.seq_len += bases;
        self.metrics.line_count += 1;
        if (bases != content_len) {
            self.markNonuniform(.sequence_whitespace, bases, actual_bytes, has_lf);
        }

        if (self.metrics.line_count == 1) {
            self.first_actual_bytes = actual_bytes;
            self.first_content_len = content_len;
            self.metrics.line_bases = bases;
            self.metrics.line_bytes = if (has_lf) actual_bytes else actual_bytes + 1;
            const sep_len = if (has_lf) actual_bytes -| content_len else @as(u32, 1);
            self.metrics.first_content_dense = bases == content_len and (sep_len == 1 or sep_len == 2);
        }

        self.pending_bases = bases;
        self.pending_actual_bytes = actual_bytes;
        self.pending_content_len = content_len;
        self.pending_has_lf = has_lf;
        self.have_pending = true;
    }

    fn finish(self: *LineMetricsBuilder) LineMetrics {
        self.blank_after_bases = false;
        if (self.metrics.line_count > 1 and self.have_pending) {
            if (self.pending_bases > self.metrics.line_bases or
                self.pending_content_len > self.first_content_len)
            {
                self.markNonuniform(.wider_line, self.pending_bases, self.pending_actual_bytes, self.pending_has_lf);
            }
        }
        return self.metrics;
    }
};

fn sequenceLengthInfoFromMetrics(metrics: LineMetrics) SequenceLengthInfo {
    if (metrics.seq_len == 0) return .{ .seq_len = 0, .uses_uniform_formula = false };
    if (!metrics.is_uniform_width or metrics.line_bases == 0 or !metrics.first_content_dense) {
        return .{ .seq_len = metrics.seq_len, .uses_uniform_formula = false };
    }
    return .{
        .seq_len = metrics.seq_len,
        .uses_uniform_formula = isDenseLineGeometry(metrics.line_bases, metrics.line_bytes),
    };
}

pub fn PackedNamesWith(comptime Diag: type) type {
    return struct {
        diag: Diag,
        allocator: std.mem.Allocator,
        blocks: std.ArrayList([]u8) = .empty,
        position: usize = 0,
        map: Map,
        const BLOCK_BYTES = 128 * 1024;
        const Ref = struct { offset: u32, len: u32 };
        const Context = struct {
            owner: *PackedNames,
            pub fn hash(self: @This(), ref: Ref) u64 {
                return std.hash_map.hashString(self.owner.bytes(ref));
            }
            pub fn eql(self: @This(), a: Ref, b: Ref) bool {
                return a.len == b.len and std.mem.eql(u8, self.owner.bytes(a), self.owner.bytes(b));
            }
        };
        const Lookup = struct {
            owner: *PackedNames,
            pub fn hash(_: @This(), name: []const u8) u64 {
                return std.hash_map.hashString(name);
            }
            pub fn eql(self: @This(), name: []const u8, ref: Ref) bool {
                return name.len == ref.len and std.mem.eql(u8, name, self.owner.bytes(ref));
            }
        };
        const Map = std.HashMap(Ref, void, Context, std.hash_map.default_max_load_percentage);

        pub fn init(allocator: std.mem.Allocator, diag: Diag) @This() {
            return .{ .diag = diag, .allocator = allocator, .map = Map.initContext(allocator, .{ .owner = undefined }) };
        }

        pub fn deinit(self: *@This()) void {
            self.map.deinit();
            for (self.blocks.items) |block| self.allocator.free(block);
            self.blocks.deinit(self.allocator);
        }

        fn bytes(self: *@This(), ref: Ref) []const u8 {
            if (ref.len == 0) return &.{};
            return self.blocks.items[ref.offset / BLOCK_BYTES][ref.offset % BLOCK_BYTES ..][0..ref.len];
        }

        pub fn observe(self: *@This(), name: []const u8) !bool {
            std.debug.assert(name.len <= BLOCK_BYTES);
            self.map.ctx.owner = self;
            const entry = self.map.getOrPutAdapted(name, Lookup{ .owner = self }) catch return self.diag.oom(.dedup_table, null);
            if (entry.found_existing) return true;
            errdefer self.map.removeByPtr(entry.key_ptr);
            const remaining = BLOCK_BYTES - self.position % BLOCK_BYTES;
            if (name.len > remaining) {
                self.position = std.math.add(usize, self.position, remaining) catch return self.diag.capacity(.name_offset, std.math.maxInt(usize), @as(u128, self.position) + remaining);
            }
            const offset = std.math.cast(u32, self.position) orelse return self.diag.capacity(.name_offset, std.math.maxInt(u32), self.position);
            const next_position = std.math.add(usize, self.position, name.len) catch return self.diag.capacity(.name_offset, std.math.maxInt(usize), @as(u128, self.position) + name.len);
            if (next_position > std.math.maxInt(u32)) return self.diag.capacity(.name_offset, std.math.maxInt(u32), next_position);
            if (name.len != 0 and self.position / BLOCK_BYTES == self.blocks.items.len) {
                const block = self.allocator.alloc(u8, BLOCK_BYTES) catch return self.diag.oom(.names, BLOCK_BYTES);
                self.blocks.append(self.allocator, block) catch {
                    self.allocator.free(block);
                    return self.diag.oom(.names, null);
                };
            }
            const reference = Ref{ .offset = offset, .len = @intCast(name.len) };
            if (name.len != 0) @memcpy(self.blocks.items[self.position / BLOCK_BYTES][self.position % BLOCK_BYTES ..][0..name.len], name);
            self.position = next_position;
            entry.key_ptr.* = reference;
            return false;
        }

        const PackedNames = @This();
    };
}

const CACHE_BYTES = 512 * 1024;
const CACHE_BLOCK_BYTES: usize = 128 * 1024;
pub const MAX_NAME_BYTES = std.math.maxInt(u16);

pub fn SourceDedupWith(comptime Diag: type) type {
    return struct {
        diag: Diag,
        allocator: std.mem.Allocator,
        io: std.Io,
        file: std.Io.File,
        tables: union(enum) { narrow: Tables(u32), wide: Tables(u64) },
        chunk: []const u8 = &.{},
        chunk_offset: u64 = 0,
        cache: std.ArrayList(u8) = .empty,
        scratch: std.ArrayList(u8) = .empty,
        cache_full: bool = false,
        allocation_failed: bool = false,
        source_match: bool = false,
        hot_blocks: std.ArrayList([]u8) = .empty,
        hot_len: usize = 0,
        read_failure: ?diagnostics.Error = null,

        pub fn init(allocator: std.mem.Allocator, diag: Diag, io: std.Io, file: std.Io.File, size: u64) @This() {
            return .{
                .diag = diag,
                .allocator = allocator,
                .io = io,
                .file = file,
                .tables = if (size <= std.math.maxInt(u31) - CACHE_BYTES) .{ .narrow = Tables(u32).init(allocator) } else .{ .wide = Tables(u64).init(allocator) },
            };
        }

        pub fn deinit(self: *@This()) void {
            switch (self.tables) {
                .narrow => |*set| set.deinit(),
                .wide => |*set| set.deinit(),
            }
            self.cache.deinit(self.allocator);
            self.scratch.deinit(self.allocator);
            for (self.hot_blocks.items) |block| self.allocator.free(block);
            self.hot_blocks.deinit(self.allocator);
        }

        pub fn setChunk(self: *@This(), data: []const u8, offset: u64) void {
            self.chunk = data;
            self.chunk_offset = offset;
        }

        pub fn observe(self: *@This(), name: []const u8, offset: u64) !bool {
            return self.observeFingerprint(name, offset, @truncate(hashName(name)));
        }

        pub fn prefetch(self: *@This(), hash: u64) u32 {
            const fingerprint: u32 = @truncate(hash);
            switch (self.tables) {
                inline else => |*set| set.prefetch(fingerprint),
            }
            return fingerprint;
        }

        pub fn observeFingerprint(self: *@This(), name: []const u8, offset: u64, fingerprint: u32) !bool {
            return switch (self.tables) {
                .narrow => |*set| if (offset >= Tables(u32).CACHE_FLAG)
                    self.diag.capacity(.name_cache_offset, Tables(u32).CACHE_FLAG - 1, offset)
                else
                    set.observeWithFingerprint(self, name, @intCast(offset), fingerprint),
                .wide => |*set| if (offset >= Tables(u64).CACHE_FLAG)
                    self.diag.capacity(.name_cache_offset, Tables(u64).CACHE_FLAG - 1, offset)
                else
                    set.observeWithFingerprint(self, name, offset, fingerprint),
            };
        }

        const CacheEncoding = struct { header: [7]u8, size: usize, middle: []const u8 };

        fn encodeCacheName(name: []const u8, prefix: usize, suffix: usize) CacheEncoding {
            const middle = name[prefix .. name.len - suffix];
            const short = prefix <= 255 and suffix <= 255 and middle.len <= 255;
            const header_size: usize = if (short) 4 else 7;
            var header: [7]u8 = undefined;
            if (name.len <= 253 and name.len + 1 <= header_size + middle.len) {
                header[0] = @intCast(name.len);
                return .{ .header = header, .size = 1, .middle = name };
            }
            if (short) {
                header[0] = 254;
                header[1] = @intCast(prefix);
                header[2] = @intCast(suffix);
                header[3] = @intCast(middle.len);
            } else {
                header[0] = 255;
                std.mem.writeInt(u16, header[1..3], @intCast(prefix), .little);
                std.mem.writeInt(u16, header[3..5], @intCast(suffix), .little);
                std.mem.writeInt(u16, header[5..7], @intCast(middle.len), .little);
            }
            return .{ .header = header, .size = header_size, .middle = middle };
        }

        fn cacheAnchor(self: *@This(), base: usize) []const u8 {
            return switch (self.cache.items[base]) {
                0...253 => |len| self.cache.items[base + 1 ..][0..len],
                254 => self.cache.items[base + 4 ..][0..self.cache.items[base + 3]],
                255 => self.cache.items[base + 7 ..][0..std.mem.readInt(u16, self.cache.items[base + 5 ..][0..2], .little)],
            };
        }

        fn remember(self: *@This(), name: []const u8, offset: u64, flag: u64) !u64 {
            std.debug.assert(name.len <= MAX_NAME_BYTES);
            if (self.cache_full or self.cache.items.len >= CACHE_BYTES) return offset;
            var prefix: usize = 0;
            var suffix: usize = 0;
            if (name.len >= 16 and self.cache.items.len % CACHE_BLOCK_BYTES != 0) {
                const base = (self.cache.items.len - 1) & ~(CACHE_BLOCK_BYTES - 1);
                const anchor = self.cacheAnchor(base);
                prefix = commonPrefix(name, anchor);
                suffix = commonSuffix(name, anchor, prefix);
            }
            var encoded = encodeCacheName(name, prefix, suffix);
            var start = self.cache.items.len;
            const remaining = CACHE_BLOCK_BYTES - (start % CACHE_BLOCK_BYTES);
            if (encoded.size + encoded.middle.len > remaining) {
                start += remaining;
                encoded = encodeCacheName(name, 0, 0);
            }
            if (start + encoded.size + encoded.middle.len > CACHE_BYTES) {
                self.cache_full = true;
                return offset;
            }
            if (self.cache.capacity == 0) self.cache.ensureTotalCapacity(self.allocator, CACHE_BYTES) catch return self.diag.oom(.name_cache, CACHE_BYTES);
            self.cache.items.len = start;
            self.cache.appendSliceAssumeCapacity(encoded.header[0..encoded.size]);
            self.cache.appendSliceAssumeCapacity(encoded.middle);
            return flag | start;
        }

        fn sameCached(self: *@This(), name: []const u8, start: usize) bool {
            const tag = self.cache.items[start];
            if (tag <= 253) {
                return name.len == tag and std.mem.eql(u8, name, self.cache.items[start + 1 ..][0..tag]);
            }
            const prefix: usize = if (tag == 254) self.cache.items[start + 1] else std.mem.readInt(u16, self.cache.items[start + 1 ..][0..2], .little);
            const suffix: usize = if (tag == 254) self.cache.items[start + 2] else std.mem.readInt(u16, self.cache.items[start + 3 ..][0..2], .little);
            const middle_len: usize = if (tag == 254) self.cache.items[start + 3] else std.mem.readInt(u16, self.cache.items[start + 5 ..][0..2], .little);
            const header_len: usize = if (tag == 254) 4 else 7;
            if (name.len != prefix + suffix + middle_len) return false;
            const anchor = self.cacheAnchor(start & ~(CACHE_BLOCK_BYTES - 1));
            return std.mem.eql(u8, name[0..prefix], anchor[0..prefix]) and
                std.mem.eql(u8, name[prefix..][0..middle_len], self.cache.items[start + header_len ..][0..middle_len]) and
                std.mem.eql(u8, name[name.len - suffix ..], anchor[anchor.len - suffix ..]);
        }

        fn appendHot(self: *@This(), input: []const u8) !void {
            var remaining = input;
            while (remaining.len != 0) {
                const block_index = self.hot_len / CACHE_BLOCK_BYTES;
                const within = self.hot_len % CACHE_BLOCK_BYTES;
                if (block_index == self.hot_blocks.items.len) {
                    const block = self.allocator.alloc(u8, CACHE_BLOCK_BYTES) catch return self.diag.oom(.retained_names, CACHE_BLOCK_BYTES);
                    errdefer self.allocator.free(block);
                    self.hot_blocks.append(self.allocator, block) catch return self.diag.oom(.retained_names, null);
                }
                const n = @min(remaining.len, CACHE_BLOCK_BYTES - within);
                @memcpy(self.hot_blocks.items[block_index][within..][0..n], remaining[0..n]);
                self.hot_len += n;
                remaining = remaining[n..];
            }
        }

        fn rememberHot(self: *@This(), name: []const u8, flag: u64) !u64 {
            std.debug.assert(name.len <= MAX_NAME_BYTES);
            if (self.hot_len % CACHE_BLOCK_BYTES == CACHE_BLOCK_BYTES - 1) try self.appendHot(&.{0});
            const start = self.hot_len;
            if (@as(u128, CACHE_BYTES) + start >= flag) return self.diag.capacity(.name_cache_offset, flag - 1, @as(u128, CACHE_BYTES) + start);
            var header: [2]u8 = undefined;
            std.mem.writeInt(u16, &header, @intCast(name.len), .little);
            try self.appendHot(&header);
            try self.appendHot(name);
            return flag | (CACHE_BYTES + start);
        }

        fn sameHot(self: *@This(), name: []const u8, start: usize) bool {
            const header_block = self.hot_blocks.items[start / CACHE_BLOCK_BYTES];
            const len = std.mem.readInt(u16, header_block[start % CACHE_BLOCK_BYTES ..][0..2], .little);
            if (len != name.len) return false;
            if (name.len == 0) return true;
            const bytes_start = start + 2;
            const within = bytes_start % CACHE_BLOCK_BYTES;
            const n = @min(name.len, CACHE_BLOCK_BYTES - within);
            const block_index = bytes_start / CACHE_BLOCK_BYTES;
            if (!std.mem.eql(u8, name[0..n], self.hot_blocks.items[block_index][within..][0..n])) return false;
            return n == name.len or std.mem.eql(u8, name[n..], self.hot_blocks.items[block_index + 1][0 .. name.len - n]);
        }

        pub fn sameName(self: *@This(), name: []const u8, offset: u64, flag: u64) bool {
            if (offset & flag != 0) {
                const start: usize = @intCast(offset & ~flag);
                return if (start < CACHE_BYTES) self.sameCached(name, start) else self.sameHot(name, start - CACHE_BYTES);
            }
            const needed = name.len + 1;
            if (offset >= self.chunk_offset and offset - self.chunk_offset <= self.chunk.len) {
                const start: usize = @intCast(offset - self.chunk_offset);
                if (needed <= self.chunk.len - start) return sameBytes(name, self.chunk[start..][0..needed]);
            }
            self.scratch.resize(self.allocator, needed) catch {
                switch (self.diag.oom(.retained_names, needed)) {
                    else => {},
                }
                self.allocation_failed = true;
                return false;
            };
            const read = self.file.readPositionalAll(self.io, self.scratch.items[0..needed], offset) catch |err| {
                var diag = self.diag;
                diag.at.location.offset = offset;
                self.read_failure = diag.fail(diagnostics.readFailure(needed, null), .read, .fasta, err);
                return false;
            };
            if (read != needed) {
                for (self.scratch.items[0..read]) |byte| {
                    if (isNameDelimiter(byte)) return false;
                }
                var diag = self.diag;
                diag.at.location.offset = offset;
                self.read_failure = diag.fail(diagnostics.readFailure(needed, read), .read, .fasta, null);
                return false;
            }
            const matches = sameBytes(name, self.scratch.items[0..needed]);
            if (matches) self.source_match = true;
            return matches;
        }

        fn sameBytes(name: []const u8, bytes: []const u8) bool {
            return isNameDelimiter(bytes[name.len]) and std.mem.eql(u8, name, bytes[0..name.len]);
        }

        const SourceDedup = @This();

        pub fn Tables(comptime Offset: type) type {
            return struct {
                pub const CACHE_FLAG: u64 = @as(u64, 1) << (@bitSizeOf(Offset) - 1);
                const Key = struct { fingerprint: u32, offset: Offset align(@alignOf(u32)) };
                const BLOCK_ENTRIES = 4096;
                const GROW_LOOKAHEAD = 16;
                const Vec = @Vector(16, u8);
                allocator: std.mem.Allocator,
                buckets: []u32 = &.{},
                metadata: []u8 = &.{},
                blocks: std.ArrayList([]Key) = .empty,
                len: u32 = 0,

                pub fn init(allocator: std.mem.Allocator) @This() {
                    return .{ .allocator = allocator };
                }

                pub fn deinit(self: *@This()) void {
                    self.allocator.free(self.buckets);
                    self.allocator.free(self.metadata);
                    for (self.blocks.items) |block| self.allocator.free(block);
                    self.blocks.deinit(self.allocator);
                }

                pub fn count(self: *const @This()) u32 {
                    return self.len;
                }

                pub fn keyAt(self: *@This(), index: u32) *Key {
                    return &self.blocks.items[index / BLOCK_ENTRIES][index % BLOCK_ENTRIES];
                }

                fn tag(fingerprint: u32) u8 {
                    return 0x80 | @as(u8, @truncate(fingerprint >> 25));
                }

                fn emptySlot(metadata: []const u8, fingerprint: u32) usize {
                    const mask = metadata.len - 1;
                    var group = spread(fingerprint) & mask & ~@as(usize, 15);
                    while (true) : (group = (group + 16) & mask) {
                        const bytes: Vec = metadata[group..][0..16].*;
                        if (std.simd.firstTrue(bytes == @as(Vec, @splat(0)))) |index| return group + index;
                    }
                }

                fn grow(self: *@This(), diag: Diag) !void {
                    var required: u128 = if (self.buckets.len == 0) 512 else @as(u128, self.buckets.len) * 2;
                    while ((@as(u128, self.len) + 1) * 5 > required * 4) required *= 2;
                    const capacity = std.math.cast(usize, required) orelse return diag.capacity(.name_map, std.math.maxInt(usize), required);
                    if (required * @sizeOf(u32) > std.math.maxInt(usize)) return diag.capacity(.name_map, std.math.maxInt(usize), required * @sizeOf(u32));
                    self.allocator.free(self.buckets);
                    self.allocator.free(self.metadata);
                    self.buckets = &.{};
                    self.metadata = &.{};
                    const metadata = self.allocator.alloc(u8, capacity) catch return diag.oom(.dedup_table, capacity);
                    errdefer self.allocator.free(metadata);
                    @memset(metadata, 0);
                    const buckets = self.allocator.alloc(u32, capacity) catch return diag.oom(.dedup_table, capacity * @sizeOf(u32));
                    for (0..self.len) |entry_index| {
                        if (entry_index + GROW_LOOKAHEAD < self.len) {
                            const ahead = spread(self.keyAt(@intCast(entry_index + GROW_LOOKAHEAD)).fingerprint) & (capacity - 1);
                            @prefetch(metadata.ptr + ahead, .{ .rw = .write });
                            @prefetch(buckets.ptr + ahead, .{ .rw = .write });
                        }
                        const key = self.keyAt(@intCast(entry_index));
                        const position = emptySlot(metadata, key.fingerprint);
                        buckets[position] = @intCast(entry_index + 1);
                        metadata[position] = tag(key.fingerprint);
                    }
                    self.buckets = buckets;
                    self.metadata = metadata;
                }

                pub fn observeWithFingerprint(self: *@This(), source: *SourceDedup, name: []const u8, offset: Offset, fingerprint: u32) !bool {
                    if (self.buckets.len == 0) try self.grow(source.diag);
                    const mask = self.buckets.len - 1;
                    var group = spread(fingerprint) & mask & ~@as(usize, 15);
                    const wanted: Vec = @splat(tag(fingerprint));
                    source.source_match = false;
                    var position: usize = undefined;
                    while (true) : (group = (group + 16) & mask) {
                        const bytes: Vec = self.metadata[group..][0..16].*;
                        var matches: u16 = @bitCast(bytes == wanted);
                        while (matches != 0) {
                            const candidate = group + @ctz(matches);
                            matches &= matches - 1;
                            const key = self.keyAt(self.buckets[candidate] - 1);
                            if (key.fingerprint != fingerprint) continue;
                            if (source.sameName(name, key.offset, CACHE_FLAG)) {
                                if (source.source_match) key.offset = @intCast(try source.rememberHot(name, CACHE_FLAG));
                                return true;
                            }
                            if (source.read_failure) |err| return err;
                            if (source.allocation_failed) return error.OutOfMemory;
                        }
                        if (std.simd.firstTrue(bytes == @as(Vec, @splat(0)))) |empty| {
                            position = group + empty;
                            break;
                        }
                    }
                    if (self.len == std.math.maxInt(u32)) {
                        @branchHint(.cold);
                        return source.diag.recordLimit(@as(u64, self.len) + 1);
                    }
                    if ((@as(u64, self.len) + 1) * 5 > @as(u64, self.buckets.len) * 4) {
                        try self.grow(source.diag);
                        position = emptySlot(self.metadata, fingerprint);
                    }
                    if (self.len == self.blocks.items.len * BLOCK_ENTRIES) {
                        const block = self.allocator.alloc(Key, BLOCK_ENTRIES) catch return source.diag.oom(.dedup_table, BLOCK_ENTRIES * @sizeOf(Key));
                        errdefer self.allocator.free(block);
                        self.blocks.append(self.allocator, block) catch return source.diag.oom(.dedup_table, null);
                    }
                    const reference = try source.remember(name, offset, CACHE_FLAG);
                    self.keyAt(self.len).* = .{ .fingerprint = fingerprint, .offset = @intCast(reference) };
                    self.buckets[position] = self.len + 1;
                    self.metadata[position] = tag(fingerprint);
                    self.len += 1;
                    return false;
                }

                fn prefetch(self: *const @This(), fingerprint: u32) void {
                    if (self.buckets.len == 0) return;
                    const group = spread(fingerprint) & (self.buckets.len - 1) & ~@as(usize, 15);
                    @prefetch(self.metadata.ptr + group, .{});
                    @prefetch(self.buckets.ptr + group, .{});
                }

                fn spread(fingerprint: u32) usize {
                    return @truncate(@as(u64, fingerprint) *% 0x9e3779b97f4a7c15);
                }
            };
        }
    };
}

pub fn hashName(name: []const u8) u64 {
    return std.hash_map.hashString(name);
}

pub const HashedNames = struct {
    allocator: std.mem.Allocator,
    io: std.Io,
    environ: ?std.process.Environ,
    failure: *diagnostics.Failure,
    most: usize = MOST_IN_MEMORY,
    hashes: std.ArrayList(u64) = .empty,
    repeated: std.ArrayList(u64) = .empty,
    runs: std.ArrayList(Run) = .empty,
    temporary: ?platform.TemporaryFile = null,

    pub const MOST_IN_MEMORY = 1 << 20;

    const Run = struct { start: u64, len: usize, loaded: usize = 0 };

    pub fn deinit(self: *HashedNames) void {
        self.hashes.deinit(self.allocator);
        self.repeated.deinit(self.allocator);
        self.runs.deinit(self.allocator);
        if (self.temporary) |*file| file.deinit(self.io);
    }

    pub fn add(self: *HashedNames, hash: u64) !void {
        if (self.hashes.items.len == self.most and self.environ != null) try self.unload();
        try self.hashes.append(self.allocator, hash);
    }

    pub fn findRepeated(self: *HashedNames) ![]const u64 {
        if (self.runs.items.len != 0) try self.unload();
        if (self.runs.items.len != 0) try self.mergeRuns() else try self.takeRepeated();
        std.mem.swap(std.ArrayList(u64), &self.hashes, &self.repeated);
        self.repeated.clearAndFree(self.allocator);
        try self.takeRepeated();
        return self.hashes.items;
    }

    fn takeRepeated(self: *HashedNames) !void {
        const hashes = self.hashes.items;
        sortKeys(hashes);
        var distinct: usize = 0;
        for (hashes) |hash| {
            if (distinct != 0 and hash == hashes[distinct - 1]) {
                if (self.repeated.getLastOrNull() != hash) try self.repeated.append(self.allocator, hash);
                continue;
            }
            hashes[distinct] = hash;
            distinct += 1;
        }
        self.hashes.items.len = distinct;
    }

    fn unload(self: *HashedNames) !void {
        try self.takeRepeated();
        const start = if (self.runs.getLastOrNull()) |last| last.start + last.len else 0;
        try self.runs.append(self.allocator, .{ .start = start, .len = self.hashes.items.len });
        if (self.write(self.hashes.items, start)) return self.hashes.clearRetainingCapacity();
        try self.hashes.ensureUnusedCapacity(self.allocator, @intCast(start));
        const unloaded = self.hashes.addManyAsSliceAssumeCapacity(@intCast(start));
        try self.read(unloaded, 0);
        self.runs.clearRetainingCapacity();
        self.environ = null;
    }

    fn mergeRuns(self: *HashedNames) !void {
        const runs = self.runs.items;
        const buffer = self.hashes.allocatedSlice()[0..self.most];
        std.debug.assert(runs.len <= buffer.len);
        while (true) {
            var bound: u64 = std.math.maxInt(u64);
            var loaded: usize = 0;
            for (runs) |*run| {
                run.loaded = @min(run.len, buffer.len / runs.len);
                const hashes = buffer[loaded..][0..run.loaded];
                try self.read(hashes, run.start);
                if (run.loaded < run.len) bound = @min(bound, hashes[hashes.len - 1]);
                loaded += run.loaded;
            }
            if (loaded == 0) return;
            var from: usize = 0;
            var kept: usize = 0;
            for (runs) |*run| {
                const hashes = buffer[from..][0..run.loaded];
                const taken = std.sort.partitionPoint(u64, hashes, bound, isWithin);
                std.mem.copyForwards(u64, buffer[kept..], hashes[0..taken]);
                from += run.loaded;
                kept += taken;
                run.start += taken;
                run.len -= taken;
            }
            self.hashes.items.len = kept;
            try self.takeRepeated();
        }
    }

    fn isWithin(bound: u64, hash: u64) bool {
        return hash <= bound;
    }

    fn write(self: *HashedNames, hashes: []const u64, start: u64) bool {
        var attempts: diagnostics.TempAttempts = .{};
        if (self.temporary == null) self.temporary = platform.openTemporaryFile(self.io, self.environ.?, self.failure, .name_spool, &attempts);
        const temporary = self.temporary orelse return false;
        temporary.file.writePositionalAll(self.io, std.mem.sliceAsBytes(hashes), start * @sizeOf(u64)) catch return false;
        return true;
    }

    fn read(self: *HashedNames, hashes: []u64, start: u64) !void {
        if (hashes.len == 0) return;
        const bytes = std.mem.sliceAsBytes(hashes);
        if (try self.temporary.?.file.readPositionalAll(self.io, bytes, start * @sizeOf(u64)) != bytes.len) return error.EndOfStream;
    }
};

pub fn sortKeys(keys: []u64) void {
    var used: u64 = 0;
    for (keys) |key| used |= key;
    if (used != 0) sortByte(keys, @intCast((63 - @clz(used)) / 8 * 8));
}

fn sortByte(keys: []u64, first_shift: u6) void {
    if (keys.len <= 32) {
        for (1..keys.len) |i| {
            const key = keys[i];
            var j = i;
            while (j > 0 and keys[j - 1] > key) : (j -= 1) keys[j] = keys[j - 1];
            keys[j] = key;
        }
        return;
    }
    var shift = first_shift;
    var ends: [256]usize = undefined;
    while (true) : (shift -= 8) {
        ends = @splat(0);
        for (keys) |key| ends[@as(u8, @truncate(key >> shift))] += 1;
        if (ends[@as(u8, @truncate(keys[0] >> shift))] != keys.len) break;
        if (shift == 0) return;
    }
    var heads: [256]usize = undefined;
    var total: usize = 0;
    for (&heads, &ends) |*head, *end| {
        head.* = total;
        total += end.*;
        end.* = total;
    }
    for (0..256) |bucket| {
        while (heads[bucket] < ends[bucket]) {
            var key = keys[heads[bucket]];
            var digit: u8 = @truncate(key >> shift);
            while (digit != bucket) {
                const displaced = keys[heads[digit]];
                keys[heads[digit]] = key;
                key = displaced;
                heads[digit] += 1;
                digit = @truncate(key >> shift);
            }
            keys[heads[bucket]] = key;
            heads[bucket] += 1;
        }
    }
    if (shift == 0) return;
    var start: usize = 0;
    for (ends) |end| {
        if (end - start > 1) sortByte(keys[start..end], shift - 8);
        start = end;
    }
}

pub fn commonPrefix(a: []const u8, b: []const u8) usize {
    const Vec = @Vector(16, u8);
    const limit = @min(a.len, b.len);
    var position: usize = 0;
    while (limit - position >= 16) : (position += 16) {
        const av: Vec = a[position..][0..16].*;
        const bv: Vec = b[position..][0..16].*;
        if (std.simd.firstTrue(av != bv)) |different| return position + different;
    }
    while (position < limit and a[position] == b[position]) : (position += 1) {}
    return position;
}

pub fn commonSuffix(a: []const u8, b: []const u8, prefix: usize) usize {
    const Vec = @Vector(16, u8);
    const limit = @min(a.len, b.len) - prefix;
    var matched: usize = 0;
    while (limit - matched >= 16) : (matched += 16) {
        const av: Vec = a[a.len - matched - 16 ..][0..16].*;
        const bv: Vec = b[b.len - matched - 16 ..][0..16].*;
        if (std.simd.lastTrue(av != bv)) |different| return matched + 15 - different;
    }
    while (matched < limit and a[a.len - matched - 1] == b[b.len - matched - 1]) : (matched += 1) {}
    return matched;
}

const SIMD_CHUNK_SIZE = 32;
const SimdVec = @Vector(SIMD_CHUNK_SIZE, u8);

pub const DENSE_VECTOR_LEN = std.simd.suggestVectorLength(u8) orelse 1;
pub const DENSE_BLOCK_LINES = 256;

fn countDenseLinesWith(comptime vector_len: usize, comptime Symbols: type, data: []const u8, start: usize, line_bases_u32: u32, line_bytes_u32: u32, first_block_lines: u16) DenseRun {
    const line_bases: usize = line_bases_u32;
    const line_bytes: usize = line_bytes_u32;
    var run: DenseRun = .{ .lines = 0, .block_lines = first_block_lines };
    if (!isDenseLineGeometry(line_bases_u32, line_bytes_u32)) return run;
    var cursor = start;
    while (data.len - cursor >= line_bytes) {
        const block_lines: usize = @min((data.len - cursor) / line_bytes, run.block_lines);
        const block = data[cursor..][0 .. block_lines * line_bytes];
        const separated_lines = separatedLines(block, line_bases, line_bytes);
        if (separated_lines == 0) return run;
        if (Symbols.countOutside(vector_len, block[0 .. separated_lines * line_bytes]) != separated_lines * (line_bytes - line_bases)) {
            run.lines += denseLinesBeforeOutside(vector_len, Symbols, block, separated_lines, line_bases, line_bytes);
            run.block_lines = 1;
            return run;
        }
        run.lines += separated_lines;
        if (separated_lines != block_lines) return run;
        cursor += block_lines * line_bytes;
        run.growBlocks();
    }
    return run;
}

fn denseLinesBeforeOutside(comptime vector_len: usize, comptime Symbols: type, block: []const u8, line_count: usize, line_bases: usize, line_bytes: usize) usize {
    for (0..line_count) |line_index| {
        if (Symbols.countOutside(vector_len, block[line_index * line_bytes ..][0..line_bases]) != 0) return line_index;
    }
    return 0;
}

fn separatedLines(block: []const u8, line_bases: usize, line_bytes: usize) usize {
    return if (line_bytes - line_bases == 2) linesEndingWith("\r\n", block, line_bases, line_bytes) else linesEndingWith("\n", block, line_bases, line_bytes);
}

fn linesEndingWith(comptime separator: []const u8, block: []const u8, line_bases: usize, line_bytes: usize) usize {
    var line_start: usize = 0;
    while (line_start != block.len) : (line_start += line_bytes) {
        if (block[line_start] == '>') break;
        if (!std.mem.eql(u8, block[line_start + line_bases ..][0..separator.len], separator)) break;
    }
    return line_start / line_bytes;
}

fn lineSliceHasWhitespace(data: []const u8, start: usize, end: usize) bool {
    const space: SimdVec = @splat(' ');
    if (end - start < SIMD_CHUNK_SIZE) {
        for (data[start..end]) |byte| if (byte <= ' ') return true;
        return false;
    }
    var pos = start;
    while (end - pos > SIMD_CHUNK_SIZE) : (pos += SIMD_CHUNK_SIZE) {
        const chunk: SimdVec = data[pos..][0..SIMD_CHUNK_SIZE].*;
        if (@reduce(.Or, chunk <= space)) return true;
    }
    const last: SimdVec = data[end - SIMD_CHUNK_SIZE ..][0..SIMD_CHUNK_SIZE].*;
    return @reduce(.Or, last <= space);
}

fn countOutsideWith(comptime vector_len: usize, data: []const u8, comptime inside: anytype) usize {
    return countVectorized(vector_len, data, struct {
        fn outside(comptime Vec: type, bytes: Vec) @Vector(@typeInfo(Vec).vector.len, bool) {
            return !inside(Vec, bytes);
        }
    }.outside);
}

fn firstOutsideWith(comptime vector_len: usize, data: []const u8, start: usize, comptime inside: anytype) usize {
    const Vec = @Vector(vector_len, u8);
    var position = start;
    while (data.len - position >= vector_len) : (position += vector_len) {
        const outside = ~@as(std.meta.Int(.unsigned, vector_len), @bitCast(inside(Vec, data[position..][0..vector_len].*)));
        if (outside != 0) return position + @ctz(outside);
    }
    while (position < data.len and inside(@Vector(1, u8), .{data[position]})[0]) position += 1;
    return position;
}

fn anyOutsideWith(comptime vector_len: usize, data: []const u8, comptime inside: anytype) bool {
    return anyVectorized(vector_len, data, struct {
        fn outside(comptime Vec: type, bytes: Vec) @Vector(@typeInfo(Vec).vector.len, bool) {
            return !inside(Vec, bytes);
        }
    }.outside);
}

fn anyVectorized(comptime vector_len: usize, data: []const u8, comptime matches: anytype) bool {
    const Vec = @Vector(vector_len, u8);
    if (data.len < vector_len) {
        comptime var half = vector_len / 2;
        inline while (half >= 4) : (half /= 2) {
            if (data.len >= half) {
                const Half = @Vector(half, u8);
                return @reduce(.Or, matches(Half, data[0..half].*) | matches(Half, data[data.len - half ..][0..half].*));
            }
        }
        for (data) |byte| {
            if (matches(@Vector(1, u8), .{byte})[0]) return true;
        }
        return false;
    }
    var found: @Vector(vector_len, bool) = @splat(false);
    var pos: usize = 0;
    while (data.len - pos > vector_len) : (pos += vector_len) found = found | matches(Vec, data[pos..][0..vector_len].*);
    found = found | matches(Vec, data[data.len - vector_len ..][0..vector_len].*);
    return @reduce(.Or, found);
}

fn countVectorized(comptime vector_len: usize, data: []const u8, comptime matches: anytype) usize {
    const Vec = @Vector(vector_len, u8);
    const Wide = @Vector(vector_len, u16);
    const one: Vec = @splat(1);
    const zero: Vec = @splat(0);
    if (data.len < vector_len) {
        var count: usize = 0;
        for (data) |byte| count += @intFromBool(matches(@Vector(1, u8), .{byte})[0]);
        return count;
    }
    const group = 128;
    const step = 4 * vector_len;
    var count: usize = 0;
    var pos: usize = 0;
    while (data.len - pos >= vector_len * group) {
        var lanes: Vec = zero;
        for (0..group / 4) |_| {
            inline for (0..4) |k| lanes +%= @select(u8, matches(Vec, data[pos + k * vector_len ..][0..vector_len].*), one, zero);
            pos += step;
        }
        count += @reduce(.Add, @as(Wide, lanes));
    }
    var lanes: Vec = zero;
    while (data.len - pos >= step) : (pos += step) {
        inline for (0..4) |k| lanes +%= @select(u8, matches(Vec, data[pos + k * vector_len ..][0..vector_len].*), one, zero);
    }
    while (data.len - pos >= vector_len) : (pos += vector_len) {
        lanes +%= @select(u8, matches(Vec, data[pos..][0..vector_len].*), one, zero);
    }
    const rest = data.len - pos;
    if (rest != 0) {
        const fresh = std.simd.iota(u8, vector_len) >= @as(Vec, @splat(@intCast(vector_len - rest)));
        lanes +%= @select(u8, matches(Vec, data[data.len - vector_len ..][0..vector_len].*), one, zero) & @select(u8, fresh, one, zero);
    }
    return count + @reduce(.Add, @as(Wide, lanes));
}

fn setPair(table: *[256]u8, left: u8, right: u8) void {
    table[left] = right;
    table[right] = left;

    table[std.ascii.toLower(left)] = std.ascii.toLower(right);
    table[std.ascii.toLower(right)] = std.ascii.toLower(left);
}

fn buildComplementTable() [256]u8 {
    var table: [256]u8 = undefined;
    for (&table, 0..) |*slot, i| {
        slot.* = @intCast(i);
    }

    setPair(&table, 'A', 'T');
    setPair(&table, 'C', 'G');
    setPair(&table, 'R', 'Y');
    setPair(&table, 'W', 'W');
    setPair(&table, 'S', 'S');
    setPair(&table, 'K', 'M');
    setPair(&table, 'B', 'V');
    setPair(&table, 'D', 'H');
    setPair(&table, 'N', 'N');

    table['U'] = 'A';
    table['u'] = 'a';

    return table;
}

const IUPAC_COMPLEMENT_TABLE: [256]u8 = buildComplementTable();

test "[property] - [fasta scanner]: whitespace counts match scalar counts" {
    var data: [12289]u8 = undefined;
    const lengths = [_]usize{ 0, 1, 15, 16, 17, 31, 32, 33, 63, 64, 65, 127, 128, 2047, 2048, 2049, 4095, 4096, 4097, 8191, 8192, 8193, data.len };
    for ([_]?u8{ null, ' ', 'X' }) |fill| {
        for (&data, 0..) |*byte, i| byte.* = fill orelse @as(u8, @truncate(i * 17 + i / 31));
        for (lengths) |len| {
            var expected: usize = 0;
            for (data[0..len]) |byte| expected += @intFromBool(byte <= ' ');
            inline for (.{ 1, 8, 16, 32, 64 }) |width| {
                try std.testing.expectEqual(expected, countWhitespace(width, data[0..len]));
            }
        }
    }
    var line = [_]u8{'A'} ** 80;
    for ([_]usize{ 0, 1, 7 }) |start| {
        for (start..line.len + 1) |end| {
            try std.testing.expect(!lineSliceHasWhitespace(&line, start, end));
            for (start..end) |at| {
                line[at] = ' ';
                try std.testing.expect(lineSliceHasWhitespace(&line, start, end));
                inline for (.{ 1, 16, 32, 64 }) |width| {
                    try std.testing.expectEqual(@as(usize, 1), countWhitespace(width, line[start..end]));
                }
                line[at] = 'A';
            }
        }
    }
}

test "[property] - [fasta scanner]: name delimiters match scalar scanning" {
    var data = [_]u8{'A'} ** 65;
    for ([_]u8{ ' ', '\t', '\r', '\n' }) |separator| {
        for ([_]usize{ 0, 1, 15, 16, 17, 31, 32, 63, 64 }) |at| {
            data[at] = separator;
            for ([_]usize{ 0, 1, 15, 16, 32, data.len }) |start| {
                try std.testing.expectEqual(if (start <= at) at else data.len, findNameDelimiter(&data, start));
            }
            data[at] = 'A';
        }
    }
}

test "[property] - [fasta scanner]: matches scalar structural boundaries" {
    const line_bases: u32 = 4;
    const line_count = 520;
    const cases = [_][]const u8{
        "AAAA\n",
        "AAAA\r\n",
    };
    const mutations = [_]u8{ ' ', '\t', '\r', '\n', 0, '>' };

    var storage: [line_count * 6]u8 = undefined;
    for (cases) |line| {
        const line_bytes: u32 = @intCast(line.len);
        const block = storage[0 .. line_count * line.len];
        for (0..line_count) |line_index| {
            @memcpy(block[line_index * line.len ..][0..line.len], line);
        }

        for ([_]usize{ 0, 1, 2, 7, 255, 256 }) |target_line| for (0..line.len + 1) |line_offset| {
            const mutation_offset = target_line * line.len + line_offset;
            const original = block[mutation_offset];
            for (mutations) |mutation| {
                block[mutation_offset] = mutation;

                const native = countDenseLines(Bases, block, 0, line_bases, line_bytes, DENSE_BLOCK_LINES).lines;
                try std.testing.expectEqual(native, countDenseLines(Bases, block, 0, line_bases, line_bytes, 1).lines);
                const scalar = reference: {
                    for (0..line_count) |line_index| {
                        const row = block[line_index * line.len ..][0..line.len];
                        if (row[0] == '>') break :reference line_index;
                        for (row[0..line_bases]) |byte| {
                            if (byte <= ' ') break :reference line_index;
                        }
                        if (!std.mem.eql(u8, row[line_bases..], line[line_bases..])) break :reference line_index;
                    }
                    break :reference line_count;
                };

                try std.testing.expectEqual(scalar, native);
                const at_next_line = line_offset == line.len;
                const invalid = if (line_offset < line_bases)
                    mutation <= ' ' or (line_offset == 0 and mutation == '>')
                else if (!at_next_line)
                    mutation != line[line_offset]
                else
                    mutation <= ' ' or mutation == '>';
                const stop_line = target_line + @as(usize, @intFromBool(at_next_line));
                try std.testing.expectEqual(if (invalid) stop_line else line_count, native);
            }
            block[mutation_offset] = original;
        };
    }
}

test "[property] - [key sort]: in-place sort matches a reference sort" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(0x50a7);
    const random = prng.random();
    for ([_]usize{ 0, 1, 32, 33, 257, 5000 }) |count| {
        for ([_]u64{ 0, 1, 40, 70_000, std.math.maxInt(u64) }) |bound| for ([_]u64{ 0, 0xAB << 56 }) |shared_bits| {
            const keys = try allocator.alloc(u64, count);
            defer allocator.free(keys);
            for (keys) |*key| key.* = random.uintAtMost(u64, bound) | shared_bits;
            const expected = try allocator.dupe(u64, keys);
            defer allocator.free(expected);
            std.mem.sortUnstable(u64, expected, {}, std.sort.asc(u64));
            sortKeys(keys);
            try std.testing.expectEqualSlices(u64, expected, keys);
        };
    }
}

const TemporaryFault = struct {
    fn create(_: ?*anyopaque, _: std.Io.Dir, _: []const u8, _: std.Io.Dir.CreateFileOptions) std.Io.File.OpenError!std.Io.File {
        return error.ReadOnlyFileSystem;
    }

    fn laterWrite(userdata: ?*anyopaque, file: std.Io.File, header: []const u8, data: []const []const u8, splat: usize, offset: u64) std.Io.File.WritePositionalError!usize {
        if (offset != 0) return error.NoSpaceLeft;
        return std.testing.io.vtable.fileWritePositional(userdata, file, header, data, splat, offset);
    }

    fn read(_: ?*anyopaque, _: std.Io.File, _: []const []u8, _: u64) std.Io.File.ReadPositionalError!usize {
        return error.InputOutput;
    }
};

test "[property] - [name catalog]: hashes that come up twice are found in memory, in a file, and when the file fails" {
    const allocator = std.testing.allocator;
    const io = std.testing.io;
    var prng = std.Random.DefaultPrng.init(std.testing.random_seed);
    const random = prng.random();
    var refuses = io.vtable.*;
    refuses.dirCreateFile = TemporaryFault.create;
    var fills_up = io.vtable.*;
    fills_up.fileWritePositional = TemporaryFault.laterWrite;
    const Place = struct { io: std.Io, environ: ?std.process.Environ, writes: bool };
    const places = [_]Place{
        .{ .io = io, .environ = null, .writes = false },
        .{ .io = io, .environ = .empty, .writes = true },
        .{ .io = .{ .userdata = io.userdata, .vtable = &refuses }, .environ = .empty, .writes = false },
        .{ .io = .{ .userdata = io.userdata, .vtable = &fills_up }, .environ = .empty, .writes = false },
    };
    for (0..400) |case| {
        errdefer std.debug.print("seed={d} case={d}\n", .{ std.testing.random_seed, case });
        const place = places[case % places.len];
        const count = ([_]usize{ 0, 1, 63, 64, 65, 128, 129, 900, 4000 })[random.uintLessThan(usize, 9)];
        const distinct = ([_]u64{ 1, 50, 3000, std.math.maxInt(u64) })[random.uintLessThan(usize, 4)];
        var failure: diagnostics.Failure = undefined;
        failure.reset(.validate);
        var names = HashedNames{ .allocator = allocator, .io = place.io, .environ = place.environ, .failure = &failure, .most = 64 };
        defer names.deinit();
        var times: std.AutoHashMapUnmanaged(u64, usize) = .empty;
        defer times.deinit(allocator);
        for (0..count) |_| {
            const hash = std.hash.int(random.uintAtMost(u64, distinct));
            try names.add(hash);
            const entry = try times.getOrPutValue(allocator, hash, 0);
            entry.value_ptr.* += 1;
        }
        const is_split = names.runs.items.len != 0;
        try std.testing.expect(!is_split or place.environ != null);
        if (place.writes and count > 64) try std.testing.expect(is_split and names.hashes.items.len <= 64);
        if (is_split) try std.testing.expect(names.repeated.items.len <= names.runs.items.len * times.count());
        const repeated = try names.findRepeated();
        for (repeated, 0..) |hash, i| {
            if (i != 0) try std.testing.expect(repeated[i - 1] < hash);
            try std.testing.expect(times.get(hash).? > 1);
            try std.testing.expect(times.remove(hash));
        }
        var once = times.valueIterator();
        while (once.next()) |n| try std.testing.expectEqual(1, n.*);
        try std.testing.expectEqual(null, failure.primary());
    }
}

fn findRepeatedOnce(allocator: std.mem.Allocator, environ: ?std.process.Environ) !void {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.validate);
    var names = HashedNames{ .allocator = allocator, .io = std.testing.io, .environ = environ, .failure = &failure, .most = 64 };
    defer names.deinit();
    for (0..500) |i| try names.add(std.hash.int(i % 499));
    try std.testing.expectEqualSlices(u64, &.{std.hash.int(@as(usize, 0))}, try names.findRepeated());
}

test "[failure] - [name catalog]: hashes keep the cause when memory runs out or the file cannot be read back" {
    for ([_]?std.process.Environ{ null, .empty }) |environ| try std.testing.checkAllAllocationFailures(std.testing.allocator, findRepeatedOnce, .{environ});
    const io = std.testing.io;
    var broken = io.vtable.*;
    broken.fileReadPositional = TemporaryFault.read;
    var failure: diagnostics.Failure = undefined;
    failure.reset(.validate);
    var names = HashedNames{ .allocator = std.testing.allocator, .io = .{ .userdata = io.userdata, .vtable = &broken }, .environ = .empty, .failure = &failure, .most = 64 };
    defer names.deinit();
    for (0..500) |i| try names.add(std.hash.int(i));
    try std.testing.expectError(error.InputOutput, names.findRepeated());
}

test "[property] - [fasta scanner]: a scan that measures no lines finds the same records, letters, and damage" {
    const allocator = std.testing.allocator;
    const Scan = struct {
        records: std.Io.Writer.Allocating,
        counter: LetterCounter,
        failure: diagnostics.Failure,
        outcome: anyerror!u32,

        fn run(self: *@This(), data: []const u8, buffer: []u8, measures_lines: bool) void {
            self.* = .{ .records = .init(allocator), .counter = .{ .allocator = allocator, .n_runs = .empty }, .failure = undefined, .outcome = undefined };
            self.failure.reset(.index);
            var reader = std.Io.Reader.fixed(data);
            self.outcome = scanRecords(allocator, &reader, buffer, .{ .refuse_damage = true, .measures_lines = measures_lines, .letters = &self.counter, .failure = &self.failure }, &self.records.writer, emit);
            _ = self.counter.finish();
        }

        fn emit(writer: *std.Io.Writer, record: ScannedRecord) !void {
            try writer.print("{s} {d} {d}\n", .{ record.name, record.header_offset, record.seq_len });
        }

        fn deinit(self: *@This()) void {
            self.records.deinit();
            self.counter.deinit();
        }
    };
    var prng = std.Random.DefaultPrng.init(std.testing.random_seed);
    const random = prng.random();
    var data = std.Io.Writer.Allocating.init(allocator);
    defer data.deinit();
    var expected = std.Io.Writer.Allocating.init(allocator);
    defer expected.deinit();
    var runs: std.ArrayList(NRun) = .empty;
    defer runs.deinit(allocator);
    const buffer = try allocator.alloc(u8, 30_000);
    defer allocator.free(buffer);
    for (0..100) |case| {
        errdefer std.debug.print("seed={d} case={d}\n", .{ std.testing.random_seed, case });
        data.clearRetainingCapacity();
        expected.clearRetainingCapacity();
        runs.clearRetainingCapacity();
        var record: u32 = 0;
        var counts: [256]u64 = @splat(0);
        const alphabet: []const u8 = ([_][]const u8{ "ACGT", "ACGTacgtNn", "NNNNNNNNNA", "MKVLAGWY*x>" })[random.uintLessThan(usize, 4)];
        for (0..random.intRangeAtMost(usize, 1, 8)) |i| {
            const header = data.written().len;
            const line_end: []const u8 = if (random.boolean()) "\n" else "\r\n";
            try data.writer.print(">r{d}{s}{s}", .{ i, ([_][]const u8{ "", " text > text", "\ttext" })[random.uintLessThan(usize, 3)], line_end });
            const width = ([_]usize{ 1, 7, 60, 61, 4095, 4096, 20_000 })[random.uintLessThan(usize, 7)];
            const lines = random.uintAtMost(usize, @min(100, 20_000 / width));
            const mess = random.enumValue(enum { none, last_line, every_line, blank_lines, blank_at_end, blank_inside });
            var bases: u64 = 0;
            for (0..lines) |line| {
                const is_short = mess == .every_line or (mess != .none and line + 1 == lines);
                const length = if (is_short) random.intRangeAtMost(usize, 1, width) else width;
                for (0..length) |at| {
                    const letter = alphabet[random.uintLessThan(usize, if (at == 0) 4 else alphabet.len)];
                    counts[letter] += 1;
                    if (letter | 0x20 == 'n') {
                        const start = bases + at;
                        const last = runs.getLastOrNull() orelse NRun{ .start = 0, .record = 0, .length = 0 };
                        if (last.length != 0 and last.record == record and last.start + last.length == start) runs.items[runs.items.len - 1].length += 1 else try runs.append(allocator, .{ .start = start, .record = record, .length = 1 });
                    }
                    try data.writer.writeByte(letter);
                    if (mess == .blank_inside and at == 2) try data.writer.writeByte(' ');
                }
                bases += length;
                if (mess == .blank_at_end) try data.writer.writeByte('\t');
                try data.writer.writeAll(line_end);
                if (mess == .blank_lines and random.boolean()) try data.writer.writeAll(line_end);
            }
            if (bases == 0) continue;
            try expected.writer.print("r{d} {d} {d}\n", .{ i, header, bases });
            record += 1;
        }
        const bytes = data.written();
        const window = buffer[0..([_]usize{ 1, 13, 64, 5000, 17_000, 30_000 })[random.uintLessThan(usize, 6)]];
        var measured: Scan = undefined;
        measured.run(bytes, window, true);
        defer measured.deinit();
        var unmeasured: Scan = undefined;
        unmeasured.run(bytes, window, false);
        defer unmeasured.deinit();
        for ('a'..'z' + 1) |lower| {
            counts[std.ascii.toUpper(@intCast(lower))] += counts[lower];
            counts[lower] = 0;
        }
        for ([_]*Scan{ &measured, &unmeasured }) |scan| {
            _ = try scan.outcome;
            try std.testing.expectEqualStrings(expected.written(), scan.records.written());
            try std.testing.expectEqualSlices(u64, &counts, &scan.counter.letters.counts);
            try std.testing.expectEqual(measured.counter.letters.lowercase, scan.counter.letters.lowercase);
            if (alphabet[0] != 'M') try std.testing.expectEqualSlices(NRun, runs.items, scan.counter.n_runs.?.items);
        }

        const zero = random.uintLessThan(usize, bytes.len);
        if (zero == 0) continue;
        bytes[zero] = 0;
        var refused: Scan = undefined;
        refused.run(bytes, window, true);
        defer refused.deinit();
        var also_refused: Scan = undefined;
        also_refused.run(bytes, window, false);
        defer also_refused.deinit();
        try std.testing.expectEqualStrings(refused.records.written(), also_refused.records.written());
        const primary = refused.failure.primary() orelse {
            try std.testing.expectEqual(null, also_refused.failure.primary());
            continue;
        };
        try std.testing.expectEqual(primary.code(), also_refused.failure.primary().?.code());
        try std.testing.expectEqual(primary.at, also_refused.failure.primary().?.at);
        try std.testing.expectEqual(zero, primary.at.location.offset.?);
    }
}

test "[failure] - [fasta scanner]: rejects sequence lines above u32 geometry" {
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    var state = RecordScanner{
        .diag = .{ .failure = &failure },
        .allocator = std.testing.allocator,
        .in_pending_line = true,
        .pending_line_bases = std.math.maxInt(u32),
    };
    const Ctx = struct {
        fn emit(_: *@This(), _: ScannedRecord) !void {
            unreachable;
        }
    };
    var ctx = Ctx{};
    try std.testing.expectError(error.InvalidIndex, state.processChunk("A", 0, null, &ctx, Ctx.emit));
    try std.testing.expectEqual(diagnostics.Code.@"index.sequence_line_too_long", failure.primary().?.code());

    failure.reset(.index);
    state.pending_line_bases = 0;
    state.pending_line_bytes = std.math.maxInt(u32);
    try std.testing.expectError(error.InvalidIndex, state.processChunk("\n", 0, null, &ctx, Ctx.emit));
    try std.testing.expectEqual(diagnostics.Code.@"index.sequence_line_too_long", failure.primary().?.code());

    failure.reset(.index);
    state.pending_line_bases = 1;
    try std.testing.expectError(error.InvalidIndex, state.emitRecord(&ctx, Ctx.emit));
    try std.testing.expectEqual(diagnostics.Code.@"index.sequence_line_too_long", failure.primary().?.code());
}

test "[edge] - [fasta scanner]: rejects excess records before emitting" {
    const Ctx = struct {
        count: usize = 0,
        fn emit(self: *@This(), _: ScannedRecord) !void {
            self.count += 1;
        }
    };
    const reference = diagnostics.Reference{ .source = .fasta, .location = .{ .offset = 0 }, .record = 1 };
    const record = ScannedRecord{
        .name = "limit",
        .header_offset = 0,
        .reference = &reference,
        .seq_offset = 7,
        .seq_len = 1,
        .line_bases = 1,
        .line_bytes = 2,
        .uses_uniform_formula = true,
    };
    var ctx = Ctx{};
    var count: u32 = std.math.maxInt(u32) - 1;
    var failure: diagnostics.Failure = undefined;
    failure.reset(.index);
    var plain = CountedEmitter(*Ctx, Ctx.emit){ .ctx = &ctx, .record_count = &count, .diag = .{ .failure = &failure } };
    try plain.emit(record);
    try std.testing.expectEqual(std.math.maxInt(u32), count);
    try std.testing.expectError(error.InvalidIndex, plain.emit(record));
    try std.testing.expectEqual(diagnostics.Code.@"index.record_count_limit_exceeded", failure.primary().?.code());
    try std.testing.expectEqual(@as(usize, 1), ctx.count);
    try std.testing.expectEqual(std.math.maxInt(u32), count);
}

test "[edge] - [fasta scanner]: a last line that fills a line with the next header still takes one step" {
    const allocator = std.testing.allocator;
    const Steps = struct {
        chunk: []const u8,
        whole: usize = 0,
        fn emit(self: *@This(), record: ScannedRecord) !void {
            const name = @intFromPtr(record.name.ptr);
            self.whole += @intFromBool(name >= @intFromPtr(self.chunk.ptr) and name < @intFromPtr(self.chunk.ptr) + self.chunk.len);
        }
    };
    const header = ">" ++ "n" ** 25 ++ "\n";
    const line = "ACGT" ** 15 ++ "\n";
    const filling = line[0 .. 60 - header.len] ++ "\n";
    const records = [_][]const u8{ header ++ line ++ filling, header ++ line ** 34 ++ filling, header ++ line ** 7 ++ filling, header ++ line ++ "AC\n" };
    for ([_][]const usize{ &.{0}, &.{1}, &.{ 0, 1, 2 }, &.{ 3, 0, 3, 3, 2 } }) |order| {
        for ([_]bool{ false, true }) |counts_letters| {
            var data: std.ArrayList(u8) = .empty;
            defer data.deinit(allocator);
            for (0..300) |i| try data.appendSlice(allocator, records[order[i % order.len]]);
            var letters = LetterCounter{ .allocator = allocator };
            var failure: diagnostics.Failure = undefined;
            var state = RecordScanner{ .allocator = allocator, .diag = .{ .failure = &failure }, .letters = if (counts_letters) &letters else null };
            defer state.name.deinit(allocator);
            var steps = Steps{ .chunk = data.items };
            try state.processChunk(data.items, 0, null, &steps, Steps.emit);
            try std.testing.expectEqual(@as(usize, 299), steps.whole);
            if (order.len == 1) try std.testing.expectEqual(records[order[0]].len, state.expected_record_bytes);
        }
    }
}

test "[failure] - [fasta scanner]: retains scanner limit operands and source positions" {
    var failure: diagnostics.Failure = undefined;
    var state = RecordScanner{ .allocator = std.testing.allocator, .diag = .{ .failure = &failure } };
    defer state.name.deinit(std.testing.allocator);
    defer state.side_table.deinit(std.testing.allocator);
    const max = std.math.maxInt(u32);
    const Ctx = struct {
        fn emit(_: *@This(), _: ScannedRecord) !void {
            unreachable;
        }
    };
    var ctx = Ctx{};
    var count: u32 = max;
    var emitter = CountedEmitter(*Ctx, Ctx.emit){ .ctx = &ctx, .record_count = &count, .diag = state.diag };
    const Emitter = @TypeOf(emitter);
    for (0..3) |i| {
        failure.reset(.index);
        state.in_pending_line = true;
        state.pending_line_file_offset = 700;
        state.pending_line_bases = if (i == 0) max else 0;
        state.pending_line_bytes = if (i == 0) 0 else max;
        if (i == 2) {
            try std.testing.expectError(error.InvalidIndex, state.emitRecord(&emitter, Emitter.emit));
        } else {
            try std.testing.expectError(error.InvalidIndex, state.processChunk("A", 700, null, &emitter, Emitter.emit));
        }
        const primary = failure.primary().?;
        const details = primary.details.@"index.sequence_line_too_long";
        try std.testing.expectEqual(@as(u128, max) + 1, details.observed.exact);
        try std.testing.expectEqual(if (i == 0) diagnostics.IndexField.line_bases else .line_bytes, details.field);
        try std.testing.expectEqual(if (i == 2) diagnostics.LineWidthRole.synthetic_separator else .index_geometry, details.width_role);
        try std.testing.expectEqual(@as(?u64, 700), primary.at.location.offset);
    }
    failure.reset(.index);
    state.in_pending_line = false;
    state.pending_line_bytes = 0;
    state.pending_line_bases = 0;
    try state.processChunk(">name\nA\n", 42, null, &emitter, Emitter.emit);
    try std.testing.expectError(error.InvalidIndex, state.emitRecord(&emitter, Emitter.emit));
    const primary = failure.primary().?;
    try std.testing.expectEqual(@as(u128, max) + 1, primary.details.@"index.record_count_limit_exceeded".record_count.exact);
    try std.testing.expectEqual(@as(?u64, 42), primary.at.location.offset);
    try std.testing.expectEqual(@as(?u64, 1), primary.at.record);

    failure.reset(.index);
    state.in_pending_line = true;
    state.pending_line_file_offset = 48;
    state.pending_line_bytes = max;
    try std.testing.expectError(error.InvalidIndex, state.processChunk("\n", 48, null, &emitter, Emitter.emit));
    try std.testing.expectEqual(diagnostics.Code.@"index.sequence_line_too_long", failure.primary().?.code());
    try std.testing.expectEqual(@as(?u64, 48), failure.primary().?.at.location.offset);
    try std.testing.expectEqual(@as(?u64, 1), failure.primary().?.at.record);

    failure.reset(.index);
    var failing = std.testing.FailingAllocator.init(std.testing.allocator, .{ .fail_index = 0 });
    var naming = RecordScanner{ .allocator = failing.allocator(), .diag = .{ .failure = &failure } };
    try std.testing.expectError(error.OutOfMemory, naming.processChunk(">name", 0, null, &emitter, Emitter.emit));
    try std.testing.expectEqual(diagnostics.AllocationRole.names, failure.primary().?.details.@"resource.out_of_memory".allocation_role);
    try std.testing.expectEqual(@as(?u64, 0), failure.primary().?.at.location.offset);
    try std.testing.expectEqual(@as(?u64, 1), failure.primary().?.at.record);
}

test "[edge] - [letters]: a run of N past four billion is split, and a drain takes every run in order" {
    const most: u64 = std.math.maxInt(u32);
    const Taken = struct {
        runs: std.ArrayList(NRun) = .empty,

        fn take(context: *anyopaque, runs: []const NRun) error{OutOfMemory}!void {
            const self: *@This() = @ptrCast(@alignCast(context));
            try self.runs.appendSlice(std.testing.allocator, runs);
        }
    };
    var taken = Taken{};
    defer taken.runs.deinit(std.testing.allocator);
    var counter = LetterCounter{ .allocator = std.testing.allocator, .n_runs = .empty, .drain = .{ .context = &taken, .shortest = 1, .take = Taken.take } };
    defer counter.deinit();
    for ([_][2]u64{ .{ 0, 3 }, .{ 3, 4 }, .{ 100, most }, .{ 100 + most, 5 } }) |run| try counter.addRun(run[0], run[1]);
    try std.testing.expectEqualSlices(NRun, &.{ .{ .start = 0, .record = 0, .length = 7 }, .{ .start = 100, .record = 0, .length = most }, .{ .start = 100 + most, .record = 0, .length = 5 } }, counter.n_runs.?.items);
    for (0..3 * LetterCounter.DRAINED_RUNS) |i| {
        try counter.addRun(200 + most + 2 * i, 1);
        try std.testing.expect(counter.n_runs.?.items.len <= LetterCounter.DRAINED_RUNS);
    }
    try taken.runs.appendSlice(std.testing.allocator, counter.n_runs.?.items);
    try std.testing.expectEqual(3 + 3 * LetterCounter.DRAINED_RUNS, taken.runs.items.len);
    for (taken.runs.items[3..], 0..) |run, i| try std.testing.expectEqual(NRun{ .start = 200 + most + 2 * i, .record = 0, .length = 1 }, run);
}

test "[property] - [letters]: a drain gets every run of N that is as long as the shortest it asks for" {
    const allocator = std.testing.allocator;
    const Taken = struct {
        shortest: u32,
        runs: std.ArrayList(NRun) = .empty,

        fn take(context: *anyopaque, runs: []const NRun) error{OutOfMemory}!void {
            const self: *@This() = @ptrCast(@alignCast(context));
            for (runs) |run| if (run.length >= self.shortest) try self.runs.append(allocator, run);
        }
    };
    var prng = std.Random.DefaultPrng.init(std.testing.random_seed);
    const random = prng.random();
    var bytes: std.ArrayList(u8) = .empty;
    defer bytes.deinit(allocator);
    var expected: std.ArrayList(NRun) = .empty;
    defer expected.deinit(allocator);
    for (0..300) |case| {
        errdefer std.debug.print("seed={d} case={d}\n", .{ std.testing.random_seed, case });
        bytes.clearRetainingCapacity();
        expected.clearRetainingCapacity();
        var taken = Taken{ .shortest = random.intRangeAtMost(u32, 1, 70) };
        defer taken.runs.deinit(allocator);
        const blanks_between = random.intRangeAtMost(usize, 1, 200);
        var base: u64 = 0;
        for (0..random.uintLessThan(usize, 200)) |i| {
            const length = if (random.boolean()) random.intRangeAtMost(u32, 1, 4) else random.intRangeAtMost(u32, 1, 140);
            if (i % 2 == 0 and length >= taken.shortest) try expected.append(allocator, .{ .start = base, .record = 0, .length = length });
            for (0..length) |_| {
                try bytes.append(allocator, if (i % 2 == 0) "Nn"[random.uintLessThan(usize, 2)] else "ACGT"[random.uintLessThan(usize, 4)]);
                base += 1;
                if (base % blanks_between == 0) try bytes.appendSlice(allocator, "\r\n");
            }
        }
        var counter = LetterCounter{ .allocator = allocator, .n_runs = .empty, .drain = .{ .context = &taken, .shortest = taken.shortest, .take = Taken.take } };
        defer counter.deinit();
        var rest: []const u8 = bytes.items;
        base = 0;
        while (rest.len != 0) {
            const piece = rest[0..random.intRangeAtMost(usize, 1, @min(rest.len, 3000))];
            try counter.add(piece, countBases(piece), base);
            base += countBases(piece);
            rest = rest[piece.len..];
        }
        try Taken.take(&taken, counter.n_runs.?.items);
        try std.testing.expectEqualSlices(NRun, expected.items, taken.runs.items);
    }
}

test "[edge] - [fasta scanner]: a header that ends where a full line would ends the run" {
    const record = ">r1 text\nACGTACGTACGTACGT\nACGTACG\n";
    const data = record ** 100;
    const header = ">r1 text\n".len;
    var block_lines: u16 = DENSE_BLOCK_LINES;
    for (0..99) |index| {
        const run = countDenseLines(Bases, data, index * record.len + header, 16, 17, block_lines);
        try std.testing.expectEqual(DenseRun{ .lines = 1, .block_lines = 1 }, run);
        block_lines = run.block_lines;
    }
    const long = "ACGTACGTACGTACGT\n" ** 1000;
    try std.testing.expectEqual(DenseRun{ .lines = 1000, .block_lines = DENSE_BLOCK_LINES }, countDenseLines(Bases, long, 0, 16, 17, 1));
}

test "[edge] - [fasta scanner]: letters are counted ahead only when the last line of a block ends in place" {
    const line = "ACGTACGTACGTACGT";
    const words = ">r1 " ++ "words " ** 9 ++ "\r\n";
    const cases = [_]struct { record: []const u8, first_line: usize, run: DenseRun }{
        .{ .record = ">r\n" ++ (line ++ " \n") ** 5, .first_line = 3, .run = .{ .lines = 0, .block_lines = DENSE_BLOCK_LINES } },
        .{ .record = ">r\r\n" ++ (line ++ "\r\n") ** 5 ++ "ACGT\r\n", .first_line = 4, .run = .{ .lines = 5, .block_lines = DENSE_BLOCK_LINES } },
        .{ .record = ">r1 words\r\n" ++ (line ++ "\r\n") ** 2 ++ "ACGTA\r\n", .first_line = 11, .run = .{ .lines = 2, .block_lines = 1 } },
        .{ .record = words ++ (line ++ "\r\n") ** 5 ++ line[0 .. 16 - (words.len + 2 + 16) % 18] ++ "\r\n", .first_line = words.len, .run = .{ .lines = 5, .block_lines = 1 } },
    };
    for (cases) |case| {
        var data: std.ArrayList(u8) = .empty;
        defer data.deinit(std.testing.allocator);
        for (0..200) |_| try data.appendSlice(std.testing.allocator, case.record);
        var letters = LetterCounter{ .allocator = std.testing.allocator };
        try std.testing.expectEqual(case.run, try letters.addDenseLines(data.items[case.first_line..], 16, 18, DENSE_BLOCK_LINES, 0));
        try std.testing.expect(!try letters.addIfDense(data.items[0..LetterCounter.STAGED_BELOW_BYTES], LetterCounter.STAGED_BELOW_BYTES, 0));
        try std.testing.expect(letters.expects_nucleotides);
        try std.testing.expectEqual(@as(u64, case.run.lines) * 16, letters.finish().total());
    }
}

test "[regression] - [fasta scanner]: checks whitespace before a later structural stop" {
    const cases = [_][]const u8{
        "AAAA\nAA A\n>b x\n",
        "AAAA\nAA A\nAAAAx",
        "AAAA\r\nAA A\r\n>b x\r\n",
        "AAAA\r\nAA A\r\nAAAAx\n",
    };
    for (cases) |data| {
        const line_bytes: u32 = if (data[4] == '\r') 6 else 5;
        try std.testing.expectEqual(@as(usize, 1), countDenseLinesWith(1, Bases, data, 0, 4, line_bytes, DENSE_BLOCK_LINES).lines);
        try std.testing.expectEqual(@as(usize, 1), countDenseLines(Bases, data, 0, 4, line_bytes, DENSE_BLOCK_LINES).lines);
    }
}

test "[unit] - [complement]: maps IUPAC symbols and preserves other bytes" {
    const pairs = [_][2]u8{
        .{ 'A', 'T' },
        .{ 'C', 'G' },
        .{ 'R', 'Y' },
        .{ 'W', 'W' },
        .{ 'S', 'S' },
        .{ 'K', 'M' },
        .{ 'B', 'V' },
        .{ 'D', 'H' },
        .{ 'N', 'N' },
    };

    for (pairs) |pair| {
        try std.testing.expectEqual(pair[1], complement(pair[0]));
        try std.testing.expectEqual(pair[0], complement(pair[1]));
        try std.testing.expectEqual(std.ascii.toLower(pair[1]), complement(std.ascii.toLower(pair[0])));
        try std.testing.expectEqual(std.ascii.toLower(pair[0]), complement(std.ascii.toLower(pair[1])));
    }
    try std.testing.expectEqual(@as(u8, 'A'), complement('U'));
    try std.testing.expectEqual(@as(u8, 'a'), complement('u'));

    for ([_]u8{ 0, '-', 'X', 'x', 0xff }) |byte| {
        try std.testing.expectEqual(byte, complement(byte));
    }
}

test "[property] - [complement]: vector blocks match the table for every byte" {
    const plain = "ACGTNacgtn-\n*" ** 8;
    var plain_out: [plain.len]u8 = undefined;
    complementInto(&plain_out, plain);
    for (plain, plain_out) |input, actual| try std.testing.expectEqual(complement(input), actual);
    var src: [256 + 31]u8 = undefined;
    for (&src, 0..) |*byte, i| byte.* = @truncate(i);
    var dst: [src.len]u8 = undefined;
    complementInto(&dst, &src);
    for (src, dst) |input, actual| try std.testing.expectEqual(complement(input), actual);
    for (0..src.len + 1) |len| {
        for ([_]bool{ false, true }) |do_complement| {
            reverseInto(dst[0..len], src[0..len], do_complement);
            for (dst[0..len], 0..) |actual, i| {
                const input = src[len - 1 - i];
                try std.testing.expectEqual(if (do_complement) complement(input) else input, actual);
            }
        }
    }
}

test "[property] - [complement]: matches scalar mapping across chunk boundaries" {
    const alphabet = "ACGTRYSWKMBDHVNacgtryswkmbdhvnUu-Xx";
    var src: [97]u8 = undefined;
    for (&src, 0..) |*byte, i| byte.* = alphabet[i % alphabet.len];

    for (0..src.len + 1) |len| {
        var dst: [src.len]u8 = @splat(0xff);
        complementInto(dst[0..len], src[0..len]);

        for (src[0..len], dst[0..len]) |input, actual| {
            try std.testing.expectEqual(complement(input), actual);
        }
        if (len < dst.len) try std.testing.expectEqual(@as(u8, 0xff), dst[len]);
    }
}

test "[property] - [symbol sets]: anyOutside agrees with countOutside" {
    var prng = std.Random.DefaultPrng.init(0xa11);
    const random = prng.random();
    var data: [200]u8 = undefined;
    const alphabet = "ACGTNacgtnU*-Xx\n \t\r";
    for (0..4000) |_| {
        const len = random.uintAtMost(usize, data.len);
        const stray = random.uintLessThan(u8, 4) == 0;
        for (data[0..len]) |*byte| byte.* = if (stray) alphabet[random.uintLessThan(usize, alphabet.len)] else "ACGTacgt"[random.uintLessThan(usize, 8)];
        const bytes = data[0..len];
        inline for (.{ PlainNucleotides, PlainDna, PlainRna, ProteinSymbols, Bases }) |Symbols| {
            inline for (.{ 1, 16, 32 }) |vector_len| {
                try std.testing.expectEqual(Symbols.countOutside(vector_len, bytes) != 0, Symbols.anyOutside(vector_len, bytes));
            }
        }
    }
}
