//! Loads and checks `.zfi` and `.fai` sidecars; owns the `.zfi` byte layout and `LoadedIndex`. A
//! `.zfi` wins, else the `.fai`, unless one is selected. A `.zfi` fails when its stored FASTA size
//! or mtime differs, a `.fai` when it is older than the FASTA. `.zfi` version 3 is little-endian: a
//! checked header that lists the sections, 16-byte records, side tables, name table, letters, and
//! runs of N. It stores no names: a table entry is a claim, and only the header line in the FASTA
//! proves it. Slot placement is part of the format and depends only on which slots are taken, so a
//! `Digest` checks a table without its entries. A name read in the FASTA lasts until the next
//! lookup; records and side tables last until `LoadedIndex.deinit`, which releases the FASTA too,
//! and in an `EntryStream` until the next entry. Loaders never reset the `Failure`; an open
//! `EntryStream` must not move. `Zfi.facts` is inline: 48 bytes are slow to hand back.

const std = @import("std");
const builtin = @import("builtin");
const fasta = @import("fasta.zig");
const platform = @import("platform.zig");
pub const diagnostics = @import("diagnostics");

pub const LineRun = fasta.LineRun;

pub const ZFI_MAGIC: [4]u8 = .{ 'Z', 'F', 'I', 0x03 };

pub const MAX_ZFI_SOURCE_BYTES = (1 << 44) - 1;

pub const ZfiHeader = extern struct {
    magic: [4]u8 = ZFI_MAGIC,
    record_count: u32,
    source_size: u64,
    source_mtime_ns: u64,
    section_count: u32 = SECTIONS.len,
    zero: u32 = 0,
};

pub const ZfiSection = extern struct {
    tag: [4]u8,
    zero: u32 = 0,
    length: u64,
};

const Section = diagnostics.Section;

const SECTIONS = [_]struct { id: Section, tag: [4]u8 }{
    .{ .id = .records, .tag = "RECS".* },
    .{ .id = .side_tables, .tag = "SIDE".* },
    .{ .id = .name_table, .tag = "NAME".* },
    .{ .id = .letters, .tag = "LETT".* },
    .{ .id = .n_runs, .tag = "NRUN".* },
};

pub const ZFI_FRONT_BYTES = @sizeOf(ZfiHeader) + SECTIONS.len * @sizeOf(ZfiSection) + CHECK_BYTES;

pub const SectionLengths = [SECTIONS.len]?u64;

pub fn encodeZfiFront(record_count: u32, source_size: u64, source_mtime_ns: u64, lengths: SectionLengths) [ZFI_FRONT_BYTES]u8 {
    var front: [ZFI_FRONT_BYTES]u8 = undefined;
    const header = ZfiHeader{ .record_count = record_count, .source_size = source_size, .source_mtime_ns = source_mtime_ns };
    front[0..@sizeOf(ZfiHeader)].* = std.mem.toBytes(header);
    for (SECTIONS, lengths, 0..) |section, length, i| {
        const entry: ZfiSection = if (length) |bytes| .{ .tag = section.tag, .length = bytes } else .{ .tag = @splat(0), .length = 0 };
        front[@sizeOf(ZfiHeader) + i * @sizeOf(ZfiSection) ..][0..@sizeOf(ZfiSection)].* = std.mem.toBytes(entry);
    }
    const check_start = ZFI_FRONT_BYTES - CHECK_BYTES;
    std.mem.writeInt(u64, front[check_start..], checksum(0, front[0..check_start]), .little);
    return front;
}

pub fn sectionPadding(length: u64) u64 {
    return std.mem.alignForward(u64, length, SECTION_ALIGNMENT) - length;
}

pub fn timestampToNs(ts: std.Io.Timestamp) error{TimestampOutOfRange}!u64 {
    return std.math.cast(u64, ts.nanoseconds) orelse error.TimestampOutOfRange;
}

pub const ZfiRecord = extern struct {
    words: [2]u64,

    pub const Facts = struct {
        header_offset: u64,
        seq_len: u64,
        shape: union(enum) { lines: Lines, side_table: u64 },

        fn bytesOnDisk(self: Facts) u64 {
            const lines = switch (self.shape) {
                .lines => |lines| lines,
                .side_table => return std.math.maxInt(u64),
            };
            return lines.gap + self.seq_len + self.seq_len / @max(lines.line_bases, 1) * (1 + @as(u64, @intFromBool(lines.crlf)));
        }
    };
    pub const Lines = struct { gap: u64, line_bases: u64, crlf: bool };

    const OFFSET_BITS = 44;
    const LENGTH_BITS = 40;
    const GAP_BITS = 16;
    const SHAPE_BITS = 34;
    const SHAPE_LOW_BITS = 64 - OFFSET_BITS;
    const CRLF_BIT = 54;
    const SIDE_TABLE_BIT = 55;
    const CHECK = 0xA5;

    pub const MAX_SEQUENCE_LENGTH = low(LENGTH_BITS);
    pub const MAX_GAP = low(GAP_BITS);
    pub const MAX_LINE_BASES = low(SHAPE_BITS - GAP_BITS);
    pub const MAX_SIDE_TABLE_OFFSET = low(SHAPE_BITS) * SECTION_ALIGNMENT;

    fn low(comptime bits: u6) u64 {
        return (1 << bits) - 1;
    }

    pub fn encode(facts: Facts) ?ZfiRecord {
        if (facts.header_offset > MAX_ZFI_SOURCE_BYTES or facts.seq_len > MAX_SEQUENCE_LENGTH) return null;
        const shape: u64, const flags: u64 = switch (facts.shape) {
            .lines => |lines| lines: {
                const line_bases = if (facts.seq_len <= lines.line_bases) 0 else lines.line_bases;
                if (lines.gap > MAX_GAP or line_bases > MAX_LINE_BASES) return null;
                break :lines .{ lines.gap | line_bases << GAP_BITS, @as(u64, @intFromBool(lines.crlf)) << CRLF_BIT };
            },
            .side_table => |offset| table: {
                std.debug.assert(offset % SECTION_ALIGNMENT == 0);
                if (offset > MAX_SIDE_TABLE_OFFSET) return null;
                break :table .{ offset / SECTION_ALIGNMENT, 1 << SIDE_TABLE_BIT };
            },
        };
        var words = [2]u64{ facts.header_offset | shape << OFFSET_BITS, facts.seq_len | shape >> SHAPE_LOW_BITS << LENGTH_BITS | flags };
        words[1] |= @as(u64, parity(words) ^ CHECK) << 56;
        return .{ .words = words };
    }

    pub fn withoutSideTable(record: fasta.ScannedRecord) ?ZfiRecord {
        if (!record.uses_uniform_formula) return null;
        return encode(.{ .header_offset = record.header_offset, .seq_len = record.seq_len, .shape = .{ .lines = .{
            .gap = record.seq_offset - record.header_offset,
            .line_bases = record.line_bases,
            .crlf = record.line_bytes - record.line_bases == 2,
        } } });
    }

    pub fn decode(self: ZfiRecord) ?Facts {
        const words = self.words;
        if (parity(words) != CHECK) return null;
        const shape = words[0] >> OFFSET_BITS | (words[1] >> LENGTH_BITS & low(SHAPE_BITS - SHAPE_LOW_BITS)) << SHAPE_LOW_BITS;
        const seq_len = self.sequenceLength();
        const line_bases = shape >> GAP_BITS;
        return .{
            .header_offset = words[0] & MAX_ZFI_SOURCE_BYTES,
            .seq_len = seq_len,
            .shape = if (words[1] >> SIDE_TABLE_BIT & 1 != 0)
                .{ .side_table = shape * SECTION_ALIGNMENT }
            else
                .{ .lines = .{ .gap = shape & MAX_GAP, .line_bases = if (line_bases == 0) seq_len else line_bases, .crlf = words[1] >> CRLF_BIT & 1 != 0 } },
        };
    }

    fn sequenceLength(self: ZfiRecord) u64 {
        return self.words[1] & MAX_SEQUENCE_LENGTH;
    }

    fn parity(words: [2]u64) u8 {
        var folded = words[0] ^ words[1];
        inline for (.{ 32, 16, 8 }) |shift| folded ^= folded >> shift;
        return @truncate(folded);
    }
};

pub const SideTableHead = extern struct {
    check: u64,
    run_count: u64,

    pub fn of(runs: []const LineRun) SideTableHead {
        return .{ .check = checksum(runs.len, std.mem.sliceAsBytes(runs)), .run_count = runs.len };
    }
};

pub fn lineRuns(record: fasta.ScannedRecord, storage: *[2]LineRun) []const LineRun {
    if (!record.uses_uniform_formula) return record.side_table;
    const last_line = (record.seq_len - 1) % record.line_bases + 1;
    const lines = (record.seq_len - last_line) / record.line_bases;
    storage.* = .{
        .{ .base_start = 0, .byte_offset = record.seq_offset, .line_bytes = record.line_bytes, .line_bases = record.line_bases },
        .{ .base_start = record.seq_len - last_line, .byte_offset = record.seq_offset + lines * record.line_bytes, .line_bytes = @intCast(last_line), .line_bases = @intCast(last_line) },
    };
    return storage[@intFromBool(lines == 0)..];
}

pub const EncodedLetters = struct {
    words: [WORDS]u64 = undefined,
    len: usize = 2,

    const WORDS = 2 + 256;
    const COUNT_BITS = 56;
    const MIN_BYTES = 3 * @sizeOf(u64);

    pub fn encode(self: *EncodedLetters, letters: *const fasta.Letters) void {
        self.len = 2;
        self.words[1] = letters.lowercase;
        for (&letters.counts, 0..) |count, symbol| if (count != 0) {
            self.words[self.len] = @as(u64, symbol) << COUNT_BITS | count;
            self.len += 1;
        };
        self.words[0] = checksum(0, self.checkedBytes());
    }

    pub fn bytes(self: *const EncodedLetters) []const u8 {
        return std.mem.sliceAsBytes(self.words[0..self.len]);
    }

    pub fn checkedBytes(self: *const EncodedLetters) []const u8 {
        return self.bytes()[CHECK_BYTES..];
    }

    fn decode(self: *const EncodedLetters, letters: *fasta.Letters) bool {
        if (checksum(0, self.checkedBytes()) != self.words[0]) return false;
        letters.* = .{ .lowercase = self.words[1] };
        for (self.words[2..self.len]) |word| letters.counts[@intCast(word >> COUNT_BITS)] = word & (1 << COUNT_BITS) - 1;
        return true;
    }
};

pub fn nRunsBytes(count: usize) u64 {
    return CHECK_BYTES + count * @sizeOf(fasta.NRun);
}

pub fn writeNRuns(runs: []const fasta.NRun, writer: *std.Io.Writer) std.Io.Writer.Error!void {
    const bytes = std.mem.sliceAsBytes(runs);
    try writer.writeInt(u64, checksum(0, bytes), .little);
    try writer.writeAll(bytes);
}

pub const IndexRecord = struct {
    name_offset: u64 = 0,
    name_len: u16 = 0,
    seq_offset: u64,
    seq_len: u64,
    line_bases: u32,
    line_bytes: u32,
    side_table: []const LineRun = &.{},

    pub fn isUniformWidth(self: IndexRecord) bool {
        return self.side_table.len == 0;
    }
};

pub const Records = union(enum) {
    owned: []const FaiRecord,
    on_demand: usize,

    pub fn len(self: Records) usize {
        return switch (self) {
            .on_demand => |count| count,
            .owned => |items| items.len,
        };
    }
};

const FaiRecord = struct {
    seq_offset: u64,
    seq_len: u64,
    line_bases: u32,
    line_bytes: u32,

    fn of(self: FaiRecord, name: []const u8) IndexRecord {
        return .{ .name_len = @intCast(name.len), .seq_offset = self.seq_offset, .seq_len = self.seq_len, .line_bases = self.line_bases, .line_bytes = self.line_bytes };
    }
};

pub const NameTable = struct {
    pub fn slotCount(record_count: u64) u64 {
        return record_count + record_count / 4 + 1;
    }

    fn ordinalBits(record_count: u64) u6 {
        return @intCast(64 - @clz(record_count));
    }

    pub fn hash(name: []const u8) u64 {
        return std.hash.XxHash3.hash(0, name);
    }

    fn home(name_hash: u64, slots: u64) u64 {
        return @intCast((@as(u128, name_hash) * slots) >> 64);
    }

    fn fingerprint(name_hash: u64, ordinal_bits: u6) u64 {
        return name_hash & ((@as(u64, 1) << @intCast(32 - @as(u7, ordinal_bits))) - 1);
    }

    fn entryFor(name_hash: u64, ordinal_bits: u6, ordinal_plus_one: u64) u32 {
        return @intCast(fingerprint(name_hash, ordinal_bits) << ordinal_bits | ordinal_plus_one);
    }

    const BLOCK_BYTES = 512;
    const BLOCK_SLOTS = (BLOCK_BYTES - CHECK_BYTES) / @sizeOf(u32);

    pub fn storedBytes(record_count: u64) u64 {
        const slots = slotCount(record_count);
        return slots * @sizeOf(u32) + (slots + BLOCK_SLOTS - 1) / BLOCK_SLOTS * CHECK_BYTES;
    }

    pub const Writer = struct {
        output: *std.Io.Writer,
        index: u64 = 0,
        started: [BLOCK_SLOTS]u32 = undefined,
        started_len: usize = 0,

        pub fn write(self: *Writer, slots: []const u32) std.Io.Writer.Error!void {
            var rest = slots;
            if (self.started_len != 0) {
                const taken = rest[0..@min(rest.len, BLOCK_SLOTS - self.started_len)];
                @memcpy(self.started[self.started_len..][0..taken.len], taken);
                self.started_len += taken.len;
                rest = rest[taken.len..];
                if (self.started_len < BLOCK_SLOTS) return;
                try self.writeBlock(&self.started);
            }
            while (rest.len >= BLOCK_SLOTS) : (rest = rest[BLOCK_SLOTS..]) try self.writeBlock(rest[0..BLOCK_SLOTS]);
            @memcpy(self.started[0..rest.len], rest);
            self.started_len = rest.len;
        }

        pub fn finish(self: *Writer) std.Io.Writer.Error!void {
            if (self.started_len != 0) try self.writeBlock(self.started[0..self.started_len]);
        }

        fn writeBlock(self: *Writer, block: []const u32) std.Io.Writer.Error!void {
            const bytes = std.mem.sliceAsBytes(block);
            try self.output.writeInt(u64, checksum(self.index, bytes), .little);
            try self.output.writeAll(bytes);
            self.index += 1;
            self.started_len = 0;
        }
    };

    pub const PARTS = 128;

    pub fn partOf(name_hash: u64) u8 {
        return @intCast(name_hash >> 64 - std.math.log2(PARTS));
    }

    fn partStart(part: u64, slots: u64) u64 {
        return part * slots / PARTS;
    }

    pub const Name = extern struct { hash: u64 align(2), step: u16 };

    pub const PartBuilder = struct {
        builder: Builder,
        room: []u32,
        slots: u64,
        first: u64 = 0,
        incoming: std.ArrayList(u32) = .empty,
        placed: usize = 0,
        outgoing: std.ArrayList(u32) = .empty,
        is_full: bool = false,

        pub fn init(allocator: std.mem.Allocator, record_count: u64) error{OutOfMemory}!PartBuilder {
            const slots = slotCount(record_count);
            const room = try allocator.alloc(u32, std.math.cast(usize, slots / PARTS + 1) orelse return error.OutOfMemory);
            return .{ .builder = .{ .slots = room, .ordinal_bits = ordinalBits(record_count), .allocator = allocator }, .room = room, .slots = slots };
        }

        pub fn deinit(self: *PartBuilder) void {
            const allocator = self.builder.allocator;
            if (self.builder.next) |next| allocator.free(next);
            allocator.free(self.room);
            self.incoming.deinit(allocator);
            self.outgoing.deinit(allocator);
        }

        pub fn begin(self: *PartBuilder, part: u64) void {
            self.first = partStart(part, self.slots);
            self.builder.slots = self.room[0..@intCast(partStart(part + 1, self.slots) - self.first)];
            clearSlots(self.builder.slots);
            if (self.builder.next) |next| self.builder.allocator.free(next);
            self.builder.next = null;
            self.placed = 0;
            self.is_full = false;
            self.outgoing.clearRetainingCapacity();
        }

        pub fn add(self: *PartBuilder, first: u32, names: []const Name) error{OutOfMemory}!void {
            const slots = self.builder.slots;
            const all = self.slots;
            const first_slot = self.first;
            const ordinal_bits = self.builder.ordinal_bits;
            var ordinal = first;
            for (names) |name| {
                const name_hash = name.hash;
                ordinal += name.step;
                if (self.placed != self.incoming.items.len) try self.placeBefore(ordinal);
                const start = home(name_hash, all) - first_slot;
                const entry = entryFor(name_hash, ordinal_bits, @as(u64, ordinal) + 1);
                if (start < slots.len and slots[@intCast(start)] == 0) {
                    slots[@intCast(start)] = entry;
                } else if (self.is_full or start >= slots.len or !self.builder.placeFrom(@intCast(start), entry)) try self.outgoing.append(self.builder.allocator, entry);
            }
        }

        fn placeBefore(self: *PartBuilder, ordinal: u32) error{OutOfMemory}!void {
            const mask = (@as(u64, 1) << self.builder.ordinal_bits) - 1;
            while (self.placed != self.incoming.items.len and self.incoming.items[self.placed] & mask <= ordinal) try self.placeIncoming();
        }

        fn placeIncoming(self: *PartBuilder) error{OutOfMemory}!void {
            const entry = self.incoming.items[self.placed];
            self.placed += 1;
            if (!self.is_full and self.builder.placeFrom(0, entry)) return;
            self.is_full = true;
            try self.outgoing.append(self.builder.allocator, entry);
        }

        pub fn finish(self: *PartBuilder) error{OutOfMemory}![]const u32 {
            while (self.placed != self.incoming.items.len and !self.is_full) try self.placeIncoming();
            try self.outgoing.appendSlice(self.builder.allocator, self.incoming.items[self.placed..]);
            std.mem.swap(std.ArrayList(u32), &self.incoming, &self.outgoing);
            return self.builder.slots;
        }
    };

    pub const Digest = struct {
        blocks: []Block,
        slots: u64,
        ordinal_bits: u6,
        count: u64 = 0,
        waiting: ?u64 = null,

        const Block = struct { taken: u128, sum: u64, next: u32 };
        const FULL: u128 = std.math.maxInt(u128);

        pub fn init(allocator: std.mem.Allocator, record_count: u64) error{OutOfMemory}!Digest {
            const slots = slotCount(record_count);
            const blocks = try allocator.alloc(Block, @intCast((slots + BLOCK_SLOTS - 1) / BLOCK_SLOTS));
            for (blocks, 1..) |*block, next| block.* = .{ .taken = FULL << BLOCK_SLOTS, .sum = 0, .next = @intCast(next) };
            blocks[blocks.len - 1].next = 0;
            blocks[blocks.len - 1].taken = FULL << @intCast((slots - 1) % BLOCK_SLOTS + 1);
            return .{ .blocks = blocks, .slots = slots, .ordinal_bits = ordinalBits(record_count) };
        }

        pub fn deinit(self: *Digest, allocator: std.mem.Allocator) void {
            allocator.free(self.blocks);
        }

        pub fn insert(self: *Digest, name: []const u8) void {
            const name_hash = hash(name);
            @prefetch(&self.blocks[@intCast(home(name_hash, self.slots) / BLOCK_SLOTS)], .{ .rw = .write });
            if (self.waiting) |earlier| self.place(earlier);
            self.waiting = name_hash;
        }

        fn finish(self: *Digest) []const Block {
            if (self.waiting) |name_hash| self.place(name_hash);
            self.waiting = null;
            return self.blocks;
        }

        fn place(self: *Digest, name_hash: u64) void {
            const start = home(name_hash, self.slots);
            var block = &self.blocks[@intCast(start / BLOCK_SLOTS)];
            var taken = block.taken | (@as(u128, 1) << @intCast(start % BLOCK_SLOTS)) - 1;
            while (taken == FULL) {
                const next = &self.blocks[block.next];
                if (next.taken == FULL) block.next = next.next;
                block = &self.blocks[block.next];
                taken = block.taken;
            }
            const slot = @ctz(~taken);
            block.taken |= @as(u128, 1) << @intCast(slot);
            self.count += 1;
            block.sum +%= share(slot, entryFor(name_hash, self.ordinal_bits, self.count));
        }

        fn share(slot: usize, entry: u32) u64 {
            return std.hash.int(@as(u64, slot) << 32 | entry);
        }

        fn sum(slots: []const u8) u64 {
            var total: u64 = 0;
            for (std.mem.bytesAsSlice(u32, slots), 0..) |entry, slot| {
                total +%= share(slot, entry) *% @intFromBool(entry != 0);
            }
            return total;
        }
    };

    fn clearSlots(slots: []u32) void {
        const blocks: [*]align(4) volatile @Vector(16, u32) = @ptrCast(slots.ptr);
        for (0..slots.len / 16) |i| blocks[i] = @splat(0);
        @memset(slots[slots.len / 16 * 16 ..], 0);
    }

    fn checkedSlots(block: []const u8, index: u64) ?[]const u8 {
        const slots = block[CHECK_BYTES..];
        return if (checksum(index, slots) == std.mem.readInt(u64, block[0..CHECK_BYTES], .little)) slots else null;
    }

    const Entry = struct { ordinal: usize, fingerprint: u64 };

    fn entryOf(slot_value: u32, record_count: u64) error{DamagedSlot}!?Entry {
        if (slot_value == 0) return null;
        const ordinal_bits = ordinalBits(record_count);
        const value: u64 = slot_value;
        const ordinal_plus_one = value & ((@as(u64, 1) << ordinal_bits) - 1);
        if (ordinal_plus_one == 0 or ordinal_plus_one > record_count) return error.DamagedSlot;
        return .{ .ordinal = @intCast(ordinal_plus_one - 1), .fingerprint = value >> ordinal_bits };
    }

    const Place = struct { slot: usize, ordinal: ?usize = null };

    fn find(slots: []const u32, record_count: u64, name_hash: u64, name: []const u8, names: anytype) Place {
        const wanted = fingerprint(name_hash, ordinalBits(record_count));
        var slot: usize = @intCast(home(name_hash, slots.len));
        while (entryOf(slots[slot], record_count) catch unreachable) |entry| : (slot = if (slot + 1 == slots.len) 0 else slot + 1) {
            if (entry.fingerprint == wanted and std.mem.eql(u8, names.nameAt(entry.ordinal), name)) return .{ .slot = slot, .ordinal = entry.ordinal };
        }
        return .{ .slot = slot };
    }

    pub const Builder = struct {
        slots: []u32,
        ordinal_bits: u6,
        allocator: std.mem.Allocator,
        next: ?[]u32 = null,
        count: u64 = 0,
        queue: [QUEUE]u64 = undefined,
        head: usize = 0,
        queued: usize = 0,
        const QUEUE = 16;

        pub fn init(allocator: std.mem.Allocator, record_count: u64) error{OutOfMemory}!Builder {
            const slots = try allocator.alloc(u32, std.math.cast(usize, slotCount(record_count)) orelse return error.OutOfMemory);
            clearSlots(slots);
            return .{ .slots = slots, .ordinal_bits = ordinalBits(record_count), .allocator = allocator };
        }

        pub fn deinit(self: *Builder, allocator: std.mem.Allocator) void {
            if (self.next) |next| allocator.free(next);
            allocator.free(self.slots);
        }

        pub fn insertHash(self: *Builder, name_hash: u64) void {
            @prefetch(&self.slots[@intCast(home(name_hash, self.slots.len))], .{ .rw = .write });
            if (self.queued == QUEUE) {
                self.place(self.queue[self.head]);
                self.queue[self.head] = name_hash;
                self.head = (self.head + 1) % QUEUE;
            } else {
                self.queue[self.queued] = name_hash;
                self.queued += 1;
            }
        }

        pub fn finish(self: *Builder) []u32 {
            for (0..self.queued) |i| self.place(self.queue[(self.head + i) % QUEUE]);
            self.head = 0;
            self.queued = 0;
            if (self.next) |next| self.allocator.free(next);
            self.next = null;
            return self.slots;
        }

        const DIRECT_WINDOWS = 4;
        const LINKED_WALK_SLOTS = 1024;

        fn place(self: *Builder, name_hash: u64) void {
            std.debug.assert(self.count + 1 < self.slots.len);
            self.count += 1;
            const entry = entryFor(name_hash, self.ordinal_bits, self.count);
            if (!self.placeFrom(@intCast(home(name_hash, self.slots.len)), entry)) std.debug.assert(self.placeFrom(0, entry));
        }

        fn placeFrom(self: *Builder, start: usize, entry: u32) bool {
            var slot = start;
            var windows: usize = 0;
            const direct_windows: usize = if (self.next == null) LINKED_WALK_SLOTS / 16 else DIRECT_WINDOWS;
            while (slot + 16 <= self.slots.len and windows < direct_windows) : (slot += 16) {
                const window: @Vector(16, u32) = self.slots[slot..][0..16].*;
                const empty: u16 = @bitCast(window == @as(@Vector(16, u32), @splat(0)));
                if (empty != 0) {
                    self.slots[slot + @ctz(empty)] = entry;
                    return true;
                }
                windows += 1;
            }
            const found = self.firstEmpty(slot, windows * 16);
            if (found == self.slots.len) return false;
            self.slots[found] = entry;
            return true;
        }

        fn after(self: *const Builder, slot: usize) usize {
            if (self.next) |next| {
                if (next[slot] != 0) return next[slot];
            }
            return slot + 1;
        }

        fn links(self: *Builder) ?[]u32 {
            if (self.slots.len >= std.math.maxInt(u32)) return null;
            const next = self.allocator.alloc(u32, self.slots.len) catch return null;
            @memset(next, 0);
            return next;
        }

        fn firstEmpty(self: *Builder, start: usize, already_walked: usize) usize {
            @branchHint(.unlikely);
            var slot = start;
            var walked: usize = 0;
            while (slot != self.slots.len and self.slots[slot] != 0) : (walked += 1) slot = self.after(slot);
            if (already_walked + walked >= LINKED_WALK_SLOTS and self.next == null) self.next = self.links();
            const next = self.next orelse return slot;
            var walk = start;
            while (walk != slot) {
                const following = self.after(walk);
                next[walk] = @intCast(slot);
                walk = following;
            }
            return slot;
        }
    };
};

pub const NameSet = struct {
    text: std.ArrayList(u8) = .empty,
    spans: std.ArrayList(Span) = .empty,
    slots: []u32 = &.{},
    next: usize = 0,

    const Span = packed struct(u64) { offset: u40, len: u24 };
    const FIRST_SLOTS = 64;

    pub fn deinit(self: *NameSet, allocator: std.mem.Allocator) void {
        self.text.deinit(allocator);
        self.spans.deinit(allocator);
        allocator.free(self.slots);
    }

    pub fn count(self: *const NameSet) usize {
        return self.spans.items.len;
    }

    pub fn nameAt(self: *const NameSet, ordinal: usize) []const u8 {
        const span = self.spans.items[ordinal];
        return self.text.items[@intCast(span.offset)..][0..span.len];
    }

    fn limit(self: *const NameSet) usize {
        return self.slots.len / 4 * 3;
    }

    pub fn find(self: *NameSet, name: []const u8) ?usize {
        if (self.count() == 0) return null;
        const is_next = self.next < self.count() and std.mem.eql(u8, self.nameAt(self.next), name);
        const ordinal = if (is_next) self.next else NameTable.find(self.slots, self.limit(), NameTable.hash(name), name, self).ordinal orelse return null;
        self.next = ordinal + 1;
        return ordinal;
    }

    pub fn add(self: *NameSet, allocator: std.mem.Allocator, name: []const u8) error{OutOfMemory}!usize {
        if (self.count() == self.limit()) try self.grow(allocator);
        const name_hash = NameTable.hash(name);
        const place = NameTable.find(self.slots, self.limit(), name_hash, name, self);
        if (place.ordinal) |ordinal| return ordinal;
        const ordinal = self.count();
        const offset = std.math.cast(u40, self.text.items.len) orelse return error.OutOfMemory;
        const len = std.math.cast(u24, name.len) orelse return error.OutOfMemory;
        try self.text.appendSlice(allocator, name);
        try self.spans.append(allocator, .{ .offset = offset, .len = len });
        self.slots[place.slot] = NameTable.entryFor(name_hash, NameTable.ordinalBits(self.limit()), ordinal + 1);
        return ordinal;
    }

    fn grow(self: *NameSet, allocator: std.mem.Allocator) error{OutOfMemory}!void {
        const wanted = @max(FIRST_SLOTS, 2 * self.slots.len);
        if (wanted > std.math.maxInt(u32)) return error.OutOfMemory;
        const slots = try allocator.alloc(u32, wanted);
        @memset(slots, 0);
        allocator.free(self.slots);
        self.slots = slots;
        for (0..self.count()) |ordinal| {
            const name_hash = NameTable.hash(self.nameAt(ordinal));
            var slot: usize = @intCast(NameTable.home(name_hash, slots.len));
            while (slots[slot] != 0) slot = if (slot + 1 == slots.len) 0 else slot + 1;
            slots[slot] = NameTable.entryFor(name_hash, NameTable.ordinalBits(self.limit()), ordinal + 1);
        }
    }
};

pub const IndexSelection = union(enum) {
    automatic,
    zfi: []const u8,
    fai: []const u8,
};

pub const LoadMode = union(enum) {
    lookup_full_map,
    requested: []const []const u8,
    gathered: *NameSet,
    stream,
    on_access,
};

pub const NameClaim = struct {
    state: enum { unknown, missing, by_hash, proven } = .unknown,
    ordinal: u32 = 0,
    record: ?ZfiRecord = null,

    pub fn headerOffset(self: NameClaim) ?u64 {
        const facts = (self.record orelse return null).decode() orelse return null;
        return facts.header_offset;
    }
};

pub const LoadedIndex = struct {
    io: std.Io,
    fasta_file: std.Io.File,
    fasta_size: u64,
    source: IndexSource,
    records: Records,
    arena: std.heap.ArenaAllocator,
    zfi: ?*Zfi = null,
    fai_file: ?std.Io.File = null,
    fai_map: ?std.Io.File.MemoryMap = null,
    fai_names: FaiNames = .{},
    checked_records: []usize = &.{},
    requested: ?*NameSet = null,

    pub const IndexSource = enum { zfi, fai };

    pub fn deinit(self: *LoadedIndex) void {
        if (self.zfi) |zfi| zfi.destroy();
        if (self.fai_map) |*map| map.destroy(self.io);
        if (self.fai_file) |file| file.close(self.io);
        self.arena.deinit();
        self.fasta_file.close(self.io);
    }

    pub fn checkedRecord(self: *const LoadedIndex, ordinal: usize, failure: *diagnostics.Failure) diagnostics.Error!IndexRecord {
        if (self.zfi) |zfi| {
            var context = Diagnostics{ .failure = failure, .at = .{ .source = .zfi } };
            return zfi.locate(ordinal, try zfi.facts(ordinal, &context), &context);
        }
        if (self.requested) |names| return self.records.owned[ordinal].of(names.nameAt(ordinal));
        var context = Diagnostics{ .failure = failure, .at = .{ .source = .fai } };
        return self.checkedFaiRecord(ordinal, &context);
    }

    pub fn findName(self: *const LoadedIndex, name: []const u8, failure: *diagnostics.Failure) diagnostics.Error!?usize {
        const zfi = self.zfi orelse return self.lookupName(name);
        var context = Diagnostics{ .failure = failure, .at = .{ .source = .zfi } };
        return zfi.find(name, &context);
    }

    pub fn recordName(self: *const LoadedIndex, ordinal: usize, failure: *diagnostics.Failure) diagnostics.Error![]const u8 {
        if (self.zfi) |zfi| {
            var context = Diagnostics{ .failure = failure, .at = .{ .source = .zfi } };
            return zfi.headers.name(try zfi.facts(ordinal, &context), ordinal, &context);
        }
        return if (self.requested) |names| names.nameAt(ordinal) else self.fai_names.nameAt(ordinal);
    }

    pub fn claimNames(self: *const LoadedIndex, allocator: std.mem.Allocator, names: []const []const u8, owners: []u32, claims: []NameClaim, buffer: []u8) error{OutOfMemory}!void {
        if (self.zfi) |zfi| try zfi.claimNames(allocator, names, owners, claims, buffer);
    }

    pub fn claimedRecord(self: *const LoadedIndex, claim: NameClaim, failure: *diagnostics.Failure) diagnostics.Error!IndexRecord {
        const record = claim.record orelse return self.checkedRecord(claim.ordinal, failure);
        const zfi = self.zfi.?;
        var context = Diagnostics{ .failure = failure, .at = zfi.reference(claim.ordinal) };
        return zfi.locate(claim.ordinal, record.decode() orelse return context.damaged(.records), &context);
    }

    pub fn settleClaim(self: *const LoadedIndex, claim: *NameClaim, name: []const u8, nearby: []const u8, nearby_start: u64, failure: *diagnostics.Failure) diagnostics.Error!void {
        const zfi = self.zfi.?;
        var context = Diagnostics{ .failure = failure, .at = .{ .source = .zfi } };
        const header_offset = claim.headerOffset().?;
        const seen = header_offset >= nearby_start and header_offset - nearby_start < nearby.len and
            headerNames(nearby[@intCast(header_offset - nearby_start)..], name);
        if (seen or zfi.headers.names(header_offset, name) or try zfi.isNamed(claim.ordinal, claim.record.?.decode().?, name, &context)) {
            claim.state = .proven;
        } else if (try zfi.find(name, &context)) |ordinal| {
            claim.* = .{ .state = .proven, .ordinal = @intCast(ordinal) };
        } else {
            claim.* = .{ .state = .missing };
        }
    }

    pub fn readLetters(self: *const LoadedIndex, letters: *fasta.Letters, failure: *diagnostics.Failure) diagnostics.Error!bool {
        const zfi = self.zfi orelse return false;
        var context = Diagnostics{ .failure = failure, .at = .{ .source = .zfi } };
        try zfi.readLetters(letters, &context);
        return true;
    }

    pub fn nRuns(self: *const LoadedIndex, failure: *diagnostics.Failure) diagnostics.Error!?NRunStream {
        const zfi = self.zfi orelse return null;
        const section = zfi.layout.sections.get(.n_runs);
        if (section.len == 0) return null;
        var context = Diagnostics{ .failure = failure, .at = .{ .source = .zfi, .location = .{ .offset = section.start } } };
        if (section.len % @sizeOf(fasta.NRun) != CHECK_BYTES) return context.damaged(.n_runs);
        var check: [CHECK_BYTES]u8 = undefined;
        return .{ .zfi = zfi, .check = std.mem.readInt(u64, (try zfi.read(section.start, &check, &context))[0..CHECK_BYTES], .little), .read = CHECK_BYTES };
    }

    pub fn fastaBytesAt(self: *const LoadedIndex, start: u64) ?[]const u8 {
        const zfi = self.zfi orelse return null;
        return zfi.headers.from(start);
    }

    pub fn lookupName(self: *const LoadedIndex, name: []const u8) ?usize {
        const names = self.requested orelse return self.fai_names.find(name);
        const ordinal = names.find(name) orelse return null;
        return if (self.records.owned[ordinal].seq_len == 0) null else ordinal;
    }

    fn checkedFaiRecord(self: *const LoadedIndex, rec_idx: usize, context: *Diagnostics) diagnostics.Error!IndexRecord {
        const line = self.fai_names.lines[rec_idx];
        const rest = self.fai_names.data[line.offset..];
        context.at = .{ .source = .fai, .record = rec_idx + 1, .location = .{ .offset = line.offset, .line = line.row(rec_idx), .column = 1 } };
        const fields = try parseFaiIndexLine(rest[0 .. std.mem.findScalar(u8, rest, '\n') orelse rest.len], self.fai_names.nameAt(rec_idx).len, context);
        const rec = IndexRecord{ .name_offset = line.offset, .name_len = fields.name_len, .seq_offset = fields.seq_offset, .seq_len = fields.seq_len, .line_bases = fields.line_bases, .line_bytes = fields.line_bytes };
        const word = &self.checked_records[rec_idx / @bitSizeOf(usize)];
        const bit = @as(usize, 1) << @intCast(rec_idx % @bitSizeOf(usize));
        if (word.* & bit == 0) {
            try checkUniformGeometry(rec, self.fasta_size, context);
            word.* |= bit;
        }
        return rec;
    }
};

const HeaderLines = struct {
    io: std.Io,
    file: std.Io.File,
    size: u64,
    allocator: std.mem.Allocator,
    window: []const u8 = &.{},
    window_start: u64 = 0,
    long: []u8 = &.{},
    short: [4096]u8 = undefined,
    kept: [KEPT_NAMES]KeptName = undefined,
    is_kept: std.StaticBitSet(KEPT_NAMES) = .initEmpty(),

    const KEPT_NAMES = 256;
    const KeptName = struct { header_offset: u64, len: u8, bytes: [55]u8 };
    const LONGEST_HEADER_START = fasta.MAX_NAME_BYTES + 2;

    fn from(self: *const HeaderLines, start: u64) ?[]const u8 {
        if (start < self.window_start or start - self.window_start >= self.window.len) return null;
        return self.window[@intCast(start - self.window_start)..];
    }

    fn name(self: *HeaderLines, record: ZfiRecord.Facts, ordinal: usize, context: *Diagnostics) diagnostics.Error![]const u8 {
        const start = record.header_offset;
        if (self.nameWithin(start)) |found| return found;
        const slot = ordinal % KEPT_NAMES;
        const kept = &self.kept[slot];
        if (self.is_kept.isSet(slot) and kept.header_offset == start) return kept.bytes[0..kept.len];
        if (start >= self.size) return self.mismatch(start, ordinal, context);

        const found = try self.readName(start, self.windowFor(record), context) orelse
            try self.readName(start, LONGEST_HEADER_START, context) orelse
            return self.mismatch(start, ordinal, context);
        if (found.len <= kept.bytes.len) {
            kept.header_offset = start;
            kept.len = @intCast(found.len);
            @memcpy(kept.bytes[0..found.len], found);
            self.is_kept.set(slot);
        }
        return found;
    }

    fn windowFor(self: *const HeaderLines, record: ZfiRecord.Facts) u64 {
        const goes_forward = self.window.len != 0 and record.header_offset >= self.window_start and
            record.header_offset - self.window_start <= self.window.len + self.short.len;
        return if (goes_forward) @max(self.short.len, 4 * self.window.len) else @min(self.short.len, record.bytesOnDisk());
    }

    fn readName(self: *HeaderLines, start: u64, wanted: u64, context: *Diagnostics) diagnostics.Error!?[]const u8 {
        if (wanted > self.short.len and self.long.len == 0) self.long = self.allocator.alloc(u8, LONGEST_HEADER_START) catch return context.allocation(.names, LONGEST_HEADER_START);
        const buffer = if (wanted > self.short.len) self.long else &self.short;
        const bytes = buffer[0..@intCast(@min(buffer.len, wanted, self.size - start))];
        self.window = &.{};
        const got = std.Io.File.readPositionalAll(self.file, self.io, bytes, start) catch |err| return context.fastaRead(start, bytes.len, null, err);
        if (got != bytes.len) return context.fastaRead(start, bytes.len, got, null);
        self.window = bytes;
        self.window_start = start;
        return self.nameWithin(start);
    }

    fn names(self: *const HeaderLines, header_offset: u64, expected: []const u8) bool {
        if (self.from(header_offset)) |bytes| return headerNames(bytes, expected);
        var buffer: [256]u8 = undefined;
        if (expected.len + 2 > buffer.len) return false;
        const got = std.Io.File.readPositionalAll(self.file, self.io, buffer[0 .. expected.len + 2], header_offset) catch return false;
        return headerNames(buffer[0..got], expected);
    }

    fn mismatch(_: *const HeaderLines, header_offset: u64, ordinal: usize, context: *Diagnostics) diagnostics.Error {
        @branchHint(.cold);
        context.at = .{ .source = .fasta, .location = .{ .offset = header_offset }, .record = ordinal + 1 };
        return context.fail(.{ .@"pair.header_mismatch" = {} });
    }

    fn nameWithin(self: *const HeaderLines, header_offset: u64) ?[]const u8 {
        const bytes = self.from(header_offset) orelse return null;
        if (bytes[0] != '>') return null;
        const end = fasta.findNameDelimiter(bytes, 1);
        return if (end == bytes.len) null else bytes[1..end];
    }
};

fn headerNames(header: []const u8, name: []const u8) bool {
    return header.len >= name.len + 2 and header[0] == '>' and std.mem.eql(u8, header[1..][0..name.len], name) and fasta.isNameDelimiter(header[name.len + 1]);
}

const Extent = struct { start: u64 = 0, len: u64 = 0 };

const ZfiLayout = struct {
    record_count: u32,
    sections: std.EnumArray(Section, Extent) = .initFill(.{}),

    const MAX_SECTIONS = 64;

    fn read(front: []const u8, zfi_size: u64, fasta_stat: std.Io.File.Stat, context: *Diagnostics) diagnostics.Error!ZfiLayout {
        if (front.len >= ZFI_MAGIC.len) try checkZfiMagic(front[0..ZFI_MAGIC.len].*, context);
        context.at.location.offset = 0;
        if (front.len < @sizeOf(ZfiHeader)) return context.truncated(.header, @sizeOf(ZfiHeader), zfi_size);
        const header = std.mem.bytesToValue(ZfiHeader, front[0..@sizeOf(ZfiHeader)]);
        if (header.section_count > MAX_SECTIONS) return context.damaged(.header);
        const check_start = @sizeOf(ZfiHeader) + @as(usize, header.section_count) * @sizeOf(ZfiSection);
        const front_end = check_start + CHECK_BYTES;
        if (front.len < front_end) return context.truncated(.header, front_end, zfi_size);
        if (checksum(0, front[0..check_start]) != std.mem.readInt(u64, front[check_start..][0..8], .little)) return context.damaged(.header);

        context.at.location.offset = @offsetOf(ZfiHeader, "source_size");
        if (header.source_size != fasta_stat.size) return context.fail(.{ .@"index.source_size_mismatch" = .{ .stored_bytes = header.source_size, .actual_bytes = fasta_stat.size } });
        context.at.location.offset = @offsetOf(ZfiHeader, "source_mtime_ns");
        const mtime_ns = fasta_stat.mtime.nanoseconds;
        if (mtime_ns != header.source_mtime_ns) return context.fail(.{ .@"index.source_mtime_mismatch" = .{ .stored_mtime_ns = header.source_mtime_ns, .actual_mtime_ns = mtime_ns } });
        context.at.location.offset = @offsetOf(ZfiHeader, "record_count");
        if (header.record_count == 0) return context.fail(.{ .@"index.no_records" = .{ .format = .zfi } });

        var layout = ZfiLayout{ .record_count = header.record_count };
        var start: u64 = front_end;
        for (0..header.section_count) |i| {
            const entry = std.mem.bytesToValue(ZfiSection, front[@sizeOf(ZfiHeader) + i * @sizeOf(ZfiSection) ..][0..@sizeOf(ZfiSection)]);
            const id = sectionOf(entry.tag);
            context.at.location.offset = start;
            const end = std.math.add(u64, start, entry.length) catch std.math.maxInt(u64);
            if (end > zfi_size) return context.truncated(id orelse .unknown, end, zfi_size);
            if (id) |known| layout.sections.set(known, .{ .start = start, .len = entry.length });
            start = end + sectionPadding(end);
        }
        try layout.require(.records, @as(u64, header.record_count) * @sizeOf(ZfiRecord), context);
        try layout.require(.name_table, NameTable.storedBytes(header.record_count), context);
        try layout.require(.letters, EncodedLetters.MIN_BYTES, context);
        return layout;
    }

    fn require(self: *const ZfiLayout, id: Section, bytes: u64, context: *Diagnostics) diagnostics.Error!void {
        const section = self.sections.get(id);
        if (section.len >= bytes) return;
        context.at.location.offset = section.start;
        return context.truncated(id, @as(u128, section.start) + bytes, section.start + section.len);
    }

    fn sectionOf(tag: [4]u8) ?Section {
        for (SECTIONS) |section| if (std.mem.eql(u8, &section.tag, &tag)) return section.id;
        return null;
    }
};

const Zfi = struct {
    io: std.Io,
    file: std.Io.File,
    map: ?std.Io.File.MemoryMap = null,
    allocator: std.mem.Allocator,
    arena: std.heap.ArenaAllocator,
    fasta_size: u64,
    layout: ZfiLayout = undefined,
    headers: HeaderLines,
    side_tables: std.AutoHashMapUnmanaged(u64, CheckedTable) = .empty,
    last_ordinal: ?usize = null,
    last: ZfiRecord = undefined,
    window: []const u8 = &.{},
    window_start: u64 = 0,
    first_window: [8192]u8 = undefined,
    side_table_window: ?[]u8 = null,

    const CheckedTable = struct { seq_len: u64, runs: []const LineRun };
    const READ_GAP_BYTES = 4096;

    fn open(allocator: std.mem.Allocator, io: std.Io, file: std.Io.File, zfi_size: u64, fasta_file: std.Io.File, fasta_stat: std.Io.File.Stat, access: enum { read, mapped }, context: *Diagnostics) diagnostics.Error!*Zfi {
        const self = allocator.create(Zfi) catch return context.allocation(.records, @sizeOf(Zfi));
        errdefer allocator.destroy(self);
        self.* = .{
            .io = io,
            .file = file,
            .allocator = allocator,
            .arena = .init(allocator),
            .fasta_size = fasta_stat.size,
            .headers = .{ .io = io, .file = fasta_file, .size = fasta_stat.size, .allocator = allocator },
        };
        const wanted = self.first_window[0..@intCast(@min(self.first_window.len, zfi_size))];
        const got = std.Io.File.readPositionalAll(file, io, wanted, 0) catch |err| return context.read(0, wanted.len, null, err);
        if (got != wanted.len) return context.read(0, wanted.len, got, null);
        self.window = wanted;
        self.layout = try .read(wanted, zfi_size, fasta_stat, context);
        if (access == .mapped) {
            const size = std.math.cast(usize, zfi_size) orelse return context.capacity(.map_bytes, std.math.maxInt(usize), zfi_size);
            self.map = platform.mapFileReadOnly(io, file, size) catch |err| return context.mapping(zfi_size, err);
        }
        return self;
    }

    fn destroy(self: *Zfi) void {
        if (self.map) |*map| map.destroy(self.io);
        self.file.close(self.io);
        self.arena.deinit();
        self.allocator.free(self.headers.long);
        self.allocator.destroy(self);
    }

    fn read(self: *Zfi, offset: u64, buffer: []u8, context: *Diagnostics) diagnostics.Error![]const u8 {
        if (self.map) |map| return map.memory[@intCast(offset)..][0..buffer.len];
        if (offset >= self.window_start and offset + buffer.len <= self.window_start + self.window.len) return self.window[@intCast(offset - self.window_start)..][0..buffer.len];
        const got = std.Io.File.readPositionalAll(self.file, self.io, buffer, offset) catch |err| return context.read(offset, buffer.len, null, err);
        if (got != buffer.len) return context.read(offset, buffer.len, got, null);
        return buffer;
    }

    fn moveWindow(self: *Zfi, buffer: []u8, offset: u64, end: u64, context: *Diagnostics) diagnostics.Error!void {
        if (offset >= self.window_start and offset + @sizeOf(SideTableHead) <= self.window_start + self.window.len) return;
        self.window = &.{};
        self.window = try self.read(offset, buffer[0..@intCast(@min(buffer.len, end - offset))], context);
        self.window_start = offset;
    }

    fn reference(self: *const Zfi, ordinal: usize) diagnostics.Reference {
        return .{ .source = .zfi, .record = ordinal + 1, .location = .{ .offset = self.layout.sections.get(.records).start + ordinal * @sizeOf(ZfiRecord) } };
    }

    inline fn facts(self: *Zfi, ordinal: usize, context: *Diagnostics) diagnostics.Error!ZfiRecord.Facts {
        context.at.source = .zfi;
        context.at.record = ordinal + 1;
        context.at.location.offset = self.layout.sections.get(.records).start + ordinal * @sizeOf(ZfiRecord);
        if (self.last_ordinal != ordinal) {
            var buffer: [@sizeOf(ZfiRecord)]u8 = undefined;
            self.last = std.mem.bytesToValue(ZfiRecord, try self.read(context.at.location.offset.?, &buffer, context));
            self.last_ordinal = ordinal;
        }
        return self.last.decode() orelse context.damaged(.records);
    }

    fn locate(self: *Zfi, ordinal: usize, found: ZfiRecord.Facts, context: *Diagnostics) diagnostics.Error!IndexRecord {
        var record = IndexRecord{ .name_offset = found.header_offset + 1, .seq_offset = found.header_offset, .seq_len = found.seq_len, .line_bases = 0, .line_bytes = 0 };
        switch (found.shape) {
            .lines => |lines| {
                record.seq_offset += lines.gap;
                record.line_bases = std.math.cast(u32, lines.line_bases) orelse std.math.maxInt(u32);
                record.line_bytes = record.line_bases +| 1 +| @intFromBool(lines.crlf);
                if (record.line_bases != lines.line_bases or uniformGeometryDefect(record, self.fasta_size) != null) {
                    context.at = self.reference(ordinal);
                    return context.fail(uniformGeometryDefect(record, self.fasta_size) orelse .{ .@"index.checksum_mismatch" = .{ .section = .records } });
                }
            },
            .side_table => |offset| {
                context.at = self.reference(ordinal);
                record.side_table = try self.sideTable(offset, found.seq_len, context);
                record.seq_offset = record.side_table[0].byte_offset;
            },
        }
        return record;
    }

    fn readLetters(self: *Zfi, letters: *fasta.Letters, context: *Diagnostics) diagnostics.Error!void {
        const section = self.layout.sections.get(.letters);
        context.at = .{ .source = .zfi, .location = .{ .offset = section.start } };
        var encoded = EncodedLetters{ .len = @intCast(section.len / @sizeOf(u64)) };
        if (section.len % @sizeOf(u64) != 0 or encoded.len > encoded.words.len) return context.damaged(.letters);
        const wanted = std.mem.sliceAsBytes(encoded.words[0..encoded.len]);
        const got = try self.read(section.start, wanted, context);
        if (got.ptr != wanted.ptr) @memcpy(wanted, got);
        if (!encoded.decode(letters)) return context.damaged(.letters);
    }

    fn sideTable(self: *Zfi, offset: u64, seq_len: u64, context: *Diagnostics) diagnostics.Error![]const LineRun {
        if (self.side_tables.get(offset)) |table| if (table.seq_len == seq_len) return table.runs;
        const section = self.layout.sections.get(.side_tables);
        const start = section.start + offset;
        const section_end = section.start + section.len;
        const runs_start = start + @sizeOf(SideTableHead);
        context.at.location.offset = start;
        if (runs_start > section_end) return context.truncated(.side_tables, runs_start, section_end);
        if (self.side_table_window) |window| try self.moveWindow(window, start, section_end, context);
        var buffer: [@sizeOf(SideTableHead)]u8 = undefined;
        const head = std.mem.bytesToValue(SideTableHead, try self.read(start, &buffer, context));
        const runs_bytes = @as(u128, head.run_count) * @sizeOf(LineRun);
        if (runs_start + runs_bytes > section_end) return context.truncated(.side_tables, runs_start + runs_bytes, section_end);
        const runs: []const LineRun = if (self.map) |map|
            @alignCast(std.mem.bytesAsSlice(LineRun, map.memory[@intCast(runs_start)..][0..@intCast(runs_bytes)]))
        else owned: {
            const owned = self.arena.allocator().alloc(LineRun, @intCast(head.run_count)) catch return context.allocation(.side_tables, @intCast(runs_bytes));
            const bytes = std.mem.sliceAsBytes(owned);
            const got = try self.read(runs_start, bytes, context);
            if (got.ptr != bytes.ptr) @memcpy(bytes, got);
            break :owned owned;
        };
        return self.keepSideTable(offset, seq_len, head, runs, context);
    }

    fn keepSideTable(self: *Zfi, offset: u64, seq_len: u64, head: SideTableHead, runs: []const LineRun, context: *Diagnostics) diagnostics.Error![]const LineRun {
        if (SideTableHead.of(runs).check != head.check) return context.damaged(.side_tables);
        if (sideTableDefect(runs, seq_len, self.fasta_size)) |entry| return context.fail(.{ .@"index.side_table_invalid" = .{ .entry = entry } });
        self.side_tables.put(self.arena.allocator(), offset, .{ .seq_len = seq_len, .runs = runs }) catch return context.allocation(.side_tables, null);
        return runs;
    }

    fn forgetSideTables(self: *Zfi) void {
        if (self.side_tables.count() == 0) return;
        self.side_tables = .empty;
        _ = self.arena.reset(.retain_capacity);
    }

    fn find(self: *Zfi, name: []const u8, context: *Diagnostics) diagnostics.Error!?usize {
        const count: u64 = self.layout.record_count;
        const slot_count = NameTable.slotCount(count);
        const name_hash = NameTable.hash(name);
        const wanted = NameTable.fingerprint(name_hash, NameTable.ordinalBits(count));
        var slot = NameTable.home(name_hash, slot_count);
        var buffer: [NameTable.BLOCK_BYTES]u8 = undefined;
        var slots: []const u8 = &.{};
        var block: ?u64 = null;
        for (0..slot_count) |_| {
            if (block != slot / NameTable.BLOCK_SLOTS) {
                block = slot / NameTable.BLOCK_SLOTS;
                slots = try self.nameSlots(block.?, &buffer, context);
            }
            const value = std.mem.readInt(u32, slots[@intCast(slot % NameTable.BLOCK_SLOTS * @sizeOf(u32))..][0..4], .little);
            const entry = (NameTable.entryOf(value, count) catch return self.damagedNames(block.?, context)) orelse return null;
            if (entry.fingerprint == wanted) {
                const found = try self.facts(entry.ordinal, context);
                if (try self.isNamed(entry.ordinal, found, name, context)) return entry.ordinal;
            }
            slot = if (slot + 1 == slot_count) 0 else slot + 1;
        }
        return null;
    }

    fn nameBlocks(self: *const Zfi, first: u64, count: u64) Extent {
        const table = self.layout.sections.get(.name_table);
        const end = @min((first + count) * NameTable.BLOCK_BYTES, NameTable.storedBytes(self.layout.record_count));
        return .{ .start = table.start + first * NameTable.BLOCK_BYTES, .len = end - first * NameTable.BLOCK_BYTES };
    }

    fn nameSlots(self: *Zfi, block: u64, buffer: *[NameTable.BLOCK_BYTES]u8, context: *Diagnostics) diagnostics.Error![]const u8 {
        const extent = self.nameBlocks(block, 1);
        context.at = .{ .source = .zfi, .location = .{ .offset = extent.start } };
        return NameTable.checkedSlots(try self.read(extent.start, buffer[0..@intCast(extent.len)], context), block) orelse self.damagedNames(block, context);
    }

    fn damagedNames(self: *const Zfi, block: u64, context: *Diagnostics) diagnostics.Error {
        @branchHint(.cold);
        context.at = .{ .source = .zfi, .location = .{ .offset = self.nameBlocks(block, 1).start } };
        return context.damaged(.name_table);
    }

    fn isNamed(self: *Zfi, ordinal: usize, record: ZfiRecord.Facts, name: []const u8, context: *Diagnostics) diagnostics.Error!bool {
        const found = try self.headers.name(record, ordinal, context);
        if (std.mem.eql(u8, found, name)) return true;
        const bits = NameTable.ordinalBits(self.layout.record_count);
        if (NameTable.fingerprint(NameTable.hash(found), bits) == NameTable.fingerprint(NameTable.hash(name), bits)) return false;
        return self.headers.mismatch(record.header_offset, ordinal, context);
    }

    const REQUEST_BITS = 30;
    const REQUEST_MASK = (1 << REQUEST_BITS) - 1;

    fn claimNames(self: *Zfi, allocator: std.mem.Allocator, names: []const []const u8, owners: []u32, claims: []NameClaim, buffer: []u8) error{OutOfMemory}!void {
        if (names.len > REQUEST_MASK) return;
        const count: u64 = self.layout.record_count;
        const bits = NameTable.ordinalBits(count);
        const slots = NameTable.slotCount(count);
        const wanted = try allocator.alloc(u32, names.len);
        const keys = try allocator.alloc(u64, names.len);
        const scratch = try allocator.alloc(u64, names.len);
        for (names, wanted, keys, 0..) |name, *fingerprint, *key, i| {
            const name_hash = NameTable.hash(name);
            fingerprint.* = @intCast(NameTable.fingerprint(name_hash, bits));
            key.* = NameTable.home(name_hash, slots) << REQUEST_BITS | i;
        }
        radixSort(keys, scratch, REQUEST_BITS);

        var window = SlotWindow{ .zfi = self, .buffer = buffer, .slot_count = slots };
        var claimed: usize = 0;
        var previous: ?u64 = null;
        for (0..keys.len) |k| {
            const key = keys[k];
            const request: u32 = @intCast(key & REQUEST_MASK);
            if (previous) |earlier| {
                const same: u32 = @intCast(earlier & REQUEST_MASK);
                if (earlier >> REQUEST_BITS == key >> REQUEST_BITS and std.mem.eql(u8, names[same], names[request])) {
                    owners[request] = same;
                    continue;
                }
            }
            previous = key;
            claims[request] = window.claim(key >> REQUEST_BITS, wanted[request], keys[k + 1 ..]);
            if (claims[request].state != .by_hash) continue;
            keys[claimed] = @as(u64, claims[request].ordinal) << REQUEST_BITS | request;
            claimed += 1;
        }
        self.readClaimedRecords(keys[0..claimed], scratch[0..claimed], claims, buffer);
        try self.readClaimedSideTables(keys[0..claimed], scratch[0..claimed], claims, buffer);
    }

    const SlotWindow = struct {
        zfi: *Zfi,
        buffer: []u8,
        slot_count: u64,
        first: u64 = 0,
        blocks: u64 = 0,

        const PROBE_SLOTS = 16;

        fn claim(self: *SlotWindow, home: u64, wanted: u32, following: []const u64) NameClaim {
            var slot = home;
            for (0..self.slot_count) |_| {
                const value = self.at(slot, following) orelse return .{};
                const entry = (NameTable.entryOf(value, self.zfi.layout.record_count) catch return .{}) orelse return .{ .state = .missing };
                if (entry.fingerprint == wanted) return .{ .state = .by_hash, .ordinal = @intCast(entry.ordinal) };
                slot = if (slot + 1 == self.slot_count) 0 else slot + 1;
            }
            return .{};
        }

        fn at(self: *SlotWindow, slot: u64, following: []const u64) ?u32 {
            const block = slot / NameTable.BLOCK_SLOTS;
            if (block < self.first or block >= self.first + self.blocks) {
                if (!self.load(slot, following)) return null;
            }
            const start = (block - self.first) * NameTable.BLOCK_BYTES + CHECK_BYTES + slot % NameTable.BLOCK_SLOTS * @sizeOf(u32);
            return std.mem.readInt(u32, self.buffer[@intCast(start)..][0..4], .little);
        }

        fn load(self: *SlotWindow, slot: u64, following: []const u64) bool {
            const first = slot / NameTable.BLOCK_SLOTS;
            const most = self.buffer.len / NameTable.BLOCK_BYTES;
            var last = @min(slot + PROBE_SLOTS, self.slot_count) - 1;
            for (following) |key| {
                const next = @min((key >> REQUEST_BITS) + PROBE_SLOTS, self.slot_count) - 1;
                if (next <= last) continue;
                if (next > last + READ_GAP_BYTES / @sizeOf(u32) or next / NameTable.BLOCK_SLOTS - first >= most) break;
                last = next;
            }
            self.blocks = 0;
            const count = last / NameTable.BLOCK_SLOTS - first + 1;
            const extent = self.zfi.nameBlocks(first, count);
            const bytes = self.buffer[0..@intCast(extent.len)];
            const got = std.Io.File.readPositionalAll(self.zfi.file, self.zfi.io, bytes, extent.start) catch 0;
            if (got != bytes.len) return false;
            var blocks = std.mem.window(u8, bytes, NameTable.BLOCK_BYTES, NameTable.BLOCK_BYTES);
            var index = first;
            while (blocks.next()) |block| : (index += 1) if (NameTable.checkedSlots(block, index) == null) return false;
            self.first = first;
            self.blocks = count;
            return true;
        }
    };

    fn readClaimedRecords(self: *Zfi, keys: []u64, scratch: []u64, claims: []NameClaim, buffer: []u8) void {
        radixSort(keys, scratch, REQUEST_BITS);
        const section = self.layout.sections.get(.records);
        var i: usize = 0;
        while (i < keys.len) {
            const first = keys[i] >> REQUEST_BITS;
            var end = i + 1;
            while (end < keys.len) : (end += 1) {
                const next = keys[end] >> REQUEST_BITS;
                if ((next - (keys[end - 1] >> REQUEST_BITS)) * @sizeOf(ZfiRecord) > READ_GAP_BYTES or (next - first + 1) * @sizeOf(ZfiRecord) > buffer.len) break;
            }
            const bytes = buffer[0..@intCast(((keys[end - 1] >> REQUEST_BITS) - first + 1) * @sizeOf(ZfiRecord))];
            const got = std.Io.File.readPositionalAll(self.file, self.io, bytes, section.start + first * @sizeOf(ZfiRecord)) catch 0;
            for (keys[i..end]) |key| {
                const claim = &claims[@intCast(key & REQUEST_MASK)];
                const record = std.mem.bytesToValue(ZfiRecord, bytes[@intCast(((key >> REQUEST_BITS) - first) * @sizeOf(ZfiRecord))..][0..@sizeOf(ZfiRecord)]);
                if (got == bytes.len and record.decode() != null) claim.record = record else claim.* = .{};
            }
            i = end;
        }
    }

    fn readClaimedSideTables(self: *Zfi, keys: []u64, scratch: []u64, claims: []const NameClaim, buffer: []u8) error{OutOfMemory}!void {
        var wanted: usize = 0;
        for (0..keys.len) |k| {
            const request = keys[k] & REQUEST_MASK;
            const facts_ = (claims[@intCast(request)].record orelse continue).decode() orelse continue;
            if (facts_.shape != .side_table or self.side_tables.contains(facts_.shape.side_table)) continue;
            keys[wanted] = facts_.shape.side_table / SECTION_ALIGNMENT << REQUEST_BITS | request;
            wanted += 1;
        }
        if (wanted == 0) return;
        const tables = keys[0..wanted];
        radixSort(tables, scratch[0..wanted], REQUEST_BITS);
        const section = self.layout.sections.get(.side_tables);
        const offsetOf = struct {
            fn get(key: u64) u64 {
                return (key >> REQUEST_BITS) * SECTION_ALIGNMENT;
            }
        }.get;
        var ignored: diagnostics.Failure = undefined;
        ignored.reset(.get);
        var context = Diagnostics{ .failure = &ignored, .at = .{ .source = .zfi } };
        var i: usize = 0;
        while (i < tables.len) {
            const first = offsetOf(tables[i]);
            if (first >= section.len) return;
            var end = i + 1;
            while (end < tables.len and offsetOf(tables[end]) - offsetOf(tables[end - 1]) <= 4 * READ_GAP_BYTES and offsetOf(tables[end]) - first < buffer.len) end += 1;
            const bytes = buffer[0..@intCast(@min(buffer.len, section.len - first, offsetOf(tables[end - 1]) - first + 4 * READ_GAP_BYTES))];
            const got = std.Io.File.readPositionalAll(self.file, self.io, bytes, section.start + first) catch 0;
            if (got != bytes.len) return;
            for (tables[i..end]) |key| {
                const table = bytes[@intCast(@min(bytes.len, offsetOf(key) - first))..];
                if (table.len < @sizeOf(SideTableHead)) break;
                const head = std.mem.bytesToValue(SideTableHead, table[0..@sizeOf(SideTableHead)]);
                if (head.run_count > (table.len - @sizeOf(SideTableHead)) / @sizeOf(LineRun)) continue;
                const runs = try self.arena.allocator().alloc(LineRun, @intCast(head.run_count));
                @memcpy(std.mem.sliceAsBytes(runs), table[@sizeOf(SideTableHead)..][0 .. runs.len * @sizeOf(LineRun)]);
                const seq_len = claims[@intCast(key & REQUEST_MASK)].record.?.decode().?.seq_len;
                _ = self.keepSideTable(offsetOf(key), seq_len, head, runs, &context) catch |err| if (err == error.OutOfMemory) return error.OutOfMemory;
            }
            i = end;
        }
    }
};

fn radixSort(keys: []u64, scratch: []u64, low_bit: u7) void {
    std.debug.assert(scratch.len == keys.len);
    var used: u64 = 0;
    for (keys) |key| used |= key;
    const digit_bits: u7 = if (keys.len < 4096) 8 else 11;
    const digits: usize = @as(usize, 1) << @intCast(digit_bits);
    var source = keys;
    var target = scratch;
    var shift: u7 = low_bit;
    while (shift < 64 - @clz(used)) : (shift += digit_bits) {
        var starts: [2048]u32 = undefined;
        @memset(starts[0..digits], 0);
        for (source) |key| starts[@intCast(key >> @intCast(shift) & (digits - 1))] += 1;
        var total: u32 = 0;
        for (starts[0..digits]) |*start| {
            const n = start.*;
            start.* = total;
            total += n;
        }
        for (source) |key| {
            const digit: usize = @intCast(key >> @intCast(shift) & (digits - 1));
            target[starts[digit]] = key;
            starts[digit] += 1;
        }
        std.mem.swap([]u64, &source, &target);
    }
    if (source.ptr != keys.ptr) @memcpy(keys, source);
}

pub const NRunStream = struct {
    zfi: *Zfi,
    check: u64,
    read: u64,
    hasher: std.hash.XxHash3 = .init(0),
    is_checked: bool = false,

    pub fn next(self: *NRunStream, buffer: []u8, failure: *diagnostics.Failure) diagnostics.Error![]align(1) const fasta.NRun {
        if (self.is_checked) return &.{};
        const section = self.zfi.layout.sections.get(.n_runs);
        var context = Diagnostics{ .failure = failure, .at = .{ .source = .zfi, .location = .{ .offset = section.start } } };
        const wanted = buffer[0..@intCast(@min(buffer.len / @sizeOf(fasta.NRun) * @sizeOf(fasta.NRun), section.len - self.read))];
        if (wanted.len == 0) {
            if (self.hasher.final() != self.check) return context.damaged(.n_runs);
            self.is_checked = true;
            return &.{};
        }
        const bytes = try self.zfi.read(section.start + self.read, wanted, &context);
        self.hasher.update(bytes);
        self.read += bytes.len;
        return std.mem.bytesAsSlice(fasta.NRun, bytes);
    }
};

pub const EntryStream = struct {
    index: LoadedIndex,
    context: Diagnostics,
    reader: std.Io.File.Reader,
    buffers: [2][FAI_READER_BUFFER_BYTES]u8 align(@alignOf(ZfiRecord)) = undefined,
    ordinal: u64 = 0,
    row: u64 = 0,
    entry: Entry = undefined,

    pub const Entry = struct { record: IndexRecord, name: []const u8 = "", offset: u64, ordinal: u64 };

    const RECORDS_PER_READ = FAI_READER_BUFFER_BYTES / @sizeOf(ZfiRecord);

    pub fn open(self: *EntryStream, allocator: std.mem.Allocator, io: std.Io, fasta_path: []const u8, selection: IndexSelection, failure: *diagnostics.Failure) diagnostics.Error!void {
        const index = try loadIndex(allocator, io, fasta_path, selection, .stream, failure);
        self.* = .{ .index = index, .context = .{ .failure = failure, .at = .{ .source = if (index.source == .zfi) .zfi else .fai } }, .reader = undefined };
        if (index.zfi) |zfi| zfi.side_table_window = &self.buffers[1];
        if (index.fai_file) |file| self.reader = file.reader(io, &self.buffers[0]);
    }

    pub fn close(self: *EntryStream) void {
        self.index.deinit();
        self.* = undefined;
    }

    pub fn next(self: *EntryStream) diagnostics.Error!?*const Entry {
        if (self.index.zfi) |zfi| return self.nextZfi(zfi);
        return self.nextFai();
    }

    pub fn recordCount(self: *const EntryStream) ?u32 {
        return if (self.index.zfi) |zfi| zfi.layout.record_count else null;
    }

    pub fn nameTableDifference(self: *EntryStream, expected: *NameTable.Digest) diagnostics.Error!?diagnostics.Reference {
        const zfi = self.index.zfi.?;
        const buffer = &self.buffers[0];
        const blocks = expected.finish();
        var index: usize = 0;
        while (index < blocks.len) {
            const extent = zfi.nameBlocks(index, buffer.len / NameTable.BLOCK_BYTES);
            self.context.at = .{ .source = .zfi, .location = .{ .offset = extent.start } };
            var stored = std.mem.window(u8, try zfi.read(extent.start, buffer[0..@intCast(extent.len)], &self.context), NameTable.BLOCK_BYTES, NameTable.BLOCK_BYTES);
            while (stored.next()) |block| : (index += 1) {
                const slots = NameTable.checkedSlots(block, index) orelse return zfi.damagedNames(index, &self.context);
                if (NameTable.Digest.sum(slots) != blocks[index].sum) return .{ .source = .zfi, .location = .{ .offset = zfi.nameBlocks(index, 1).start } };
            }
        }
        return null;
    }

    pub fn sectionDifference(self: *EntryStream, id: Section, expected: ?[]const u8) diagnostics.Error!?diagnostics.Reference {
        const zfi = self.index.zfi.?;
        const section = zfi.layout.sections.get(id);
        self.context.at = .{ .source = .zfi, .location = .{ .offset = section.start } };
        const at = self.context.at;
        if (section.len == 0) return if (expected == null) null else at;
        if (section.len < CHECK_BYTES) return self.context.damaged(id);
        const buffer = &self.buffers[0];
        const check = std.mem.readInt(u64, (try zfi.read(section.start, buffer[0..CHECK_BYTES], &self.context))[0..CHECK_BYTES], .little);
        var same = if (expected) |bytes| bytes.len == section.len - CHECK_BYTES else false;
        var hasher = std.hash.XxHash3.init(0);
        var offset: u64 = CHECK_BYTES;
        while (offset < section.len) {
            const bytes = try zfi.read(section.start + offset, buffer[0..@intCast(@min(buffer.len, section.len - offset))], &self.context);
            hasher.update(bytes);
            same = same and std.mem.eql(u8, bytes, expected.?[@intCast(offset - CHECK_BYTES)..][0..bytes.len]);
            offset += bytes.len;
        }
        if (hasher.final() != check) return self.context.damaged(id);
        return if (same) null else at;
    }

    pub fn nextLengths(self: *EntryStream) diagnostics.Error![]const u64 {
        const zfi = self.index.zfi.?;
        const records = try self.readRecords(zfi);
        std.debug.assert(zfi.window.ptr != &self.buffers[1]);
        const lengths = std.mem.bytesAsSlice(u64, &self.buffers[1])[0..records.len];
        var odd: u8 = 0;
        for (records, lengths) |record, *length| {
            length.* = record.sequenceLength();
            odd |= (ZfiRecord.parity(record.words) ^ ZfiRecord.CHECK) | @intFromBool(length.* == 0);
        }
        if (odd != 0) for (records, lengths, @as(usize, @intCast(self.ordinal))..) |record, length, ordinal| {
            self.context.at = zfi.reference(ordinal);
            if (record.decode() == null) return self.context.damaged(.records);
            if (length == 0) return self.context.fail(.{ .@"index.zero_sequence_length" = .{} });
        };
        self.ordinal += records.len;
        return lengths;
    }

    fn readRecords(self: *EntryStream, zfi: *Zfi) diagnostics.Error![]const ZfiRecord {
        const remaining = zfi.layout.record_count - self.ordinal;
        const records = std.mem.bytesAsSlice(ZfiRecord, &self.buffers[0])[0..@intCast(@min(RECORDS_PER_READ, remaining))];
        if (records.len == 0) return records;
        self.context.at = zfi.reference(@intCast(self.ordinal));
        const bytes = std.mem.sliceAsBytes(records);
        const got = try zfi.read(self.context.at.location.offset.?, bytes, &self.context);
        if (got.ptr != bytes.ptr) @memcpy(bytes, got);
        return records;
    }

    fn nextZfi(self: *EntryStream, zfi: *Zfi) diagnostics.Error!?*const Entry {
        const ordinal: usize = @intCast(self.ordinal);
        if (ordinal == zfi.layout.record_count) return null;
        const place = ordinal % RECORDS_PER_READ;
        if (place == 0) _ = try self.readRecords(zfi);
        const facts = std.mem.bytesAsSlice(ZfiRecord, &self.buffers[0])[place].decode() orelse {
            self.context.at = zfi.reference(ordinal);
            return self.context.damaged(.records);
        };
        zfi.forgetSideTables();
        self.entry = .{ .record = try zfi.locate(ordinal, facts, &self.context), .offset = zfi.reference(ordinal).location.offset.?, .ordinal = self.ordinal + 1 };
        self.ordinal += 1;
        return &self.entry;
    }

    fn nextFai(self: *EntryStream) diagnostics.Error!?*const Entry {
        const context = &self.context;
        while (true) {
            const offset = self.reader.logicalPos();
            const available = self.reader.interface.buffered();
            var long: ?FaiLineFields = null;
            var name_end: ?usize = null;
            const maybe_line = if (@call(.always_inline, faiLineBreaks, .{available})) |breaks| buffered: {
                self.reader.interface.toss(breaks.end + 1);
                name_end = breaks.tab orelse breaks.end;
                break :buffered available[0..breaks.end];
            } else self.reader.interface.takeDelimiter('\n') catch |err| switch (err) {
                error.ReadFailed => return context.ioFailure(.read, self.reader.err orelse err),
                error.StreamTooLong => long_line: {
                    self.row = try context.nextOrdinal(self.row, .physical_lines);
                    context.at = .{ .source = .fai, .record = self.ordinal + 1, .location = .{ .offset = offset, .line = self.row, .column = 1 } };
                    const parsed = try takeLongFaiLine(&self.reader, &self.buffers[1], context);
                    long = parsed.fields;
                    break :long_line parsed.name;
                },
            };
            const line = maybe_line orelse {
                if (self.ordinal == 0) return context.fail(.{ .@"index.no_records" = .{ .format = .fai } });
                return null;
            };
            if (long == null) {
                self.row = try context.nextOrdinal(self.row, .physical_lines);
                context.at = .{ .source = .fai, .record = self.ordinal + 1, .location = .{ .offset = offset, .line = self.row, .column = 1 } };
                if (line.len == 0) continue;
            }
            const fields = long orelse try @call(.always_inline, parseFaiIndexLine, .{ line, name_end orelse faiLineName(line).len, context });
            self.ordinal += 1;
            self.entry = .{
                .record = .{ .name_offset = offset, .name_len = fields.name_len, .seq_offset = fields.seq_offset, .seq_len = fields.seq_len, .line_bases = fields.line_bases, .line_bytes = fields.line_bytes },
                .name = line[0..fields.name_end],
                .offset = offset,
                .ordinal = self.ordinal,
            };
            try checkUniformGeometry(self.entry.record, self.index.fasta_size, context);
            return &self.entry;
        }
    }
};

pub noinline fn sidecarBytes(io: std.Io, fasta_path: []const u8, suffix: []const u8) ?u64 {
    var buffer: [4096]u8 = undefined;
    const path = std.fmt.bufPrint(&buffer, "{s}{s}", .{ fasta_path, suffix }) catch return null;
    const stat = std.Io.Dir.cwd().statFile(io, path, .{}) catch return null;
    return stat.size;
}

pub fn loadIndex(
    allocator: std.mem.Allocator,
    io: std.Io,
    fasta_path: []const u8,
    selection: IndexSelection,
    mode: LoadMode,
    failure: *diagnostics.Failure,
) diagnostics.Error!LoadedIndex {
    switch (selection) {
        .automatic => {},
        .zfi => |path| if (failure.sources.get(.zfi) == null) failure.sources.set(.zfi, .{ .label = .{ .borrowed = path }, .kind = .path }),
        .fai => |path| if (failure.sources.get(.fai) == null) failure.sources.set(.fai, .{ .label = .{ .borrowed = path }, .kind = .path }),
    }
    inline for (.{ diagnostics.SourceId.fasta, diagnostics.SourceId.zfi, diagnostics.SourceId.fai }) |source| {
        if (failure.sources.get(source) == null) failure.sources.set(source, .{
            .label = .{ .borrowed = fasta_path },
            .kind = .path,
            .suffix = switch (source) {
                .zfi => .zfi,
                .fai => .fai,
                else => .none,
            },
        });
    }
    var context = Diagnostics{ .failure = failure, .at = .{ .source = .fasta } };
    const fasta_file = platform.openWithoutWaiting(io, fasta_path) catch |err| return context.ioFailure(.open, err);
    errdefer fasta_file.close(io);
    const fasta_stat = fasta_file.stat(io) catch |err| return context.ioFailure(.stat, err);
    if (fasta_stat.kind != .file) return context.notRegularFile(fasta_stat.kind, .stat);
    if (fasta_stat.size == 0) return context.fail(.{ .@"fasta.no_records" = {} });
    var start: [2]u8 = undefined;
    const got = fasta_file.readPositionalAll(io, &start, 0) catch |err| return context.read(0, start.len, null, err);
    if (diagnostics.compressedInput(start[0..got])) |found| return failure.fail(found);

    switch (selection) {
        .automatic => {},
        .zfi => |path| {
            context.at.source = .zfi;
            return (try tryLoadZfi(allocator, io, path, fasta_file, fasta_stat, mode, &context)) orelse context.ioFailure(.open, error.FileNotFound);
        },
        .fai => |path| {
            context.at.source = .fai;
            return (try tryLoadFai(allocator, io, path, fasta_file, fasta_stat, mode, &context)) orelse context.ioFailure(.open, error.FileNotFound);
        },
    }

    var path_buf: [4096]u8 = undefined;
    context.at.source = .zfi;
    const zfi_path = std.fmt.bufPrint(&path_buf, "{s}.zfi", .{fasta_path}) catch return context.pathLimit(path_buf.len);
    if (try tryLoadZfi(allocator, io, zfi_path, fasta_file, fasta_stat, mode, &context)) |loaded| return loaded;

    context.at.source = .fai;
    const fai_path = std.fmt.bufPrint(&path_buf, "{s}.fai", .{fasta_path}) catch return context.pathLimit(path_buf.len);
    return (try tryLoadFai(allocator, io, fai_path, fasta_file, fasta_stat, mode, &context)) orelse context.fail(.{ .@"index.not_found" = .{ .zfi_source = .zfi, .fai_source = .fai } });
}

const SECTION_ALIGNMENT = 8;

const CHECK_BYTES = @sizeOf(u64);

const FAI_READER_BUFFER_BYTES: usize = 65_600;

comptime {
    if (builtin.cpu.arch.endian() != .little) @compileError(".zfi records are read in place, which needs a little-endian target");
    if (@sizeOf(ZfiHeader) != 32 or @sizeOf(ZfiSection) != 16 or @sizeOf(ZfiRecord) != 16 or @sizeOf(SideTableHead) != 16 or @sizeOf(LineRun) != 24 or @sizeOf(fasta.NRun) != 16) @compileError("a .zfi structure differs from its size on disk");
    for (.{ ZfiHeader, ZfiSection, ZfiRecord, SideTableHead, LineRun, fasta.NRun }) |Type| {
        if (@sizeOf(Type) % SECTION_ALIGNMENT != 0 or @alignOf(Type) > SECTION_ALIGNMENT) @compileError("a .zfi structure breaks the section alignment");
    }
}

fn checksum(seed: u64, bytes: []const u8) u64 {
    return std.hash.XxHash3.hash(seed, bytes);
}

const Diagnostics = struct {
    failure: *diagnostics.Failure,
    at: diagnostics.Reference,

    fn failureStage(details: diagnostics.Details) diagnostics.Stage {
        return switch (std.meta.activeTag(details)) {
            .@"fasta.no_records" => .stat,
            .@"index.not_found" => .open,
            .@"index.older_than_source", .@"index.source_mtime_in_future", .@"index.source_size_mismatch", .@"index.source_mtime_mismatch", .@"pair.header_mismatch" => .check_identity,
            else => .parse,
        };
    }

    fn fail(self: *const Diagnostics, details: diagnostics.Details) diagnostics.Error {
        @branchHint(.cold);
        return self.failure.fail(.{ .details = details, .stage = failureStage(details), .at = self.at });
    }

    const IoStage = enum { open, stat, read };

    fn ioFailure(self: *const Diagnostics, stage: IoStage, err: anyerror) diagnostics.Error {
        @branchHint(.cold);
        const details: diagnostics.Details = switch (stage) {
            .open => diagnostics.openFailure(err),
            .stat => .{ .@"io.stat_failed" = {} },
            .read => .{ .@"io.read_failed" = .{} },
        };
        return self.failure.fail(.{ .details = details, .stage = switch (stage) {
            .open => .open,
            .stat => .stat,
            .read => .read,
        }, .at = self.at, .cause = .{ .zig = err } });
    }

    fn read(self: *const Diagnostics, offset: u64, requested: u64, received: ?u64, cause: ?anyerror) diagnostics.Error {
        @branchHint(.cold);
        var at = self.at;
        at.location.offset = offset;
        return self.failure.fail(.{ .details = diagnostics.readFailure(requested, received), .stage = .read, .at = at, .cause = if (cause) |err| .{ .zig = err } else null });
    }

    fn fastaRead(self: *const Diagnostics, offset: u64, requested: u64, received: ?u64, cause: ?anyerror) diagnostics.Error {
        @branchHint(.cold);
        var from_fasta = self.*;
        from_fasta.at.source = .fasta;
        return from_fasta.read(offset, requested, received, cause);
    }

    fn allocation(self: *const Diagnostics, role: diagnostics.AllocationRole, bytes: ?u64) diagnostics.Error {
        @branchHint(.cold);
        return self.failure.fail(.{ .details = .{ .@"resource.out_of_memory" = .{ .allocation_role = role, .requested_bytes = bytes } }, .stage = .allocate, .at = self.at, .cause = .{ .zig = error.OutOfMemory } });
    }

    fn mapping(self: *const Diagnostics, bytes: u64, err: ?anyerror) diagnostics.Error {
        @branchHint(.cold);
        return self.failure.fail(.{ .details = .{ .@"io.map_failed" = .{ .map_bytes = bytes } }, .stage = .map, .at = self.at, .cause = if (err) |cause| .{ .zig = cause } else null });
    }

    fn notRegularFile(self: *const Diagnostics, kind: std.Io.File.Kind, stage: diagnostics.Stage) diagnostics.Error {
        @branchHint(.cold);
        return self.failure.fail(.{ .details = .{ .@"io.invalid_path" = .{ .reason = if (kind == .directory) .directory else .not_regular_file } }, .stage = stage, .at = self.at });
    }

    fn pathLimit(self: *const Diagnostics, limit: u64) diagnostics.Error {
        @branchHint(.cold);
        return self.failure.fail(.{ .details = .{ .@"io.invalid_path" = .{ .reason = .too_long, .limit_bytes = limit } }, .stage = .open, .at = self.at });
    }

    fn capacity(self: *const Diagnostics, role: diagnostics.CapacityRole, limit: u128, required: u128) diagnostics.Error {
        @branchHint(.cold);
        return self.failure.fail(.{ .details = .{ .@"resource.capacity_limit_exceeded" = .{ .capacity_role = role, .limit = limit, .required = .{ .exact = required } } }, .stage = switch (role) {
            .map_bytes => .map,
            .name_map, .records => .allocate,
            .input_bytes => .read,
            else => .parse,
        }, .at = self.at });
    }

    fn nextOrdinal(self: *const Diagnostics, value: u64, counter: diagnostics.Counter) diagnostics.Error!u64 {
        return std.math.add(u64, value, 1) catch return self.failure.fail(.{ .details = .{ .@"resource.count_overflow" = .{ .counter = counter, .max_value = std.math.maxInt(u64), .current = value, .increment = 1 } }, .stage = .parse, .at = self.at });
    }

    fn damaged(self: *const Diagnostics, section: Section) diagnostics.Error {
        @branchHint(.cold);
        return self.fail(.{ .@"index.checksum_mismatch" = .{ .section = section } });
    }

    fn truncated(self: *const Diagnostics, section: diagnostics.Section, required: u128, available: u64) diagnostics.Error {
        @branchHint(.cold);
        return self.fail(.{ .@"index.truncated" = .{ .section = section, .required_end = required, .available_end = available } });
    }
};

fn tryLoadZfi(
    allocator: std.mem.Allocator,
    io: std.Io,
    zfi_path: []const u8,
    fasta_file: std.Io.File,
    fasta_stat: std.Io.File.Stat,
    mode: LoadMode,
    context: *Diagnostics,
) diagnostics.Error!?LoadedIndex {
    const file = platform.openWithoutWaiting(io, zfi_path) catch |err| switch (err) {
        error.FileNotFound => {
            _ = std.Io.Dir.cwd().statFile(io, zfi_path, .{ .follow_symlinks = false }) catch return null;
            return context.ioFailure(.open, err);
        },
        else => return context.ioFailure(.open, err),
    };
    errdefer file.close(io);
    const stat = file.stat(io) catch |err| return context.ioFailure(.stat, err);
    if (stat.kind != .file) return context.notRegularFile(stat.kind, .open);
    const zfi = try Zfi.open(allocator, io, file, stat.size, fasta_file, fasta_stat, if (mode == .on_access) .mapped else .read, context);
    return .{
        .io = io,
        .fasta_file = fasta_file,
        .fasta_size = fasta_stat.size,
        .source = .zfi,
        .records = .{ .on_demand = zfi.layout.record_count },
        .arena = .init(allocator),
        .zfi = zfi,
    };
}

fn geometryConstraint(geometry: diagnostics.Geometry) ?diagnostics.GeometryConstraint {
    if (geometry.line_bases == 0) return .bases_zero;
    if (geometry.line_bytes == 0) return .bytes_zero;
    if (geometry.line_bytes < geometry.line_bases) return .bytes_below_bases;
    return null;
}

fn sequenceStartDefect(rec: IndexRecord, fasta_len: u64) ?diagnostics.Details {
    if (rec.seq_len == 0) return .{ .@"index.zero_sequence_length" = .{} };
    if (rec.seq_offset >= fasta_len) return .{ .@"index.sequence_offset_out_of_bounds" = .{ .sequence_offset = rec.seq_offset, .source_bytes = fasta_len } };
    return null;
}

fn uniformGeometryDefect(rec: IndexRecord, fasta_len: u64) ?diagnostics.Details {
    if (sequenceStartDefect(rec, fasta_len)) |defect| return defect;
    const geometry = diagnostics.Geometry{ .line_bases = rec.line_bases, .line_bytes = rec.line_bytes };
    if (geometryConstraint(geometry)) |constraint| return .{ .@"index.invalid_line_geometry" = .{ .geometry = geometry, .constraint = constraint } };
    const last_index: u128 = rec.seq_len - 1;
    const required_end = rec.seq_offset + (last_index / rec.line_bases) * rec.line_bytes + (last_index % rec.line_bases) + 1;
    if (required_end > fasta_len) return .{ .@"index.sequence_span_out_of_bounds" = .{ .required_end = required_end, .source_bytes = fasta_len } };
    return null;
}

fn checkUniformGeometry(rec: IndexRecord, fasta_len: u64, context: *Diagnostics) diagnostics.Error!void {
    if (uniformGeometryDefect(rec, fasta_len)) |defect| return context.fail(defect);
}

fn sideTableDefect(runs: []const LineRun, seq_len: u64, fasta_size: u64) ?u64 {
    if (runs.len == 0 or runs[0].base_start != 0) return 1;
    for (runs, 1..) |run, entry| {
        const following = if (entry < runs.len) runs[entry] else LineRun{ .base_start = seq_len, .byte_offset = fasta_size, .line_bytes = 0, .line_bases = 0 };
        if (run.line_bases == 0 or run.line_bytes < run.line_bases or following.base_start <= run.base_start) return entry;
        const bases = following.base_start - run.base_start;
        if (bases % run.line_bases != 0) return entry;
        if (@as(u128, run.byte_offset) + @as(u128, bases / run.line_bases) * run.line_bytes > following.byte_offset) return entry;
    }
    return null;
}

fn checkZfiMagic(magic: [4]u8, context: *Diagnostics) diagnostics.Error!void {
    context.at.location.offset = 0;
    if (!std.mem.eql(u8, magic[0..3], ZFI_MAGIC[0..3])) return context.fail(.{ .@"index.invalid_magic" = .{ .expected_magic = ZFI_MAGIC, .actual = context.failure.retain(&magic, 4) } });
    if (magic[3] != ZFI_MAGIC[3]) {
        context.at.location.offset = 3;
        return context.fail(.{ .@"index.unsupported_version" = .{ .found_version = magic[3], .supported_version = ZFI_MAGIC[3] } });
    }
}

fn tryLoadFai(
    backing_allocator: std.mem.Allocator,
    io: std.Io,
    fai_path: []const u8,
    fasta_file: std.Io.File,
    fasta_stat: std.Io.File.Stat,
    mode: LoadMode,
    context: *Diagnostics,
) diagnostics.Error!?LoadedIndex {
    const fai_file = platform.openWithoutWaiting(io, fai_path) catch |err| switch (err) {
        error.FileNotFound => return null,
        else => return context.ioFailure(.open, err),
    };
    var keep_file = false;
    defer if (!keep_file) fai_file.close(io);

    const fai_stat = fai_file.stat(io) catch |err| return context.ioFailure(.stat, err);
    if (fai_stat.kind != .file) return context.notRegularFile(fai_stat.kind, .open);

    if (fai_stat.mtime.nanoseconds < fasta_stat.mtime.nanoseconds) {
        const clock_ns = std.Io.Clock.Timestamp.now(io, .real).raw.nanoseconds;
        if (fasta_stat.mtime.nanoseconds > clock_ns) {
            context.at.source = .fasta;
            return context.fail(.{ .@"index.source_mtime_in_future" = .{ .source_mtime_ns = fasta_stat.mtime.nanoseconds, .clock_ns = clock_ns } });
        }
        return context.fail(.{ .@"index.older_than_source" = .{ .index_mtime_ns = fai_stat.mtime.nanoseconds, .source_mtime_ns = fasta_stat.mtime.nanoseconds } });
    }

    if (fai_stat.size == 0) {
        return context.fail(.{ .@"index.no_records" = .{ .format = .fai } });
    }
    const rows = LoadedIndex{ .io = io, .fasta_file = fasta_file, .fasta_size = fasta_stat.size, .source = .fai, .records = .{ .owned = &.{} }, .arena = .init(backing_allocator), .fai_file = fai_file };
    if (mode == .stream) {
        keep_file = true;
        return rows;
    }

    if (mode == .requested or mode == .gathered) return try loadFaiStreamed(backing_allocator, io, fai_file, fasta_file, fasta_stat, mode, context);

    const fai_size = std.math.cast(usize, fai_stat.size) orelse return context.capacity(.map_bytes, std.math.maxInt(usize), fai_stat.size);
    var fai_map = platform.mapFileReadOnly(io, fai_file, fai_size) catch |err| return context.mapping(fai_stat.size, err);

    errdefer fai_map.destroy(io);

    var arena = std.heap.ArenaAllocator.init(backing_allocator);
    errdefer arena.deinit();
    const allocator = arena.allocator();

    const lazy = try loadFaiLazy(allocator, fai_map.memory, context);
    return LoadedIndex{
        .io = io,
        .fasta_file = fasta_file,
        .fai_map = fai_map,
        .records = .{ .on_demand = lazy.names.lines.len },
        .fai_names = lazy.names,
        .checked_records = lazy.checked,
        .fasta_size = fasta_stat.size,
        .source = .fai,
        .arena = arena,
    };
}

const FaiLine = packed struct(u64) {
    offset: u40,
    blank_rows: u24,

    fn row(self: FaiLine, ordinal: usize) ?u64 {
        return if (self.blank_rows == std.math.maxInt(u24)) null else ordinal + 1 + self.blank_rows;
    }
};

const FaiNames = struct {
    slots: []u32 = &.{},
    row_count: u64 = 0,
    lines: []const FaiLine = &.{},
    data: []const u8 = &.{},

    fn nameAt(self: FaiNames, ordinal: usize) []const u8 {
        return faiLineName(self.data[self.lines[ordinal].offset..]);
    }

    fn find(self: FaiNames, name: []const u8) ?usize {
        return NameTable.find(self.slots, self.row_count, NameTable.hash(name), name, self).ordinal;
    }

    const Row = struct { name_hash: u64, name: []const u8 };

    fn addFirst(self: FaiNames, row: Row, ordinal: usize) void {
        const place = NameTable.find(self.slots, self.row_count, row.name_hash, row.name, self);
        if (place.ordinal == null) self.slots[place.slot] = NameTable.entryFor(row.name_hash, NameTable.ordinalBits(self.row_count), ordinal + 1);
    }
};

fn faiLineName(line: []const u8) []const u8 {
    for (line, 0..) |byte, i| if (byte == '\t' or byte == '\n') return line[0..i];
    return line;
}

fn loadFaiLazy(allocator: std.mem.Allocator, data: []const u8, context: *Diagnostics) diagnostics.Error!struct { names: FaiNames, checked: []usize } {
    const row_count = std.mem.count(u8, data, "\n") + 1;
    if (row_count > std.math.maxInt(u32)) return context.capacity(.records, std.math.maxInt(u32), row_count);
    if (data.len > std.math.maxInt(u40)) return context.capacity(.map_bytes, std.math.maxInt(u40), data.len);
    var lines: std.ArrayList(FaiLine) = .empty;
    lines.ensureTotalCapacityPrecise(allocator, row_count) catch return context.allocation(.records, @as(u64, row_count) * @sizeOf(FaiLine));
    const slots = allocator.alloc(u32, @intCast(NameTable.slotCount(row_count))) catch return context.allocation(.name_map, NameTable.slotCount(row_count) * @sizeOf(u32));
    NameTable.clearSlots(slots);
    var names = FaiNames{ .slots = slots, .row_count = row_count, .data = data };
    var waiting: [16]FaiNames.Row = undefined;
    var pos: usize = 0;
    var blank_rows: u24 = 0;
    while (pos < data.len) {
        const breaks = @call(.always_inline, faiLineBreaks, .{data[pos..]});
        const end = if (breaks) |found| pos + found.end else data.len;
        defer pos = end + 1;
        if (end == pos) {
            blank_rows +|= 1;
            continue;
        }
        const name_end = if (breaks) |found| if (found.tab) |tab| pos + tab else end else if (std.mem.findScalar(u8, data[pos..end], '\t')) |tab| pos + tab else end;
        const row = FaiNames.Row{ .name_hash = NameTable.hash(data[pos..name_end]), .name = data[pos..name_end] };
        @prefetch(&slots[@intCast(NameTable.home(row.name_hash, slots.len))], .{ .rw = .write });
        const ordinal = lines.items.len;
        if (ordinal >= waiting.len) names.addFirst(waiting[ordinal % waiting.len], ordinal - waiting.len);
        waiting[ordinal % waiting.len] = row;
        lines.appendAssumeCapacity(.{ .offset = @intCast(pos), .blank_rows = blank_rows });
        names.lines = lines.items;
    }
    for (lines.items.len -| waiting.len..lines.items.len) |ordinal| names.addFirst(waiting[ordinal % waiting.len], ordinal);
    if (lines.items.len == 0) return context.fail(.{ .@"index.no_records" = .{ .format = .fai } });
    const checked = allocator.alloc(usize, (lines.items.len + @bitSizeOf(usize) - 1) / @bitSizeOf(usize)) catch return context.allocation(.records, null);
    @memset(checked, 0);
    return .{ .names = names, .checked = checked };
}

fn loadFaiStreamed(
    backing_allocator: std.mem.Allocator,
    io: std.Io,
    fai_file: std.Io.File,
    fasta_file: std.Io.File,
    fasta_stat: std.Io.File.Stat,
    mode: LoadMode,
    context: *Diagnostics,
) diagnostics.Error!LoadedIndex {
    var arena = std.heap.ArenaAllocator.init(backing_allocator);
    errdefer arena.deinit();
    const allocator = arena.allocator();

    const names = if (mode == .gathered) mode.gathered else requested: {
        const set = allocator.create(NameSet) catch return context.allocation(.names, @sizeOf(NameSet));
        set.* = .{};
        for (mode.requested) |name| _ = set.add(allocator, name) catch return context.allocation(.names, null);
        break :requested set;
    };
    const records = allocator.alloc(FaiRecord, names.count()) catch return context.allocation(.records, @as(u64, names.count()) * @sizeOf(FaiRecord));
    @memset(records, .{ .seq_offset = 0, .seq_len = 0, .line_bases = 0, .line_bytes = 0 });
    const prefilter = allocator.create(NamePrefilter) catch return context.allocation(.name_map, @sizeOf(NamePrefilter));
    prefilter.* = .{};
    for (0..names.count()) |ordinal| prefilter.add(names.nameAt(ordinal));
    var unmatched = names.count();

    const buffers = backing_allocator.alloc(u8, 2 * FAI_READER_BUFFER_BYTES) catch return context.allocation(.reader_buffer, 2 * FAI_READER_BUFFER_BYTES);
    defer backing_allocator.free(buffers);
    var file_reader = fai_file.reader(io, buffers[0..FAI_READER_BUFFER_BYTES]);
    const long_line_buffer = buffers[FAI_READER_BUFFER_BYTES..][0..FAI_READER_BUFFER_BYTES];
    var saw_record = false;

    var row_number: u64 = 0;
    var record_number: u64 = 0;
    while (true) {
        const offset = file_reader.logicalPos();
        row_number += 1;
        const available = file_reader.interface.buffered();
        var long_fields: ?FaiLineFields = null;
        const name, const line = if (@call(.always_inline, faiLineBreaks, .{available})) |breaks| buffered: {
            file_reader.interface.toss(breaks.end + 1);
            break :buffered .{ available[0 .. breaks.tab orelse breaks.end], available[0..breaks.end] };
        } else unbuffered: {
            context.at.location = .{ .offset = offset, .line = row_number, .column = 1 };
            context.at.record = null;
            const line = file_reader.interface.takeDelimiter('\n') catch |err| switch (err) {
                error.ReadFailed => return context.ioFailure(.read, file_reader.err orelse err),
                error.StreamTooLong => {
                    context.at.record = record_number + 1;
                    const parsed = try takeLongFaiLine(&file_reader, long_line_buffer, context);
                    long_fields = parsed.fields;
                    break :unbuffered .{ parsed.name, parsed.name };
                },
            } orelse break;
            break :unbuffered .{ line[0 .. std.mem.findScalar(u8, line, '\t') orelse line.len], line };
        };
        if (line.len == 0 and long_fields == null) continue;
        record_number += 1;
        saw_record = true;

        if (!prefilter.mayHold(name)) continue;
        const record = &records[names.find(name) orelse continue];
        if (record.seq_len != 0) continue;

        context.at.location = .{ .offset = offset, .line = row_number, .column = 1 };
        context.at.record = record_number;
        const fields = long_fields orelse try parseFaiIndexLine(line, name.len, context);

        const found = FaiRecord{ .seq_offset = fields.seq_offset, .seq_len = fields.seq_len, .line_bases = fields.line_bases, .line_bytes = fields.line_bytes };
        try checkUniformGeometry(found.of(name), fasta_stat.size, context);
        record.* = found;
        unmatched -= 1;
        if (unmatched == 0) break;
    }

    if (!saw_record) return context.fail(.{ .@"index.no_records" = .{ .format = .fai } });

    return LoadedIndex{
        .io = io,
        .fasta_file = fasta_file,
        .records = .{ .owned = records },
        .requested = names,
        .fasta_size = fasta_stat.size,
        .source = .fai,
        .arena = arena,
    };
}

const FaiLineFields = struct {
    name_end: usize,
    name_len: u16,
    seq_len: u64,
    seq_offset: u64,
    line_bases: u32,
    line_bytes: u32,
};

const FAI_NUMERIC_FIELDS = [_]diagnostics.FaiField{ .length, .offset, .line_bases, .line_bytes };

fn faiFieldContext(context: *Diagnostics, start: u64) Diagnostics {
    var field_context = context.*;
    field_context.at.location.offset = context.at.location.offset.? + start;
    field_context.at.location.column = start + 1;
    return field_context;
}

fn missingFaiField(context: *Diagnostics, field: diagnostics.FaiField) diagnostics.Error {
    @branchHint(.cold);
    return context.fail(.{ .@"index.fai.field_missing" = .{ .field = field, .column_number = @intCast(@intFromEnum(field) + 1) } });
}

fn checkFaiInteger(value: u64, lexical: bool, overflow: bool, bytes: u64, prefix: []const u8, field: diagnostics.FaiField, max: u64, context: *Diagnostics) diagnostics.Error!u64 {
    if (bytes == 0) return missingFaiField(context, field);
    if (lexical) return context.fail(.{ .@"index.fai.invalid_integer" = .{ .field = field, .value = context.failure.retainPrefix(prefix, .{ .exact = bytes }, 32) } });
    if (overflow or value > max) return context.fail(.{ .@"index.fai.integer_out_of_range" = .{ .field = field, .max_value = max, .value = context.failure.retainPrefix(prefix, .{ .exact = bytes }, 32) } });
    return value;
}

fn parseFaiAsciiU64(line: []const u8, start: usize) ?struct { value: u64, end: usize } {
    var end = start;
    var value: u64 = 0;
    while (end < line.len and line[end] != '\t') : (end += 1) {
        const byte = line[end];
        if (byte < '0' or byte > '9') return null;
        value = if (end - start < 19) value * 10 + (byte - '0') else appendFaiDigit(value, byte) orelse return null;
    }
    if (end == start) return null;
    return .{ .value = value, .end = end };
}

fn faiIntegerFailure(text: []const u8, field: diagnostics.FaiField, max: u64, context: *Diagnostics) diagnostics.Error {
    @branchHint(.cold);
    if (text.len == 0) return missingFaiField(context, field);
    const preview = context.failure.retain(text, 32);
    for (text) |byte| {
        if (byte < '0' or byte > '9') return context.fail(.{ .@"index.fai.invalid_integer" = .{ .field = field, .value = preview } });
    }
    return context.fail(.{ .@"index.fai.integer_out_of_range" = .{ .field = field, .max_value = max, .value = preview } });
}

fn faiLineBreaks(bytes: []const u8) ?struct { tab: ?usize, end: usize } {
    const Block = @Vector(32, u8);
    var tab: ?usize = null;
    var i: usize = 0;
    while (i + 32 <= bytes.len) : (i += 32) {
        const block: Block = bytes[i..][0..32].*;
        const newlines: u32 = @bitCast(block == @as(Block, @splat('\n')));
        if (tab == null) {
            const tabs: u32 = @bitCast(block == @as(Block, @splat('\t')));
            if (tabs != 0 and (newlines == 0 or @ctz(tabs) < @ctz(newlines))) tab = i + @ctz(tabs);
        }
        if (newlines != 0) return .{ .tab = tab, .end = i + @ctz(newlines) };
    }
    while (i < bytes.len) : (i += 1) {
        if (bytes[i] == '\n') return .{ .tab = tab, .end = i };
        if (tab == null and bytes[i] == '\t') tab = i;
    }
    return null;
}

const NamePrefilter = struct {
    bits: [1024]u64 = .{0} ** 1024,

    fn key(name: []const u8) u16 {
        var mixed: u64 = name.len *% 0x9E3779B97F4A7C15;
        if (name.len >= 16) {
            mixed ^= std.mem.readInt(u64, name[0..8], .little) *% 0xC2B2AE3D27D4EB4F;
            mixed ^= std.mem.readInt(u64, name[8..16], .little) *% 0x165667B19E3779F9;
            mixed ^= std.mem.readInt(u64, name[name.len - 8 ..][0..8], .little) *% 0x27D4EB2F165667C5;
        } else {
            var padded = [_]u8{0} ** 16;
            @memcpy(padded[0..name.len], name);
            mixed ^= std.mem.readInt(u64, padded[0..8], .little) *% 0xC2B2AE3D27D4EB4F;
            mixed ^= std.mem.readInt(u64, padded[8..16], .little) *% 0x165667B19E3779F9;
        }
        mixed ^= mixed >> 29;
        return @truncate((mixed *% 0xBF58476D1CE4E5B9) >> 48);
    }

    fn add(self: *NamePrefilter, name: []const u8) void {
        const k = key(name);
        self.bits[k >> 6] |= @as(u64, 1) << @intCast(k & 63);
    }

    fn mayHold(self: *const NamePrefilter, name: []const u8) bool {
        const k = key(name);
        return self.bits[k >> 6] & @as(u64, 1) << @intCast(k & 63) != 0;
    }
};

fn parseFaiIndexLine(row: []const u8, name_end: usize, context: *Diagnostics) diagnostics.Error!FaiLineFields {
    const line = if (row.len != 0 and row[row.len - 1] == '\r') row[0 .. row.len - 1] else row;
    if (name_end >= line.len) {
        var field_context = faiFieldContext(context, line.len);
        return missingFaiField(&field_context, .length);
    }
    const name_len = std.math.cast(u16, name_end) orelse return context.fail(.{ .@"index.identifier_too_long" = .{ .observed_bytes = .{ .exact = name_end }, .limit_bytes = std.math.maxInt(u16), .format = .fai } });
    var start = name_end;
    var values: [4]u64 = undefined;
    inline for (FAI_NUMERIC_FIELDS, 0..) |field, i| {
        if (start < line.len and line[start] == '\t') start += 1;
        const max = if (i < 2) std.math.maxInt(u64) else std.math.maxInt(u32);
        const parsed = parseFaiAsciiU64(line, start) orelse {
            const end = std.mem.findScalarPos(u8, line, start, '\t') orelse line.len;
            var field_context = faiFieldContext(context, start);
            return faiIntegerFailure(line[start..end], field, max, &field_context);
        };
        values[i] = parsed.value;
        if (values[i] > max) {
            var field_context = faiFieldContext(context, start);
            return faiIntegerFailure(line[start..parsed.end], field, max, &field_context);
        }
        start = parsed.end;
    }
    return .{ .name_end = name_end, .name_len = name_len, .seq_len = values[0], .seq_offset = values[1], .line_bases = @intCast(values[2]), .line_bytes = @intCast(values[3]) };
}

fn takeLongFaiLine(file_reader: *std.Io.File.Reader, buffer: []u8, context: *Diagnostics) diagnostics.Error!struct { name: []const u8, fields: FaiLineFields } {
    const reader = &file_reader.interface;
    var name_bytes: u64 = 0;
    while (true) {
        const byte = reader.takeByte() catch |err| switch (err) {
            error.ReadFailed => return context.ioFailure(.read, file_reader.err orelse err),
            error.EndOfStream => {
                var field_context = faiFieldContext(context, name_bytes);
                return missingFaiField(&field_context, .length);
            },
        };
        if (byte == '\t') break;
        if (byte == '\n') {
            var field_context = faiFieldContext(context, name_bytes);
            return missingFaiField(&field_context, .length);
        }
        if (name_bytes < std.math.maxInt(u16)) buffer[@intCast(name_bytes)] = byte;
        name_bytes = std.math.add(u64, name_bytes, 1) catch return context.capacity(.input_bytes, std.math.maxInt(u64), @as(u128, name_bytes) + 1);
    }
    const name_len = std.math.cast(u16, name_bytes) orelse return context.fail(.{ .@"index.identifier_too_long" = .{ .observed_bytes = .{ .exact = name_bytes }, .limit_bytes = std.math.maxInt(u16), .format = .fai } });
    var values: [4]u64 = .{0} ** 4;
    var field: usize = 0;
    var position = name_bytes + 1;
    var field_start = position;
    var bytes: u64 = 0;
    var prefix: [32]u8 = undefined;
    var lexical = false;
    var overflow = false;
    while (true) {
        const byte = reader.takeByte() catch |err| switch (err) {
            error.ReadFailed => return context.ioFailure(.read, file_reader.err orelse err),
            error.EndOfStream => break,
        };
        if (byte == '\n') break;
        if (byte == '\r' and (reader.peekByte() catch 0) == '\n') continue;
        if (field == values.len) continue;
        if (byte == '\t') {
            var field_context = faiFieldContext(context, field_start);
            values[field] = try checkFaiInteger(values[field], lexical, overflow, bytes, prefix[0..@intCast(@min(bytes, prefix.len))], FAI_NUMERIC_FIELDS[field], if (field < 2) std.math.maxInt(u64) else std.math.maxInt(u32), &field_context);
            field += 1;
            bytes = 0;
            lexical = false;
            overflow = false;
            field_start = position + 1;
        } else {
            if (bytes < prefix.len) prefix[@intCast(bytes)] = byte;
            bytes += 1;
            if (byte < '0' or byte > '9') lexical = true else if (!overflow) values[field] = appendFaiDigit(values[field], byte) orelse overflowed: {
                overflow = true;
                break :overflowed values[field];
            };
        }
        position += 1;
    }
    if (field < values.len) {
        var field_context = faiFieldContext(context, field_start);
        values[field] = try checkFaiInteger(values[field], lexical, overflow, bytes, prefix[0..@intCast(@min(bytes, prefix.len))], FAI_NUMERIC_FIELDS[field], if (field < 2) std.math.maxInt(u64) else std.math.maxInt(u32), &field_context);
        if (field < 3) {
            field_context = faiFieldContext(context, position);
            return missingFaiField(&field_context, FAI_NUMERIC_FIELDS[field + 1]);
        }
    }
    return .{ .name = buffer[0..name_len], .fields = .{ .name_end = name_len, .name_len = name_len, .seq_len = values[0], .seq_offset = values[1], .line_bases = @intCast(values[2]), .line_bytes = @intCast(values[3]) } };
}

fn appendFaiDigit(value: u64, byte: u8) ?u64 {
    const shifted = std.math.mul(u64, value, 10) catch return null;
    return std.math.add(u64, shifted, byte - '0') catch null;
}

test "[property] - [fai parser]: integer fields match a reference parse" {
    var prng = std.Random.DefaultPrng.init(0xfa1);
    const random = prng.random();
    var line: [40]u8 = undefined;
    for (0..20_000) |_| {
        const digits = random.intRangeAtMost(usize, 0, 22);
        const tail = random.intRangeAtMost(usize, 0, 12);
        for (line[0..digits]) |*byte| byte.* = '0' + random.uintLessThan(u8, 10);
        for (line[digits..][0..tail]) |*byte| byte.* = switch (random.uintLessThan(u8, 4)) {
            0 => '\t',
            1 => '0' + random.uintLessThan(u8, 10),
            2 => '/',
            else => ':',
        };
        const text = line[0 .. digits + tail];
        const field_end = std.mem.findScalar(u8, text, '\t') orelse text.len;
        const expected = std.fmt.parseInt(u64, text[0..field_end], 10) catch null;
        const got = parseFaiAsciiU64(text, 0);
        if (expected) |value| {
            try std.testing.expectEqual(value, got.?.value);
            try std.testing.expectEqual(field_end, got.?.end);
        } else {
            try std.testing.expect(got == null);
        }
    }
}

test "[property] - [zfi loader]: radix sort orders keys with 8-bit and 11-bit digits" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(0x7261_6469);
    const random = prng.random();
    for ([_]usize{ 1, 100, 4095, 4096, 5000 }) |count| {
        for ([_]u7{ 0, 24 }) |low_bit| {
            const keys = try allocator.alloc(u64, count);
            defer allocator.free(keys);
            const scratch = try allocator.alloc(u64, count);
            defer allocator.free(scratch);
            const low_mask = (@as(u64, 1) << @intCast(low_bit)) -% 1;
            for (keys) |*key| key.* = random.int(u64) & ~low_mask;
            const expected = try allocator.dupe(u64, keys);
            defer allocator.free(expected);
            std.mem.sort(u64, expected, {}, std.sort.asc(u64));
            radixSort(keys, scratch, low_bit);
            try std.testing.expectEqualSlices(u64, expected, keys);
        }
    }
}

fn checkNameSet(allocator: std.mem.Allocator, seed: u64, count: usize, distinct: u64) !void {
    var prng = std.Random.DefaultPrng.init(seed);
    const random = prng.random();
    var set = NameSet{};
    defer set.deinit(allocator);
    var model: std.StringArrayHashMapUnmanaged(void) = .empty;
    defer model.deinit(std.testing.allocator);
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    try std.testing.expectEqual(null, set.find(""));
    for (0..count) |_| {
        const number = random.uintLessThan(u64, distinct);
        const name = if (number == 0) "" else try std.fmt.allocPrint(arena.allocator(), "n{x}", .{number});
        const entry = try model.getOrPut(std.testing.allocator, name);
        try std.testing.expectEqual(entry.index, try set.add(allocator, name));
    }
    try std.testing.expectEqual(model.count(), set.count());
    for (model.keys(), 0..) |name, ordinal| {
        try std.testing.expectEqual(ordinal, set.find(name).?);
        try std.testing.expectEqualStrings(name, set.nameAt(ordinal));
    }
    for (0..count) |_| {
        const known = random.uintLessThan(usize, model.count());
        try std.testing.expectEqual(known, set.find(model.keys()[known]).?);
        const name = try std.fmt.allocPrint(arena.allocator(), "n{x}", .{random.uintLessThan(u64, 2 * distinct)});
        try std.testing.expectEqual(model.getIndex(name), set.find(name));
    }
}

test "[property] - [name set]: numbers distinct names in order and finds them in any order" {
    for ([_]usize{ 1, 47, 48, 49, 500, 20_000 }) |count| {
        for ([_]u64{ 1, 3, 1 << 40 }) |distinct| try checkNameSet(std.testing.allocator, std.testing.random_seed +% count, count, distinct);
    }
    try std.testing.checkAllAllocationFailures(std.testing.allocator, checkNameSet, .{ 7, 200, 1 << 40 });
}

test "[property] - [zfi name table]: placement matches a plain first-empty-slot walk" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(0x6e74);
    const random = prng.random();
    for ([_]usize{ 1, 17, 300, 5000 }) |count| {
        for ([_]u64{ 1, 3, 1000 }) |distinct| {
            var builder = try NameTable.Builder.init(allocator, count);
            defer builder.deinit(allocator);
            const reference = try allocator.alloc(u32, builder.slots.len);
            defer allocator.free(reference);
            @memset(reference, 0);
            for (1..count + 1) |ordinal| {
                const name_hash = NameTable.hash(std.mem.asBytes(&random.uintLessThan(u64, distinct)));
                builder.insertHash(name_hash);
                const entry: u32 = @intCast(NameTable.fingerprint(name_hash, builder.ordinal_bits) << builder.ordinal_bits | ordinal);
                var slot: usize = @intCast(NameTable.home(name_hash, reference.len));
                while (reference[slot] != 0) slot = (slot + 1) % reference.len;
                reference[slot] = entry;
            }
            try std.testing.expectEqualSlices(u32, reference, builder.finish());
        }
    }
}

fn expectDigestOf(builder: *NameTable.Builder, digest: *NameTable.Digest) !void {
    const slots = builder.finish();
    for (digest.finish(), 0..) |block, i| {
        const first = i * NameTable.BLOCK_SLOTS;
        const held = slots[first..@min(first + NameTable.BLOCK_SLOTS, slots.len)];
        try std.testing.expectEqual(NameTable.Digest.sum(std.mem.sliceAsBytes(held)), block.sum);
        for (held, 0..) |entry, slot| try std.testing.expectEqual(entry != 0, block.taken >> @intCast(slot) & 1 != 0);
    }
}

test "[property] - [zfi name table]: a digest has the sums of the whole table, and a change to a block has another" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(std.testing.random_seed);
    const random = prng.random();
    errdefer std.debug.print("seed={d}\n", .{std.testing.random_seed});
    for ([_]usize{ 1, 2, 100, 101, 201, 3000, 20_000 }) |count| {
        for ([_]u64{ 1, 3, 1000, std.math.maxInt(u64) }) |distinct| {
            var builder = try NameTable.Builder.init(allocator, count);
            defer builder.deinit(allocator);
            var digest = try NameTable.Digest.init(allocator, count);
            defer digest.deinit(allocator);
            for (0..count) |_| {
                const name = random.uintLessThan(u64, distinct);
                builder.insertHash(NameTable.hash(std.mem.asBytes(&name)));
                digest.insert(std.mem.asBytes(&name));
            }
            try expectDigestOf(&builder, &digest);
            for (0..40) |round| {
                const slot = random.uintLessThan(usize, builder.slots.len);
                const block = slot / NameTable.BLOCK_SLOTS;
                const first = block * NameTable.BLOCK_SLOTS;
                const held = builder.slots[first..@min(first + NameTable.BLOCK_SLOTS, builder.slots.len)];
                const one = &builder.slots[slot];
                const other = &held[random.uintLessThan(usize, held.len)];
                const before = .{ one.*, other.* };
                if (round % 2 == 0) one.* ^= @as(u32, 1) << random.int(u5) else std.mem.swap(u32, one, other);
                try std.testing.expectEqual(one.* == before[0], NameTable.Digest.sum(std.mem.sliceAsBytes(held)) == digest.blocks[block].sum);
                other.* = before[1];
                one.* = before[0];
            }
        }
    }
}

test "[edge] - [zfi name table]: many records with one name place in near-linear time" {
    const allocator = std.testing.allocator;
    const count = 200_000;
    for ([_]bool{ false, true }) |near_end| {
        var builder = try NameTable.Builder.init(allocator, count);
        defer builder.deinit(allocator);
        var digest = try NameTable.Digest.init(allocator, count);
        defer digest.deinit(allocator);
        const name = for (0..1_000_000) |i| {
            const start = NameTable.home(NameTable.hash(std.mem.asBytes(&i)), builder.slots.len);
            if ((builder.slots.len - start < 100) == near_end) break i;
        } else unreachable;
        const started = std.Io.Clock.Timestamp.now(std.testing.io, .awake);
        for (0..count) |i| {
            const other = if (i % 8 == 0) i else name;
            builder.insertHash(NameTable.hash(std.mem.asBytes(&other)));
            digest.insert(std.mem.asBytes(&other));
        }
        try expectDigestOf(&builder, &digest);
        const slots = builder.finish();
        const elapsed = started.durationTo(std.Io.Clock.Timestamp.now(std.testing.io, .awake));
        try std.testing.expect(elapsed.raw.toNanoseconds() < 5 * std.time.ns_per_s);
        var filled: usize = 0;
        for (slots) |slot| filled += @intFromBool(slot != 0);
        try std.testing.expectEqual(@as(usize, count), filled);
    }
}

test "[edge] - [fai loader]: one name repeated many times does not slow the others" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const allocator = arena.allocator();
    const count = 200_000;
    var rows: std.ArrayList(u8) = .empty;
    for (0..count) |i| if (i % 2 == 0) try rows.print(allocator, "n{d}\t1\t3\t1\t2\n", .{i}) else try rows.appendSlice(allocator, "x\t1\t3\t1\t2\n");
    var failure: diagnostics.Failure = undefined;
    failure.reset(.get);
    var context = Diagnostics{ .failure = &failure, .at = .{ .source = .fai } };
    const started = std.Io.Clock.Timestamp.now(std.testing.io, .awake);
    const names = (try loadFaiLazy(allocator, rows.items, &context)).names;
    var buffer: [16]u8 = undefined;
    for (0..count) |i| {
        const name = try std.fmt.bufPrint(&buffer, "n{d}", .{i});
        try std.testing.expectEqual(if (i % 2 == 0) i else null, names.find(name));
    }
    try std.testing.expectEqual(1, names.find("x"));
    try std.testing.expect(started.durationTo(std.Io.Clock.Timestamp.now(std.testing.io, .awake)).raw.toNanoseconds() < 5 * std.time.ns_per_s);
}

test "[edge] - [zfi name table]: only a long walk makes the links, and their absence keeps every slot" {
    const allocator = std.testing.allocator;
    var unique = try NameTable.Builder.init(allocator, 20_000);
    defer unique.deinit(allocator);
    var name_buf: [16]u8 = undefined;
    for (0..20_000) |i| unique.insertHash(NameTable.hash(try std.fmt.bufPrint(&name_buf, "n{d}", .{i})));
    try std.testing.expect(unique.next == null);

    const count = 4000;
    var linked = try NameTable.Builder.init(allocator, count);
    defer linked.deinit(allocator);
    var failing = std.testing.FailingAllocator.init(allocator, .{});
    var unlinked = try NameTable.Builder.init(failing.allocator(), count);
    defer unlinked.deinit(failing.allocator());
    failing.fail_index = failing.alloc_index;
    for (0..count) |_| {
        linked.insertHash(NameTable.hash("a"));
        unlinked.insertHash(NameTable.hash("a"));
    }
    try std.testing.expect(linked.next != null and unlinked.next == null and failing.has_induced_failure);
    try std.testing.expectEqualSlices(u32, linked.finish(), unlinked.finish());
}

test "[edge] - [zfi name table]: a probe that fills the table's last window wraps to slot 0" {
    const allocator = std.testing.allocator;
    const count = 17;
    var builder = try NameTable.Builder.init(allocator, count);
    defer builder.deinit(allocator);
    try std.testing.expectEqual(@as(usize, 22), builder.slots.len);
    var name_buf: [16]u8 = undefined;
    const name = for (0..100_000) |i| {
        const candidate = try std.fmt.bufPrint(&name_buf, "n{d}", .{i});
        if (NameTable.home(NameTable.hash(candidate), builder.slots.len) == 6) break candidate;
    } else unreachable;
    for (0..count) |_| builder.insertHash(NameTable.hash(name));
    const slots = builder.finish();
    for (slots[6..]) |slot| try std.testing.expect(slot != 0);
    try std.testing.expect(slots[0] != 0);
    try std.testing.expectEqual(@as(u64, count), slots[0] & ((@as(u64, 1) << builder.ordinal_bits) - 1));
}
