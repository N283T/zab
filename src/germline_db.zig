//! Runtime germline database combining the built-in CC0 OGRDB reference tables
//! (`src/germlines.zig`) with optional user-supplied TSV records (`--germlines`).
//!
//! TSV format (one record per line, `#` comments and blank lines ignored):
//!   kind<TAB>name<TAB>species<TAB>locus<TAB>is_vhh_or_anchor<TAB>seq
//!   - `kind`: `V` or `J`
//!   - `species`: `human` | `mouse` | `alpaca` | `other`
//!   - `locus`: `igh` | `igk` | `igl` (case-insensitive)
//!   - `is_vhh_or_anchor`: for `V`, `0`/`1`/`false`/`true`; for `J`, 0-based anchor index or `auto`
//!   - `seq`: for `V`, exact 104-column IMGT-gapped AA sequence (`.` = gap); for `J`, ungapped AA sequence

const std = @import("std");
const Allocator = std.mem.Allocator;
const germlines = @import("germlines.zig");

pub const Species = germlines.Species;
pub const Locus = germlines.Locus;
pub const VGene = germlines.VGene;
pub const JGene = germlines.JGene;

pub const GermlineDb = struct {
    v_genes: []const VGene,
    j_genes: []const JGene,
    owned: bool = false,
    extra_strings: [][]u8 = &.{},
    extra_vseqs: []*[104]u8 = &.{},

    pub fn builtin() GermlineDb {
        return .{
            .v_genes = &germlines.v_genes,
            .j_genes = &germlines.j_genes,
            .owned = false,
        };
    }

    pub fn deinit(self: *GermlineDb, allocator: Allocator) void {
        if (!self.owned) return;
        for (self.extra_strings) |s| allocator.free(s);
        allocator.free(self.extra_strings);
        for (self.extra_vseqs) |p| allocator.destroy(p);
        allocator.free(self.extra_vseqs);
        allocator.free(self.v_genes);
        allocator.free(self.j_genes);
        self.* = undefined;
    }

    /// Parse extra TSV germline records and merge them after the built-in CC0 OGRDB entries.
    pub fn loadCombinedFromSlice(allocator: Allocator, tsv_text: []const u8) !GermlineDb {
        var v_list: std.ArrayList(VGene) = .empty;
        errdefer v_list.deinit(allocator);
        var j_list: std.ArrayList(JGene) = .empty;
        errdefer j_list.deinit(allocator);
        var strings: std.ArrayList([]u8) = .empty;
        errdefer {
            for (strings.items) |s| allocator.free(s);
            strings.deinit(allocator);
        }
        var vseqs: std.ArrayList(*[104]u8) = .empty;
        errdefer {
            for (vseqs.items) |p| allocator.destroy(p);
            vseqs.deinit(allocator);
        }

        try v_list.appendSlice(allocator, &germlines.v_genes);
        try j_list.appendSlice(allocator, &germlines.j_genes);

        var lines = std.mem.splitScalar(u8, tsv_text, '\n');
        while (lines.next()) |raw_line| {
            const line = std.mem.trim(u8, raw_line, " \t\r");
            if (line.len == 0 or line[0] == '#') continue;

            var cols = std.mem.splitScalar(u8, line, '\t');
            const kind = cols.next() orelse return error.InvalidGermlineFormat;
            const name_raw = cols.next() orelse return error.InvalidGermlineFormat;
            const sp_raw = cols.next() orelse return error.InvalidGermlineFormat;
            const loc_raw = cols.next() orelse return error.InvalidGermlineFormat;
            const meta_raw = cols.next() orelse return error.InvalidGermlineFormat;
            const seq_raw = std.mem.trim(u8, cols.next() orelse return error.InvalidGermlineFormat, " \t\r");

            const species = parseSpecies(sp_raw) orelse return error.InvalidGermlineSpecies;
            const locus = parseLocus(loc_raw) orelse return error.InvalidGermlineLocus;
            const name_owned = try allocator.dupe(u8, name_raw);
            try strings.append(allocator, name_owned);

            if (std.ascii.eqlIgnoreCase(kind, "V")) {
                if (seq_raw.len != 104) return error.InvalidVGeneLength;
                const is_vhh = parseBool(meta_raw) orelse return error.InvalidGermlineMeta;
                const seq_ptr = try allocator.create([104]u8);
                for (seq_raw, 0..) |ch, i| {
                    seq_ptr[i] = std.ascii.toUpper(ch);
                }
                try vseqs.append(allocator, seq_ptr);
                try v_list.append(allocator, .{
                    .name = name_owned,
                    .species = species,
                    .locus = locus,
                    .is_vhh = is_vhh,
                    .imgt_seq = seq_ptr,
                });
            } else if (std.ascii.eqlIgnoreCase(kind, "J")) {
                if (seq_raw.len < 6) return error.InvalidJGeneLength;
                const seq_owned = try allocator.alloc(u8, seq_raw.len);
                for (seq_raw, 0..) |ch, i| {
                    seq_owned[i] = std.ascii.toUpper(ch);
                }
                try strings.append(allocator, seq_owned);
                const anchor_idx: u8 = if (std.ascii.eqlIgnoreCase(meta_raw, "auto"))
                    findJAnchor(seq_owned, locus) orelse return error.InvalidJAnchor
                else
                    std.fmt.parseInt(u8, meta_raw, 10) catch return error.InvalidJAnchor;
                if (anchor_idx >= seq_owned.len) return error.InvalidJAnchor;
                try j_list.append(allocator, .{
                    .name = name_owned,
                    .species = species,
                    .locus = locus,
                    .seq = seq_owned,
                    .anchor_idx = anchor_idx,
                });
            } else {
                return error.InvalidGermlineKind;
            }
        }

        const v_slice = try v_list.toOwnedSlice(allocator);
        errdefer allocator.free(v_slice);
        const j_slice = try j_list.toOwnedSlice(allocator);
        errdefer allocator.free(j_slice);
        const str_slice = try strings.toOwnedSlice(allocator);
        errdefer allocator.free(str_slice);
        const vs_slice = try vseqs.toOwnedSlice(allocator);

        return .{
            .v_genes = v_slice,
            .j_genes = j_slice,
            .owned = true,
            .extra_strings = str_slice,
            .extra_vseqs = vs_slice,
        };
    }

    pub fn loadCombined(allocator: Allocator, io: std.Io, path: []const u8) !GermlineDb {
        const data = try std.Io.Dir.cwd().readFileAlloc(io, path, allocator, .limited(32 * 1024 * 1024));
        defer allocator.free(data);
        return loadCombinedFromSlice(allocator, data);
    }
};

fn parseSpecies(s: []const u8) ?Species {
    if (std.ascii.eqlIgnoreCase(s, "human")) return .human;
    if (std.ascii.eqlIgnoreCase(s, "mouse")) return .mouse;
    if (std.ascii.eqlIgnoreCase(s, "alpaca")) return .alpaca;
    if (std.ascii.eqlIgnoreCase(s, "other")) return .other;
    return null;
}

fn parseLocus(s: []const u8) ?Locus {
    if (std.ascii.eqlIgnoreCase(s, "igh")) return .igh;
    if (std.ascii.eqlIgnoreCase(s, "igk")) return .igk;
    if (std.ascii.eqlIgnoreCase(s, "igl")) return .igl;
    return null;
}

fn parseBool(s: []const u8) ?bool {
    if (std.mem.eql(u8, s, "1") or std.ascii.eqlIgnoreCase(s, "true")) return true;
    if (std.mem.eql(u8, s, "0") or std.ascii.eqlIgnoreCase(s, "false")) return false;
    return null;
}

fn findJAnchor(aa: []const u8, locus: Locus) ?u8 {
    const anchor: u8 = if (locus == .igh) 'W' else 'F';
    if (aa.len < 4) return null;
    for (0..aa.len - 3) |i| {
        if (aa[i] == anchor and aa[i + 1] == 'G' and aa[i + 3] == 'G' and aa.len - i >= 8) {
            return @intCast(i);
        }
    }
    for (0..aa.len - 2) |i| {
        if (aa[i] == anchor and aa[i + 1] == 'G' and aa.len - i >= 8) {
            return @intCast(i);
        }
    }
    return null;
}

test "GermlineDb.loadCombinedFromSlice appends custom V and J entries" {
    const alloc = std.testing.allocator;
    const tsv =
        "# custom germline entries\n" ++
        "V\tcustom-vhh\talpaca\tigh\t1\tQVQLVESGG.GLVQAGGSLRLSCAASGRTF....SSYAMGWFRQAPGKEREFVAAISWS..GGSTYYADSVK.GRFTISRDNAKNTVYLQMNSLKPEDTAVYYC\n" ++
        "J\tcustom-j\talpaca\tigh\tauto\tEYDYWGQGTQVTVSS\n";
    var db = try GermlineDb.loadCombinedFromSlice(alloc, tsv);
    defer db.deinit(alloc);
    try std.testing.expectEqual(germlines.v_genes.len + 1, db.v_genes.len);
    try std.testing.expectEqual(germlines.j_genes.len + 1, db.j_genes.len);
    const lv = db.v_genes[db.v_genes.len - 1];
    try std.testing.expectEqualStrings("custom-vhh", lv.name);
    try std.testing.expect(lv.is_vhh);
    try std.testing.expectEqual(Species.alpaca, lv.species);
    const lj = db.j_genes[db.j_genes.len - 1];
    try std.testing.expectEqual(@as(u8, 4), lj.anchor_idx);
}
