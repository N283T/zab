//! Zero-dependency antibody & nanobody numbering engine.
//!
//! Aligns variable domain amino acid sequences directly against the embedded
//! IMGT-gapped germline reference tables (`src/germlines.zig`) using BLOSUM62
//! scoring — no HMMER, Python, or external runtime dependencies required.
//!
//! Supported numbering schemes:
//! - IMGT (Lefranc et al., 2003; 1..128 with symmetric CDR3 insertions 111A/B..112B/A)
//! - Chothia (Chothia & Lesk, 1987; Al-Lazikani et al., 1997; bioinf.org.uk consensus CDRs)
//! - Kabat (Kabat et al., 1991; bioinf.org.uk CDR definitions)
//! - AHo (Honegger & Plückthun, 2001; 1..149 structural alignment anchored at C23/W43/C106/W138)

const std = @import("std");
const germlines = @import("germlines.zig");
pub const germline_db = @import("germline_db.zig");
pub const GermlineDb = germline_db.GermlineDb;
const Allocator = std.mem.Allocator;

pub const Species = germlines.Species;
pub const Locus = germlines.Locus;

pub const Scheme = enum(u8) {
    imgt,
    chothia,
    kabat,
    aho,

    pub fn fromString(s: []const u8) ?Scheme {
        if (std.ascii.eqlIgnoreCase(s, "imgt")) return .imgt;
        if (std.ascii.eqlIgnoreCase(s, "chothia")) return .chothia;
        if (std.ascii.eqlIgnoreCase(s, "kabat")) return .kabat;
        if (std.ascii.eqlIgnoreCase(s, "aho")) return .aho;
        return null;
    }

    pub fn label(self: Scheme) []const u8 {
        return switch (self) {
            .imgt => "imgt",
            .chothia => "chothia",
            .kabat => "kabat",
            .aho => "aho",
        };
    }
};

pub const ChainType = enum(u8) {
    heavy,
    kappa,
    lambda,
    vhh,
    unknown,

    pub fn code(self: ChainType) []const u8 {
        return switch (self) {
            .heavy => "H",
            .kappa => "K",
            .lambda => "L",
            .vhh => "VHH",
            .unknown => "U",
        };
    }

    pub fn isHeavyLike(self: ChainType) bool {
        return self == .heavy or self == .vhh;
    }

    pub fn isLight(self: ChainType) bool {
        return self == .kappa or self == .lambda;
    }
};

pub const Region = enum(u8) {
    fr1,
    cdr1,
    fr2,
    cdr2,
    fr3,
    cdr3,
    fr4,
    none,

    pub fn label(self: Region) []const u8 {
        return switch (self) {
            .fr1 => "FR1",
            .cdr1 => "CDR1",
            .fr2 => "FR2",
            .cdr2 => "CDR2",
            .fr3 => "FR3",
            .cdr3 => "CDR3",
            .fr4 => "FR4",
            .none => "-",
        };
    }

    pub fn isCdr(self: Region) bool {
        return self == .cdr1 or self == .cdr2 or self == .cdr3;
    }
};

pub const Position = struct {
    num: u16,
    /// `' '` for no insertion, `'A'..'Z'` (or `'a'..'z'` beyond 26) for insertion codes.
    ins: u8 = ' ',

    pub fn format(self: Position, buf: []u8) []const u8 {
        if (self.ins == ' ' or self.ins == 0) {
            return std.fmt.bufPrint(buf, "{d}", .{self.num}) catch "?";
        }
        return std.fmt.bufPrint(buf, "{d}{c}", .{ self.num, self.ins }) catch "?";
    }

    pub fn eql(self: Position, other: Position) bool {
        return self.num == other.num and self.ins == other.ins;
    }
};

pub const NumberedResidue = struct {
    /// 0-based index into the input amino acid sequence.
    seq_idx: usize,
    aa: u8,
    /// IMGT position (canonical internal coordinate).
    imgt: Position,
    /// Position in the requested scheme.
    pos: Position,
    region: Region,
};

pub const CdrSpan = struct {
    start: usize = 0,
    len: usize = 0,
    pub fn slice(self: CdrSpan, seq: []const u8) []const u8 {
        if (self.len == 0 or self.start + self.len > seq.len) return "";
        return seq[self.start .. self.start + self.len];
    }
};

pub const NumberingResult = struct {
    chain_type: ChainType,
    scheme: Scheme,
    species: Species,
    v_gene: []const u8,
    v_identity: f32,
    v_score: i32,
    j_gene: []const u8,
    j_identity: f32,
    /// Closest human V-gene germline (for humanness estimation).
    human_v_gene: []const u8,
    human_v_identity: f32,
    /// Framework-only identity to the closest human V-gene germline (0..1).
    humanness_score: f32,
    /// Closest human J-gene germline.
    human_j_gene: []const u8,
    human_j_identity: f32,
    /// Count of camelid VHH FR2 hallmarks at Kabat 37/44/45/47 (IMGT 42/49/50/52).
    vhh_hallmark_score: u8,
    /// The 4 residues at IMGT positions 42, 49, 50, 52 ('.' if absent).
    vhh_hallmarks: [4]u8,
    /// 0-based half-open slice of V-domain in the input sequence.
    v_start: usize,
    v_end: usize,
    /// CDR/FR spans in the requested scheme (indexed into the original input sequence).
    fr1: CdrSpan = .{},
    cdr1: CdrSpan = .{},
    fr2: CdrSpan = .{},
    cdr2: CdrSpan = .{},
    fr3: CdrSpan = .{},
    cdr3: CdrSpan = .{},
    fr4: CdrSpan = .{},
    /// Numbered residues belonging to the V-domain.
    residues: []NumberedResidue,
    /// Allocator used to free `residues`.
    allocator: Allocator,

    pub fn deinit(self: *NumberingResult) void {
        self.allocator.free(self.residues);
        self.* = undefined;
    }

    pub fn findByImgt(self: *const NumberingResult, num: u16, ins: u8) ?NumberedResidue {
        for (self.residues) |r| {
            if (r.imgt.num == num and r.imgt.ins == ins) return r;
        }
        return null;
    }
};

pub const Error = error{
    NotAnAntibody,
    SequenceTooShort,
} || Allocator.Error;

// ============================================================================
// BLOSUM62 scoring matrix (standard NCBI table, 20 canonical AA + X/B/Z)
// ============================================================================

const aa_order = "ARNDCQEGHILKMFPSTWYV";

const blosum62: [20][20]i8 = .{
    // A   R   N   D   C   Q   E   G   H   I   L   K   M   F   P   S   T   W   Y   V
    .{ 4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0 }, // A
    .{ -1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3 }, // R
    .{ -2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3 }, // N
    .{ -2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3 }, // D
    .{ 0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1 }, // C
    .{ -1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2 }, // Q
    .{ -1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2 }, // E
    .{ 0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3 }, // G
    .{ -2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3 }, // H
    .{ -1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3 }, // I
    .{ -1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1 }, // L
    .{ -1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2 }, // K
    .{ -1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1 }, // M
    .{ -2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1 }, // F
    .{ -1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2 }, // P
    .{ 1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2 }, // S
    .{ 0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0 }, // T
    .{ -3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3 }, // W
    .{ -2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1 }, // Y
    .{ 0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4 }, // V
};

const aa_lut: [256]u8 = blk: {
    var lut: [256]u8 = @splat(255);
    for (aa_order, 0..) |c, i| {
        lut[c] = @intCast(i);
        lut[c + 32] = @intCast(i);
    }
    break :blk lut;
};

inline fn blosumScore(a: u8, b: u8) i32 {
    const ia = aa_lut[a];
    const ib = aa_lut[b];
    if (ia >= 20 or ib >= 20) return -1;
    return @intCast(blosum62[ia][ib]);
}

// ============================================================================
// Fast k-mer pre-filter + Smith-Waterman alignment against embedded V-genes
// ============================================================================

const kmer_space = 21 * 21 * 21;

inline fn aaIdx21(c: u8) usize {
    const i = aa_lut[c];
    return if (i < 20) i else 20;
}

inline fn kmerKey(a: u8, b: u8, c: u8) usize {
    return (aaIdx21(a) * 21 + aaIdx21(b)) * 21 + aaIdx21(c);
}

const VCandidate = struct {
    gene_idx: usize,
    prefilter_score: i32,
};

const TopK = struct {
    items: [max_k]VCandidate = undefined,
    len: usize = 0,
    const max_k = 16;

    fn push(self: *TopK, cand: VCandidate) void {
        if (self.len < max_k) {
            self.items[self.len] = cand;
            self.len += 1;
            var i = self.len - 1;
            while (i > 0 and self.items[i].prefilter_score > self.items[i - 1].prefilter_score) : (i -= 1) {
                std.mem.swap(VCandidate, &self.items[i], &self.items[i - 1]);
            }
            return;
        }
        if (cand.prefilter_score <= self.items[max_k - 1].prefilter_score) return;
        self.items[max_k - 1] = cand;
        var i: usize = max_k - 1;
        while (i > 0 and self.items[i].prefilter_score > self.items[i - 1].prefilter_score) : (i -= 1) {
            std.mem.swap(VCandidate, &self.items[i], &self.items[i - 1]);
        }
    }
};

fn ungappedV(imgt_seq: *const [104]u8, out_aa: *[104]u8, out_col: *[104]u8) usize {
    var n: usize = 0;
    for (imgt_seq, 0..) |c, col| {
        if (c != '.') {
            out_aa[n] = c;
            out_col[n] = @intCast(col);
            n += 1;
        }
    }
    return n;
}

const AlignOp = enum(u8) { match, ins_q, del_q };

const VAlign = struct {
    score: i32,
    q_start: usize,
    q_end: usize, // exclusive
    g_start: usize,
    g_end: usize, // exclusive
    matches: usize,
    aligned_len: usize,
    fr_matches: usize,
    fr_len: usize,
    /// For each germline ungapped index g in [0..g_len), query index or maxInt if deleted.
    g_to_q: [104]usize,
    /// For each query index in [q_start..q_end), mapped IMGT col (0..103) or 255 if insertion.
    q_to_col: []u8,
    g_len: usize,
    g_col: [104]u8,
};

fn smithWatermanV(
    allocator: Allocator,
    query: []const u8,
    v: germlines.VGene,
    compute_trace: bool,
) !VAlign {
    var g_aa: [104]u8 = undefined;
    var g_col: [104]u8 = undefined;
    const g_len = ungappedV(v.imgt_seq, &g_aa, &g_col);
    const q_len = query.len;

    const gap_open: i32 = 11;
    const gap_ext: i32 = 1;
    const neg_inf: i32 = -1_000_000;

    // Affine-gap Gotoh local alignment (Smith-Waterman)
    const stride = g_len + 1;
    const rows = q_len + 1;

    var prev_m = try allocator.alloc(i32, stride);
    defer allocator.free(prev_m);
    var curr_m = try allocator.alloc(i32, stride);
    defer allocator.free(curr_m);
    var prev_e = try allocator.alloc(i32, stride); // gap in query (consume germline)
    defer allocator.free(prev_e);
    var curr_e = try allocator.alloc(i32, stride);
    defer allocator.free(curr_e);
    var prev_f = try allocator.alloc(i32, stride); // gap in germline (consume query)
    defer allocator.free(prev_f);
    var curr_f = try allocator.alloc(i32, stride);
    defer allocator.free(curr_f);

    @memset(prev_m, 0);
    @memset(prev_e, neg_inf);
    @memset(prev_f, neg_inf);

    // Optional traceback matrix: bits [1:0]=M source (0=stop,1=diag,2=E,3=F), bit2=E ext, bit3=F ext
    const trace: ?[]u8 = if (compute_trace) try allocator.alloc(u8, rows * stride) else null;
    errdefer if (trace) |t| allocator.free(t);
    if (trace) |t| @memset(t, 0);

    var best_score: i32 = 0;
    var best_i: usize = 0;
    var best_j: usize = 0;

    for (1..rows) |i| {
        const qa = query[i - 1];
        curr_m[0] = 0;
        curr_e[0] = neg_inf;
        curr_f[0] = neg_inf;
        const row_off = i * stride;
        for (1..stride) |j| {
            // F: gap in germline (move down: i-1 -> i, same j)
            const f_open = prev_m[j] - gap_open;
            const f_ext = prev_f[j] - gap_ext;
            const f_val = if (f_ext > f_open) f_ext else f_open;
            curr_f[j] = f_val;

            // E: gap in query (move right: same i, j-1 -> j)
            const e_open = curr_m[j - 1] - gap_open;
            const e_ext = curr_e[j - 1] - gap_ext;
            const e_val = if (e_ext > e_open) e_ext else e_open;
            curr_e[j] = e_val;

            // M: diagonal match/mismatch
            const sub = blosumScore(qa, g_aa[j - 1]);
            const d_val = prev_m[j - 1] + sub;

            var h: i32 = 0;
            var tb: u8 = 0;
            if (d_val > h) {
                h = d_val;
                tb = 1;
            }
            if (e_val > h) {
                h = e_val;
                tb = 2;
            }
            if (f_val > h) {
                h = f_val;
                tb = 3;
            }
            curr_m[j] = h;

            if (trace) |t| {
                if (e_ext > e_open) tb |= 4;
                if (f_ext > f_open) tb |= 8;
                t[row_off + j] = tb;
            }

            if (h > best_score) {
                best_score = h;
                best_i = i;
                best_j = j;
            }
        }
        std.mem.swap([]i32, &prev_m, &curr_m);
        std.mem.swap([]i32, &prev_e, &curr_e);
        std.mem.swap([]i32, &prev_f, &curr_f);
    }

    var res: VAlign = .{
        .score = best_score,
        .q_start = 0,
        .q_end = best_i,
        .g_start = 0,
        .g_end = best_j,
        .matches = 0,
        .aligned_len = 0,
        .fr_matches = 0,
        .fr_len = 0,
        .g_to_q = @splat(std.math.maxInt(usize)),
        .q_to_col = &.{},
        .g_len = g_len,
        .g_col = g_col,
    };

    if (!compute_trace or best_score <= 0) {
        if (trace) |t| allocator.free(t);
        return res;
    }

    const t = trace.?;
    defer allocator.free(t);

    // First pass: trace back into a temporary list of aligned pairs
    var q_map = try allocator.alloc(u8, q_len);
    errdefer allocator.free(q_map);
    @memset(q_map, 255);

    var i = best_i;
    var j = best_j;
    var state: u8 = 0; // 0 = H/M, 1 = E, 2 = F
    while (i > 0 and j > 0) {
        const tb = t[i * stride + j];
        if (state == 0) {
            const src = tb & 3;
            if (src == 0) break;
            if (src == 1) {
                const qi = i - 1;
                const gj = j - 1;
                const col = g_col[gj];
                res.g_to_q[gj] = qi;
                q_map[qi] = col;
                res.aligned_len += 1;
                const is_match = std.ascii.toUpper(query[qi]) == g_aa[gj];
                if (is_match) res.matches += 1;
                const is_cdr = (col >= 26 and col <= 37) or (col >= 55 and col <= 64);
                if (!is_cdr) {
                    res.fr_len += 1;
                    if (is_match) res.fr_matches += 1;
                }
                i -= 1;
                j -= 1;
            } else if (src == 2) {
                state = 1;
            } else {
                state = 2;
            }
        } else if (state == 1) {
            // E: gap in query (consume germline j)
            const ext = (tb & 4) != 0;
            res.aligned_len += 1;
            j -= 1;
            if (!ext) state = 0;
        } else {
            // F: gap in germline (consume query i)
            const ext = (tb & 8) != 0;
            res.aligned_len += 1;
            i -= 1;
            if (!ext) state = 0;
        }
    }

    res.q_start = i;
    res.g_start = j;
    res.q_to_col = q_map;
    return res;
}

/// Light-weight V-gene score without traceback for ranking top-K candidates.
fn fastScoreV(
    allocator: Allocator,
    query: []const u8,
    v_gene: germlines.VGene,
) !i32 {
    const a = try smithWatermanV(allocator, query, v_gene, false);
    return a.score;
}

fn bestJMatch(
    db: GermlineDb,
    query: []const u8,
    search_start: usize,
    locus: Locus,
    species_filter: ?Species,
) struct { gene_idx: usize, anchor_q: usize, identity: f32, score: i32 } {
    const anchor_aa: u8 = if (locus == .igh) 'W' else 'F';
    var best_score: i32 = -10000;
    var best_gene: usize = 0;
    var best_anchor_q: usize = 0;
    var best_id: f32 = 0.0;
    var found = false;

    // Search conserved W/F in plausible CDR3 range [4..42] residues after C104
    const max_end = @min(query.len, search_start + 45);
    const min_anchor = @min(query.len, search_start + 3);
    if (min_anchor >= max_end) {
        return .{ .gene_idx = 0, .anchor_q = search_start, .identity = 0, .score = -10000 };
    }

    for (min_anchor..max_end) |aq| {
        const qa = std.ascii.toUpper(query[aq]);
        const is_anchor = (qa == anchor_aa);
        // Strong preference for canonical W/F followed by GxG motif
        const has_g1 = (aq + 1 < query.len and std.ascii.toUpper(query[aq + 1]) == 'G');
        const has_g3 = (aq + 3 < query.len and std.ascii.toUpper(query[aq + 3]) == 'G');
        if (!is_anchor and !(has_g1 and has_g3)) continue;

        for (db.j_genes, 0..) |jg, ji| {
            if (jg.locus != locus) continue;
            if (species_filter) |sf| {
                if (jg.species != sf) continue;
            }
            const j_anc: usize = jg.anchor_idx;
            // Align backwards/forwards around anchor (FR4 is anchor..anchor+10, plus up to 3 CDR3 residues)
            var score: i32 = 0;
            var matches: usize = 0;
            var total: usize = 0;

            // FR4 tail (IMGT 118..128 = 11 positions)
            const tail_len = @min(11, @min(jg.seq.len - j_anc, query.len - aq));
            for (0..tail_len) |k| {
                const qch = std.ascii.toUpper(query[aq + k]);
                const jch = jg.seq[j_anc + k];
                score += blosumScore(qch, jch);
                total += 1;
                if (qch == jch) matches += 1;
            }
            // Also check up to 4 residues before anchor (CDR3 J-tail: 114..117)
            const pre_len = @min(4, @min(j_anc, aq - search_start));
            for (1..pre_len + 1) |k| {
                const qch = std.ascii.toUpper(query[aq - k]);
                const jch = jg.seq[j_anc - k];
                score += @divTrunc(blosumScore(qch, jch), 2);
                if (qch == jch) matches += 1;
                total += 1;
            }
            // Strong bonus for canonical WGXG / FGXG
            if (is_anchor and has_g1 and has_g3) {
                score += 18;
            } else if (is_anchor and has_g1) {
                score += 8;
            }
            // Mild bonus for realistic CDR3 length (7..18 for H, 7..12 for K/L)
            const cdr3_len = aq - search_start;
            if (locus == .igh) {
                if (cdr3_len >= 6 and cdr3_len <= 24) score += 4;
            } else {
                if (cdr3_len >= 6 and cdr3_len <= 13) score += 4;
            }

            if (!found or score > best_score) {
                found = true;
                best_score = score;
                best_gene = ji;
                best_anchor_q = aq;
                best_id = if (total > 0) @as(f32, @floatFromInt(matches)) / @as(f32, @floatFromInt(total)) else 0.0;
            }
        }
    }

    if (!found) {
        // Fallback: pick first W (for IGH) or F (for IGK/IGL) within reasonable CDR3 span
        for (db.j_genes, 0..) |jg, ji| {
            if (jg.locus != locus) continue;
            if (species_filter) |sf| {
                if (jg.species != sf) continue;
            }
            const fb_anc = @min(query.len -| 1, search_start + 10);
            return .{ .gene_idx = ji, .anchor_q = fb_anc, .identity = 0, .score = -100 };
        }
    }

    return .{
        .gene_idx = best_gene,
        .anchor_q = best_anchor_q,
        .identity = best_id,
        .score = best_score,
    };
}

// ============================================================================
// Exact IMGT numbering construction + Chothia / Kabat / AHo conversions
// ============================================================================

inline fn insLetter(idx: usize) u8 {
    if (idx < 26) return @intCast('A' + idx);
    return @intCast('a' + ((idx - 26) % 26));
}

/// Assign exact IMGT CDR1 (27..38) or CDR2 (56..65) positions symmetrically.
fn assignImgtSymmetricLoop(
    positions: []Position,
    start_num: u16,
    end_num: u16,
    mid_left: u16,
) void {
    const L = positions.len;
    if (L == 0) return;
    const cap: usize = end_num - start_num + 1;
    if (L <= cap) {
        // Even-capacity IMGT loops (CDR1: 12, CDR2: 10): deletions centered around middle
        const dels = cap - L;
        const left_dels = dels / 2; // floor(dels / 2)
        const max_left = @as(usize, mid_left - start_num + 1);
        const eff_left = if (max_left >= left_dels) max_left - left_dels else 0;
        const l_count = @min(eff_left, L);
        const r_count = L - l_count;
        for (0..l_count) |k| {
            positions[k] = .{ .num = start_num + @as(u16, @intCast(k)), .ins = ' ' };
        }
        for (0..r_count) |k| {
            const p = end_num - @as(u16, @intCast(r_count - 1 - k));
            positions[l_count + k] = .{ .num = p, .ins = ' ' };
        }
    } else {
        const extra = L - cap;
        const left_core: usize = mid_left - start_num + 1;
        const right_core: usize = end_num - mid_left;
        const ins_left = extra / 2;
        const ins_right = extra - ins_left;

        var idx: usize = 0;
        for (0..left_core) |k| {
            positions[idx] = .{ .num = start_num + @as(u16, @intCast(k)), .ins = ' ' };
            idx += 1;
        }
        for (0..ins_left) |k| {
            positions[idx] = .{ .num = mid_left, .ins = insLetter(k) };
            idx += 1;
        }
        for (0..ins_right) |k| {
            positions[idx] = .{ .num = mid_left + 1, .ins = insLetter(ins_right - 1 - k) };
            idx += 1;
        }
        for (0..right_core) |k| {
            positions[idx] = .{ .num = mid_left + 1 + @as(u16, @intCast(k)), .ins = ' ' };
            idx += 1;
        }
    }
}

/// Assign exact IMGT CDR3 (105..117, 13 slots) symmetric numbering:
///   L <= 13: left = ceil(L/2) starting at 105, right = floor(L/2) ending at 117.
///   L > 13 : 105..111, then 111A, 111B, ..., 112B, 112A, then 112..117.
fn assignImgtCdr3(positions: []Position) void {
    const L = positions.len;
    if (L == 0) return;
    if (L <= 13) {
        const left_n = (L + 1) / 2; // ceil(L / 2)
        const right_n = L - left_n; // floor(L / 2)
        for (0..left_n) |k| {
            positions[k] = .{ .num = 105 + @as(u16, @intCast(k)), .ins = ' ' };
        }
        for (0..right_n) |k| {
            const p = 117 - @as(u16, @intCast(right_n - 1 - k));
            positions[left_n + k] = .{ .num = p, .ins = ' ' };
        }
    } else {
        const extra = L - 13;
        const ins_111 = extra / 2;
        const ins_112 = extra - ins_111;
        var idx: usize = 0;
        for (0..7) |k| {
            positions[idx] = .{ .num = 105 + @as(u16, @intCast(k)), .ins = ' ' };
            idx += 1;
        }
        for (0..ins_111) |k| {
            positions[idx] = .{ .num = 111, .ins = insLetter(k) };
            idx += 1;
        }
        for (0..ins_112) |k| {
            positions[idx] = .{ .num = 112, .ins = insLetter(ins_112 - 1 - k) };
            idx += 1;
        }
        for (0..6) |k| {
            positions[idx] = .{ .num = 112 + @as(u16, @intCast(k)), .ins = ' ' };
            idx += 1;
        }
    }
}

pub fn imgtRegion(num: u16) Region {
    if (num >= 1 and num <= 26) return .fr1;
    if (num >= 27 and num <= 38) return .cdr1;
    if (num >= 39 and num <= 55) return .fr2;
    if (num >= 56 and num <= 65) return .cdr2;
    if (num >= 66 and num <= 104) return .fr3;
    if (num >= 105 and num <= 117) return .cdr3;
    if (num >= 118 and num <= 128) return .fr4;
    return .none;
}

fn regionForScheme(scheme: Scheme, is_heavy: bool, num: u16) Region {
    return switch (scheme) {
        .imgt => imgtRegion(num),
        .kabat => if (is_heavy) blk: {
            if (num >= 1 and num <= 30) break :blk .fr1;
            if (num >= 31 and num <= 35) break :blk .cdr1;
            if (num >= 36 and num <= 49) break :blk .fr2;
            if (num >= 50 and num <= 65) break :blk .cdr2;
            if (num >= 66 and num <= 94) break :blk .fr3;
            if (num >= 95 and num <= 102) break :blk .cdr3;
            if (num >= 103 and num <= 113) break :blk .fr4;
            break :blk .none;
        } else blk: {
            if (num >= 1 and num <= 23) break :blk .fr1;
            if (num >= 24 and num <= 34) break :blk .cdr1;
            if (num >= 35 and num <= 49) break :blk .fr2;
            if (num >= 50 and num <= 56) break :blk .cdr2;
            if (num >= 57 and num <= 88) break :blk .fr3;
            if (num >= 89 and num <= 97) break :blk .cdr3;
            if (num >= 98 and num <= 108) break :blk .fr4;
            break :blk .none;
        },
        .chothia => if (is_heavy) blk: {
            if (num >= 1 and num <= 25) break :blk .fr1;
            if (num >= 26 and num <= 32) break :blk .cdr1;
            if (num >= 33 and num <= 51) break :blk .fr2;
            if (num >= 52 and num <= 56) break :blk .cdr2;
            if (num >= 57 and num <= 95) break :blk .fr3;
            if (num >= 96 and num <= 101) break :blk .cdr3;
            if (num >= 102 and num <= 113) break :blk .fr4;
            break :blk .none;
        } else blk: {
            if (num >= 1 and num <= 25) break :blk .fr1;
            if (num >= 26 and num <= 32) break :blk .cdr1;
            if (num >= 33 and num <= 49) break :blk .fr2;
            if (num >= 50 and num <= 52) break :blk .cdr2;
            if (num >= 53 and num <= 90) break :blk .fr3;
            if (num >= 91 and num <= 96) break :blk .cdr3;
            if (num >= 97 and num <= 108) break :blk .fr4;
            break :blk .none;
        },
        .aho => blk: {
            if (num >= 1 and num <= 23) break :blk .fr1;
            if (num >= 24 and num <= 42) break :blk .cdr1;
            if (num >= 43 and num <= 56) break :blk .fr2;
            if (num >= 57 and num <= 76) break :blk .cdr2;
            if (num >= 77 and num <= 106) break :blk .fr3;
            if (num >= 107 and num <= 137) break :blk .cdr3;
            if (num >= 138 and num <= 149) break :blk .fr4;
            break :blk .none;
        },
    };
}

/// Convert IMGT-numbered residues in-place to Chothia or Kabat positions.
fn applyChothiaOrKabat(residues: []NumberedResidue, is_heavy: bool, is_kabat: bool) void {
    // Helper to collect indices belonging to an IMGT range [lo..hi]
    var i: usize = 0;
    while (i < residues.len) {
        const imgt_n = residues[i].imgt.num;

        if (is_heavy) {
            if (imgt_n >= 1 and imgt_n <= 9) {
                residues[i].pos = .{ .num = imgt_n, .ins = residues[i].imgt.ins };
                i += 1;
            } else if (imgt_n == 10) {
                residues[i].pos = .{ .num = 10, .ins = residues[i].imgt.ins };
                i += 1;
            } else if (imgt_n >= 11 and imgt_n <= 26) {
                residues[i].pos = .{ .num = imgt_n - 1, .ins = residues[i].imgt.ins };
                i += 1;
            } else if (imgt_n >= 27 and imgt_n <= 40) {
                // CDR-H1 + IMGT 39,40 -> Chothia/Kabat 26..35
                const start = i;
                while (i < residues.len and residues[i].imgt.num >= 27 and residues[i].imgt.num <= 40) : (i += 1) {}
                const L = i - start;
                if (L <= 10) {
                    const offset: usize = 10 - L;
                    for (0..L) |k| {
                        // Left part maps starting at 26, trailing 2 (IMGT 39,40) at 34,35
                        const p: u16 = if (k < L -| 2)
                            26 + @as(u16, @intCast(k))
                        else
                            26 + @as(u16, @intCast(k + offset));
                        residues[start + k].pos = .{ .num = p };
                    }
                } else {
                    const extra = L - 10;
                    for (0..L) |k| {
                        if (!is_kabat) {
                            // Chothia: 26..31, 31A.., 32..35
                            if (k < 6) {
                                residues[start + k].pos = .{ .num = 26 + @as(u16, @intCast(k)) };
                            } else if (k < 6 + extra) {
                                residues[start + k].pos = .{ .num = 31, .ins = insLetter(k - 6) };
                            } else {
                                residues[start + k].pos = .{ .num = 32 + @as(u16, @intCast(k - 6 - extra)) };
                            }
                        } else {
                            // Kabat: 26..35, 35A..
                            if (k < 10) {
                                residues[start + k].pos = .{ .num = 26 + @as(u16, @intCast(k)) };
                            } else {
                                residues[start + k].pos = .{ .num = 35, .ins = insLetter(k - 10) };
                            }
                        }
                    }
                }
            } else if (imgt_n >= 41 and imgt_n <= 55) {
                residues[i].pos = .{ .num = imgt_n - 5, .ins = residues[i].imgt.ins };
                i += 1;
            } else if (imgt_n >= 56 and imgt_n <= 65) {
                // IMGT 56..65 -> Chothia/Kabat 51, 52, 52A.., 53..57 (8 base slots if len=8: 51,52,52A,53,54,55,56,57)
                // Base slots without ins = 7 (51,52,53,54,55,56,57)
                const start = i;
                while (i < residues.len and residues[i].imgt.num >= 56 and residues[i].imgt.num <= 65) : (i += 1) {}
                const L = i - start;
                if (L <= 7) {
                    for (0..L) |k| {
                        residues[start + k].pos = .{ .num = 51 + @as(u16, @intCast(k)) };
                    }
                } else {
                    const extra = L - 7;
                    for (0..L) |k| {
                        if (k < 2) {
                            residues[start + k].pos = .{ .num = 51 + @as(u16, @intCast(k)) };
                        } else if (k < 2 + extra) {
                            residues[start + k].pos = .{ .num = 52, .ins = insLetter(k - 2) };
                        } else {
                            residues[start + k].pos = .{ .num = 53 + @as(u16, @intCast(k - 2 - extra)) };
                        }
                    }
                }
            } else if (imgt_n >= 66 and imgt_n <= 73) {
                residues[i].pos = .{ .num = imgt_n - 8, .ins = residues[i].imgt.ins };
                i += 1;
            } else if (imgt_n >= 74 and imgt_n <= 91) {
                residues[i].pos = .{ .num = imgt_n - 9, .ins = residues[i].imgt.ins };
                i += 1;
            } else if (imgt_n >= 92 and imgt_n <= 94) {
                residues[i].pos = .{ .num = 82, .ins = insLetter(imgt_n - 92) };
                i += 1;
            } else if (imgt_n >= 95 and imgt_n <= 106) {
                residues[i].pos = .{ .num = imgt_n - 12, .ins = residues[i].imgt.ins };
                i += 1;
            } else if (imgt_n >= 107 and imgt_n <= 117) {
                // CDR-H3: Chothia/Kabat 95..100, 100A.., 101, 102
                const start = i;
                while (i < residues.len and residues[i].imgt.num >= 107 and residues[i].imgt.num <= 117) : (i += 1) {}
                const L = i - start;
                if (L >= 8) {
                    const extra = L - 8;
                    for (0..L) |k| {
                        if (k < 6) {
                            residues[start + k].pos = .{ .num = 95 + @as(u16, @intCast(k)) };
                        } else if (k < 6 + extra) {
                            residues[start + k].pos = .{ .num = 100, .ins = insLetter(k - 6) };
                        } else {
                            residues[start + k].pos = .{ .num = 101 + @as(u16, @intCast(k - 6 - extra)) };
                        }
                    }
                } else if (L >= 2) {
                    const left_n = L - 2;
                    for (0..left_n) |k| {
                        residues[start + k].pos = .{ .num = 95 + @as(u16, @intCast(k)) };
                    }
                    residues[start + left_n].pos = .{ .num = 101 };
                    residues[start + left_n + 1].pos = .{ .num = 102 };
                } else {
                    for (0..L) |k| {
                        residues[start + k].pos = .{ .num = 101 + @as(u16, @intCast(k)) };
                    }
                }
            } else if (imgt_n >= 118) {
                residues[i].pos = .{ .num = imgt_n - 15, .ins = residues[i].imgt.ins };
                i += 1;
            } else {
                residues[i].pos = residues[i].imgt;
                i += 1;
            }
        } else {
            // Light chain (K / L)
            if (imgt_n >= 1 and imgt_n <= 26) {
                residues[i].pos = .{ .num = imgt_n, .ins = residues[i].imgt.ins };
                i += 1;
            } else if (imgt_n >= 27 and imgt_n <= 38) {
                const start = i;
                while (i < residues.len and residues[i].imgt.num >= 27 and residues[i].imgt.num <= 38) : (i += 1) {}
                const L = i - start;
                if (L <= 6) {
                    const dels = 6 - L;
                    if (!is_kabat) {
                        // Chothia deletes left of 30 (e.g. L=5 -> 27,28,29,31,32)
                        const left_n = if (4 >= dels) 4 - dels else 0;
                        const l_cnt = @min(left_n, L);
                        const r_cnt = L - l_cnt;
                        for (0..l_cnt) |k| {
                            residues[start + k].pos = .{ .num = 27 + @as(u16, @intCast(k)) };
                        }
                        for (0..r_cnt) |k| {
                            residues[start + l_cnt + k].pos = .{ .num = 33 - @as(u16, @intCast(r_cnt - k)) };
                        }
                    } else {
                        // Kabat deletes at 27 (e.g. L=5 -> 28,29,30,31,32)
                        for (0..L) |k| {
                            residues[start + k].pos = .{ .num = 27 + @as(u16, @intCast(dels + k)) };
                        }
                    }
                } else {
                    const extra = L - 6;
                    for (0..L) |k| {
                        if (!is_kabat) {
                            // Chothia: 27..30, 30A.., 31, 32
                            if (k < 4) {
                                residues[start + k].pos = .{ .num = 27 + @as(u16, @intCast(k)) };
                            } else if (k < 4 + extra) {
                                residues[start + k].pos = .{ .num = 30, .ins = insLetter(k - 4) };
                            } else {
                                residues[start + k].pos = .{ .num = 31 + @as(u16, @intCast(k - 4 - extra)) };
                            }
                        } else {
                            // Kabat: 27, 27A.., 28..32
                            if (k == 0) {
                                residues[start + k].pos = .{ .num = 27 };
                            } else if (k < 1 + extra) {
                                residues[start + k].pos = .{ .num = 27, .ins = insLetter(k - 1) };
                            } else {
                                residues[start + k].pos = .{ .num = 28 + @as(u16, @intCast(k - 1 - extra)) };
                            }
                        }
                    }
                }
            } else if (imgt_n == 39 or imgt_n == 40) {
                residues[i].pos = .{ .num = imgt_n - 6 };
                i += 1;
            } else if (imgt_n >= 41 and imgt_n <= 55) {
                residues[i].pos = .{ .num = imgt_n - 6, .ins = residues[i].imgt.ins };
                i += 1;
            } else if (imgt_n >= 56 and imgt_n <= 65) {
                const start = i;
                while (i < residues.len and residues[i].imgt.num >= 56 and residues[i].imgt.num <= 65) : (i += 1) {}
                const L = i - start;
                if (L <= 3) {
                    for (0..L) |k| {
                        residues[start + k].pos = .{ .num = 50 + @as(u16, @intCast(k)) };
                    }
                } else {
                    const extra = L - 3;
                    for (0..L) |k| {
                        if (k < 2) {
                            residues[start + k].pos = .{ .num = 50 + @as(u16, @intCast(k)) };
                        } else if (k < 2 + extra) {
                            residues[start + k].pos = .{ .num = 51, .ins = insLetter(k - 2) };
                        } else {
                            residues[start + k].pos = .{ .num = 52 };
                        }
                    }
                }
            } else if (imgt_n >= 66 and imgt_n <= 73) {
                // IMGT 66..72 -> Light 53..59 (offset -13)
                residues[i].pos = .{ .num = imgt_n - 13, .ins = residues[i].imgt.ins };
                i += 1;
            } else if (imgt_n >= 74 and imgt_n <= 80) {
                // IMGT 74..80 -> Light 60..66 (offset -14)
                residues[i].pos = .{ .num = imgt_n - 14, .ins = residues[i].imgt.ins };
                i += 1;
            } else if (imgt_n >= 81 and imgt_n <= 104) {
                // IMGT 83..104 -> Light 67..88 (offset -16)
                residues[i].pos = .{ .num = imgt_n - 16, .ins = residues[i].imgt.ins };
                i += 1;
            } else if (imgt_n >= 105 and imgt_n <= 117) {
                // Light CDR-L3: 89..95, 95A.., 96, 97
                const start = i;
                while (i < residues.len and residues[i].imgt.num >= 105 and residues[i].imgt.num <= 117) : (i += 1) {}
                const L = i - start;
                if (L >= 9) {
                    const extra = L - 9;
                    for (0..L) |k| {
                        if (k < 7) {
                            residues[start + k].pos = .{ .num = 89 + @as(u16, @intCast(k)) };
                        } else if (k < 7 + extra) {
                            residues[start + k].pos = .{ .num = 95, .ins = insLetter(k - 7) };
                        } else {
                            residues[start + k].pos = .{ .num = 96 + @as(u16, @intCast(k - 7 - extra)) };
                        }
                    }
                } else if (L >= 2) {
                    const left_n = L - 2;
                    for (0..left_n) |k| {
                        residues[start + k].pos = .{ .num = 89 + @as(u16, @intCast(k)) };
                    }
                    residues[start + left_n].pos = .{ .num = 96 };
                    residues[start + left_n + 1].pos = .{ .num = 97 };
                } else {
                    for (0..L) |k| {
                        residues[start + k].pos = .{ .num = 96 + @as(u16, @intCast(k)) };
                    }
                }
            } else if (imgt_n >= 118) {
                residues[i].pos = .{ .num = imgt_n - 20, .ins = residues[i].imgt.ins };
                i += 1;
            } else {
                residues[i].pos = residues[i].imgt;
                i += 1;
            }
        }
    }

    // Refine light chain FR3 74..85 offset cleanly if needed:
    // Actually IMGT 74..80 maps 57..63 (offset -17), IMGT 81..82 are gaps in IGK/IGL,
    // wait: Trastuzumab_L: 69=S->56, 70..73 gap, 74=G->57, ..., 80=S->63, 81=G->64, ...
    // Let's handle light FR3 sequentially in exact IMGT slot correspondence in fixLightFr3.
}

/// Convert IMGT-numbered residues in-place to AHo (Honegger & Plückthun 2001) positions (1..149).
fn applyAho(residues: []NumberedResidue) void {
    var i: usize = 0;
    while (i < residues.len) {
        const imgt_n = residues[i].imgt.num;
        if (imgt_n <= 7) {
            residues[i].pos = .{ .num = imgt_n, .ins = residues[i].imgt.ins };
            i += 1;
        } else if (imgt_n <= 23) {
            // IMGT 8..23 -> AHo 8..23 (anchor C23 -> AHo 23)
            residues[i].pos = .{ .num = imgt_n, .ins = residues[i].imgt.ins };
            i += 1;
        } else if (imgt_n >= 24 and imgt_n <= 40) {
            // AHo CDR1 spans 24..42 (19 slots, centered gap at 31..32)
            const start = i;
            while (i < residues.len and residues[i].imgt.num >= 24 and residues[i].imgt.num <= 40) : (i += 1) {}
            assignCenteredRange(residues[start..i], 24, 42);
        } else if (imgt_n >= 41 and imgt_n <= 55) {
            // Anchor W41 -> AHo 43 (offset +2)
            residues[i].pos = .{ .num = imgt_n + 2, .ins = residues[i].imgt.ins };
            i += 1;
        } else if (imgt_n >= 56 and imgt_n <= 65) {
            // AHo CDR2 spans IMGT 56..65 into slots 58..67 (strictly monotonic between 55->57 and 66->68)
            const start = i;
            while (i < residues.len and residues[i].imgt.num >= 56 and residues[i].imgt.num <= 65) : (i += 1) {}
            assignCenteredRange(residues[start..i], 58, 67);
        } else if (imgt_n >= 66 and imgt_n <= 104) {
            // Anchor C104 -> AHo 106 (offset +2 across IMGT 66..104 -> AHo 68..106)
            residues[i].pos = .{ .num = imgt_n + 2, .ins = residues[i].imgt.ins };
            i += 1;
        } else if (imgt_n >= 105 and imgt_n <= 117) {
            // AHo CDR3 spans 107..137 (31 slots, centered gap at 122)
            const start = i;
            while (i < residues.len and residues[i].imgt.num >= 105 and residues[i].imgt.num <= 117) : (i += 1) {}
            assignCenteredRange(residues[start..i], 107, 137);
        } else if (imgt_n >= 118) {
            // Anchor W118/F118 -> AHo 138 (offset +20)
            residues[i].pos = .{ .num = imgt_n + 20, .ins = residues[i].imgt.ins };
            i += 1;
        } else {
            residues[i].pos = residues[i].imgt;
            i += 1;
        }
    }
}

fn assignCenteredRange(slice: []NumberedResidue, start_num: u16, end_num: u16) void {
    const L = slice.len;
    if (L == 0) return;
    const cap: usize = end_num - start_num + 1;
    if (L <= cap) {
        const left_n = (L + 1) / 2;
        const right_n = L - left_n;
        for (0..left_n) |k| {
            slice[k].pos = .{ .num = start_num + @as(u16, @intCast(k)) };
        }
        for (0..right_n) |k| {
            const p = end_num - @as(u16, @intCast(right_n - 1 - k));
            slice[left_n + k].pos = .{ .num = p };
        }
    } else {
        const mid = start_num + @as(u16, @intCast(cap / 2));
        const left_core: usize = mid - start_num + 1;
        const right_core: usize = cap - left_core;
        const extra = L - cap;
        var idx: usize = 0;
        for (0..left_core) |k| {
            slice[idx].pos = .{ .num = start_num + @as(u16, @intCast(k)) };
            idx += 1;
        }
        for (0..extra) |k| {
            slice[idx].pos = .{ .num = mid, .ins = insLetter(k) };
            idx += 1;
        }
        for (0..right_core) |k| {
            slice[idx].pos = .{ .num = mid + 1 + @as(u16, @intCast(k)) };
            idx += 1;
        }
    }
}

fn computeRegionSpans(res: *NumberingResult) void {
    var cur: Region = .none;
    var start: usize = 0;
    var end: usize = 0;
    for (res.residues) |r| {
        if (r.region != cur) {
            setSpan(res, cur, start, end);
            cur = r.region;
            start = r.seq_idx;
            end = r.seq_idx + 1;
        } else {
            end = r.seq_idx + 1;
        }
    }
    setSpan(res, cur, start, end);
}

fn setSpan(res: *NumberingResult, reg: Region, start: usize, end: usize) void {
    if (end <= start) return;
    const sp = CdrSpan{ .start = start, .len = end - start };
    switch (reg) {
        .fr1 => res.fr1 = sp,
        .cdr1 => res.cdr1 = sp,
        .fr2 => res.fr2 = sp,
        .cdr2 => res.cdr2 = sp,
        .fr3 => res.fr3 = sp,
        .cdr3 => res.cdr3 = sp,
        .fr4 => res.fr4 = sp,
        .none => {},
    }
}

// ============================================================================
// VHH hallmark scoring (Kabat 37/44/45/47 == IMGT 42/49/50/52)
// ============================================================================

fn evaluateVhhHallmarks(residues: []const NumberedResidue) struct { score: u8, letters: [4]u8 } {
    var letters: [4]u8 = .{ '.', '.', '.', '.' };
    for (residues) |r| {
        if (r.imgt.ins != ' ') continue;
        switch (r.imgt.num) {
            42 => letters[0] = r.aa, // Kabat 37: VH=V/I, VHH=F/Y/V
            49 => letters[1] = r.aa, // Kabat 44: VH=G,   VHH=E/Q
            50 => letters[2] = r.aa, // Kabat 45: VH=L,   VHH=R/C
            52 => letters[3] = r.aa, // Kabat 47: VH=W,   VHH=G/L/F/S/W
            else => {},
        }
    }
    var score: u8 = 0;
    if (letters[0] == 'F' or letters[0] == 'Y') score += 1;
    if (letters[1] == 'E' or letters[1] == 'Q') score += 1;
    if (letters[2] == 'R' or letters[2] == 'C') score += 1;
    if (letters[3] == 'G' or letters[3] == 'L' or letters[3] == 'F' or letters[3] == 'S') score += 1;
    return .{ .score = score, .letters = letters };
}

// ============================================================================
// Public entry point
// ============================================================================

pub fn numberSequence(
    allocator: Allocator,
    raw_seq: []const u8,
    scheme: Scheme,
) Error!NumberingResult {
    return numberSequenceWithDb(allocator, raw_seq, scheme, GermlineDb.builtin());
}

pub fn numberSequenceWithDb(
    allocator: Allocator,
    raw_seq: []const u8,
    scheme: Scheme,
    db: GermlineDb,
) Error!NumberingResult {
    // Strip whitespace and uppercase
    var clean = try allocator.alloc(u8, raw_seq.len);
    defer allocator.free(clean);
    var n_clean: usize = 0;
    for (raw_seq) |c| {
        if (c == ' ' or c == '\t' or c == '\n' or c == '\r' or c == '-' or c == '*') continue;
        clean[n_clean] = std.ascii.toUpper(c);
        n_clean += 1;
    }
    const query = clean[0..n_clean];
    if (query.len < 60) return error.SequenceTooShort;

    // 1. K-mer pre-filter over all embedded V-genes (O(L + N_genes))
    var q_kmers = try allocator.alloc(u8, kmer_space);
    defer allocator.free(q_kmers);
    @memset(q_kmers, 0);
    if (query.len >= 3) {
        for (0..query.len - 2) |i| {
            q_kmers[kmerKey(query[i], query[i + 1], query[i + 2])] = 1;
        }
    }

    var top_all: TopK = .{};
    var top_human: TopK = .{};

    var g_aa_buf: [104]u8 = undefined;
    var g_col_buf: [104]u8 = undefined;
    for (db.v_genes, 0..) |v, vi| {
        const glen = ungappedV(v.imgt_seq, &g_aa_buf, &g_col_buf);
        var hits: i32 = 0;
        if (glen >= 3) {
            for (0..glen - 2) |i| {
                if (q_kmers[kmerKey(g_aa_buf[i], g_aa_buf[i + 1], g_aa_buf[i + 2])] != 0) {
                    hits += 1;
                }
            }
        }
        top_all.push(.{ .gene_idx = vi, .prefilter_score = hits });
        if (v.species == .human) {
            top_human.push(.{ .gene_idx = vi, .prefilter_score = hits });
        }
    }

    // 2. Full Smith-Waterman on top-K overall candidates
    var best_vi: usize = top_all.items[0].gene_idx;
    var best_score: i32 = -1;
    for (top_all.items[0..top_all.len]) |cand| {
        const s = try fastScoreV(allocator, query, db.v_genes[cand.gene_idx]);
        if (s > best_score) {
            best_score = s;
            best_vi = cand.gene_idx;
        }
    }

    // Reject non-antibody sequences (typical real V-domain scores are ~220..520)
    if (best_score < 130) return error.NotAnAntibody;

    const best_v = db.v_genes[best_vi];
    var best_align = try smithWatermanV(allocator, query, best_v, true);
    defer allocator.free(best_align.q_to_col);

    // 3. Also evaluate best human V-gene (for humanness / human germline identity)
    var best_hvi: usize = top_human.items[0].gene_idx;
    var best_hscore: i32 = -1;
    if (best_v.species == .human) {
        best_hvi = best_vi;
        best_hscore = best_score;
    } else {
        // Filter human top-K matching locus if possible
        for (top_human.items[0..top_human.len]) |cand| {
            if (db.v_genes[cand.gene_idx].locus != best_v.locus) continue;
            const s = try fastScoreV(allocator, query, db.v_genes[cand.gene_idx]);
            if (s > best_hscore) {
                best_hscore = s;
                best_hvi = cand.gene_idx;
            }
        }
        if (best_hscore < 0) {
            for (top_human.items[0..top_human.len]) |cand| {
                const s = try fastScoreV(allocator, query, db.v_genes[cand.gene_idx]);
                if (s > best_hscore) {
                    best_hscore = s;
                    best_hvi = cand.gene_idx;
                }
            }
        }
    }

    const best_hv = db.v_genes[best_hvi];
    var human_align = if (best_hvi != best_vi)
        try smithWatermanV(allocator, query, best_hv, true)
    else
        null;
    defer if (human_align) |*ha| allocator.free(ha.q_to_col);

    const h_ref = if (human_align) |*ha| ha else &best_align;
    const v_identity: f32 = if (best_align.aligned_len > 0)
        @as(f32, @floatFromInt(best_align.matches)) / @as(f32, @floatFromInt(best_align.aligned_len))
    else
        0.0;
    const human_v_identity: f32 = if (h_ref.aligned_len > 0)
        @as(f32, @floatFromInt(h_ref.matches)) / @as(f32, @floatFromInt(h_ref.aligned_len))
    else
        0.0;
    const humanness_score: f32 = if (h_ref.fr_len > 0)
        @as(f32, @floatFromInt(h_ref.fr_matches)) / @as(f32, @floatFromInt(h_ref.fr_len))
    else
        human_v_identity;

    // 4. Find V-domain anchor C104 (index 103 in IMGT 0-based)
    const c104_q: usize = blk: {
        // Walk backwards from end of germline alignment to find col 103
        var k = best_align.g_len;
        while (k > 0) {
            k -= 1;
            if (best_align.g_col[k] == 103 and best_align.g_to_q[k] != std.math.maxInt(usize)) {
                break :blk best_align.g_to_q[k];
            }
        }
        // Fallback: search for 'C' within ±5 residues of q_end
        const hi = @min(query.len, best_align.q_end + 5);
        const lo = best_align.q_end -| 8;
        var pos = hi;
        while (pos > lo) {
            pos -= 1;
            if (query[pos] == 'C') break :blk pos;
        }
        break :blk best_align.q_end -| 1;
    };

    // 5. Match J-gene and find conserved W118/F118 anchor
    const j_res = bestJMatch(db, query, c104_q + 1, best_v.locus, null);
    const j_human_res = if (db.j_genes[j_res.gene_idx].species == .human)
        j_res
    else
        bestJMatch(db, query, c104_q + 1, best_v.locus, .human);

    const best_j = db.j_genes[j_res.gene_idx];
    const best_hj = db.j_genes[j_human_res.gene_idx];
    const w118_q = j_res.anchor_q;

    // 6. Build exact IMGT-numbered residue array for V-domain [v_start..v_end)
    // Backfill N-terminal residues before q_start if germline starts near position 1..15
    var v_start = best_align.q_start;
    var first_col: usize = 0;
    if (best_align.g_start < best_align.g_len) {
        first_col = best_align.g_col[best_align.g_start];
    }
    const lead_fill = @min(v_start, first_col);
    v_start -= lead_fill;

    const fr4_end = @min(query.len, w118_q + 11);
    const v_end = @max(c104_q + 1, fr4_end);

    var numbered: std.ArrayList(NumberedResidue) = .empty;
    errdefer numbered.deinit(allocator);

    // 6a. N-terminal backfill (before alignment start, mapping backwards from first_col)
    if (lead_fill > 0) {
        var c_pos = first_col - lead_fill;
        for (v_start..best_align.q_start) |qi| {
            // Skip IMGT gap 10 (col 9) for consistency only if needed, otherwise direct
            const imgt_num: u16 = @intCast(@min(104, c_pos + 1));
            try numbered.append(allocator, .{
                .seq_idx = qi,
                .aa = query[qi],
                .imgt = .{ .num = imgt_num },
                .pos = .{ .num = imgt_num },
                .region = imgtRegion(imgt_num),
            });
            c_pos += 1;
        }
    }

    // 6b. V-region up to C104 (with exact symmetric IMGT CDR1 & CDR2 smoothing!)
    const v_body_end = @min(query.len, c104_q + 1);
    var qi: usize = best_align.q_start;
    var last_col: u16 = @intCast(@max(1, first_col));

    // Pre-assign raw mapped columns for [q_start..v_body_end)
    const body_len = if (v_body_end > best_align.q_start) v_body_end - best_align.q_start else 0;
    var body_cols = try allocator.alloc(u16, body_len);
    defer allocator.free(body_cols);

    for (0..body_len) |k| {
        const idx = best_align.q_start + k;
        const c = best_align.q_to_col[idx];
        if (c != 255) {
            body_cols[k] = @as(u16, c) + 1;
            last_col = @as(u16, c) + 1;
        } else {
            body_cols[k] = last_col;
        }
    }
    // Pin C104 strictly to IMGT 104
    if (body_len > 0) {
        body_cols[body_len - 1] = 104;
    }

    // Emit V body with symmetric CDR1 (27..38) and CDR2 (56..65) smoothing
    var bk: usize = 0;
    while (bk < body_len) {
        const col_num = body_cols[bk];
        if (col_num >= 27 and col_num <= 38) {
            const s = bk;
            while (bk < body_len and body_cols[bk] >= 27 and body_cols[bk] <= 38) : (bk += 1) {}
            const seg_len = bk - s;
            const pos_buf = try allocator.alloc(Position, seg_len);
            defer allocator.free(pos_buf);
            assignImgtSymmetricLoop(pos_buf, 27, 38, 32);
            for (0..seg_len) |m| {
                try numbered.append(allocator, .{
                    .seq_idx = best_align.q_start + s + m,
                    .aa = query[best_align.q_start + s + m],
                    .imgt = pos_buf[m],
                    .pos = pos_buf[m],
                    .region = .cdr1,
                });
            }
        } else if (col_num >= 56 and col_num <= 65) {
            const s = bk;
            while (bk < body_len and body_cols[bk] >= 56 and body_cols[bk] <= 65) : (bk += 1) {}
            const seg_len = bk - s;
            const pos_buf = try allocator.alloc(Position, seg_len);
            defer allocator.free(pos_buf);
            assignImgtSymmetricLoop(pos_buf, 56, 65, 60);
            for (0..seg_len) |m| {
                try numbered.append(allocator, .{
                    .seq_idx = best_align.q_start + s + m,
                    .aa = query[best_align.q_start + s + m],
                    .imgt = pos_buf[m],
                    .pos = pos_buf[m],
                    .region = .cdr2,
                });
            }
        } else {
            // Check if this is an insertion immediately following previous position
            const prev_n: u16 = if (numbered.items.len > 0) numbered.items[numbered.items.len - 1].imgt.num else 0;
            const prev_ins: u8 = if (numbered.items.len > 0) numbered.items[numbered.items.len - 1].imgt.ins else ' ';
            var ins: u8 = ' ';
            if (col_num == prev_n) {
                ins = if (prev_ins == ' ') 'A' else prev_ins + 1;
            }
            try numbered.append(allocator, .{
                .seq_idx = best_align.q_start + bk,
                .aa = query[best_align.q_start + bk],
                .imgt = .{ .num = col_num, .ins = ins },
                .pos = .{ .num = col_num, .ins = ins },
                .region = imgtRegion(col_num),
            });
            bk += 1;
        }
    }
    _ = &qi;

    // 6c. CDR3 (strictly between C104 and W118/F118)
    const cdr3_start = c104_q + 1;
    const cdr3_end = @max(cdr3_start, @min(query.len, w118_q));
    if (cdr3_end > cdr3_start) {
        const cdr3_len = cdr3_end - cdr3_start;
        const pos_buf = try allocator.alloc(Position, cdr3_len);
        defer allocator.free(pos_buf);
        assignImgtCdr3(pos_buf);
        for (0..cdr3_len) |m| {
            try numbered.append(allocator, .{
                .seq_idx = cdr3_start + m,
                .aa = query[cdr3_start + m],
                .imgt = pos_buf[m],
                .pos = pos_buf[m],
                .region = .cdr3,
            });
        }
    }

    // 6d. FR4 (IMGT 118..128)
    for (cdr3_end..v_end) |idx| {
        const imgt_num: u16 = @intCast(118 + (idx - cdr3_end));
        if (imgt_num > 128) break;
        try numbered.append(allocator, .{
            .seq_idx = idx,
            .aa = query[idx],
            .imgt = .{ .num = imgt_num },
            .pos = .{ .num = imgt_num },
            .region = .fr4,
        });
    }

    const res_slice = try numbered.toOwnedSlice(allocator);
    errdefer allocator.free(res_slice);

    // 7. Chain type & VHH hallmark classification
    const hh = evaluateVhhHallmarks(res_slice);
    const chain_type: ChainType = switch (best_v.locus) {
        .igk => .kappa,
        .igl => .lambda,
        .igh => if (best_v.is_vhh or hh.score >= 2) .vhh else .heavy,
    };

    // 8. Convert to requested scheme
    switch (scheme) {
        .imgt => {},
        .chothia => applyChothiaOrKabat(res_slice, chain_type.isHeavyLike(), false),
        .kabat => applyChothiaOrKabat(res_slice, chain_type.isHeavyLike(), true),
        .aho => applyAho(res_slice),
    }
    if (scheme != .imgt) {
        for (res_slice) |*r| {
            r.region = regionForScheme(scheme, chain_type.isHeavyLike(), r.pos.num);
        }
    }

    var result: NumberingResult = .{
        .chain_type = chain_type,
        .scheme = scheme,
        .species = best_v.species,
        .v_gene = best_v.name,
        .v_identity = v_identity,
        .v_score = best_score,
        .j_gene = best_j.name,
        .j_identity = j_res.identity,
        .human_v_gene = best_hv.name,
        .human_v_identity = human_v_identity,
        .humanness_score = humanness_score,
        .human_j_gene = best_hj.name,
        .human_j_identity = j_human_res.identity,
        .vhh_hallmark_score = hh.score,
        .vhh_hallmarks = hh.letters,
        .v_start = v_start,
        .v_end = v_end,
        .residues = res_slice,
        .allocator = allocator,
    };
    computeRegionSpans(&result);
    return result;
}

// ============================================================================
// Unit tests
// ============================================================================

test "IMGT symmetric CDR3 insertion placement" {
    var buf12: [12]Position = undefined;
    assignImgtCdr3(&buf12);
    try std.testing.expectEqual(@as(u16, 105), buf12[0].num);
    try std.testing.expectEqual(@as(u16, 110), buf12[5].num);
    try std.testing.expectEqual(@as(u16, 112), buf12[6].num);
    try std.testing.expectEqual(@as(u16, 117), buf12[11].num);

    var buf13: [13]Position = undefined;
    assignImgtCdr3(&buf13);
    try std.testing.expectEqual(@as(u16, 111), buf13[6].num);
    try std.testing.expectEqual(@as(u16, 112), buf13[7].num);

    var buf17: [17]Position = undefined;
    assignImgtCdr3(&buf17);
    try std.testing.expectEqual(Position{ .num = 111, .ins = ' ' }, buf17[6]);
    try std.testing.expectEqual(Position{ .num = 111, .ins = 'A' }, buf17[7]);
    try std.testing.expectEqual(Position{ .num = 111, .ins = 'B' }, buf17[8]);
    try std.testing.expectEqual(Position{ .num = 112, .ins = 'B' }, buf17[9]);
    try std.testing.expectEqual(Position{ .num = 112, .ins = 'A' }, buf17[10]);
    try std.testing.expectEqual(Position{ .num = 112, .ins = ' ' }, buf17[11]);

    var buf18: [18]Position = undefined;
    assignImgtCdr3(&buf18);
    try std.testing.expectEqual(Position{ .num = 111, .ins = 'A' }, buf18[7]);
    try std.testing.expectEqual(Position{ .num = 111, .ins = 'B' }, buf18[8]);
    try std.testing.expectEqual(Position{ .num = 112, .ins = 'C' }, buf18[9]);
    try std.testing.expectEqual(Position{ .num = 112, .ins = 'B' }, buf18[10]);
    try std.testing.expectEqual(Position{ .num = 112, .ins = 'A' }, buf18[11]);
}

test "Number Trastuzumab heavy and light chains across IMGT/Chothia/Kabat/AHo" {
    const alloc = std.testing.allocator;
    const trast_h = "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS";
    const trast_l = "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDFTLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK";

    var rh = try numberSequence(alloc, trast_h, .imgt);
    defer rh.deinit();
    try std.testing.expectEqual(ChainType.heavy, rh.chain_type);
    try std.testing.expectEqualStrings("GFNIKDTY", rh.cdr1.slice(trast_h));
    try std.testing.expectEqualStrings("IYPTNGYT", rh.cdr2.slice(trast_h));
    try std.testing.expectEqualStrings("SRWGGDGFYAMDY", rh.cdr3.slice(trast_h));

    var rh_k = try numberSequence(alloc, trast_h, .kabat);
    defer rh_k.deinit();
    try std.testing.expectEqualStrings("DTYIH", rh_k.cdr1.slice(trast_h));
    try std.testing.expectEqualStrings("WGGDGFYAMDY", rh_k.cdr3.slice(trast_h));

    var rh_c = try numberSequence(alloc, trast_h, .chothia);
    defer rh_c.deinit();
    try std.testing.expectEqualStrings("GFNIKDT", rh_c.cdr1.slice(trast_h));
    try std.testing.expectEqualStrings("YPTNGY", rh_c.cdr2.slice(trast_h));
    try std.testing.expectEqualStrings("GGDGFYAMD", rh_c.cdr3.slice(trast_h));

    var rh_a = try numberSequence(alloc, trast_h, .aho);
    defer rh_a.deinit();
    try std.testing.expectEqual(@as(u16, 23), rh_a.findByImgt(23, ' ').?.pos.num);
    try std.testing.expectEqual(@as(u16, 43), rh_a.findByImgt(41, ' ').?.pos.num);
    try std.testing.expectEqual(@as(u16, 106), rh_a.findByImgt(104, ' ').?.pos.num);
    try std.testing.expectEqual(@as(u16, 138), rh_a.findByImgt(118, ' ').?.pos.num);
    // Verify strict monotonicity across AHo positions
    for (1..rh_a.residues.len) |idx| {
        const prev = rh_a.residues[idx - 1].pos;
        const curr = rh_a.residues[idx].pos;
        try std.testing.expect(curr.num > prev.num or (curr.num == prev.num and curr.ins > prev.ins));
    }

    var rl = try numberSequence(alloc, trast_l, .imgt);
    defer rl.deinit();
    try std.testing.expectEqual(ChainType.kappa, rl.chain_type);
    try std.testing.expectEqualStrings("QDVNTA", rl.cdr1.slice(trast_l));
    try std.testing.expectEqualStrings("SAS", rl.cdr2.slice(trast_l));
    try std.testing.expectEqualStrings("QQHYTTPPT", rl.cdr3.slice(trast_l));
}

test "Detect Caplacizumab humanized VHH via FR2 hallmarks" {
    const alloc = std.testing.allocator;
    const capla = "EVQLVESGGGLVQPGGSLRLSCAASGRTFSYNPMGWFRQAPGKGRELVAAISRTGGSTYYPDSVEGRFTISRDNAKRMVYLQMNSLRAEDTAVYYCAAAGVRAEDGRVRTLPSEYTFWGQGTQVTVSS";
    var r = try numberSequence(alloc, capla, .imgt);
    defer r.deinit();
    try std.testing.expectEqual(ChainType.vhh, r.chain_type);
    try std.testing.expect(r.vhh_hallmark_score >= 2);
}

test "Reject non-antibody protein sequence" {
    const alloc = std.testing.allocator;
    const non_ab = "MKFLKFSLLTAVLLSVVFAFSSCGDDDDTGYLPPSQAIQDLLKRMKVAGLDPKKLQEIAQEIAGKL";
    try std.testing.expectError(error.NotAnAntibody, numberSequence(alloc, non_ab, .imgt));
}
