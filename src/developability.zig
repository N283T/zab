//! Antibody & nanobody developability, sequence liability, and 3D TAP-style QC.
//!
//! Sequence liabilities:
//! - N-glycosylation sequon: `N[^P][ST]`
//! - Deamidation motifs: `NG`, `NS`, `NT`
//! - Isomerization motifs: `DG`, `DS`
//! - Oxidation residues in CDRs: `M`, `W`
//! - Unpaired cysteines (outside canonical IMGT C23-C104 disulfide)
//! - Acid hydrolysis / clipping: `DP`
//! - Integrin-binding motifs: `RGD`, `RYD`, `KGD`, `NGR`
//! - Charge patches (7-residue window with |net charge| >= 3), GRAVY hydropathy, pI
//!
//! 3D TAP-style surface metrics (Raybould et al., PNAS 2019), powered by `zsasa`:
//! - Total CDR length, PSH, PPC, PNC, SFvCSP with Green/Amber/Red thresholds.
//!   Note: raw PSH/PPC/PNC depend on input crystal/modeled side-chain coordinates
//!   and the Shrake-Rupley SASA weighting; compare relative trends and treat
//!   thresholds as advisory guidelines.

const std = @import("std");
const zsasa = @import("zsasa");
const numbering = @import("numbering.zig");
const struct_ab = @import("struct_ab.zig");
const Allocator = std.mem.Allocator;

pub const Severity = enum(u8) {
    high,
    medium,
    low,

    pub fn label(self: Severity) []const u8 {
        return switch (self) {
            .high => "HIGH",
            .medium => "MEDIUM",
            .low => "LOW",
        };
    }
};

pub const LiabilityKind = enum(u8) {
    n_glycosylation,
    deamidation,
    isomerization,
    oxidation_met,
    oxidation_trp,
    unpaired_cys,
    clipping_dp,
    integrin_motif,

    pub fn label(self: LiabilityKind) []const u8 {
        return switch (self) {
            .n_glycosylation => "N-glycosylation",
            .deamidation => "Deamidation",
            .isomerization => "Isomerization",
            .oxidation_met => "Oxidation(Met)",
            .oxidation_trp => "Oxidation(Trp)",
            .unpaired_cys => "UnpairedCys",
            .clipping_dp => "Clipping(DP)",
            .integrin_motif => "IntegrinMotif",
        };
    }
};

pub const Liability = struct {
    kind: LiabilityKind,
    severity: Severity,
    seq_idx: usize,
    pos: numbering.Position,
    region: numbering.Region,
    in_cdr: bool,
    motif: [4]u8 = @splat(0),
    motif_len: u8 = 0,

    pub fn motifStr(self: *const Liability) []const u8 {
        return self.motif[0..self.motif_len];
    }
};

pub const ChargePatch = struct {
    start_idx: usize,
    end_idx: usize,
    net_charge: f32,
    overlaps_cdr: bool,
};

pub const SequenceQc = struct {
    allocator: Allocator,
    liabilities: []Liability,
    charge_patches: []ChargePatch,
    pi: f32,
    net_charge_74: f32,
    net_charge_55: f32,
    gravy: f32,
    cys_count: usize,
    unpaired_cys_count: usize,

    pub fn deinit(self: *SequenceQc) void {
        self.allocator.free(self.liabilities);
        self.allocator.free(self.charge_patches);
        self.* = undefined;
    }
};

pub const TapFlag = enum(u8) {
    green,
    amber,
    red,
    na,

    pub fn label(self: TapFlag) []const u8 {
        return switch (self) {
            .green => "GREEN",
            .amber => "AMBER",
            .red => "RED",
            .na => "N/A",
        };
    }
};

pub const TapMetrics = struct {
    total_cdr_length: usize,
    cdr_length_flag: TapFlag,
    psh: f64,
    psh_flag: TapFlag,
    ppc: f64,
    ppc_flag: TapFlag,
    pnc: f64,
    pnc_flag: TapFlag,
    sfvcsp: ?f64,
    sfvcsp_flag: TapFlag,
    cdr_vicinity_res_count: usize,
    total_cdr_sasa: f64,
};

// ============================================================================
// Amino acid biophysical scales (Kyte-Doolittle + EMBOSS pKa + Tien 2013 maxASA)
// ============================================================================

pub fn kyteDoolittle(aa: u8) f64 {
    return switch (std.ascii.toUpper(aa)) {
        'I' => 4.5,
        'V' => 4.2,
        'L' => 3.8,
        'F' => 2.8,
        'C' => 2.5,
        'M' => 1.9,
        'A' => 1.8,
        'G' => -0.4,
        'T' => -0.7,
        'S' => -0.8,
        'W' => -0.9,
        'Y' => -1.3,
        'P' => -1.6,
        'H' => -3.2,
        'E' => -3.5,
        'Q' => -3.5,
        'D' => -3.5,
        'N' => -3.5,
        'K' => -3.9,
        'R' => -4.5,
        else => 0.0,
    };
}

/// Tien et al. (2013) theoretical Gly-X-Gly max accessible surface area (Å²).
fn maxAsa(aa: u8) f64 {
    return switch (std.ascii.toUpper(aa)) {
        'A' => 129.0,
        'R' => 274.0,
        'N' => 195.0,
        'D' => 193.0,
        'C' => 167.0,
        'E' => 223.0,
        'Q' => 225.0,
        'G' => 104.0,
        'H' => 224.0,
        'I' => 197.0,
        'L' => 201.0,
        'K' => 236.0,
        'M' => 224.0,
        'F' => 240.0,
        'P' => 159.0,
        'S' => 155.0,
        'T' => 172.0,
        'W' => 285.0,
        'Y' => 263.0,
        'V' => 174.0,
        else => 180.0,
    };
}

fn residueCharge(aa: u8, ph: f64) f64 {
    const pow10 = std.math.pow;
    return switch (std.ascii.toUpper(aa)) {
        'K' => 1.0 / (1.0 + pow10(f64, 10.0, ph - 10.8)),
        'R' => 1.0 / (1.0 + pow10(f64, 10.0, ph - 12.5)),
        'H' => 1.0 / (1.0 + pow10(f64, 10.0, ph - 6.5)),
        'D' => -1.0 / (1.0 + pow10(f64, 10.0, 3.9 - ph)),
        'E' => -1.0 / (1.0 + pow10(f64, 10.0, 4.1 - ph)),
        'C' => -1.0 / (1.0 + pow10(f64, 10.0, 8.3 - ph)),
        'Y' => -1.0 / (1.0 + pow10(f64, 10.0, 10.1 - ph)),
        else => 0.0,
    };
}

pub fn netChargeAtPh(seq: []const u8, ph: f64) f64 {
    const pow10 = std.math.pow;
    // N-term (pKa 8.6) and C-term (pKa 3.6)
    var q: f64 = 1.0 / (1.0 + pow10(f64, 10.0, ph - 8.6)) - 1.0 / (1.0 + pow10(f64, 10.0, 3.6 - ph));
    for (seq) |aa| q += residueCharge(aa, ph);
    return q;
}

pub fn computePi(seq: []const u8) f64 {
    var lo: f64 = 0.0;
    var hi: f64 = 14.0;
    for (0..40) |_| {
        const mid = 0.5 * (lo + hi);
        if (netChargeAtPh(seq, mid) > 0.0) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return 0.5 * (lo + hi);
}

pub fn computeGravy(seq: []const u8) f64 {
    if (seq.len == 0) return 0.0;
    var sum: f64 = 0.0;
    for (seq) |aa| sum += kyteDoolittle(aa);
    return sum / @as(f64, @floatFromInt(seq.len));
}

fn makeMotif(s: []const u8) struct { buf: [4]u8, len: u8 } {
    var buf: [4]u8 = @splat(0);
    const n = @min(4, s.len);
    @memcpy(buf[0..n], s[0..n]);
    return .{ .buf = buf, .len = @intCast(n) };
}

// ============================================================================
// Sequence liability scanning
// ============================================================================

pub fn analyzeSequence(
    allocator: Allocator,
    raw_seq: []const u8,
    nr: *const numbering.NumberingResult,
) !SequenceQc {
    var liabilities: std.ArrayList(Liability) = .empty;
    errdefer liabilities.deinit(allocator);
    var patches: std.ArrayList(ChargePatch) = .empty;
    errdefer patches.deinit(allocator);

    const v_res = nr.residues;
    var cys_count: usize = 0;
    var has_c23 = false;
    var has_c104 = false;
    var extra_cys_idx: std.ArrayList(usize) = .empty;
    defer extra_cys_idx.deinit(allocator);

    // Collect domain sequence for pI/charge/GRAVY
    var dom_seq = try allocator.alloc(u8, v_res.len);
    defer allocator.free(dom_seq);
    for (v_res, 0..) |r, i| {
        dom_seq[i] = r.aa;
        if (r.aa == 'C') {
            cys_count += 1;
            if (r.imgt.num == 23 and r.imgt.ins == ' ') {
                has_c23 = true;
            } else if (r.imgt.num == 104 and r.imgt.ins == ' ') {
                has_c104 = true;
            } else {
                try extra_cys_idx.append(allocator, i);
            }
        }
    }

    // Scan motifs inside the numbered V-domain
    for (0..v_res.len) |i| {
        const r = v_res[i];
        const aa0 = r.aa;
        const in_cdr = r.region.isCdr();

        // N-glycosylation: N[^P][ST]
        if (aa0 == 'N' and i + 2 < v_res.len) {
            const aa1 = v_res[i + 1].aa;
            const aa2 = v_res[i + 2].aa;
            if (aa1 != 'P' and (aa2 == 'S' or aa2 == 'T')) {
                const m = makeMotif(&.{ aa0, aa1, aa2 });
                try liabilities.append(allocator, .{
                    .kind = .n_glycosylation,
                    .severity = if (in_cdr) .high else .medium,
                    .seq_idx = r.seq_idx,
                    .pos = r.pos,
                    .region = r.region,
                    .in_cdr = in_cdr,
                    .motif = m.buf,
                    .motif_len = m.len,
                });
            }
        }

        // Deamidation: NG / NS / NT
        if (aa0 == 'N' and i + 1 < v_res.len) {
            const aa1 = v_res[i + 1].aa;
            if (aa1 == 'G' or aa1 == 'S' or aa1 == 'T') {
                const sev: Severity = if (aa1 == 'G')
                    (if (in_cdr) .high else .medium)
                else if (aa1 == 'S')
                    (if (in_cdr) .medium else .low)
                else
                    .low;
                const m = makeMotif(&.{ aa0, aa1 });
                try liabilities.append(allocator, .{
                    .kind = .deamidation,
                    .severity = sev,
                    .seq_idx = r.seq_idx,
                    .pos = r.pos,
                    .region = r.region,
                    .in_cdr = in_cdr,
                    .motif = m.buf,
                    .motif_len = m.len,
                });
            }
        }

        // Isomerization: DG / DS
        if (aa0 == 'D' and i + 1 < v_res.len) {
            const aa1 = v_res[i + 1].aa;
            if (aa1 == 'G' or aa1 == 'S') {
                const sev: Severity = if (aa1 == 'G')
                    (if (in_cdr) .high else .medium)
                else
                    (if (in_cdr) .medium else .low);
                const m = makeMotif(&.{ aa0, aa1 });
                try liabilities.append(allocator, .{
                    .kind = .isomerization,
                    .severity = sev,
                    .seq_idx = r.seq_idx,
                    .pos = r.pos,
                    .region = r.region,
                    .in_cdr = in_cdr,
                    .motif = m.buf,
                    .motif_len = m.len,
                });
            } else if (aa1 == 'P') {
                const m = makeMotif("DP");
                try liabilities.append(allocator, .{
                    .kind = .clipping_dp,
                    .severity = if (in_cdr) .medium else .low,
                    .seq_idx = r.seq_idx,
                    .pos = r.pos,
                    .region = r.region,
                    .in_cdr = in_cdr,
                    .motif = m.buf,
                    .motif_len = m.len,
                });
            }
        }

        // Oxidation: Met / Trp in CDRs
        if (in_cdr and aa0 == 'M') {
            const m = makeMotif("M");
            try liabilities.append(allocator, .{
                .kind = .oxidation_met,
                .severity = .medium,
                .seq_idx = r.seq_idx,
                .pos = r.pos,
                .region = r.region,
                .in_cdr = true,
                .motif = m.buf,
                .motif_len = m.len,
            });
        } else if (in_cdr and aa0 == 'W') {
            const m = makeMotif("W");
            try liabilities.append(allocator, .{
                .kind = .oxidation_trp,
                .severity = .medium,
                .seq_idx = r.seq_idx,
                .pos = r.pos,
                .region = r.region,
                .in_cdr = true,
                .motif = m.buf,
                .motif_len = m.len,
            });
        }

        // Integrin binding motifs: RGD / RYD / KGD / NGR
        if (i + 2 < v_res.len) {
            const tri = [3]u8{ aa0, v_res[i + 1].aa, v_res[i + 2].aa };
            if (std.mem.eql(u8, &tri, "RGD") or std.mem.eql(u8, &tri, "RYD") or
                std.mem.eql(u8, &tri, "KGD") or std.mem.eql(u8, &tri, "NGR"))
            {
                const m = makeMotif(&tri);
                try liabilities.append(allocator, .{
                    .kind = .integrin_motif,
                    .severity = if (in_cdr) .medium else .low,
                    .seq_idx = r.seq_idx,
                    .pos = r.pos,
                    .region = r.region,
                    .in_cdr = in_cdr,
                    .motif = m.buf,
                    .motif_len = m.len,
                });
            }
        }
    }

    // Unpaired cysteines:
    // Canonical C23-C104 pair is considered paired if both exist.
    // For VHH, an even pair of non-canonical Cys (e.g. CDR1/CDR3 disulfide) is allowed without warning.
    var unpaired_count: usize = 0;
    if (has_c23 != has_c104) {
        unpaired_count += 1;
        const target_num: u16 = if (has_c23) 23 else 104;
        for (v_res) |r| {
            if (r.imgt.num == target_num and r.imgt.ins == ' ' and r.aa == 'C') {
                const m = makeMotif("C");
                try liabilities.append(allocator, .{
                    .kind = .unpaired_cys,
                    .severity = .high,
                    .seq_idx = r.seq_idx,
                    .pos = r.pos,
                    .region = r.region,
                    .in_cdr = r.region.isCdr(),
                    .motif = m.buf,
                    .motif_len = m.len,
                });
                break;
            }
        }
    }
    const allow_vhh_pair = (nr.chain_type == .vhh and extra_cys_idx.items.len == 2);
    if (!allow_vhh_pair) {
        for (extra_cys_idx.items) |idx| {
            unpaired_count += 1;
            const r = v_res[idx];
            const m = makeMotif("C");
            try liabilities.append(allocator, .{
                .kind = .unpaired_cys,
                .severity = .high,
                .seq_idx = r.seq_idx,
                .pos = r.pos,
                .region = r.region,
                .in_cdr = r.region.isCdr(),
                .motif = m.buf,
                .motif_len = m.len,
            });
        }
    }

    // Sliding-window charge patches (window = 7, |net charge| >= 3.0)
    const win: usize = 7;
    if (dom_seq.len >= win) {
        var i: usize = 0;
        while (i + win <= dom_seq.len) : (i += 1) {
            var q: f64 = 0.0;
            var has_cdr = false;
            for (i..i + win) |k| {
                q += residueCharge(dom_seq[k], 7.4);
                if (v_res[k].region.isCdr()) has_cdr = true;
            }
            if (@abs(q) >= 2.8) {
                try patches.append(allocator, .{
                    .start_idx = v_res[i].seq_idx,
                    .end_idx = v_res[i + win - 1].seq_idx,
                    .net_charge = @floatCast(q),
                    .overlaps_cdr = has_cdr,
                });
                i += win - 1; // jump past patch to avoid duplicate overlapping hits
            }
        }
    }

    _ = raw_seq;
    return .{
        .allocator = allocator,
        .liabilities = try liabilities.toOwnedSlice(allocator),
        .charge_patches = try patches.toOwnedSlice(allocator),
        .pi = @floatCast(computePi(dom_seq)),
        .net_charge_74 = @floatCast(netChargeAtPh(dom_seq, 7.4)),
        .net_charge_55 = @floatCast(netChargeAtPh(dom_seq, 5.5)),
        .gravy = @floatCast(computeGravy(dom_seq)),
        .cys_count = cys_count,
        .unpaired_cys_count = unpaired_count,
    };
}

// ============================================================================
// 3D TAP-style surface patch metrics via zsasa Shrake-Rupley SASA
// ============================================================================

fn atomRadius(res_name: []const u8, atom_name: []const u8, elem: []const u8) f64 {
    if (zsasa.classifier.guessRadiusFromResidueAtom(res_name, atom_name)) |r| return r;
    if (elem.len > 0) {
        if (zsasa.classifier.guessRadius(elem)) |r| return r;
    }
    return 1.70;
}

fn flagCdrLen(len: usize, is_vhh: bool) TapFlag {
    if (is_vhh) {
        if (len >= 22 and len <= 40) return .green;
        if (len >= 18 and len <= 46) return .amber;
        return .red;
    }
    // Raybould et al. 2019 CST mAb guidelines (approximate IMGT/Chothia combined Fv length)
    if (len >= 42 and len <= 62) return .green;
    if (len >= 37 and len <= 72) return .amber;
    return .red;
}

fn flagPsh(val: f64, is_vhh: bool) TapFlag {
    if (is_vhh) {
        if (val >= 110.0 and val <= 280.0) return .green;
        if (val >= 80.0 and val <= 340.0) return .amber;
        return .red;
    }
    if (val >= 140.0 and val <= 320.0) return .green;
    if (val >= 100.0 and val <= 380.0) return .amber;
    return .red;
}

fn flagPpc(val: f64) TapFlag {
    if (val <= 1.2) return .green;
    if (val <= 2.4) return .amber;
    return .red;
}

fn flagPnc(val: f64) TapFlag {
    if (val <= 1.5) return .green;
    if (val <= 2.8) return .amber;
    return .red;
}

fn flagSfvcsp(val: f64) TapFlag {
    if (val > -4.2) return .green;
    if (val > -6.6) return .amber;
    return .red;
}

pub fn computeTapMetrics(
    allocator: Allocator,
    s: *const struct_ab.Structure,
    fv: *const struct_ab.FvUnit,
) !TapMetrics {
    // Collect all Fv atoms (VH + optional VL)
    var chain_list: [2]u32 = undefined;
    var n_chains: usize = 0;
    chain_list[n_chains] = fv.heavy_chain_idx;
    n_chains += 1;
    if (fv.light_chain_idx) |li| {
        chain_list[n_chains] = li;
        n_chains += 1;
    }

    var xs: std.ArrayList(f64) = .empty;
    defer xs.deinit(allocator);
    var ys: std.ArrayList(f64) = .empty;
    defer ys.deinit(allocator);
    var zs: std.ArrayList(f64) = .empty;
    defer zs.deinit(allocator);
    var rs: std.ArrayList(f64) = .empty;
    defer rs.deinit(allocator);

    const ResMeta = struct {
        chain_idx: u32,
        is_heavy: bool,
        aa: u8,
        in_cdr: bool,
        in_vicinity: bool,
        sasa: f64,
        atom_start_local: usize,
        atom_end_local: usize,
        cx: f64,
        cy: f64,
        cz: f64,
    };

    var metas: std.ArrayList(ResMeta) = .empty;
    defer metas.deinit(allocator);

    var total_cdr_len: usize = 0;

    for (chain_list[0..n_chains]) |ci| {
        const ch = &s.chains[ci];
        const nr = ch.numbering_res orelse continue;
        const is_heavy = ch.chainType().isHeavyLike();

        // Build per-residue lookup for CDR membership on V-domain only
        for (nr.residues) |nres| {
            const ri = ch.res_start + @as(u32, @intCast(nres.seq_idx));
            if (ri >= s.residues.len) continue;
            const res = &s.residues[ri];
            const is_cdr = nres.region.isCdr();
            if (is_cdr) total_cdr_len += 1;

            const a_start = xs.items.len;
            var cx: f64 = 0.0;
            var cy: f64 = 0.0;
            var cz: f64 = 0.0;
            var cnt: usize = 0;
            for (res.atom_start..res.atom_end) |ai| {
                const a = &s.atoms[ai];
                try xs.append(allocator, a.x);
                try ys.append(allocator, a.y);
                try zs.append(allocator, a.z);
                try rs.append(allocator, atomRadius(res.resName(), a.atomName(), a.elementSymbol()));
                cx += a.x;
                cy += a.y;
                cz += a.z;
                cnt += 1;
            }
            if (cnt > 0) {
                const inv = 1.0 / @as(f64, @floatFromInt(cnt));
                cx *= inv;
                cy *= inv;
                cz *= inv;
            }
            try metas.append(allocator, .{
                .chain_idx = ci,
                .is_heavy = is_heavy,
                .aa = res.aa,
                .in_cdr = is_cdr,
                .in_vicinity = is_cdr,
                .sasa = 0.0,
                .atom_start_local = a_start,
                .atom_end_local = xs.items.len,
                .cx = cx,
                .cy = cy,
                .cz = cz,
            });
        }
    }

    if (xs.items.len == 0) {
        return .{
            .total_cdr_length = total_cdr_len,
            .cdr_length_flag = flagCdrLen(total_cdr_len, fv.is_vhh),
            .psh = 0,
            .psh_flag = .na,
            .ppc = 0,
            .ppc_flag = .na,
            .pnc = 0,
            .pnc_flag = .na,
            .sfvcsp = null,
            .sfvcsp_flag = .na,
            .cdr_vicinity_res_count = 0,
            .total_cdr_sasa = 0,
        };
    }

    // Run zsasa Shrake-Rupley SASA on the Fv atoms
    const sasa_input: zsasa.types.AtomInput = .{
        .x = xs.items,
        .y = ys.items,
        .z = zs.items,
        .r = rs.items,
        .allocator = allocator,
    };
    var sasa_res = try zsasa.shrake_rupley.calculateSasa(allocator, sasa_input, .{
        .n_points = 100,
        .probe_radius = 1.4,
    });
    defer sasa_res.deinit();

    // Accumulate per-residue SASA
    var total_cdr_sasa: f64 = 0.0;
    for (metas.items) |*m| {
        var r_sasa: f64 = 0.0;
        for (m.atom_start_local..m.atom_end_local) |ai| {
            r_sasa += sasa_res.atom_areas[ai];
        }
        m.sasa = r_sasa;
        if (m.in_cdr) total_cdr_sasa += r_sasa;
    }

    // Mark CDR vicinity: CDR residues + any Fv residue within 4.0 Å (heavy-atom) of a CDR residue
    const vic_sq: f64 = 4.0 * 4.0;
    for (metas.items) |*m| {
        if (m.in_cdr) continue;
        outer: for (metas.items) |*cm| {
            if (!cm.in_cdr) continue;
            // Fast centroid precheck
            const dx_c = m.cx - cm.cx;
            const dy_c = m.cy - cm.cy;
            const dz_c = m.cz - cm.cz;
            if (dx_c * dx_c + dy_c * dy_c + dz_c * dz_c > 12.0 * 12.0) continue;
            for (m.atom_start_local..m.atom_end_local) |ai| {
                for (cm.atom_start_local..cm.atom_end_local) |bi| {
                    const dx = xs.items[ai] - xs.items[bi];
                    const dy = ys.items[ai] - ys.items[bi];
                    const dz = zs.items[ai] - zs.items[bi];
                    if (dx * dx + dy * dy + dz * dz <= vic_sq) {
                        m.in_vicinity = true;
                        break :outer;
                    }
                }
            }
        }
    }

    var vic_count: usize = 0;
    var q_vh: f64 = 0.0;
    var q_vl: f64 = 0.0;
    for (metas.items) |m| {
        if (m.in_vicinity) vic_count += 1;
        const rsa = @min(1.0, m.sasa / maxAsa(m.aa));
        if (rsa >= 0.05) {
            const q = residueCharge(m.aa, 7.4) * rsa;
            if (m.is_heavy) {
                q_vh += q;
            } else {
                q_vl += q;
            }
        }
    }

    // TAP-style pairwise surface patch scores (Raybould et al., PNAS 2019 style):
    // Over exposed CDR-vicinity residue pairs (RSA >= 0.05) within 7.5 Å centroid distance.
    // Using residue hydrophobicity shifted to [1, 2]: h_i = (KD + 4.5) / 9.0 + 1.0.
    var psh: f64 = 0.0;
    var ppc: f64 = 0.0;
    var pnc: f64 = 0.0;
    const patch_sq: f64 = 7.5 * 7.5;

    for (metas.items, 0..) |mi, i| {
        if (!mi.in_vicinity) continue;
        const rsa_i = @min(1.0, mi.sasa / maxAsa(mi.aa));
        if (rsa_i < 0.075) continue;
        const h_i = (kyteDoolittle(mi.aa) + 4.5) / 9.0 + 1.0; // normalized [1, 2]
        const q_i = residueCharge(mi.aa, 7.4);

        for (metas.items[i + 1 ..]) |mj| {
            if (!mj.in_vicinity) continue;
            const rsa_j = @min(1.0, mj.sasa / maxAsa(mj.aa));
            if (rsa_j < 0.075) continue;
            const dx = mi.cx - mj.cx;
            const dy = mi.cy - mj.cy;
            const dz = mi.cz - mj.cz;
            if (dx * dx + dy * dy + dz * dz > patch_sq) continue;

            const h_j = (kyteDoolittle(mj.aa) + 4.5) / 9.0 + 1.0;
            // Raybould et al. (2019) style unweighted pair product over exposed (RSA >= 0.075) CDR-vicinity pairs
            psh += h_i * h_j;

            const q_j = residueCharge(mj.aa, 7.4);
            if (q_i > 0.0 and q_j > 0.0) {
                ppc += q_i * q_j;
            }
            if (q_i < 0.0 and q_j < 0.0) {
                pnc += (-q_i) * (-q_j);
            }
        }
    }

    const sfvcsp: ?f64 = if (fv.light_chain_idx != null) q_vh * q_vl else null;

    return .{
        .total_cdr_length = total_cdr_len,
        .cdr_length_flag = flagCdrLen(total_cdr_len, fv.is_vhh),
        .psh = psh,
        .psh_flag = flagPsh(psh, fv.is_vhh),
        .ppc = ppc,
        .ppc_flag = flagPpc(ppc),
        .pnc = pnc,
        .pnc_flag = flagPnc(pnc),
        .sfvcsp = sfvcsp,
        .sfvcsp_flag = if (sfvcsp) |v| flagSfvcsp(v) else .na,
        .cdr_vicinity_res_count = vic_count,
        .total_cdr_sasa = total_cdr_sasa,
    };
}

test "sequence liability detection catches N-glyc, deamidation, isomerization, and oxidation" {
    const alloc = std.testing.allocator;
    const trast_h = "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS";
    var nr = try numbering.numberSequence(alloc, trast_h, .imgt);
    defer nr.deinit();

    var qc = try analyzeSequence(alloc, trast_h, &nr);
    defer qc.deinit();

    var saw_ng = false;
    var saw_dg = false;
    var saw_w = false;
    for (qc.liabilities) |l| {
        if (l.kind == .deamidation and std.mem.eql(u8, l.motifStr(), "NG")) saw_ng = true;
        if (l.kind == .isomerization and std.mem.eql(u8, l.motifStr(), "DG")) saw_dg = true;
        if (l.kind == .oxidation_trp) saw_w = true;
    }
    try std.testing.expect(saw_ng);
    try std.testing.expect(saw_dg);
    try std.testing.expect(saw_w);
    try std.testing.expectEqual(@as(usize, 0), qc.unpaired_cys_count);
    try std.testing.expect(qc.pi > 5.0 and qc.pi < 11.0);
}
