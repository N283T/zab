//! 3D structural antibody/nanobody analysis built on `zbiokit-commons`.
//!
//! Features:
//! - Unified PDB / mmCIF / BinaryCIF (including `.gz` / `.zst`) structure loader
//! - Automatic Heavy / Light / VHH / Antigen chain classification and 3D numbering
//! - VH–VL Fv pairing (supports multi-Fab IgGs such as 1IGT and standalone VHHs)
//! - CDR-H3 length, stem/apex geometry, and torso kinked/extended classification
//! - ABangle-style VH–VL packing angle (`HL`, `HC1`, `LC1`, `dc`)
//! - Spatial-grid-accelerated 3D paratope & epitope contact detection (default 4.5 Å)

const std = @import("std");
const commons = @import("zbiokit_commons");
const numbering = @import("numbering.zig");
const Allocator = std.mem.Allocator;

const Vec3 = commons.geom.Vec3;
const AutoGrid = commons.spatial.AutoGrid;

pub const Atom = struct {
    x: f64,
    y: f64,
    z: f64,
    name: [4]u8,
    name_len: u8,
    element: [2]u8,
    elem_len: u8,
    res_idx: u32,

    pub fn atomName(self: *const Atom) []const u8 {
        return self.name[0..self.name_len];
    }

    pub fn elementSymbol(self: *const Atom) []const u8 {
        return self.element[0..self.elem_len];
    }

    pub fn pos(self: *const Atom) Vec3 {
        return .{ .x = self.x, .y = self.y, .z = self.z };
    }
};

pub const Residue = struct {
    chain_idx: u32,
    seq_idx: u32,
    res_seq: i32,
    ins_code: u8,
    res_name: [4]u8,
    res_name_len: u8,
    aa: u8,
    ca_idx: ?u32 = null,
    cb_idx: ?u32 = null,
    atom_start: u32 = 0,
    atom_end: u32 = 0,

    pub fn resName(self: *const Residue) []const u8 {
        return self.res_name[0..self.res_name_len];
    }
};

pub const Chain = struct {
    id: [8]u8,
    id_len: u8,
    sequence: []u8,
    res_start: u32,
    res_end: u32,
    numbering_res: ?numbering.NumberingResult = null,

    pub fn chainId(self: *const Chain) []const u8 {
        return self.id[0..self.id_len];
    }

    pub fn chainType(self: *const Chain) numbering.ChainType {
        if (self.numbering_res) |nr| return nr.chain_type;
        return .unknown;
    }

    pub fn isAntibody(self: *const Chain) bool {
        return self.numbering_res != null;
    }

    /// Look up the residue belonging to a given IMGT number (ins = ' ') on this chain.
    pub fn findResidueByImgt(self: *const Chain, residues: []const Residue, num: u16, ins: u8) ?u32 {
        const nr = self.numbering_res orelse return null;
        for (nr.residues) |r| {
            if (r.imgt.num == num and r.imgt.ins == ins) {
                const ri = self.res_start + @as(u32, @intCast(r.seq_idx));
                if (ri < residues.len) return ri;
            }
        }
        return null;
    }
};

pub const Structure = struct {
    allocator: Allocator,
    atoms: []Atom,
    residues: []Residue,
    chains: []Chain,

    pub fn deinit(self: *Structure) void {
        for (self.chains) |*c| {
            self.allocator.free(c.sequence);
            if (c.numbering_res) |*nr| nr.deinit();
        }
        self.allocator.free(self.chains);
        self.allocator.free(self.residues);
        self.allocator.free(self.atoms);
        self.* = undefined;
    }

    pub fn annotateChains(self: *Structure, scheme: numbering.Scheme) !void {
        return self.annotateChainsWithDb(scheme, numbering.GermlineDb.builtin());
    }

    pub fn annotateChainsWithDb(self: *Structure, scheme: numbering.Scheme, db: numbering.GermlineDb) !void {
        for (self.chains) |*c| {
            if (c.numbering_res) |*nr| {
                nr.deinit();
                c.numbering_res = null;
            }
            if (c.sequence.len < 60) continue;
            c.numbering_res = numbering.numberSequenceWithDb(self.allocator, c.sequence, scheme, db) catch |err| switch (err) {
                error.NotAnAntibody, error.SequenceTooShort => null,
                error.OutOfMemory => return error.OutOfMemory,
            };
        }
    }
};

pub const H3TorsoClass = enum {
    kinked,
    extended,
    unknown,

    pub fn label(self: H3TorsoClass) []const u8 {
        return switch (self) {
            .kinked => "kinked",
            .extended => "extended",
            .unknown => "unknown",
        };
    }
};

pub const H3Geometry = struct {
    chain_id: [8]u8,
    chain_id_len: u8,
    imgt_length: usize,
    kabat_length: usize,
    stem_ca_dist: ?f64,
    apex_height: ?f64,
    tau_101_deg: ?f64,
    alpha_101_deg: ?f64,
    torso: H3TorsoClass,

    pub fn chainId(self: *const H3Geometry) []const u8 {
        return self.chain_id[0..self.chain_id_len];
    }
};

pub const PackingAngles = struct {
    vh_chain_idx: u32,
    vl_chain_idx: u32,
    dc_angstrom: f64,
    hl_angle_deg: f64,
    hc1_deg: f64,
    lc1_deg: f64,
};

pub const FvUnit = struct {
    heavy_chain_idx: u32,
    light_chain_idx: ?u32,
    is_vhh: bool,
    h3: H3Geometry,
    packing: ?PackingAngles,
};

pub const ContactResidue = struct {
    chain_idx: u32,
    res_idx: u32,
    is_paratope: bool,
    numbered_pos: ?numbering.Position,
    region: numbering.Region,
    min_dist: f64,
    contact_count: u32,
    partner_chain_idx: u32,
};

pub const ParatopeReport = struct {
    allocator: Allocator,
    cutoff: f64,
    fv_units: []FvUnit,
    paratope: []ContactResidue,
    epitope: []ContactResidue,
    antigen_chain_count: usize,

    pub fn deinit(self: *ParatopeReport) void {
        self.allocator.free(self.fv_units);
        self.allocator.free(self.paratope);
        self.allocator.free(self.epitope);
        self.* = undefined;
    }
};

// ============================================================================
// Residue name mapping (3-letter -> 1-letter)
// ============================================================================

pub fn res3ToAa(raw: []const u8) ?u8 {
    var buf: [3]u8 = undefined;
    if (raw.len < 3) return null;
    for (0..3) |i| buf[i] = std.ascii.toUpper(raw[i]);
    const s = buf[0..3];
    if (std.mem.eql(u8, s, "ALA")) return 'A';
    if (std.mem.eql(u8, s, "ARG")) return 'R';
    if (std.mem.eql(u8, s, "ASN")) return 'N';
    if (std.mem.eql(u8, s, "ASP")) return 'D';
    if (std.mem.eql(u8, s, "CYS") or std.mem.eql(u8, s, "CYX") or std.mem.eql(u8, s, "CSO")) return 'C';
    if (std.mem.eql(u8, s, "GLN")) return 'Q';
    if (std.mem.eql(u8, s, "GLU")) return 'E';
    if (std.mem.eql(u8, s, "GLY")) return 'G';
    if (std.mem.eql(u8, s, "HIS") or std.mem.eql(u8, s, "HSD") or std.mem.eql(u8, s, "HSE") or std.mem.eql(u8, s, "HSP")) return 'H';
    if (std.mem.eql(u8, s, "ILE")) return 'I';
    if (std.mem.eql(u8, s, "LEU")) return 'L';
    if (std.mem.eql(u8, s, "LYS")) return 'K';
    if (std.mem.eql(u8, s, "MET") or std.mem.eql(u8, s, "MSE")) return 'M';
    if (std.mem.eql(u8, s, "PHE")) return 'F';
    if (std.mem.eql(u8, s, "PRO")) return 'P';
    if (std.mem.eql(u8, s, "SER") or std.mem.eql(u8, s, "SEP")) return 'S';
    if (std.mem.eql(u8, s, "THR") or std.mem.eql(u8, s, "TPO")) return 'T';
    if (std.mem.eql(u8, s, "TRP")) return 'W';
    if (std.mem.eql(u8, s, "TYR") or std.mem.eql(u8, s, "PTR")) return 'Y';
    if (std.mem.eql(u8, s, "VAL")) return 'V';
    if (std.mem.eql(u8, s, "UNK") or std.mem.eql(u8, s, "SEC")) return 'X';
    return null;
}

const RawAtom = struct {
    chain_id: []const u8,
    res_name: []const u8,
    atom_name: []const u8,
    element: []const u8,
    res_seq: i32,
    ins_code: u8,
    alt_loc: u8,
    x: f64,
    y: f64,
    z: f64,
    occupancy: f64,
    is_hetatm: bool,
    model_num: i32,
};

fn copyFixed(comptime N: usize, src: []const u8) struct { data: [N]u8, len: u8 } {
    var data: [N]u8 = @splat(0);
    const n: usize = @min(N, src.len);
    @memcpy(data[0..n], src[0..n]);
    return .{ .data = data, .len = @intCast(n) };
}

fn isHydrogen(atom_name: []const u8, element: []const u8) bool {
    if (element.len > 0) {
        const e0 = std.ascii.toUpper(element[0]);
        if (e0 == 'H' or e0 == 'D') {
            if (element.len == 1) return true;
        }
    }
    if (atom_name.len > 0 and std.ascii.toUpper(atom_name[0]) == 'H' and element.len == 0) {
        return true;
    }
    return false;
}

fn buildStructureFromRaw(allocator: Allocator, raw: []const RawAtom) !Structure {
    var atoms: std.ArrayList(Atom) = .empty;
    errdefer atoms.deinit(allocator);
    var residues: std.ArrayList(Residue) = .empty;
    errdefer residues.deinit(allocator);
    var chains: std.ArrayList(Chain) = .empty;
    errdefer {
        for (chains.items) |c| allocator.free(c.sequence);
        chains.deinit(allocator);
    }

    var seq_buf: std.ArrayList(u8) = .empty;
    defer seq_buf.deinit(allocator);

    var cur_chain_idx: ?u32 = null;
    var cur_chain_id: []const u8 = "";
    var cur_res_idx: ?u32 = null;
    var cur_res_seq: i32 = 0;
    var cur_ins: u8 = 0;
    var cur_res_name: []const u8 = "";
    var first_model: ?i32 = null;

    for (raw) |ra| {
        if (first_model == null) first_model = ra.model_num;
        if (ra.model_num != first_model.?) continue;
        // Keep MSE as selenomethionine even when marked HETATM
        if (ra.is_hetatm and !std.ascii.eqlIgnoreCase(ra.res_name, "MSE")) continue;
        const aa = res3ToAa(ra.res_name) orelse continue;
        // Keep blank or 'A' alternate conformation only
        if (ra.alt_loc != 0 and ra.alt_loc != ' ' and ra.alt_loc != '.' and ra.alt_loc != '?' and ra.alt_loc != 'A') continue;
        if (isHydrogen(ra.atom_name, ra.element)) continue;

        const same_chain = cur_chain_idx != null and std.mem.eql(u8, ra.chain_id, cur_chain_id);
        if (!same_chain) {
            // Finalize previous chain
            if (cur_chain_idx) |ci| {
                chains.items[ci].res_end = @intCast(residues.items.len);
                chains.items[ci].sequence = try seq_buf.toOwnedSlice(allocator);
                seq_buf = .empty;
            }
            const cf = copyFixed(8, ra.chain_id);
            const ci: u32 = @intCast(chains.items.len);
            try chains.append(allocator, .{
                .id = cf.data,
                .id_len = cf.len,
                .sequence = &.{},
                .res_start = @intCast(residues.items.len),
                .res_end = @intCast(residues.items.len),
            });
            cur_chain_idx = ci;
            cur_chain_id = ra.chain_id;
            cur_res_idx = null;
        }

        const same_res = same_chain and cur_res_idx != null and
            ra.res_seq == cur_res_seq and ra.ins_code == cur_ins and
            std.mem.eql(u8, ra.res_name, cur_res_name);

        if (!same_res) {
            if (cur_res_idx) |ri| {
                residues.items[ri].atom_end = @intCast(atoms.items.len);
            }
            const rf = copyFixed(4, ra.res_name);
            const ri: u32 = @intCast(residues.items.len);
            try residues.append(allocator, .{
                .chain_idx = cur_chain_idx.?,
                .seq_idx = @intCast(seq_buf.items.len),
                .res_seq = ra.res_seq,
                .ins_code = ra.ins_code,
                .res_name = rf.data,
                .res_name_len = rf.len,
                .aa = aa,
                .atom_start = @intCast(atoms.items.len),
                .atom_end = @intCast(atoms.items.len),
            });
            try seq_buf.append(allocator, aa);
            cur_res_idx = ri;
            cur_res_seq = ra.res_seq;
            cur_ins = ra.ins_code;
            cur_res_name = ra.res_name;
        }

        const nf = copyFixed(4, ra.atom_name);
        const ef = copyFixed(2, ra.element);
        const ai: u32 = @intCast(atoms.items.len);
        try atoms.append(allocator, .{
            .x = ra.x,
            .y = ra.y,
            .z = ra.z,
            .name = nf.data,
            .name_len = nf.len,
            .element = ef.data,
            .elem_len = ef.len,
            .res_idx = cur_res_idx.?,
        });
        if (std.mem.eql(u8, ra.atom_name, "CA") and residues.items[cur_res_idx.?].ca_idx == null) {
            residues.items[cur_res_idx.?].ca_idx = ai;
        } else if (std.mem.eql(u8, ra.atom_name, "CB") and residues.items[cur_res_idx.?].cb_idx == null) {
            residues.items[cur_res_idx.?].cb_idx = ai;
        }
    }

    if (cur_res_idx) |ri| {
        residues.items[ri].atom_end = @intCast(atoms.items.len);
    }
    if (cur_chain_idx) |ci| {
        chains.items[ci].res_end = @intCast(residues.items.len);
        chains.items[ci].sequence = try seq_buf.toOwnedSlice(allocator);
    }

    return .{
        .allocator = allocator,
        .atoms = try atoms.toOwnedSlice(allocator),
        .residues = try residues.toOwnedSlice(allocator),
        .chains = try chains.toOwnedSlice(allocator),
    };
}

pub fn loadStructure(allocator: Allocator, io: std.Io, path: []const u8) !Structure {
    const max_bytes: usize = 256 * 1024 * 1024;
    const data = try commons.io.compress.readFileMaybeCompressed(allocator, io, path, max_bytes);
    defer allocator.free(data);

    const det = commons.io.format.fromPath(path);
    const fmt = if (det.format == .unknown and commons.io.bcif.looksLike(data))
        commons.io.format.FileFormat.bcif
    else
        det.format;

    return switch (fmt) {
        .pdb, .pqr => parsePdbStructure(allocator, data),
        .mmcif => parseCifStructure(allocator, data),
        .bcif => parseBcifStructure(allocator, data),
        else => if (commons.io.bcif.looksLike(data))
            parseBcifStructure(allocator, data)
        else if (std.mem.indexOf(u8, data[0..@min(data.len, 2048)], "_atom_site.") != null)
            parseCifStructure(allocator, data)
        else
            parsePdbStructure(allocator, data),
    };
}

pub fn parsePdbStructure(allocator: Allocator, data: []const u8) !Structure {
    const parsed = try commons.io.pdb.parseAtoms(allocator, data, .{ .include_hetatm = true });
    defer allocator.free(parsed);

    var raw = try allocator.alloc(RawAtom, parsed.len);
    defer allocator.free(raw);
    var chain_bytes = try allocator.alloc(u8, parsed.len);
    defer allocator.free(chain_bytes);

    for (parsed, 0..) |a, i| {
        chain_bytes[i] = a.chain_id;
        raw[i] = .{
            .chain_id = chain_bytes[i .. i + 1],
            .res_name = a.res_name,
            .atom_name = a.name,
            .element = a.element,
            .res_seq = a.res_seq,
            .ins_code = a.i_code,
            .alt_loc = a.alt_loc,
            .x = a.x,
            .y = a.y,
            .z = a.z,
            .occupancy = a.occupancy,
            .is_hetatm = a.is_hetatm,
            .model_num = a.model_num,
        };
    }
    return buildStructureFromRaw(allocator, raw);
}

pub fn parseCifStructure(allocator: Allocator, data: []const u8) !Structure {
    var parsed = try commons.io.cif_parser.parseAtomSites(allocator, data, .{
        .include_hetatm = true,
        .first_model_only = true,
        .prefer_auth = true,
    });
    defer parsed.deinit();

    var raw = try allocator.alloc(RawAtom, parsed.atoms.len);
    defer allocator.free(raw);

    for (parsed.atoms, 0..) |a, i| {
        raw[i] = .{
            .chain_id = if (a.auth_chain_id.len > 0) a.auth_chain_id else a.chain_id,
            .res_name = a.comp_id,
            .atom_name = a.atom_name,
            .element = a.type_symbol,
            .res_seq = if (a.auth_seq_id != 0) a.auth_seq_id else a.seq_id,
            .ins_code = a.ins_code,
            .alt_loc = a.alt_id,
            .x = a.x,
            .y = a.y,
            .z = a.z,
            .occupancy = a.occupancy,
            .is_hetatm = a.is_hetatm,
            .model_num = a.model_num,
        };
    }
    return buildStructureFromRaw(allocator, raw);
}

fn bcifText(col: commons.io.bcif.Column, i: usize) ?[]const u8 {
    if (i >= col.values.len) return null;
    const v = col.values[i];
    if (v.kind != .present) return null;
    return v.text;
}

pub fn parseBcifStructure(allocator: Allocator, data: []const u8) !Structure {
    var doc = try commons.io.bcif.parse(allocator, data);
    defer doc.deinit();
    if (doc.blocks.len == 0) return buildStructureFromRaw(allocator, &.{});
    const cat = doc.blocks[0].category("_atom_site") orelse doc.blocks[0].category("atom_site") orelse return buildStructureFromRaw(allocator, &.{});

    const c_group = cat.column("group_PDB");
    const c_chain = cat.column("auth_asym_id") orelse cat.column("label_asym_id");
    const c_comp = cat.column("label_comp_id") orelse cat.column("auth_comp_id");
    const c_atom = cat.column("label_atom_id") orelse cat.column("auth_atom_id");
    const c_elem = cat.column("type_symbol");
    const c_seq = cat.column("auth_seq_id") orelse cat.column("label_seq_id");
    const c_ins = cat.column("pdbx_PDB_ins_code");
    const c_alt = cat.column("label_alt_id");
    const c_x = cat.column("Cartn_x");
    const c_y = cat.column("Cartn_y");
    const c_z = cat.column("Cartn_z");
    const c_mod = cat.column("pdbx_PDB_model_num");

    if (c_chain == null or c_comp == null or c_atom == null or c_x == null or c_y == null or c_z == null) {
        return buildStructureFromRaw(allocator, &.{});
    }

    const nrows = cat.rowCount();
    var raw = try allocator.alloc(RawAtom, nrows);
    defer allocator.free(raw);

    for (0..nrows) |i| {
        const grp = if (c_group) |c| bcifText(c, i) orelse "ATOM" else "ATOM";
        const ins_s = if (c_ins) |c| bcifText(c, i) orelse "" else "";
        const alt_s = if (c_alt) |c| bcifText(c, i) orelse "" else "";
        const seq_s = if (c_seq) |c| bcifText(c, i) orelse "" else "";
        const mod_s = if (c_mod) |c| bcifText(c, i) orelse "" else "";
        const xs = bcifText(c_x.?, i) orelse "0";
        const ys = bcifText(c_y.?, i) orelse "0";
        const zs = bcifText(c_z.?, i) orelse "0";
        raw[i] = .{
            .chain_id = bcifText(c_chain.?, i) orelse "A",
            .res_name = bcifText(c_comp.?, i) orelse "UNK",
            .atom_name = bcifText(c_atom.?, i) orelse "",
            .element = if (c_elem) |c| bcifText(c, i) orelse "" else "",
            .res_seq = std.fmt.parseInt(i32, seq_s, 10) catch @intCast(i + 1),
            .ins_code = if (ins_s.len > 0) ins_s[0] else 0,
            .alt_loc = if (alt_s.len > 0) alt_s[0] else 0,
            .x = std.fmt.parseFloat(f64, xs) catch 0.0,
            .y = std.fmt.parseFloat(f64, ys) catch 0.0,
            .z = std.fmt.parseFloat(f64, zs) catch 0.0,
            .occupancy = 1.0,
            .is_hetatm = std.mem.eql(u8, grp, "HETATM"),
            .model_num = std.fmt.parseInt(i32, mod_s, 10) catch 1,
        };
    }
    return buildStructureFromRaw(allocator, raw);
}

// ============================================================================
// CDR-H3 geometry & torso classification
// ============================================================================

fn distPointToSegment(p: Vec3, a: Vec3, b: Vec3) f64 {
    const ab = b.sub(a);
    const len_sq = ab.dot(ab);
    if (len_sq < 1e-12) return p.sub(a).norm();
    const t = std.math.clamp(p.sub(a).dot(ab) / len_sq, 0.0, 1.0);
    const proj = a.add(ab.scale(t));
    return p.sub(proj).norm();
}

pub fn computeH3Geometry(s: *const Structure, chain_idx: u32) H3Geometry {
    const c = &s.chains[chain_idx];
    var geom: H3Geometry = .{
        .chain_id = c.id,
        .chain_id_len = c.id_len,
        .imgt_length = 0,
        .kabat_length = 0,
        .stem_ca_dist = null,
        .apex_height = null,
        .tau_101_deg = null,
        .alpha_101_deg = null,
        .torso = .unknown,
    };

    const nr = c.numbering_res orelse return geom;
    var h3_indices: [80]u32 = undefined;
    var h3_len: usize = 0;
    for (nr.residues) |r| {
        if (r.imgt.num >= 105 and r.imgt.num <= 117) {
            if (h3_len < h3_indices.len) {
                h3_indices[h3_len] = c.res_start + @as(u32, @intCast(r.seq_idx));
                h3_len += 1;
            }
        }
    }
    geom.imgt_length = h3_len;
    geom.kabat_length = h3_len -| 2;

    const c104_ri = c.findResidueByImgt(s.residues, 104, ' ');
    const w118_ri = c.findResidueByImgt(s.residues, 118, ' ');
    if (c104_ri != null and w118_ri != null) {
        const ca104_i = s.residues[c104_ri.?].ca_idx;
        const ca118_i = s.residues[w118_ri.?].ca_idx;
        if (ca104_i != null and ca118_i != null) {
            const p104 = s.atoms[ca104_i.?].pos();
            const p118 = s.atoms[ca118_i.?].pos();
            geom.stem_ca_dist = p118.sub(p104).norm();

            var max_h: f64 = 0.0;
            for (h3_indices[0..h3_len]) |ri| {
                if (s.residues[ri].ca_idx) |cai| {
                    const h = distPointToSegment(s.atoms[cai].pos(), p104, p118);
                    if (h > max_h) max_h = h;
                }
            }
            geom.apex_height = max_h;
        }
    }

    // Torso kinked vs extended (Shirai 1996 / Weitzner et al. 2015 tau_101 / alpha_101):
    // Measured at the C-terminal anchor 4-tuple ending at W118 (IMGT 115, 116, 117, 118 == Kabat 100x, 101, 102, 103).
    if (h3_len >= 3 and w118_ri != null) {
        const r0 = h3_indices[h3_len - 3]; // n-3 (Kabat ~100x)
        const r1 = h3_indices[h3_len - 2]; // n-2 (Kabat 101)
        const r2 = h3_indices[h3_len - 1]; // n-1 (Kabat 102)
        const r3 = w118_ri.?; // n   (Kabat 103 / IMGT 118)
        if (s.residues[r0].ca_idx != null and s.residues[r1].ca_idx != null and
            s.residues[r2].ca_idx != null and s.residues[r3].ca_idx != null)
        {
            const p0 = s.atoms[s.residues[r0].ca_idx.?].pos();
            const p1 = s.atoms[s.residues[r1].ca_idx.?].pos();
            const p2 = s.atoms[s.residues[r2].ca_idx.?].pos();
            const p3 = s.atoms[s.residues[r3].ca_idx.?].pos();
            const tau = std.math.radiansToDegrees(commons.geom.dihedral(p0, p1, p2, p3));
            const alpha = std.math.radiansToDegrees(commons.geom.angle(p0, p1, p2));
            geom.tau_101_deg = tau;
            geom.alpha_101_deg = alpha;
            if (tau > -10.0 and tau < 120.0 and alpha > 75.0 and alpha < 130.0) {
                geom.torso = .kinked;
            } else {
                geom.torso = .extended;
            }
        }
    }

    return geom;
}

// ============================================================================
// ABangle-style VH–VL packing angle
// ============================================================================

const vh_core_imgt = [_]u16{ 40, 41, 42, 43, 44, 51, 52, 53, 54, 96, 97, 98, 99, 100, 101, 102, 103, 104 };
const vl_core_imgt = [_]u16{ 40, 41, 42, 43, 44, 51, 52, 53, 54, 96, 97, 98, 99, 100, 101, 102, 103, 104 };

fn collectCoreCa(s: *const Structure, chain_idx: u32, imgt_pos: []const u16, out: *[32]Vec3) usize {
    const c = &s.chains[chain_idx];
    var n: usize = 0;
    for (imgt_pos) |p| {
        if (c.findResidueByImgt(s.residues, p, ' ')) |ri| {
            if (s.residues[ri].ca_idx) |cai| {
                if (n < out.len) {
                    out[n] = s.atoms[cai].pos();
                    n += 1;
                }
            }
        }
    }
    return n;
}

fn frameAxisPair(s: *const Structure, chain_idx: u32, pos_a: u16, pos_b: u16) ?Vec3 {
    const c = &s.chains[chain_idx];
    const ra = c.findResidueByImgt(s.residues, pos_a, ' ') orelse return null;
    const rb = c.findResidueByImgt(s.residues, pos_b, ' ') orelse return null;
    const ca = s.residues[ra].ca_idx orelse return null;
    const cb = s.residues[rb].ca_idx orelse return null;
    const v = s.atoms[cb].pos().sub(s.atoms[ca].pos());
    const len = v.norm();
    if (len < 1e-6) return null;
    return v.scale(1.0 / len);
}

fn signedAngleBetween(a: Vec3, b: Vec3, axis: Vec3) f64 {
    const ax_len = axis.norm();
    if (ax_len < 1e-9) return 0.0;
    const u = axis.scale(1.0 / ax_len);
    const ap = a.sub(u.scale(a.dot(u)));
    const bp = b.sub(u.scale(b.dot(u)));
    const al = ap.norm();
    const bl = bp.norm();
    if (al < 1e-9 or bl < 1e-9) return 0.0;
    const an = ap.scale(1.0 / al);
    const bn = bp.scale(1.0 / bl);
    const cos_t = std.math.clamp(an.dot(bn), -1.0, 1.0);
    const sin_t = u.dot(an.cross(bn));
    return std.math.radiansToDegrees(std.math.atan2(sin_t, cos_t));
}

pub fn computePackingAngles(s: *const Structure, vh_idx: u32, vl_idx: u32) ?PackingAngles {
    var vh_pts: [32]Vec3 = undefined;
    var vl_pts: [32]Vec3 = undefined;
    const nh = collectCoreCa(s, vh_idx, &vh_core_imgt, &vh_pts);
    const nl = collectCoreCa(s, vl_idx, &vl_core_imgt, &vl_pts);
    if (nh < 6 or nl < 6) return null;

    const ch = commons.geom.centroid(vh_pts[0..nh]);
    const cl = commons.geom.centroid(vl_pts[0..nl]);
    const c_vec = cl.sub(ch);
    const dc = c_vec.norm();
    if (dc < 1e-6) return null;
    const c_unit = c_vec.scale(1.0 / dc);

    // β-sheet plane direction along the C->W strand direction (IMGT 104 -> 41) for VH,
    // opposite orientation (IMGT 41 -> 104) for VL to match the ABangle signed torsion convention.
    const h1 = frameAxisPair(s, vh_idx, 104, 41) orelse return null;
    const l1 = frameAxisPair(s, vl_idx, 41, 104) orelse return null;

    const hl = signedAngleBetween(h1, l1, c_unit);
    const hc1 = std.math.radiansToDegrees(std.math.acos(std.math.clamp(h1.dot(c_unit), -1.0, 1.0)));
    const lc1 = std.math.radiansToDegrees(std.math.acos(std.math.clamp(l1.dot(c_unit.scale(-1.0)), -1.0, 1.0)));

    return .{
        .vh_chain_idx = vh_idx,
        .vl_chain_idx = vl_idx,
        .dc_angstrom = dc,
        .hl_angle_deg = hl,
        .hc1_deg = hc1,
        .lc1_deg = lc1,
    };
}

// ============================================================================
// Fv assembly pairing + 3D paratope / epitope contact detection
// ============================================================================

pub fn pairFvUnits(allocator: Allocator, s: *const Structure) ![]FvUnit {
    var units: std.ArrayList(FvUnit) = .empty;
    errdefer units.deinit(allocator);

    var light_used = try allocator.alloc(bool, s.chains.len);
    defer allocator.free(light_used);
    @memset(light_used, false);

    for (s.chains, 0..) |*ch, ci| {
        const ct = ch.chainType();
        if (!ct.isHeavyLike()) continue;

        const uci: u32 = @intCast(ci);
        var paired_light: ?u32 = null;
        var packing: ?PackingAngles = null;

        if (ct == .heavy) {
            var best_dist: f64 = 28.0;
            const c104_h = ch.findResidueByImgt(s.residues, 104, ' ');
            for (s.chains, 0..) |*lc, li| {
                if (light_used[li] or !lc.chainType().isLight()) continue;
                const c104_l = lc.findResidueByImgt(s.residues, 104, ' ');
                const dist: f64 = blk: {
                    if (c104_h != null and c104_l != null) {
                        const ca_h = s.residues[c104_h.?].ca_idx;
                        const ca_l = s.residues[c104_l.?].ca_idx;
                        if (ca_h != null and ca_l != null) {
                            break :blk s.atoms[ca_l.?].pos().sub(s.atoms[ca_h.?].pos()).norm();
                        }
                    }
                    break :blk 999.0;
                };
                if (dist < best_dist) {
                    best_dist = dist;
                    paired_light = @intCast(li);
                }
            }
            if (paired_light) |li| {
                light_used[li] = true;
                packing = computePackingAngles(s, uci, li);
            }
        }

        try units.append(allocator, .{
            .heavy_chain_idx = uci,
            .light_chain_idx = paired_light,
            .is_vhh = (ct == .vhh),
            .h3 = computeH3Geometry(s, uci),
            .packing = packing,
        });
    }

    return units.toOwnedSlice(allocator);
}

pub fn computeParatope(
    allocator: Allocator,
    s: *const Structure,
    cutoff: f64,
) !ParatopeReport {
    const fvs = try pairFvUnits(allocator, s);
    errdefer allocator.free(fvs);

    var ag_atoms_pts: std.ArrayList([3]f64) = .empty;
    defer ag_atoms_pts.deinit(allocator);
    var ag_atom_res: std.ArrayList(u32) = .empty;
    defer ag_atom_res.deinit(allocator);
    var ag_atom_chain: std.ArrayList(u32) = .empty;
    defer ag_atom_chain.deinit(allocator);

    var ag_chain_count: usize = 0;
    for (s.chains, 0..) |*ch, ci| {
        if (ch.isAntibody()) continue;
        ag_chain_count += 1;
        for (ch.res_start..ch.res_end) |ri| {
            const res = &s.residues[ri];
            for (res.atom_start..res.atom_end) |ai| {
                const a = &s.atoms[ai];
                try ag_atoms_pts.append(allocator, .{ a.x, a.y, a.z });
                try ag_atom_res.append(allocator, @intCast(ri));
                try ag_atom_chain.append(allocator, @intCast(ci));
            }
        }
    }

    if (ag_atoms_pts.items.len == 0) {
        return .{
            .allocator = allocator,
            .cutoff = cutoff,
            .fv_units = fvs,
            .paratope = &.{},
            .epitope = &.{},
            .antigen_chain_count = 0,
        };
    }

    var grid = (try AutoGrid.init(allocator, ag_atoms_pts.items, cutoff)) orelse {
        return .{
            .allocator = allocator,
            .cutoff = cutoff,
            .fv_units = fvs,
            .paratope = &.{},
            .epitope = &.{},
            .antigen_chain_count = ag_chain_count,
        };
    };
    defer grid.deinit(allocator);

    const cutoff_sq = cutoff * cutoff;
    var epi_min = try allocator.alloc(f64, s.residues.len);
    defer allocator.free(epi_min);
    @memset(epi_min, 1e9);
    var epi_cnt = try allocator.alloc(u32, s.residues.len);
    defer allocator.free(epi_cnt);
    @memset(epi_cnt, 0);
    var epi_partner = try allocator.alloc(u32, s.residues.len);
    defer allocator.free(epi_partner);
    @memset(epi_partner, 0);

    var paratope: std.ArrayList(ContactResidue) = .empty;
    errdefer paratope.deinit(allocator);

    for (s.chains, 0..) |*ch, ci| {
        const nr = ch.numbering_res orelse continue;
        // Build quick map from seq_idx -> NumberedResidue
        for (nr.residues) |nres| {
            const ri = ch.res_start + @as(u32, @intCast(nres.seq_idx));
            if (ri >= s.residues.len) continue;
            const res = &s.residues[ri];

            var min_d_sq: f64 = 1e18;
            var contacts: u32 = 0;
            var best_partner: u32 = 0;

            for (res.atom_start..res.atom_end) |ai| {
                const a = &s.atoms[ai];
                var it = grid.neighbors(.{ a.x, a.y, a.z }) orelse continue;
                while (it.next()) |agi| {
                    const p = ag_atoms_pts.items[agi];
                    const dx = a.x - p[0];
                    const dy = a.y - p[1];
                    const dz = a.z - p[2];
                    const d_sq = dx * dx + dy * dy + dz * dz;
                    if (d_sq <= cutoff_sq) {
                        contacts += 1;
                        if (d_sq < min_d_sq) {
                            min_d_sq = d_sq;
                            best_partner = ag_atom_chain.items[agi];
                        }
                        const ari = ag_atom_res.items[agi];
                        const d = @sqrt(d_sq);
                        if (d < epi_min[ari]) {
                            epi_min[ari] = d;
                            epi_partner[ari] = @intCast(ci);
                        }
                        epi_cnt[ari] += 1;
                    }
                }
            }

            if (contacts > 0) {
                try paratope.append(allocator, .{
                    .chain_idx = @intCast(ci),
                    .res_idx = ri,
                    .is_paratope = true,
                    .numbered_pos = nres.pos,
                    .region = nres.region,
                    .min_dist = @sqrt(min_d_sq),
                    .contact_count = contacts,
                    .partner_chain_idx = best_partner,
                });
            }
        }
    }

    var epitope: std.ArrayList(ContactResidue) = .empty;
    errdefer epitope.deinit(allocator);
    for (s.residues, 0..) |res, ri| {
        if (epi_cnt[ri] > 0) {
            try epitope.append(allocator, .{
                .chain_idx = res.chain_idx,
                .res_idx = @intCast(ri),
                .is_paratope = false,
                .numbered_pos = null,
                .region = .none,
                .min_dist = epi_min[ri],
                .contact_count = epi_cnt[ri],
                .partner_chain_idx = epi_partner[ri],
            });
        }
    }

    return .{
        .allocator = allocator,
        .cutoff = cutoff,
        .fv_units = fvs,
        .paratope = try paratope.toOwnedSlice(allocator),
        .epitope = try epitope.toOwnedSlice(allocator),
        .antigen_chain_count = ag_chain_count,
    };
}

test "res3ToAa handles standard and modified residues" {
    try std.testing.expectEqual(@as(?u8, 'A'), res3ToAa("ALA"));
    try std.testing.expectEqual(@as(?u8, 'M'), res3ToAa("MSE"));
    try std.testing.expectEqual(@as(?u8, 'H'), res3ToAa("HSD"));
    try std.testing.expectEqual(@as(?u8, null), res3ToAa("HOH"));
}
