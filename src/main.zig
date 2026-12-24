//! `zab` CLI: antibody & nanobody numbering, CDR extraction, paratope/epitope analysis, and QC.

const std = @import("std");
const build_options = @import("build_options");
const commons = @import("zbiokit_commons");
const zab = @import("zab");
const Allocator = std.mem.Allocator;

const Command = enum {
    number,
    cdr,
    paratope,
    qc,
};

const Args = struct {
    cmd: Command,
    input_path: []const u8,
    scheme: zab.numbering.Scheme = .imgt,
    cutoff: f64 = 4.5,
    germlines_path: ?[]const u8 = null,
    json: bool = false,
};

fn printUsage(w: *std.Io.Writer) !void {
    try w.writeAll(
        \\zab — Pure-Zig Antibody & Nanobody Numbering, Paratope & Developability QC
        \\
        \\Usage:
        \\  zab number   <in.fasta|pdb|cif|bcif> [--scheme imgt|chothia|kabat|aho] [--germlines FILE.tsv] [--json]
        \\  zab cdr      <in.fasta|pdb|cif|bcif> [--scheme imgt|chothia|kabat|aho] [--germlines FILE.tsv] [--json]
        \\  zab paratope <complex.pdb|cif|bcif>  [--cutoff 4.5] [--scheme imgt|chothia|kabat|aho] [--germlines FILE.tsv] [--json]
        \\  zab qc       <in.fasta|pdb|cif|bcif> [--scheme imgt|chothia|kabat|aho] [--germlines FILE.tsv] [--json]
        \\  zab --version | --help
        \\
        \\Environment:
        \\  ZAB_GERMLINES   Optional path to extra germline TSV merged with built-in CC0 OGRDB tables
        \\
    );
}

fn parseArgs(args_list: []const []const u8) !?Args {
    if (args_list.len < 2) return null;
    const cmd_s = args_list[1];
    if (std.mem.eql(u8, cmd_s, "--help") or std.mem.eql(u8, cmd_s, "-h")) return null;
    if (std.mem.eql(u8, cmd_s, "--version") or std.mem.eql(u8, cmd_s, "-V")) {
        return error.PrintVersion;
    }

    const cmd: Command = if (std.mem.eql(u8, cmd_s, "number"))
        .number
    else if (std.mem.eql(u8, cmd_s, "cdr"))
        .cdr
    else if (std.mem.eql(u8, cmd_s, "paratope"))
        .paratope
    else if (std.mem.eql(u8, cmd_s, "qc"))
        .qc
    else
        return error.UnknownCommand;

    var res: Args = .{
        .cmd = cmd,
        .input_path = "",
    };

    var i: usize = 2;
    while (i < args_list.len) : (i += 1) {
        const a = args_list[i];
        if (std.mem.eql(u8, a, "--json")) {
            res.json = true;
        } else if (std.mem.eql(u8, a, "--scheme")) {
            i += 1;
            if (i >= args_list.len) return error.MissingArgument;
            res.scheme = zab.numbering.Scheme.fromString(args_list[i]) orelse return error.InvalidScheme;
        } else if (std.mem.eql(u8, a, "--cutoff")) {
            i += 1;
            if (i >= args_list.len) return error.MissingArgument;
            res.cutoff = std.fmt.parseFloat(f64, args_list[i]) catch return error.InvalidCutoff;
        } else if (std.mem.eql(u8, a, "--germlines")) {
            i += 1;
            if (i >= args_list.len) return error.MissingArgument;
            res.germlines_path = args_list[i];
        } else if (a.len > 0 and a[0] == '-') {
            return error.UnknownFlag;
        } else if (res.input_path.len == 0) {
            res.input_path = a;
        } else {
            return error.TooManyArguments;
        }
    }
    if (res.input_path.len == 0) return error.MissingInput;
    return res;
}

fn isStructurePath(path: []const u8) bool {
    const det = commons.io.format.fromPath(path);
    return switch (det.format) {
        .pdb, .pqr, .mmcif, .bcif => true,
        else => false,
    };
}

fn writeJsonStr(w: *std.Io.Writer, s: []const u8) !void {
    try w.writeByte('"');
    for (s) |c| {
        switch (c) {
            '"' => try w.writeAll("\\\""),
            '\\' => try w.writeAll("\\\\"),
            '\n' => try w.writeAll("\\n"),
            '\r' => try w.writeAll("\\r"),
            '\t' => try w.writeAll("\\t"),
            else => try w.writeByte(c),
        }
    }
    try w.writeByte('"');
}

const SeqEntry = struct {
    id: []u8,
    seq: []u8,
    nr: zab.numbering.NumberingResult,
};

fn loadFastaNumbered(
    allocator: Allocator,
    io: std.Io,
    path: []const u8,
    scheme: zab.numbering.Scheme,
    db: zab.germline_db.GermlineDb,
) ![]SeqEntry {
    const data = try commons.io.compress.readFileMaybeCompressed(allocator, io, path, 64 * 1024 * 1024);
    defer allocator.free(data);

    var out: std.ArrayList(SeqEntry) = .empty;
    errdefer {
        for (out.items) |*e| {
            allocator.free(e.id);
            allocator.free(e.seq);
            e.nr.deinit();
        }
        out.deinit(allocator);
    }

    var it = commons.io.seq.fasta.Iterator.init(data);
    while (try it.next(allocator)) |rec_val| {
        var rec = rec_val;
        defer rec.deinit(allocator);

        // Strip whitespace and uppercase sequence copy
        var clean = try allocator.alloc(u8, rec.seq.len);
        var n: usize = 0;
        for (rec.seq) |c| {
            if (c == ' ' or c == '\t' or c == '\n' or c == '\r' or c == '-' or c == '*') continue;
            clean[n] = std.ascii.toUpper(c);
            n += 1;
        }
        const seq_owned = try allocator.realloc(clean, n);
        errdefer allocator.free(seq_owned);

        const nr = zab.numbering.numberSequenceWithDb(allocator, seq_owned, scheme, db) catch |err| switch (err) {
            error.NotAnAntibody, error.SequenceTooShort => {
                allocator.free(seq_owned);
                continue;
            },
            error.OutOfMemory => return error.OutOfMemory,
        };
        const id_owned = try allocator.dupe(u8, rec.id);
        try out.append(allocator, .{ .id = id_owned, .seq = seq_owned, .nr = nr });
    }
    return out.toOwnedSlice(allocator);
}

fn freeEntries(allocator: Allocator, entries: []SeqEntry) void {
    for (entries) |*e| {
        allocator.free(e.id);
        allocator.free(e.seq);
        e.nr.deinit();
    }
    allocator.free(entries);
}

fn runNumberOrCdr(allocator: Allocator, io: std.Io, w: *std.Io.Writer, args: Args, db: zab.germline_db.GermlineDb, cdr_only: bool) !void {
    const is_struct = isStructurePath(args.input_path);
    var entries: []SeqEntry = &.{};
    defer if (!is_struct) freeEntries(allocator, entries);

    var st: ?zab.struct_ab.Structure = null;
    defer if (st) |*s| s.deinit();

    if (is_struct) {
        st = try zab.struct_ab.loadStructure(allocator, io, args.input_path);
        try st.?.annotateChainsWithDb(args.scheme, db);
        var list: std.ArrayList(SeqEntry) = .empty;
        defer list.deinit(allocator);
        for (st.?.chains) |*ch| {
            if (ch.numbering_res) |nr| {
                try list.append(allocator, .{
                    .id = @constCast(ch.chainId()),
                    .seq = ch.sequence,
                    .nr = nr,
                });
            }
        }
        entries = try list.toOwnedSlice(allocator);
    } else {
        entries = try loadFastaNumbered(allocator, io, args.input_path, args.scheme, db);
    }
    defer if (is_struct) allocator.free(entries);

    if (args.json) {
        try w.writeByte('[');
        for (entries, 0..) |e, ei| {
            if (ei > 0) try w.writeByte(',');
            try w.writeAll("{\"id\":");
            try writeJsonStr(w, e.id);
            try w.print(",\"chain_type\":\"{s}\",\"scheme\":\"{s}\",\"species\":\"{s}\",\"v_gene\":\"{s}\",\"v_identity\":{d:.4},\"j_gene\":\"{s}\",\"j_identity\":{d:.4},\"human_v_gene\":\"{s}\",\"human_v_identity\":{d:.4},\"humanness\":{d:.4},\"vhh_hallmark_score\":{d},\"vhh_hallmarks\":\"{s}\",\"cdr1\":\"{s}\",\"cdr2\":\"{s}\",\"cdr3\":\"{s}\"", .{
                e.nr.chain_type.code(),
                e.nr.scheme.label(),
                e.nr.species.label(),
                e.nr.v_gene,
                e.nr.v_identity,
                e.nr.j_gene,
                e.nr.j_identity,
                e.nr.human_v_gene,
                e.nr.human_v_identity,
                e.nr.humanness_score,
                e.nr.vhh_hallmark_score,
                &e.nr.vhh_hallmarks,
                e.nr.cdr1.slice(e.seq),
                e.nr.cdr2.slice(e.seq),
                e.nr.cdr3.slice(e.seq),
            });
            if (!cdr_only) {
                try w.writeAll(",\"numbering\":[");
                var pbuf: [16]u8 = undefined;
                for (e.nr.residues, 0..) |r, ri| {
                    if (ri > 0) try w.writeByte(',');
                    try w.print("[\"{s}\",\"{c}\",\"{s}\"]", .{ r.pos.format(&pbuf), r.aa, r.region.label() });
                }
                try w.writeByte(']');
            }
            try w.writeByte('}');
        }
        try w.writeAll("]\n");
        return;
    }

    var pbuf: [16]u8 = undefined;
    for (entries) |e| {
        try w.print(">{s}  type={s}  scheme={s}  species={s}  V={s}({d:.1}%)  J={s}({d:.1}%)  humanness={d:.1}%({s})  VHH_hallmarks={d}/4({s})\n", .{
            e.id,
            e.nr.chain_type.code(),
            e.nr.scheme.label(),
            e.nr.species.label(),
            e.nr.v_gene,
            e.nr.v_identity * 100.0,
            e.nr.j_gene,
            e.nr.j_identity * 100.0,
            e.nr.humanness_score * 100.0,
            e.nr.human_v_gene,
            e.nr.vhh_hallmark_score,
            &e.nr.vhh_hallmarks,
        });
        try w.print("  CDR1 ({d}): {s}\n  CDR2 ({d}): {s}\n  CDR3 ({d}): {s}\n", .{
            e.nr.cdr1.len,
            e.nr.cdr1.slice(e.seq),
            e.nr.cdr2.len,
            e.nr.cdr2.slice(e.seq),
            e.nr.cdr3.len,
            e.nr.cdr3.slice(e.seq),
        });
        if (!cdr_only) {
            try w.writeAll("  ");
            for (e.nr.residues, 0..) |r, ri| {
                if (ri > 0) try w.writeByte(' ');
                try w.print("{s}:{c}", .{ r.pos.format(&pbuf), r.aa });
            }
            try w.writeByte('\n');
        }
    }
}

fn runParatope(allocator: Allocator, io: std.Io, w: *std.Io.Writer, args: Args, db: zab.germline_db.GermlineDb) !void {
    var st = try zab.struct_ab.loadStructure(allocator, io, args.input_path);
    defer st.deinit();
    try st.annotateChainsWithDb(args.scheme, db);

    var rep = try zab.struct_ab.computeParatope(allocator, &st, args.cutoff);
    defer rep.deinit();

    var pbuf: [16]u8 = undefined;
    if (args.json) {
        try w.print("{{\"cutoff\":{d:.2},\"antigen_chains\":{d},\"fv_units\":[", .{ rep.cutoff, rep.antigen_chain_count });
        for (rep.fv_units, 0..) |fv, fi| {
            if (fi > 0) try w.writeByte(',');
            const h_id = st.chains[fv.heavy_chain_idx].chainId();
            try w.writeAll("{\"heavy\":");
            try writeJsonStr(w, h_id);
            try w.writeAll(",\"light\":");
            if (fv.light_chain_idx) |li| {
                try writeJsonStr(w, st.chains[li].chainId());
            } else {
                try w.writeAll("null");
            }
            try w.print(",\"is_vhh\":{},\"h3_imgt_len\":{d},\"h3_kabat_len\":{d},\"h3_torso\":\"{s}\"", .{
                fv.is_vhh,
                fv.h3.imgt_length,
                fv.h3.kabat_length,
                fv.h3.torso.label(),
            });
            if (fv.h3.stem_ca_dist) |d| try w.print(",\"h3_stem_dist\":{d:.2}", .{d});
            if (fv.h3.apex_height) |d| try w.print(",\"h3_apex_height\":{d:.2}", .{d});
            if (fv.h3.tau_101_deg) |d| try w.print(",\"h3_tau101_deg\":{d:.2}", .{d});
            if (fv.h3.alpha_101_deg) |d| try w.print(",\"h3_alpha101_deg\":{d:.2}", .{d});
            if (fv.packing) |pk| {
                try w.print(",\"packing\":{{\"dc\":{d:.2},\"hl_deg\":{d:.2},\"hc1_deg\":{d:.2},\"lc1_deg\":{d:.2}}}", .{
                    pk.dc_angstrom, pk.hl_angle_deg, pk.hc1_deg, pk.lc1_deg,
                });
            }
            try w.writeByte('}');
        }
        try w.writeAll("],\"paratope\":[");
        for (rep.paratope, 0..) |pr, pi| {
            if (pi > 0) try w.writeByte(',');
            const r = &st.residues[pr.res_idx];
            const pos_s = if (pr.numbered_pos) |p| p.format(&pbuf) else "-";
            try w.print("{{\"chain\":\"{s}\",\"resseq\":{d},\"resname\":\"{s}\",\"aa\":\"{c}\",\"pos\":\"{s}\",\"region\":\"{s}\",\"min_dist\":{d:.2},\"contacts\":{d},\"partner\":\"{s}\"}}", .{
                st.chains[pr.chain_idx].chainId(),
                r.res_seq,
                r.resName(),
                r.aa,
                pos_s,
                pr.region.label(),
                pr.min_dist,
                pr.contact_count,
                st.chains[pr.partner_chain_idx].chainId(),
            });
        }
        try w.writeAll("],\"epitope\":[");
        for (rep.epitope, 0..) |ep, ei| {
            if (ei > 0) try w.writeByte(',');
            const r = &st.residues[ep.res_idx];
            try w.print("{{\"chain\":\"{s}\",\"resseq\":{d},\"resname\":\"{s}\",\"aa\":\"{c}\",\"min_dist\":{d:.2},\"contacts\":{d},\"partner\":\"{s}\"}}", .{
                st.chains[ep.chain_idx].chainId(),
                r.res_seq,
                r.resName(),
                r.aa,
                ep.min_dist,
                ep.contact_count,
                st.chains[ep.partner_chain_idx].chainId(),
            });
        }
        try w.writeAll("]}\n");
        return;
    }

    try w.print("Chains: {d} total ({d} antigen)\n", .{ st.chains.len, rep.antigen_chain_count });
    for (rep.fv_units, 0..) |fv, fi| {
        const h_id = st.chains[fv.heavy_chain_idx].chainId();
        const l_id = if (fv.light_chain_idx) |li| st.chains[li].chainId() else "-";
        try w.print("Fv[{d}]: H/VHH={s} ({s})  L={s}  H3_IMGT={d}  H3_Kabat={d}  torso={s}", .{
            fi,
            h_id,
            st.chains[fv.heavy_chain_idx].chainType().code(),
            l_id,
            fv.h3.imgt_length,
            fv.h3.kabat_length,
            fv.h3.torso.label(),
        });
        if (fv.h3.stem_ca_dist) |d| try w.print("  stem={d:.2}Å", .{d});
        if (fv.h3.tau_101_deg) |d| try w.print("  tau101={d:.1}°", .{d});
        try w.writeByte('\n');
        if (fv.packing) |pk| {
            try w.print("  VH-VL packing: dc={d:.2}Å  HL={d:.1}°  HC1={d:.1}°  LC1={d:.1}°\n", .{
                pk.dc_angstrom, pk.hl_angle_deg, pk.hc1_deg, pk.lc1_deg,
            });
        }
    }
    try w.print("Paratope residues (<= {d:.1} Å): {d}\n", .{ rep.cutoff, rep.paratope.len });
    for (rep.paratope) |pr| {
        const r = &st.residues[pr.res_idx];
        const pos_s = if (pr.numbered_pos) |p| p.format(&pbuf) else "-";
        try w.print("  {s}:{s}{d} ({c})  pos={s}  reg={s}  dist={d:.2}Å  contacts={d}  ag={s}\n", .{
            st.chains[pr.chain_idx].chainId(),
            r.resName(),
            r.res_seq,
            r.aa,
            pos_s,
            pr.region.label(),
            pr.min_dist,
            pr.contact_count,
            st.chains[pr.partner_chain_idx].chainId(),
        });
    }
    try w.print("Epitope residues (<= {d:.1} Å): {d}\n", .{ rep.cutoff, rep.epitope.len });
    for (rep.epitope) |ep| {
        const r = &st.residues[ep.res_idx];
        try w.print("  {s}:{s}{d} ({c})  dist={d:.2}Å  contacts={d}  ab={s}\n", .{
            st.chains[ep.chain_idx].chainId(),
            r.resName(),
            r.res_seq,
            r.aa,
            ep.min_dist,
            ep.contact_count,
            st.chains[ep.partner_chain_idx].chainId(),
        });
    }
}

fn runQc(allocator: Allocator, io: std.Io, w: *std.Io.Writer, args: Args, db: zab.germline_db.GermlineDb) !void {
    const is_struct = isStructurePath(args.input_path);
    var pbuf: [16]u8 = undefined;

    if (is_struct) {
        var st = try zab.struct_ab.loadStructure(allocator, io, args.input_path);
        defer st.deinit();
        try st.annotateChainsWithDb(args.scheme, db);

        const fvs = try zab.struct_ab.pairFvUnits(allocator, &st);
        defer allocator.free(fvs);

        if (args.json) {
            try w.writeAll("{\"mode\":\"structure\",\"chains\":[");
            var first_c = true;
            for (st.chains) |*ch| {
                const nr = &(ch.numbering_res orelse continue);
                if (!first_c) try w.writeByte(',');
                first_c = false;
                var sqc = try zab.developability.analyzeSequence(allocator, ch.sequence, nr);
                defer sqc.deinit();
                try w.print("{{\"id\":\"{s}\",\"chain_type\":\"{s}\",\"pi\":{d:.2},\"net_charge_74\":{d:.2},\"gravy\":{d:.3},\"cys_count\":{d},\"unpaired_cys\":{d},\"humanness\":{d:.4},\"liabilities\":[", .{
                    ch.chainId(), nr.chain_type.code(), sqc.pi, sqc.net_charge_74, sqc.gravy, sqc.cys_count, sqc.unpaired_cys_count, nr.humanness_score,
                });
                for (sqc.liabilities, 0..) |l, li| {
                    if (li > 0) try w.writeByte(',');
                    try w.print("{{\"kind\":\"{s}\",\"severity\":\"{s}\",\"pos\":\"{s}\",\"region\":\"{s}\",\"motif\":\"{s}\",\"in_cdr\":{}}}", .{
                        l.kind.label(), l.severity.label(), l.pos.format(&pbuf), l.region.label(), l.motifStr(), l.in_cdr,
                    });
                }
                try w.writeAll("]}");
            }
            try w.writeAll("],\"tap\":[");
            for (fvs, 0..) |*fv, fi| {
                if (fi > 0) try w.writeByte(',');
                const tap = try zab.developability.computeTapMetrics(allocator, &st, fv);
                const h_id = st.chains[fv.heavy_chain_idx].chainId();
                const l_id = if (fv.light_chain_idx) |li| st.chains[li].chainId() else "";
                try w.print("{{\"heavy\":\"{s}\",\"light\":\"{s}\",\"is_vhh\":{},\"cdr_len\":{d},\"cdr_len_flag\":\"{s}\",\"psh\":{d:.2},\"psh_flag\":\"{s}\",\"ppc\":{d:.2},\"ppc_flag\":\"{s}\",\"pnc\":{d:.2},\"pnc_flag\":\"{s}\",\"sfvcsp\":", .{
                    h_id,
                    l_id,
                    fv.is_vhh,
                    tap.total_cdr_length,
                    tap.cdr_length_flag.label(),
                    tap.psh,
                    tap.psh_flag.label(),
                    tap.ppc,
                    tap.ppc_flag.label(),
                    tap.pnc,
                    tap.pnc_flag.label(),
                });
                if (tap.sfvcsp) |sv| {
                    try w.print("{d:.2}", .{sv});
                } else {
                    try w.writeAll("null");
                }
                try w.print(",\"sfvcsp_flag\":\"{s}\",\"cdr_sasa\":{d:.1}}}", .{ tap.sfvcsp_flag.label(), tap.total_cdr_sasa });
            }
            try w.writeAll("]}\n");
            return;
        }

        for (st.chains) |*ch| {
            const nr = &(ch.numbering_res orelse continue);
            var sqc = try zab.developability.analyzeSequence(allocator, ch.sequence, nr);
            defer sqc.deinit();
            try w.print("Chain {s} ({s})  V={s}({d:.1}%)  humanness={d:.1}%  pI={d:.2}  Q(7.4)={d:.2}  GRAVY={d:.3}  Cys={d}(unpaired={d})\n", .{
                ch.chainId(),
                nr.chain_type.code(),
                nr.v_gene,
                nr.v_identity * 100.0,
                nr.humanness_score * 100.0,
                sqc.pi,
                sqc.net_charge_74,
                sqc.gravy,
                sqc.cys_count,
                sqc.unpaired_cys_count,
            });
            for (sqc.liabilities) |l| {
                try w.print("  [{s}] {s}  motif={s}  pos={s} ({s})\n", .{
                    l.severity.label(), l.kind.label(), l.motifStr(), l.pos.format(&pbuf), l.region.label(),
                });
            }
        }
        for (fvs, 0..) |*fv, fi| {
            const tap = try zab.developability.computeTapMetrics(allocator, &st, fv);
            const h_id = st.chains[fv.heavy_chain_idx].chainId();
            const l_id = if (fv.light_chain_idx) |li| st.chains[li].chainId() else "-";
            try w.print("TAP Fv[{d}] ({s}/{s}): CDR_len={d}[{s}]  PSH={d:.2}[{s}]  PPC={d:.2}[{s}]  PNC={d:.2}[{s}]", .{
                fi,
                h_id,
                l_id,
                tap.total_cdr_length,
                tap.cdr_length_flag.label(),
                tap.psh,
                tap.psh_flag.label(),
                tap.ppc,
                tap.ppc_flag.label(),
                tap.pnc,
                tap.pnc_flag.label(),
            });
            if (tap.sfvcsp) |sv| {
                try w.print("  SFvCSP={d:.2}[{s}]", .{ sv, tap.sfvcsp_flag.label() });
            } else {
                try w.writeAll("  SFvCSP=N/A");
            }
            try w.print("  CDR_SASA={d:.1}Å²\n", .{tap.total_cdr_sasa});
        }
        return;
    }

    // FASTA sequence-only QC
    const entries = try loadFastaNumbered(allocator, io, args.input_path, args.scheme, db);
    defer freeEntries(allocator, entries);

    if (args.json) {
        try w.writeAll("{\"mode\":\"sequence\",\"chains\":[");
        for (entries, 0..) |e, ei| {
            if (ei > 0) try w.writeByte(',');
            var sqc = try zab.developability.analyzeSequence(allocator, e.seq, &e.nr);
            defer sqc.deinit();
            try w.writeAll("{\"id\":");
            try writeJsonStr(w, e.id);
            try w.print(",\"chain_type\":\"{s}\",\"pi\":{d:.2},\"net_charge_74\":{d:.2},\"gravy\":{d:.3},\"cys_count\":{d},\"unpaired_cys\":{d},\"humanness\":{d:.4},\"liabilities\":[", .{
                e.nr.chain_type.code(), sqc.pi, sqc.net_charge_74, sqc.gravy, sqc.cys_count, sqc.unpaired_cys_count, e.nr.humanness_score,
            });
            for (sqc.liabilities, 0..) |l, li| {
                if (li > 0) try w.writeByte(',');
                try w.print("{{\"kind\":\"{s}\",\"severity\":\"{s}\",\"pos\":\"{s}\",\"region\":\"{s}\",\"motif\":\"{s}\",\"in_cdr\":{}}}", .{
                    l.kind.label(), l.severity.label(), l.pos.format(&pbuf), l.region.label(), l.motifStr(), l.in_cdr,
                });
            }
            try w.writeAll("]}");
        }
        try w.writeAll("]}\n");
        return;
    }

    for (entries) |e| {
        var sqc = try zab.developability.analyzeSequence(allocator, e.seq, &e.nr);
        defer sqc.deinit();
        try w.print(">{s} ({s})  V={s}({d:.1}%)  humanness={d:.1}%  pI={d:.2}  Q(7.4)={d:.2}  GRAVY={d:.3}  Cys={d}(unpaired={d})\n", .{
            e.id,
            e.nr.chain_type.code(),
            e.nr.v_gene,
            e.nr.v_identity * 100.0,
            e.nr.humanness_score * 100.0,
            sqc.pi,
            sqc.net_charge_74,
            sqc.gravy,
            sqc.cys_count,
            sqc.unpaired_cys_count,
        });
        for (sqc.liabilities) |l| {
            try w.print("  [{s}] {s}  motif={s}  pos={s} ({s})\n", .{
                l.severity.label(), l.kind.label(), l.motifStr(), l.pos.format(&pbuf), l.region.label(),
            });
        }
        for (sqc.charge_patches) |p| {
            try w.print("  [PATCH] seq[{d}..{d}]  Q={d:.2}  cdr={}\n", .{ p.start_idx + 1, p.end_idx + 1, p.net_charge, p.overlaps_cdr });
        }
    }
}

pub fn main(init: std.process.Init) !void {
    const allocator = init.gpa;
    const io = init.io;

    var stdout_buf: [64 * 1024]u8 = undefined;
    var stdout_writer = std.Io.File.stdout().writer(io, &stdout_buf);
    const out = &stdout_writer.interface;

    var stderr_buf: [4096]u8 = undefined;
    var stderr_writer = std.Io.File.stderr().writer(io, &stderr_buf);
    const err_out = &stderr_writer.interface;

    const raw_args = try init.minimal.args.toSlice(allocator);
    defer allocator.free(raw_args);

    const parsed = parseArgs(raw_args) catch |err| {
        if (err == error.PrintVersion) {
            try out.print("zab {s}\n", .{build_options.version});
            try out.flush();
            return;
        }
        try err_out.print("error: {s}\n", .{@errorName(err)});
        try printUsage(err_out);
        try err_out.flush();
        std.process.exit(1);
    };

    const args = parsed orelse {
        try printUsage(out);
        try out.flush();
        return;
    };

    const env_germlines = init.environ_map.get("ZAB_GERMLINES");
    const extra_path = args.germlines_path orelse env_germlines;
    var db = if (extra_path) |gp| blk: {
        break :blk zab.germline_db.GermlineDb.loadCombined(allocator, io, gp) catch |err| {
            try err_out.print("error: failed to load --germlines '{s}': {s}\n", .{ gp, @errorName(err) });
            try err_out.flush();
            std.process.exit(1);
        };
    } else zab.germline_db.GermlineDb.builtin();
    defer db.deinit(allocator);

    const res = switch (args.cmd) {
        .number => runNumberOrCdr(allocator, io, out, args, db, false),
        .cdr => runNumberOrCdr(allocator, io, out, args, db, true),
        .paratope => runParatope(allocator, io, out, args, db),
        .qc => runQc(allocator, io, out, args, db),
    };
    res catch |err| {
        try err_out.print("error: {s}\n", .{@errorName(err)});
        try err_out.flush();
        std.process.exit(1);
    };
    try out.flush();
}
