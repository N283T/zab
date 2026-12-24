#!/usr/bin/env python3
"""Generate pure-Zig embedded IMGT germline tables (src/germlines.zig).

Sources (100% CC0 1.0 Universal Public Domain):
- Human (Homo sapiens) IGHV/IGKV/IGLJ/IGHJ/IGKJ/IGLJ and Mouse (Mus musculus)
  IGHV/IGKV/IGLV/IGHJ from OGRDB (Open Germline Receptor Database).
  Expected in ~/.cache/zab/ogrdb/{human_igh,human_igk,human_igl,
  mouse_balbc_igh,mouse_b6_igh,mouse_b6_igk,mouse_b6_igl}.fasta

Optional additional species/alleles (e.g., camelid VHH, mouse IGKJ/IGLJ, or
proprietary germlines) can be supplied at runtime via `zab --germlines <path.tsv>`.

Usage:
  python3 scripts/build_germlines.py
"""

from __future__ import annotations

import re
import sys
from collections import Counter
from pathlib import Path

CODON = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def parse_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name: str | None = None
    chunks: list[str] = []
    with open(path, "r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks)))
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        records.append((name, "".join(chunks)))
    return records


def translate_gapped_v(nt: str) -> str | None:
    nt = nt.upper()
    out: list[str] = []
    for i in range(0, len(nt) - (len(nt) % 3), 3):
        c = nt[i : i + 3]
        if "." in c:
            if c == "...":
                out.append(".")
            else:
                return None
        elif "-" in c:
            out.append(".")
        else:
            aa = CODON.get(c, "X")
            if aa == "*":
                return None
            out.append(aa)
        if len(out) == 104:
            break
    if len(out) < 90:
        return None
    while len(out) < 104:
        out.append(".")
    seq = "".join(out)
    # Require canonical C23, W41, and C104.
    if seq[22] != "C" or seq[40] != "W" or seq[103] != "C":
        return None
    return seq


def translate_j(nt: str, locus: str) -> tuple[str, int] | None:
    """Translate J-gene nucleotide sequence in the productive WGXG / FGXG frame."""
    nt = nt.upper().replace(".", "").replace("-", "")
    anchor = "W" if locus == "igh" else "F"
    pattern = re.compile(rf"({anchor}G.G)")
    for frame in (0, 1, 2):
        sub = nt[frame:]
        aas: list[str] = []
        for i in range(0, len(sub) - (len(sub) % 3), 3):
            aa = CODON.get(sub[i : i + 3], "X")
            if aa == "*":
                aas = []
                break
            aas.append(aa)
        if not aas:
            continue
        s = "".join(aas)
        m = pattern.search(s)
        if m and len(s) - m.start() >= 9:
            return s, m.start()
    return None


def zig_escape(s: str) -> str:
    return s.replace("\\", "\\\\").replace('"', '\\"')


def main() -> int:
    ogrdb_dir = Path.home() / ".cache" / "zab" / "ogrdb"
    if not ogrdb_dir.exists():
        print(f"ERROR: missing {ogrdb_dir}", file=sys.stderr)
        return 1

    v_genes: list[dict[str, object]] = []
    seen_v_keys: set[tuple[str, str, str]] = set()

    def add_v(name: str, species: str, locus: str, is_vhh: bool, imgt_seq: str) -> None:
        if len(imgt_seq) != 104 or "X" in imgt_seq:
            return
        key = (species, locus, imgt_seq)
        if key in seen_v_keys:
            return
        seen_v_keys.add(key)
        v_genes.append({
            "name": name,
            "species": species,
            "locus": locus,
            "is_vhh": is_vhh,
            "imgt_seq": imgt_seq,
        })

    # 1. OGRDB Human V-genes (CC0 1.0)
    for locus, fname in [("igh", "human_igh.fasta"), ("igk", "human_igk.fasta"), ("igl", "human_igl.fasta")]:
        for name, nt in parse_fasta(ogrdb_dir / fname):
            if "V" not in name[:6]:
                continue
            aa = translate_gapped_v(nt)
            if aa is not None:
                add_v(name, "human", locus, False, aa)

    # 2. OGRDB Mouse V-genes (CC0 1.0)
    for locus, fname in [
        ("igh", "mouse_balbc_igh.fasta"),
        ("igh", "mouse_b6_igh.fasta"),
        ("igk", "mouse_b6_igk.fasta"),
        ("igl", "mouse_b6_igl.fasta"),
    ]:
        for name, nt in parse_fasta(ogrdb_dir / fname):
            if "V" not in name[:6]:
                continue
            aa = translate_gapped_v(nt)
            if aa is not None:
                add_v(name, "mouse", locus, False, aa)

    # 3. J-genes (OGRDB CC0 1.0 only)
    j_genes: list[dict[str, object]] = []
    seen_j_keys: set[tuple[str, str, str]] = set()

    def add_j(name: str, species: str, locus: str, seq: str, anchor_idx: int) -> None:
        key = (species, locus, seq)
        if key in seen_j_keys:
            return
        seen_j_keys.add(key)
        j_genes.append({
            "name": name,
            "species": species,
            "locus": locus,
            "seq": seq,
            "anchor_idx": anchor_idx,
        })

    for locus, fname in [("igh", "human_igh.fasta"), ("igk", "human_igk.fasta"), ("igl", "human_igl.fasta")]:
        for name, nt in parse_fasta(ogrdb_dir / fname):
            if "J" not in name[:6]:
                continue
            res = translate_j(nt, locus)
            if res is not None:
                add_j(name, "human", locus, res[0], res[1])

    for fname in ["mouse_balbc_igh.fasta", "mouse_b6_igh.fasta"]:
        for name, nt in parse_fasta(ogrdb_dir / fname):
            if "J" not in name[:6]:
                continue
            res = translate_j(nt, "igh")
            if res is not None:
                add_j(name, "mouse", "igh", res[0], res[1])

    sp_order = {"human": 0, "mouse": 1, "alpaca": 2, "other": 3}
    loc_order = {"igh": 0, "igk": 1, "igl": 2}
    v_genes.sort(key=lambda g: (sp_order[str(g["species"])], loc_order[str(g["locus"])], str(g["name"])))
    j_genes.sort(key=lambda g: (sp_order[str(g["species"])], loc_order[str(g["locus"])], str(g["name"])))

    vc = Counter((g["species"], g["locus"], g["is_vhh"]) for g in v_genes)
    jc = Counter((g["species"], g["locus"]) for g in j_genes)
    print(f"Total V-genes: {len(v_genes)}")
    for k, v in sorted(vc.items()):
        print(f"  V {k}: {v}")
    print(f"Total J-genes: {len(j_genes)}")
    for k, v in sorted(jc.items()):
        print(f"  J {k}: {v}")

    out_path = Path(__file__).resolve().parent.parent / "src" / "germlines.zig"
    lines: list[str] = [
        "//! Embedded IMGT-aligned germline V-gene and J-gene reference tables.",
        "//!",
        "//! Generated by `scripts/build_germlines.py`. Do not edit manually.",
        "//! Zero runtime dependencies (no HMMER, no Python).",
        "//!",
        "//! Attribution & Licensing:",
        "//! - 100% OGRDB (Open Germline Receptor Database, CC0 1.0 Universal Public Domain):",
        "//!   Human (Homo sapiens) IGH/IGK/IGL V & J genes, Mouse (Mus musculus) IGH/IGK/IGL V & IGHJ genes.",
        "//! - Custom/additional species (e.g., camelid VH/VHH, mouse IGKJ/IGLJ) can be loaded at runtime",
        "//!   via `--germlines <path.tsv>` (or `ZAB_GERMLINES`). See `THIRD_PARTY_NOTICES.md`.",
        "",
        "pub const Species = enum(u8) {",
        "    human,",
        "    mouse,",
        "    alpaca,",
        "    other,",
        "",
        "    pub fn label(self: Species) []const u8 {",
        "        return switch (self) {",
        '            .human => "human",',
        '            .mouse => "mouse",',
        '            .alpaca => "alpaca",',
        '            .other => "other",',
        "        };",
        "    }",
        "};",
        "",
        "pub const Locus = enum(u8) {",
        "    igh,",
        "    igk,",
        "    igl,",
        "",
        "    pub fn label(self: Locus) []const u8 {",
        "        return switch (self) {",
        '            .igh => "IGH",',
        '            .igk => "IGK",',
        '            .igl => "IGL",',
        "        };",
        "    }",
        "};",
        "",
        "pub const VGene = struct {",
        "    name: []const u8,",
        "    species: Species,",
        "    locus: Locus,",
        "    is_vhh: bool,",
        "    /// Exact 104-column IMGT-gapped V-gene amino acid sequence (positions 1..104, '.' = gap).",
        "    imgt_seq: *const [104]u8,",
        "};",
        "",
        "pub const JGene = struct {",
        "    name: []const u8,",
        "    species: Species,",
        "    locus: Locus,",
        "    seq: []const u8,",
        "    /// 0-based index of conserved IMGT 118 anchor ('W' for IGH, 'F' for IGK/IGL).",
        "    anchor_idx: u8,",
        "};",
        "",
        "pub const v_genes = [_]VGene{",
    ]
    for g in v_genes:
        is_vhh_str = "true" if g["is_vhh"] else "false"
        lines.append(
            f'    .{{ .name = "{zig_escape(str(g["name"]))}", '
            f'.species = .{g["species"]}, '
            f'.locus = .{g["locus"]}, '
            f'.is_vhh = {is_vhh_str}, '
            f'.imgt_seq = "{g["imgt_seq"]}" }},'
        )
    lines.extend(["};", "", "pub const j_genes = [_]JGene{"])
    for g in j_genes:
        lines.append(
            f'    .{{ .name = "{zig_escape(str(g["name"]))}", '
            f'.species = .{g["species"]}, '
            f'.locus = .{g["locus"]}, '
            f'.seq = "{g["seq"]}", '
            f'.anchor_idx = {g["anchor_idx"]} }},'
        )
    lines.extend([
        "};",
        "",
        f"pub const v_gene_count: usize = {len(v_genes)};",
        f"pub const j_gene_count: usize = {len(j_genes)};",
        "",
    ])

    out_path.write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
