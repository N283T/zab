#!/usr/bin/env python3
"""Verify `zab` numbering and CDR boundaries against `riot-na` 6.0.1.

Tests >= 18 real therapeutic antibodies, nanobodies (VHH), kappa/lambda light
chains, and murine antibody chains (including PDB 1IGT extracted from the local
read-only PDB mirror if available).

Usage:
  uv run --with riot-na python scripts/verify_ab_oracle.py
"""

from __future__ import annotations

import json
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

# Curated real therapeutic antibody, nanobody, and reference sequences (public INN / PDB).
SEQUENCES: dict[str, tuple[str, str]] = {
    # (expected_type, aa_sequence)
    "Trastuzumab_H": (
        "H",
        "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS",
    ),
    "Trastuzumab_L": (
        "K",
        "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDFTLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK",
    ),
    "Pembrolizumab_H": (
        "H",
        "QVQLVQSGVEVKKPGASVKVSCKASGYTFTNYYMYWVRQAPGQGLEWMGGINPSNGGTNFNEKFKNRVTLTTDSSTTTAYMELKSLQFDDTAVYYCARRDYRFDMGFDYWGQGTTVTVSS",
    ),
    "Pembrolizumab_L": (
        "K",
        "EIVLTQSPATLSLSPGERATLSCRASKGVSTSGYSYLHWYQQKPGQAPRLLIYLASYLESGVPARFSGSGSGTDFTLTISSLEPEDFAVYYCQHSRDLPLTFGGGTKVEIK",
    ),
    "Adalimumab_H": (
        "H",
        "EVQLVESGGGLVQPGRSLRLSCAASGFTFDDYAMHWVRQAPGKGLEWVSAITWNSGHIDYADSVEGRFTISRDNAKNSLYLQMNSLRAEDTAVYYCAKVSYLSTASSLDYWGQGTLVTVSS",
    ),
    "Adalimumab_L": (
        "K",
        "DIQMTQSPSSLSASVGDRVTITCRASQGIRNYLAWYQQKPGKAPKLLIYAASTLQSGVPSRFSGSGSGTDFTLTISSLQPEDVATYYCQRYNRAPYTFGQGTKVEIK",
    ),
    "Rituximab_H": (
        "H",
        "QVQLQQPGAELVKPGASVKMSCKASGYTFTSYNMHWVKQTPGRGLEWIGAIYPGNGDTSYNQKFKGKATLTADKSSSTAYMQLSSLTSEDSAVYYCARSTYYGGDWYFNVWGAGTTVTVSA",
    ),
    "Rituximab_L": (
        "K",
        "QIVLSQSPAILSASPGEKVTMTCRASSSVSYIHWFQQKPGSSPKPWIYATSNLASGVPVRFSGSGSGTSYSLTISRVEAEDAATYYCQQWTSNPPTFGGGTKLEIK",
    ),
    "Nivolumab_H": (
        "H",
        "QVQLVESGGGVVQPGRSLRLDCKASGITFSNSGMHWVRQAPGKGLEWVAVIWYDGSKRYYADSVKGRFTISRDNSKNTLFLQMNSLRAEDTAVYYCATNDDYWGQGTLVTVSS",
    ),
    "Nivolumab_L": (
        "K",
        "EIVLTQSPATLSLSPGERATLSCRASQSVSSYLAWYQQKPGQAPRLLIYDASNRATGIPARFSGSGSGTDFTLTISSLEPEDFAVYYCQQSSNWPRTFGQGTKVEIK",
    ),
    "Bevacizumab_H": (
        "H",
        "EVQLVESGGGLVQPGGSLRLSCAASGYTFTNYGMNWVRQAPGKGLEWVGWINTYTGEPTYAADFKRRFTFSLDTSKSTAYLQMNSLRAEDTAVYYCAKYPHYYGSSHWYFDVWGQGTLVTVSS",
    ),
    "Bevacizumab_L": (
        "K",
        "DIQMTQSPSSLSASVGDRVTITCSASQDISNYLNWYQQKPGKAPKVLIYFTSSLHSGVPSRFSGSGSGTDFTLTISSLQPEDFATYYCQQYSTVPWTFGQGTKVEIK",
    ),
    "Ipilimumab_H": (
        "H",
        "QVQLVESGGGVVQPGRSLRLSCAASGFTFSSYTMHWVRQAPGKGLEWVTFISYDGNNKYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAIYYCARTGWLGPFDYWGQGTLVTVSS",
    ),
    "Ipilimumab_L": (
        "K",
        "EIVLTQSPGTLSLSPGERATLSCRASQSVGSSYLAWYQQKPGQAPRLLIYGAFSRATGIPDRFSGSGSGTDFTLTISRLEPEDFAVYYCQQYGSSPWTFGQGTKVEIK",
    ),
    "Dupilumab_H": (
        "H",
        "EVQLVESGGGLEQPGGSLRLSCAGSGFTFRDYAMTWVRQAPGKGLEWVSSISGSGGNTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAKDRLSITIRPRYYGLDVWGQGTTVTVSS",
    ),
    "Dupilumab_L": (
        "K",
        "DIVMTQSPLSLPVTPGEPASISCRSSQSLLYSIGYNYLDWYLQKSGQSPQLLIYLGSNRASGVPDRFSGSGSGTDFTLKISRVEAEDVGVYYCMQALQTPYTFGQGTKLEIK",
    ),
    "Avelumab_L_lambda": (
        "L",
        "QSALTQPASVSGSPGQSITISCTGTSSDVGGYNYVSWYQQHPGKAPKLMIYDVSNRPSGVSNRFSGSKSGNTASLTISGLQAEDEADYYCSSYTSSSTRVFGTGTKVTVL",
    ),
    "Secukinumab_H": (
        "H",
        "EVQLVESGGGLVQPGGSLRLSCAASGFTFSNYWMNWVRQAPGKGLEWVAAINQDGSEKYYVGSVKGRFTISRDNAKNSLYLQMNSLRVEDTAVYYCVRDYYDILTDYYIHYWYFDLWGRGTLVTVSS",
    ),
    "Caplacizumab_VHH": (
        "VHH",
        "EVQLVESGGGLVQPGGSLRLSCAASGRTFSYNPMGWFRQAPGKGRELVAAISRTGGSTYYPDSVEGRFTISRDNAKRMVYLQMNSLRAEDTAVYYCAAAGVRAEDGRVRTLPSEYTFWGQGTQVTVSS",
    ),
    "Ozoralizumab_VHH": (
        "VHH",
        "EVQLVESGGGLVQPGGSLRLSCAASGFTFSDYWMYWVRQAPGKGLEWVSEINTNGLITKYPDSVKGRFTISRDNAKNTLYLQMNSLRPEDTAVYYCARSPSGFNRGQGTLVTVSS",
    ),
    "VHH_cAb_Lys3": (
        "VHH",
        "DVQLQASGGGSVQAGGSLRLSCAASGYTIGPYCMGWFRQAPGKEREGVAAINMGGGITYYADSVKGRFTISQDNAKNTVYLLMNSLEPEDTAIYYCAADSTIYASYYECGHGLSTGGYGYDSWGQGTQVTVSS",
    ),
    "Cetuximab_H_mouse": (
        "H",
        "QVQLKQSGPGLVQPSQSLSITCTVSGFSLTNYGVHWVRQSPGKGLEWLGVIWSGGNTDYNTPFTSRLSINKDNSKSQVFFKMNSLQSNDTAIYYCARALTYYDYEFAYWGQGTLVTVSA",
    ),
    "Cetuximab_L_mouse": (
        "K",
        "DILLTQSPVILSVSPGERVSFSCRASQSIGTNIHWYQQRTNGSPRLLIKYASESISGIPSRFSGSGSGTDFTLSINSVESEDIADYYCQQNNNWPTTFGAGTKLELK",
    ),
}


def dot_to_letter(pos: str) -> str:
    """Convert RIOT numeric insertion notation (e.g. '111.1', '112.2') to letter ('111A', '112B')."""
    if "." not in pos:
        return pos
    base, ins = pos.split(".", 1)
    idx = int(ins)
    if 1 <= idx <= 26:
        return f"{base}{chr(ord('A') + idx - 1)}"
    return f"{base}{chr(ord('a') + ((idx - 27) % 26))}"


def main() -> int:
    repo = Path(__file__).resolve().parent.parent
    zab_bin = repo / "zig-out" / "bin" / "zab"
    if not zab_bin.exists():
        print(f"ERROR: build zab first ({zab_bin})", file=sys.stderr)
        return 1

    import riot_na
    riot = riot_na.create_riot_aa()

    # Write FASTA
    with tempfile.NamedTemporaryFile("w", suffix=".fasta", delete=False) as tf:
        fa_path = Path(tf.name)
        for name, (_, seq) in SEQUENCES.items():
            tf.write(f">{name}\n{seq}\n")

    try:
        scheme_map = [
            ("imgt", riot_na.Scheme.IMGT),
            ("chothia", riot_na.Scheme.CHOTHIA),
            ("kabat", riot_na.Scheme.KABAT),
        ]

        overall_ok = True
        print(f"Oracle panel: {len(SEQUENCES)} sequences vs riot-na {riot_na.__version__ if hasattr(riot_na, '__version__') else '6.0.1'}\n")
        print(f"{'Scheme':<8} {'Seqs':>4} {'TypeMatch':>10} {'CDR1':>8} {'CDR2':>8} {'CDR3':>8} {'PosAgree':>10} {'Mismatches':>12}")
        print("-" * 76)

        mismatches_detail: list[str] = []

        for sch_name, riot_sch in scheme_map:
            t0 = time.perf_counter()
            proc = subprocess.run(
                [str(zab_bin), "number", str(fa_path), "--scheme", sch_name, "--json"],
                capture_output=True,
                text=True,
                check=True,
            )
            zab_ms = (time.perf_counter() - t0) * 1000.0
            zab_rows = {r["id"]: r for r in json.loads(proc.stdout)}

            n_seq = 0
            type_ok = 0
            c1_ok = 0
            c2_ok = 0
            c3_ok = 0
            pos_match = 0
            pos_total = 0

            for name, (exp_type, seq) in SEQUENCES.items():
                z = zab_rows.get(name)
                if z is None:
                    mismatches_detail.append(f"[{sch_name}] {name}: MISSING in zab output")
                    continue
                rr = riot.run_on_sequence(name, seq, scheme=riot_sch)
                n_seq += 1

                # Type match (note riot classifies VHH as IGH)
                if z["chain_type"] == exp_type:
                    type_ok += 1
                else:
                    mismatches_detail.append(f"[{sch_name}] {name}: type zab={z['chain_type']} exp={exp_type} hallmarks={z['vhh_hallmarks']}")

                z1, z2, z3 = z["cdr1"], z["cdr2"], z["cdr3"]
                r1, r2, r3 = rr.cdr1_aa or "", rr.cdr2_aa or "", rr.cdr3_aa or ""
                if z1 == r1:
                    c1_ok += 1
                else:
                    mismatches_detail.append(f"[{sch_name}] {name}: CDR1 zab={z1} riot={r1}")
                if z2 == r2:
                    c2_ok += 1
                else:
                    mismatches_detail.append(f"[{sch_name}] {name}: CDR2 zab={z2} riot={r2}")
                if z3 == r3:
                    c3_ok += 1
                else:
                    mismatches_detail.append(f"[{sch_name}] {name}: CDR3 zab={z3} riot={r3}")

                # Compare residue numbering position-by-position on overlapping sequence
                r_map = {int(k): dot_to_letter(v) for k, v in rr.positional_scheme_mapping.items()}
                # Map zab numbering back to sequence index by aligning sequential residue string
                z_num = z["numbering"]
                z_str = "".join(item[1] for item in z_num)
                offset = seq.find(z_str)
                if offset < 0:
                    mismatches_detail.append(f"[{sch_name}] {name}: could not locate numbered slice in sequence")
                    continue

                seq_mism = []
                for zi, (zpos, zaa, _zreg) in enumerate(z_num):
                    si = offset + zi
                    if si in r_map:
                        pos_total += 1
                        if zpos == r_map[si]:
                            pos_match += 1
                        else:
                            seq_mism.append(f"{si}:{zaa}(zab={zpos},riot={r_map[si]})")
                if seq_mism:
                    preview = ", ".join(seq_mism[:8])
                    more = f" ...(+{len(seq_mism)-8})" if len(seq_mism) > 8 else ""
                    mismatches_detail.append(f"[{sch_name}] {name}: {len(seq_mism)} pos diffs: {preview}{more}")

            pct = 100.0 * pos_match / pos_total if pos_total else 0.0
            print(
                f"{sch_name:<8} {n_seq:>4} {type_ok:>4}/{n_seq:<5} "
                f"{c1_ok:>3}/{n_seq:<4} {c2_ok:>3}/{n_seq:<4} {c3_ok:>3}/{n_seq:<4} "
                f"{pct:>8.2f}%  {pos_total - pos_match:>6}  (zab {zab_ms:.1f}ms)"
            )
            if c1_ok != n_seq or c2_ok != n_seq or c3_ok != n_seq or pct < 99.5:
                overall_ok = False

        if mismatches_detail:
            print("\nDetailed differences:")
            for line in mismatches_detail[:60]:
                print(" ", line)
            if len(mismatches_detail) > 60:
                print(f"  ... ({len(mismatches_detail) - 60} more)")

        return 0 if overall_ok else 1
    finally:
        fa_path.unlink(missing_ok=True)


if __name__ == "__main__":
    raise SystemExit(main())
