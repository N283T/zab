# zab

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25599963.svg)](https://doi.org/10.5281/zenodo.25599963)

Pure-Zig 0.17.1 **antibody & nanobody numbering, CDR/paratope annotation, and developability QC engine** with zero runtime dependencies (no HMMER, no Python).

Built on [`zbiokit-commons`](https://github.com/N283T/zbiokit-commons) (PDB / mmCIF / BinaryCIF / gzip / FASTA / geometry / spatial grid) and [`zsasa`](https://github.com/N283T/zsasa) (Shrake-Rupley SASA for 3D TAP-style surface patch metrics).

## Features

1. **Zero-Dependency Germline Numbering (`src/numbering.zig`, `src/germlines.zig`, `src/germline_db.zig`)**
   - Embedded IMGT-gapped reference library (**100% CC0 1.0 Public Domain** from [OGRDB](https://ogrdb.airr-community.org/)): **605 deduplicated V-genes** and **27 J-genes** across human (`IGH`/`IGK`/`IGL` V & J) and mouse (`IGH`/`IGK`/`IGL` V & `IGHJ`).
   - Optional runtime extension via `--germlines <path.tsv>` (or `ZAB_GERMLINES`) to merge camelid VH/VHH, mouse `IGKJ`/`IGLJ`, or custom germline entries (`kind\tname\tspecies\tlocus\tis_vhh_or_anchor\tseq`).
   - 3-mer pre-filter + affine-gap BLOSUM62 Smith-Waterman alignment (Gotoh DP).
   - **Schemes**: `imgt`, `chothia`, `kabat`, and `aho`.
   - Exact IMGT symmetric CDR3 numbering (`105..111, 111A, 111B, ..., 112B, 112A, 112..117`).
   - Chain classification (`H`, `K`, `L`, `VHH`) combining germline locus and camelid FR2 hallmark tetrad (`IMGT 42/49/50/52` ≡ `Kabat 37/44/45/47`: `F/Y`, `E/Q`, `R/C`, `G/L/F/S`).
   - Best V/J germline hit, identity %, and framework-only identity to the closest human germline (`humanness`).

2. **3D Structural Paratope / Epitope & CDR Geometry (`src/struct_ab.zig`)**
   - Reads `.pdb`, `.cif`/`.mmcif`, and `.bcif` (including `.gz`/`.zst` compressed files).
   - Automatically identifies Heavy, Light, VHH, and Antigen chains and numbers variable domains in 3D.
   - Pairs VH–VL Fv units (handles multi-Fab IgGs such as `1IGT` and `5DK3`) and standalone VHHs.
   - Computes **CDR-H3 length** (IMGT & Kabat), stem Cα–Cα distance (`C104–W118`), apex height, and **torso kinked/extended classification** (`τ_101`, `α_101`).
   - Computes **ABangle-style VH–VL packing angles** (`dc`, `HL`, `HC1`, `LC1`).
   - Computes **3D paratope & epitope residues** within `--cutoff` (default `4.5 Å`) using `zbiokit_commons.spatial.AutoGrid`.

3. **Developability & Liability QC (`src/developability.zig`)**
   - Sequence liabilities: N-glycosylation (`N[^P][ST]`), deamidation (`NG`/`NS`/`NT`), isomerization (`DG`/`DS`), Met/Trp oxidation in CDRs, unpaired Cys (preserving canonical `C23–C104` and allowing one even VHH non-canonical pair), acid clipping (`DP`), and integrin motifs (`RGD`/`RYD`/`KGD`/`NGR`).
   - Biophysical descriptors: theoretical pI, net charge at pH 7.4 and pH 5.5, Kyte-Doolittle GRAVY, and 7-residue charge patches (`|Q| >= 2.8`).
   - **TAP-style 3D surface metrics** via `zsasa` (`Shrake-Rupley`, probe `1.4 Å`, `n_points = 100`): CDR length, **PSH**, **PPC**, **PNC**, **SFvCSP**, and CDR SASA, flagged as `GREEN` / `AMBER` / `RED`.

## CLI Usage

```bash
zab number   <in.fasta|pdb|cif|bcif> [--scheme imgt|chothia|kabat|aho] [--germlines FILE.tsv] [--json]
zab cdr      <in.fasta|pdb|cif|bcif> [--scheme imgt|chothia|kabat|aho] [--germlines FILE.tsv] [--json]
zab paratope <complex.pdb|cif|bcif>  [--cutoff 4.5] [--scheme imgt|chothia|kabat|aho] [--germlines FILE.tsv] [--json]
zab qc       <in.fasta|pdb|cif|bcif> [--scheme imgt|chothia|kabat|aho] [--germlines FILE.tsv] [--json]
zab --version | --help
```

## Build & Verify

```bash
zig fmt --check src/ build.zig
zig build test --summary all
zig build -Dtarget=x86_64-linux-gnu
zig build -Doptimize=ReleaseFast
```

## Oracle Parity vs `riot-na` 6.0.1

Verified by `uv run --with riot-na python scripts/verify_ab_oracle.py` across **23 real therapeutic antibodies, nanobodies, kappa/lambda light chains, and murine antibodies** (Trastuzumab, Pembrolizumab, Adalimumab, Rituximab, Nivolumab, Bevacizumab, Ipilimumab, Dupilumab, Avelumab-λ, Secukinumab, Caplacizumab-VHH, Ozoralizumab-VHH, cAb-Lys3-VHH, Cetuximab).

| Scheme | Sequences | Chain Type | CDR1 Exact | CDR2 Exact | CDR3 Exact | Residue Numbering | Mismatches |
|---|---|---|---|---|---|---|---|
| **IMGT** | 23 | 22/23* | **23/23 (100%)** | **23/23 (100%)** | **23/23 (100%)** | **100.00%** | **0** |
| **Chothia** | 23 | 22/23* | **23/23 (100%)** | **23/23 (100%)** | **23/23 (100%)** | **100.00%** | **0** |
| **Kabat** | 23 | 22/23* | **23/23 (100%)** | **23/23 (100%)** | **23/23 (100%)** | **100.00%** | **0** |

*\*`Ozoralizumab_VHH` (ATN-103) is a humanized VHH whose FR2 hallmark tetrad was back-mutated to human VH3 `V37/G44/L45/W47` (`VGLW`). Without CH1/pairing context, pure sequence classifiers (including `riot-na`) classify it as conventional `H`/`IGH`.*

## Real PDB / mmCIF Structure Showcase

Tested on compressed mmCIF files from a standard PDB mirror (`structures/divided/mmCIF/`):

| PDB | Description | Fvs (H/L or VHH) | H3 IMGT / Torso (`τ₁₀₁`) | `HL` Packing (`dc`) | Paratope / Epitope (4.5 Å) | CDR Len | PSH | PPC | PNC | SFvCSP |
|---|---|---|---|---|---|---|---|---|---|---|
| `1IGT` | Intact mouse IgG2a | 2 (`B/A`, `D/C`) | 11 / kinked (`26.9°`) | `-28.5°` (`18.5 Å`) | 0 / 0 (no Ag) | 45 [GREEN] | 230.4 [GREEN] | 0.00 [GREEN] | 0.00 [GREEN] | 0.56 [GREEN] |
| `1N8Z` | Trastuzumab + HER2 | 1 (`B/A`) | 13 / kinked (`39.2°`) | `-24.8°` (`18.3 Å`) | 20 / 19 | 47 [GREEN] | 211.9 [GREEN] | 1.00 [GREEN] | 0.01 [GREEN] | -0.89 [GREEN] |
| `3WD5` | Adalimumab + TNFα | 1 (`H/L`) | 14 / kinked (`19.0°`) | `-25.4°` (`18.2 Å`) | 20 / 17 | 48 [GREEN] | 257.6 [GREEN] | 0.00 [GREEN] | 1.01 [GREEN] | -5.15 [AMBER] |
| `1BJ1` | Bevacizumab + VEGF | 2 (`H/L`, `K/J`) | 16 / kinked (`31.9°`) | `-30.3°` (`18.6 Å`) | 46 / 38 | 50 [GREEN] | 258.5 [GREEN] | 0.00 [GREEN] | 0.00 [GREEN] | 0.32 [GREEN] |
| `5DK3` | Pembrolizumab IgG4 | 2 (`B/A`, `G/F`) | 13 / kinked (`32.4°`) | `-27.5°` (`18.5 Å`) | 0 / 0 (no Ag) | 51 [GREEN] | 316.4 [GREEN] | 2.00 [AMBER] | 2.01 [AMBER] | 0.92 [GREEN] |
| `6XXP` | Single-domain VHH | 1 (`A/-`) | 17 / kinked (`61.1°`) | — | 0 / 0 (no Ag) | 33 [GREEN] | 182.5 [GREEN] | 1.00 [GREEN] | 1.00 [GREEN] | N/A |
| `5M2I` | 6× VHH–antigen complex | 6 (`G..L`) | 16 / extended (`-150.0°`) | — | 151 / 172 | 32 [GREEN] | 158.3 [GREEN] | 0.00 [GREEN] | 2.00 [AMBER] | N/A |
| `3HFM` | HyHEL-10 + lysozyme | 1 (`H/L`) | 7 / kinked (`22.1°`) | `-35.6°` (`18.8 Å`) | 20 / 18 | 40 [AMBER] | 160.8 [GREEN] | 0.00 [GREEN] | 2.00 [AMBER] | -0.28 [GREEN] |

## Throughput Benchmark

Apple M5 Ultra (macOS ARM64), single-threaded, 1,000 real antibody/VHH sequences (`--scheme imgt`):

| Engine | Time (1,000 seqs) | Throughput | Relative | Notes |
|---|---|---|---|---|
| **`zab` (`ReleaseFast`)** | **563.2 ms** | **1,776 seq/s** | **3.42×** | End-to-end CLI incl. FASTA parse & JSON output |
| `riot-na` 6.0.1 | 1,927.0 ms | 519 seq/s | 1.00× | Warm in-process Python API (excl. startup & JSON) |

## Caveats & Limitations

- **Insertion notation**: `zab` uses letter insertion codes (`111A, 111B, ..., 112B, 112A`) matching IMGT/Chothia/Kabat PDB conventions. `riot-na` emits numeric dot suffixes (`111.1, 112.1`), which `scripts/verify_ab_oracle.py` converts 1-to-1 when comparing.
- **AHo validation**: `riot-na` does not implement AHo; `zab`'s AHo scheme (`1..149`) is verified by unit tests against the Honegger & Plückthun (2001) conserved anchors (`C23`, `W43`, `C106`, `W138/F138`) and symmetric gap centering.
- **Humanized VHHs**: Pure sequence-based FR2 hallmark detection (`IMGT 42/49/50/52`) cannot reliably separate VHHs back-mutated to human VH3 `VGLW` (e.g., Ozoralizumab) from conventional VH domains.
- **TAP-style metrics**: `zab` evaluates Shrake-Rupley SASA directly on the provided coordinates using residue-level shifted Kyte-Doolittle hydrophobicity (`[1, 2]`) and Henderson-Hasselbalch charges at pH 7.4 over exposed (`RSA >= 0.075`) CDR-vicinity pairs within `7.5 Å`. Because Raybould et al. (2019) used homology-modeled Fvs and atom-level hydrophobicity normalization, absolute `PSH` values differ in scale from the official SAbDab TAP web server; treat thresholds as advisory guidelines.
- **ABangle-style packing angle**: `zab` computes the signed torsion between VH (`IMGT 104→41`) and VL (`IMGT 41→104`) core β-strand vectors around the VH→VL centroid axis (`-24°` to `-36°` on typical Fabs). This correlates with packing geometry but differs numerically from Dunbar et al. (2013)'s 40-residue PCA consensus frame.
- **Humanness proxy**: `humanness` is the framework-only sequence identity to the closest human germline in `src/germlines.zig`, not a learned OASis/AbNatiV/BioPhi score.
- **Germline licensing**: All built-in V- and J-gene reference tables are derived exclusively from **OGRDB (CC0 1.0 Universal Public Domain)** (human `IGH`/`IGK`/`IGL` V & J, mouse `IGH`/`IGK`/`IGL` V & `IGHJ`). No CC BY-NC germline data is bundled. Camelid VHH, mouse `IGKJ`/`IGLJ`, or custom germline entries can be supplied at runtime via `--germlines <path.tsv>` (or `ZAB_GERMLINES`). See [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md) for full details.
