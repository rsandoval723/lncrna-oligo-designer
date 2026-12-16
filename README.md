# lncRNA Antisense Oligonucleotide (ASO) Design Pipeline

A modular Python & Biopython pipeline for tiling long non-coding RNAs (lncRNAs), scoring RNA–DNA heteroduplex thermodynamics and local target accessibility, and screening top candidates against the human transcriptome via NCBI BLAST.

Demonstrated on human **MALAT1** (`NR_002819.4`, 8,779 nt) to identify high-affinity, non-overlapping 20-nt gapmer ASO candidates.

---

## Pipeline Architecture & Filtering Funnel

| Step | Script | Method / Biophysical Criteria | Output | Candidate Count |
| :--- | :--- | :--- | :--- | :--- |
| **1. Tiling** | `scripts/01_tile_target.py` | Sliding 20-nt window (1-nt step) + reverse complement (`Bio.Seq`) | `results/01_raw_candidates.csv` | **8,760** |
| **2. Sequence & Tm** | `scripts/02_filter_candidates.py` | 40–65% GC content; exclude homopolymer/G-quadruplex runs (`GGGG`, `CCCC`, `AAAA`, `TTTT`); nearest-neighbor RNA–DNA Tm (`R_DNA_NN1`) | `results/02_filtered_candidates.csv` | **3,137** |
| **3. Structure Proxy** | `scripts/03_structure_accessibility.py` | Self-complementarity sliding check (<= 5 contiguous bp); 60-nt flanking GC% accessibility proxy (<= 60%); composite ranking score | `results/03_ranked_candidates.csv` | **2,499** |
| **4. Off-Target Screen** | `scripts/04_offtarget_screen.py` | Top 10 non-overlapping candidates (>= 50 nt spacing); batch `blastn-short` vs. human `refseq_rna` (`txid9606`), flagging >= 17/20 nt homology | `results/04_final_vetted_asos.csv` | **10 vetted leads** |

---

## Top Lead Candidates (*MALAT1*, `NR_002819.4`)

| Coordinates (1-based) | ASO Sequence (5' → 3') | GC% | Duplex Tm (°C) | Flanking GC% | Design Score | Off-Target Hits (>= 17/20 nt) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `747–766` | `ATCGGAGCAGCACGGGCTGT` | 65.0 | 63.1 | 45.0 | 40.60 | 4 |
| `225–244` | `TACCACCACCTGGAATGGCC` | 60.0 | 62.0 | 43.3 | 40.35 | 4 |
| `4453–4472` | `GCCCAGTAGGCCAGACCAAC` | 65.0 | 62.9 | 45.0 | 40.40 | 5 |

*Note: Low-complexity purine/pyrimidine tracts (e.g., `GGGAGAGAGAAACCCACACA` at `7035–7054`) passed thermodynamic filters (`design_score = 40.05`) but accumulated 13+ partial transcriptome hits, highlighting the necessity of transcriptome-wide BLAST filtering.*

---

## Repository Structure

```text
lncrna-oligo-designer/
├── data/
│   └── MALAT1.fa                        # Target lncRNA FASTA (NR_002819.4)
├── scripts/
│   ├── 01_tile_target.py                # Sliding-window 20-nt tiling & reverse complement
│   ├── 02_filter_candidates.py          # GC%, homopolymer filter, & RNA-DNA Tm
│   ├── 03_structure_accessibility.py    # Self-folding check & flanking GC accessibility
│   └── 04_offtarget_screen.py           # Spacing selection & batch NCBI BLAST screen
├── results/
│   ├── 01_raw_candidates.csv
│   ├── 02_filtered_candidates.csv
│   ├── 03_ranked_candidates.csv
│   └── 04_final_vetted_asos.csv
├── docs/
│   └── pipeline_study_notes.md          # Python, Biopython, & pandas reference notes
└── README.md
```

---

## Quickstart

```bash
# 1. Activate environment
conda activate oligo-py

# 2. Run pipeline sequentially
python scripts/01_tile_target.py
python scripts/02_filter_candidates.py
python scripts/03_structure_accessibility.py
python scripts/04_offtarget_screen.py
```

### Dependencies
* Python 3.11+
* `biopython`
* `pandas`
