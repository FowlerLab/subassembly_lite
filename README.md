# subassembly_lite

A fast, cross-platform, single-command re-implementation of [Pacybara](https://github.com/rothlab/pacybara) (Weile et al., *Bioinformatics* 2024, [PMC9980134](https://pmc.ncbi.nlm.nih.gov/articles/PMC9980134/)) for long-read PacBio HiFi / Revio barcode-to-genotype subassembly on laptops and desktops — with **zero HPC cluster, zero Conda, zero Docker, and zero R dependencies**.

## Benchmarks (Apple M4, 10 cores, 32 GB RAM)

| Dataset | Reads | Amplicon | Runtime | Peak RAM | Concordance |
| :--- | ---: | ---: | ---: | ---: | :--- |
| **Simon et al. (2026) `SOS1_abundance`** (Revio, `IGVFFI3208LLDE`) | 5,504,708 | 10.3 kb plasmid | **19m 38s** | **3.44 GB** | **99.14%** shared BCs, **99.64%** exact non-del `aaChanges` vs. `IGVFFI0809XDBI`\* |
| **Weile et al. (2024) `LDLR` R01** (Sequel II CCS, `SRR27176476`) | 1,524,467 | 3.0 kb dual-BC | **4m 24s** | **1.25 GB** | 78,989 soft-filtered clones, 17.4% remediable collisions (paper: ~80k, 17.3%) |

*\*Also fixes a multi-base deletion `+(L − 1)` downstream coordinate shift bug in legacy `yogiseq::varcallCandidates` + `pacybara_extractBCORF.R` (verified directly on raw `SOS1` PacBio reads).*

## Features

- **Cross-platform, one-command install (`uv`):** Pure Python + native C/C++ wheels (`mappy`/minimap2, `rapidfuzz`, `isal`, `numpy`, `matplotlib`) on macOS (Apple Silicon & Intel) and Linux (x86_64 & ARM64).
- **Drop-in compatibility with existing Fowler Lab workflows:**
  - Batch CSV sample sheets (`gene,assay,fragment,fiveprime,target,threeprime,fastq` + `params.yaml` defaults from `FowlerLab/pacbio-pipeline-nf` / `pacybara_prep`)
  - Classic Pacybara `pacybara_parameters.txt` files
  - Standard Pacybara gzipped CSV outputs (`clusters.csv.gz`, `clusters_transl.csv.gz`, `clusters_transl_filtered.csv.gz`, `clusters_transl_softfilter.csv.gz`) + all 8 QC PDFs + self-contained `qc_report.html` and `summary.json`
- **Algorithmic speedups (50–500× faster, 10–50× less RAM):**
  - Active `[barcode .. ORF]` window alignment with vectorized gap-free fast-path (including single-codon 2–3 bp MNVs) and automatic `mappy` (minimap2 `map-hifi`) fallback on sliced sub-reads
  - **100% exact** all-vs-all barcode edit-distance graph via pigeonhole block seeding + SIMD Levenshtein (`rapidfuzz`) — replaces `seqret`, `bowtie2`, and `pacybara_calcEdits.R`
  - `O(N)` joint barcode + genotype clustering on deduplicated `(barcode, genotype)` groups with Union-Find and in-process consensus calling (eliminates `O(N^2)` read-pair explosions and `muscle` subprocesses)
  - Built-in Q-score inspection (`subassembly-lite inspect`) and auto-calibration (`--auto-qual`) across CCS, DeepConsensus, and Revio HiFi scales

## Installation

Requires [uv](https://docs.astral.sh/uv/) (Python 3.11+):

```bash
uv sync
```

## Quick Start

### 1. Batch CSV sample sheet (Fowler Lab `pacbio-pipeline-nf` / `pacybara_prep` format)
```bash
uv run subassembly-lite batch sample_sheet.csv \
  --data-dir /path/to/fastqs \
  --output-dir /path/to/output \
  --defaults params.yaml \
  --resume
```

### 2. Classic Pacybara parameter file
```bash
uv run subassembly-lite run pacybara_parameters.txt
```

Optional overrides:
```bash
uv run subassembly-lite run pacybara_parameters.txt \
  --fastq my_revio_reads.fastq.gz \
  --workspace results/my_lib \
  --cluster-mode virtual \
  --auto-qual \
  --cpus 8
```

### 3. Inspect Q-score distribution before running
```bash
uv run subassembly-lite inspect pacybara_parameters.txt --fastq my_revio_reads.fastq.gz
```

## Development

```bash
uv sync --extra dev
uv run pytest -v
```

## License

GPL-3.0-or-later (matching Pacybara).
