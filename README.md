# subassembly_lite

A fast, cross-platform, single-command re-implementation of [Pacybara](https://github.com/rothlab/pacybara) (Weile et al., *Bioinformatics* 2024, [PMC9980134](https://pmc.ncbi.nlm.nih.gov/articles/PMC9980134/)) for long-read PacBio HiFi / Revio barcode-to-genotype subassembly on **laptops, desktops, or an SGE HPC cluster** — with **zero Conda, zero Docker, zero `samtools`, and zero R dependencies**. Built as the PacBio long-read Tier-1A sibling of [`bclconvert`](https://github.com/FowlerLab/bclconvert) (Illumina demux), [`seqtoscore`](https://github.com/FowlerLab/seqtoscore) (short-read barcode counting & variant scoring), [`dms_basic_analysis`](https://github.com/FowlerLab/dms_basic_analysis) (multi-tile assembly, biological analysis & MaveDB), and [`fowler-dashboard`](https://github.com/FowlerLab/fowler-dashboard).

## Benchmarks (Apple M4, 10 cores, 32 GB RAM)

Validated on **17.8 million real PacBio reads** across three Fowler Lab Revio MAPK libraries ([Simon et al., 2026](https://data.igvf.org/)) and the original Pacybara Sequel II benchmark ([Weile et al., 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC9980134/)):

| Library | Reads | Amplicon / ORF | Runtime | Peak RAM | Shared BCs vs. Pacybara | Exact Variant Match\* |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| **`ARAF_nterm_act`** (Revio, `IGVFFI3087JIVH`) | 3,752,065 | 7.3 kb / 1.8 kb | **7m 19s** | **4.22 GB** | **99.16%** (336,864 / 339,730) | **99.48%** (99.90% non-del `aaChanges`) |
| **`KSR1_nterm_abu`** (Revio, `IGVFFI4256POPM`) | 7,039,636 | 9.1 kb / 2.8 kb | **12m 24s** | **4.73 GB** | **99.16%** (321,038 / 323,751) | **99.55%** (99.81% non-del `aaChanges`) |
| **`SOS1_abundance`** (Revio, `IGVFFI3208LLDE`) | 5,504,708 | 10.3 kb / 4.0 kb | **19m 38s** | **3.44 GB** | **99.14%** (255,587 / 257,807) | **99.03%** (99.63% non-del `aaChanges`) |
| **`LDLR` R01** (Sequel II, `SRR27176476`) | 1,524,467 | 3.0 kb dual-BC | **4m 24s** | **1.25 GB** | 78,989 soft-filtered clones | 17.4% remediable collisions (paper: ~80k, 17.3%) |

*\*Non-deletion clones (~85% of each library) match published `aaChanges` verbatim at 99.6–99.9%. For multi-base deletions ($L \ge 2$ bp), `subassembly_lite` reports exact alignment coordinates, fixing a legacy `+(L − 1)` downstream coordinate shift bug in original Pacybara (`yogiseq::varcallCandidates` + `pacybara_extractBCORF.R`). See [docs/benchmarks.md](docs/benchmarks.md) for the full breakdown.*

## Why `subassembly_lite`?

- **Runs on a laptop in minutes — or fans out across an SGE cluster:** Replaces `minimap2`/`bwa`/`samtools`/`bowtie2`/`seqret`/`muscle` subprocesses and R scripts with pure Python + native C/C++ wheels (`mappy`, `rapidfuzz`, `isal`, `numpy`, `matplotlib`). Works identically on macOS, Linux desktops, and headless SGE HPC nodes with zero code changes (see [docs/cluster.md](docs/cluster.md)).
- **One-command install on macOS & Linux:** Powered by [`uv`](https://docs.astral.sh/uv/) (Python 3.11+, Apple Silicon, Intel macOS, Linux x86_64/ARM64).
- **Drop-in compatible with existing Fowler Lab & Pacybara workflows:**
  - Accepts **`.fastq.gz`, `.fastq`, and native `.bam`** inputs (both unaligned PacBio Revio `.hifi_reads.bam` and aligned `.bam` files — no `samtools` needed!)
  - Accepts `FowlerLab/pacbio-pipeline-nf` / `pacybara_prep` CSV sample sheets + `params.yaml` defaults (`subassembly-lite batch`)
  - Accepts classic Pacybara `pacybara_parameters.txt` files (`subassembly-lite run`)
  - Writes standard Pacybara gzipped CSV tables (`clusters_transl_softfilter.csv.gz`, `clusters_transl_filtered.csv.gz`, `clusters_transl.csv.gz`, `clusters.csv.gz`), diagnostic QC PDFs (including barcode-frequency usability & decile coverage), `summary.json`, and a self-contained `qc_report.html`
- **No plasmid map? Auto-discover your config in ~15 seconds (`subassembly-lite probe` + `AGENTS.md`):** Reconstructs the wild-type plasmid consensus, detects single- or dual-tag barcode motifs (`NNNN...` or `SWSW...`), pins exact `+`-strand `ORFSTART..ORFEND` boundaries (stripping N-/C-terminal fusion tags like HaloTag/MS2/FLAG), identifies the mutagenized tile, and writes a reproducible `pacybara_parameters.txt` — works standalone or driven by an AI agent (Claude Code, Antigravity, Codex, Cursor) from just a FASTQ + gene name.
- **Cleaner calls on full-plasmid Revio reads:** Aligns the active `[barcode .. ORF] ± 200 bp` window by default, preventing noisy 1-bp indels in the 5 kb vector backbone from splitting low-pass CCS reads into spurious size-1 collision clusters.

## Installation

Install [`uv`](https://docs.astral.sh/uv/getting-started/installation/) if you don't have it, then clone and sync:

```bash
git clone https://github.com/FowlerLab/subassembly_lite.git
cd subassembly_lite
uv sync
```

Verify the installation:

```bash
uv run subassembly-lite --help
```

## Quick Start

### 1. Run a batch from a Fowler Lab CSV sample sheet (`pacybara_prep` format)

```bash
uv run subassembly-lite batch sample_sheet.csv \
  --data-dir /path/to/fastqs \
  --output-dir /path/to/output \
  --defaults params.yaml \
  --resume
```

### 2. Run a single library from a classic Pacybara `parameters.txt`

```bash
uv run subassembly-lite run pacybara_parameters.txt
```

With overrides (e.g., smoke-testing the first 10,000 reads or auto-calibrating Q-scores):

```bash
uv run subassembly-lite run pacybara_parameters.txt \
  --fastq my_revio_reads.fastq.gz \
  --workspace results/my_lib \
  --auto-qual \
  --cpus 8
```

### 3. Auto-discover a config from a raw FASTQ (no plasmid map required!)

Only have a `.fastq.gz` and your target gene's amino acid sequence (or FASTA)? `subassembly-lite probe` reconstructs the consensus amplicon, detects the barcode motif(s) and Q-score scale, aligns your protein across all 6 frames (automatically stripping N-/C-terminal fusions and setting `+`-strand `ORFSTART..ORFEND`), detects the mutagenized region, and writes a shareable `pacybara_parameters.txt`:

```bash
uv run subassembly-lite probe my_reads.fastq.gz \
  --protein-fasta target_protein.fa \
  --title my_library \
  --write-params my_library_parameters.txt
```

> **Tip for AI-assistant users (Claude Code, Antigravity, Codex, Cursor):** Just point your agent at this repo with your `.fastq.gz` path and gene name (e.g., *"Use `AGENTS.md` to probe `reads.fastq.gz` for human `SUFU`, review the detected construct with me, and run `subassembly-lite`"*). The agent fetches the canonical protein sequence, runs `probe`, checks for fusions/isoforms/tiles with you, writes a reproducible `parameters.txt`, smoke-tests it, and runs the pipeline.

### 4. Inspect read Q-scores before running

PacBio Sequel II CCS (Q up to 93) and Revio / DeepConsensus (Q capped at 40) use different Phred scales. Check yours in ~2 seconds:

```bash
uv run subassembly-lite inspect pacybara_parameters.txt --fastq my_reads.fastq.gz
```

## Documentation

- **[Visual Lab Guide (2-page Quick Reference + Printable PDF)](https://fowler-web.gs.washington.edu/#guides/subassembly_lite)** — Live guide hosted in the Fowler Lab Dashboard ([Architecture Overview](https://fowler-web.gs.washington.edu/#guides/overview))
- **[User Guide & CLI Reference](docs/usage.md)** — Input formats (`sample_sheet.csv`, `pacybara_parameters.txt`), full-gene ORF vs. mutagenized-tile coordinates, all CLI flags, output CSV schemas, and troubleshooting.
- **[HPC Cluster Guide (UW GS SGE)](docs/cluster.md)** — Running single libraries or full Revio flowcells via SGE array jobs, shared cluster directory conventions (`raw_data/pacbio/`, `pipeline_outputs/`), SSH `ControlMaster` agentic workflow, and downstream handoff to [`seqtoscore`](https://github.com/FowlerLab/seqtoscore).
- **[Slack Notifications (`#ngs_sequencing`)](docs/slack_notifications.md)** — Posting run summaries (`@channel`) + native multi-page QC PDFs via the shared Fowler Lab Slack Bot token (`subassembly-lite notify-slack`).
- **[Architecture & Algorithms](docs/architecture.md)** — How barcodes and ORFs are extracted, exact pigeonhole barcode graph, $O(N)$ clustering, HGVS translation, and differences vs. original Pacybara.
- **[Benchmarks & Validation](docs/benchmarks.md)** — Reproducible validation against 4 published PacBio datasets, per-stage timings, and verification of the legacy Pacybara `+(L − 1)` deletion bug.
- **[AI Agent Guide (`AGENTS.md`)](AGENTS.md)** — Local and SGE cluster (SSH `ControlMaster` + Duo 2FA) playbooks for AI coding assistants (Antigravity, Claude Code, Codex, Cursor, etc.).

## Development

```bash
uv sync --extra dev
uv run pytest -v
```

## License

GPL-3.0-or-later (matching [Pacybara](https://github.com/rothlab/pacybara)).
