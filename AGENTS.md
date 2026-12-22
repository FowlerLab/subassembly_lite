# AGENTS.md — Guide for AI Coding & Research Agents

This file provides concise, practical instructions for AI agents (Antigravity, Claude Code, Codex, Cursor, etc.) working with or running **`subassembly_lite`** on behalf of users.

## 1. What This Repo Does

`subassembly_lite` is a fast, cross-platform Python + C/C++ wheel re-implementation of **Pacybara** (long-read PacBio HiFi / Revio barcode-to-genotype subassembly), built as the PacBio long-read Tier-1A sibling of [`bclconvert`](https://github.com/FowlerLab/bclconvert), [`seqtoscore`](https://github.com/FowlerLab/seqtoscore), [`dms_basic_analysis`](https://github.com/FowlerLab/dms_basic_analysis), and [`fowler-dashboard`](https://github.com/FowlerLab/fowler-dashboard). It replaces the legacy HPC/SLURM + R + `bowtie2`/`samtools`/`muscle` pipeline so a biologist can map 3–10M PacBio Revio reads to barcode-variant tables in 5–20 minutes on a laptop (<5 GB RAM) — or fan out an entire flowcell in parallel on an SGE HPC cluster with zero code changes.

- **Scope:** Pacybara long-read subassembly **only** (use [`bclconvert`](https://github.com/FowlerLab/bclconvert) for Illumina BCL demultiplexing and [`seqtoscore`](https://github.com/FowlerLab/seqtoscore) for downstream short-read barcode counting and variant scoring).
- **Zero external CLI dependencies:** Do **not** introduce shell calls to `minimap2`, `samtools`, `bowtie2`, `seqret`, `muscle`, `Rscript`, Conda, or Docker. Everything must run inside `uv` via pure Python + PyPI wheels (`mappy`, `rapidfuzz`, `numpy`, `isal`, `matplotlib`, `pyyaml`, `click`).

## Cluster & Filesystem Safety Rules (Strict)

When running on a shared lab cluster (e.g., UW Genome Sciences SGE):
- **Never write, modify, move, or delete any file outside the user's home directory (`$HOME` / `~`) or `/net/fowler/vol1/shared/pipeline_outputs/`** (unless the user explicitly approves an additional target directory in the session), with one narrow exception below for dataset-local `AGENTS.md` notes. Keep shared outputs group-writable (`chmod -R g+rwX`) for `fowlerlab`.
- **Treat all data files in `raw_data/` and `reference_data/` as strictly read-only** — never modify, rename, or delete raw PacBio FASTQs/BAMs, sample sheets, or existing maps.
  - **Dataset-local `AGENTS.md` exception (progressive disclosure):** Agents **may** create or update a plain-text `AGENTS.md` inside a target `raw_data/` or `reference_data/` directory (only after confirming with the user and when directory permissions allow) to document dataset-specific quirks (e.g., construct isoform notes, overlapping legacy LUT sets) without bloating repo-wide `AGENTS.md`. **Always check for and read any `AGENTS.md` files in an inspected `raw_data/`/`reference_data/` directory and its parent directories up to `raw_data/` before probing or running.**
- Pin `uv`, `XDG_CACHE_HOME`, and `MPLCONFIGDIR` caches inside `$HOME` (or compute-node `$TMPDIR`).
- Never run heavy multi-million-read subassembly jobs on a login node (`nexus3`); submit via SGE (`qsub`) or an allocated `qlogin` compute node. Note that non-login `ssh gs` shells need `/opt/sge/bin/lx-amd64` on `PATH` and `/opt/sge/default/common/settings.sh` sourced (avoid `set -u` while sourcing `/etc/profile` due to `/etc/profile.d/Z97-byobu.sh`), and invoke commands with `ssh -o BatchMode=yes gs` so expired ControlMaster sessions fail cleanly instead of hanging.

## 2. Repository Map

```text
subassembly_lite/
├── pyproject.toml                       # Package metadata, deps, CLI entrypoint (subassembly-lite)
├── uv.lock                              # Locked cross-platform dependency graph
├── src/subassembly_lite/
│   ├── cli.py                           # Click CLI: `run`, `batch`, `inspect`, `probe`, `catalog`, `notify-slack`
│   ├── provenance.py                    # NFS-safe PacBio subassembly catalog (`subassemblies.tsv` + `subassemblies.html`)
│   ├── config.py                        # Parses `parameters.txt` & FowlerLab CSV sample sheets
│   ├── read_io.py                       # Unified native FASTQ / FASTQ.GZ / BAM streaming (zero samtools)
│   ├── probe.py                         # Offline FASTQ/BAM probe (consensus, barcodes, 6-frame ORF, tile, Q-scale)
│   ├── align_extract.py                 # Active-window anchor fast-path + mappy fallback + Q calibration
│   ├── barcode_graph.py                 # Exact all-vs-all Levenshtein graph (pigeonhole + rapidfuzz)
│   ├── cluster.py                       # O(N) Union-Find joint BC+genotype clustering + star consensus
│   ├── translate.py                     # Pure-Python HGVS/protein translator, collision flags, CSV writer
│   ├── qc.py                            # Pacybara QC PDFs + bcFrequencyUsability + summary.json + qc_report.html
│   ├── slack.py                         # Slack #ngs_sequencing notifier (<!channel> summary + native QC PDF)
│   └── pipeline.py                      # End-to-end orchestration (`run_library`)
├── tests/
│   └── test_subassembly_lite.py         # Unit + end-to-end synthetic tests (must stay fast & deterministic)
└── docs/
    ├── usage.md                         # Input formats, CLI reference, output schemas, troubleshooting
    ├── cluster.md                       # Running on UW GS SGE cluster (array jobs, SSH ControlMaster, shared layout)
    ├── slack_notifications.md           # Slack Bot Token setup & notify-slack dry-run / --send usage
    ├── architecture.md                  # Algorithms, coordinate conventions, differences vs. Pacybara
    └── benchmarks.md                    # Real-data validation across SOS1, ARAF, KSR1, and LDLR
```

## 3. Essential Commands

Always run through `uv`:

```bash
# Install / sync environment (includes pytest)
uv sync --extra dev
# On Apple Silicon macOS with python.org universal2 Python, use:
# uv sync --extra dev --python-preference only-managed

# Run test suite (fast, ~2 seconds)
MPLCONFIGDIR=/tmp/mpl_cache uv run pytest -v

# De novo probe a FASTQ (no plasmid map required!) and draft a reproducible parameters.txt
uv run subassembly-lite probe reads.fastq.gz \
  --protein-seq "MAELRP..." \
  --title MyGene_abu \
  --write-params mygene_parameters.txt

# Inspect Q-score distribution on a FASTQ before committing to a full run
uv run subassembly-lite inspect params.txt --fastq reads.fastq.gz

# Quick 10,000-read smoke test (~2-3 seconds)
MPLCONFIGDIR=/tmp/mpl_cache uv run subassembly-lite run params.txt --max-reads 10000

# Full single-library run
MPLCONFIGDIR=/tmp/mpl_cache uv run subassembly-lite run params.txt --cpus 8

# Batch run from FowlerLab/pacybara_prep CSV sample sheet
MPLCONFIGDIR=/tmp/mpl_cache uv run subassembly-lite batch sample_sheet.csv \
  --data-dir /path/to/fastqs \
  --output-dir /path/to/output \
  --defaults params.yaml \
  --resume

# Rebuild central PacBio subassembly catalog (subassemblies.tsv + subassemblies.html)
uv run subassembly-lite catalog /net/fowler/vol1/shared/pipeline_outputs/SUBASSEMBLY

# Preview (dry-run) or send a run summary + native QC PDF to #ngs_sequencing
MPLCONFIGDIR=/tmp/mpl_cache uv run subassembly-lite notify-slack \
  /path/to/output --run-label 20261218_PacBio [--send]
```

*(Note: Setting `MPLCONFIGDIR=/tmp/mpl_cache` avoids Matplotlib font-cache permission warnings inside sandboxed agent environments.)*

## 4. Workflow A: Auto-Discover Config from Raw FASTQ (No Plasmid Map Needed)

When a user has a raw PacBio HiFi/Revio `.fastq.gz`, `.fastq`, or `.bam` (unaligned `.hifi_reads.bam` or aligned `.bam`) and a **gene name** (no `parameters.txt`, SnapGene map, or sample sheet yet), use this workflow to produce a **reproducible, human-auditable `pacybara_parameters.txt`** artifact without modifying the core pipeline:

1. **Use Ensembl MANE Select as the reference sequence** (what Fowler Lab libraries are designed for). On any machine with internet access (laptop or login node), pass `--gene <SYMBOL>` directly to `probe` so it auto-fetches MANE Select (`ENST…` / `NM_…`) and audits the consensus ORF. On offline cluster compute nodes (`qlogin`/SGE), fetch the MANE Select protein locally and pass `--protein-seq` / `--protein-fasta` alongside `--ref-label "MANE Select ENST... / NM_..."`.
2. **Run the read-only probe** (~10–25 seconds on a full Revio FASTQ):
   ```bash
   # Online (auto-fetches Ensembl MANE Select):
   uv run subassembly-lite probe reads.fastq.gz \
     --gene <GENE_SYMBOL> \
     --title <LIBRARY_TITLE> \
     --workspace <OUTPUT_DIR> \
     --write-params <OUTPUT_PARAMS_TXT>

   # Offline (e.g., on an SGE/qlogin compute node with no outbound HTTPS):
   uv run subassembly-lite probe reads.fastq.gz \
     --protein-seq "<MANE_SELECT_AA_SEQ>" \
     --ref-label "MANE Select ENST... / NM_..." \
     --title <LIBRARY_TITLE> \
     --workspace <OUTPUT_DIR> \
     --write-params <OUTPUT_PARAMS_TXT>
   ```
   *(If the gene name is unknown, omit `--gene`/`--protein-seq` first; `probe` still reconstructs the consensus, finds barcodes, and prints `top_6frame_orfs` so you can identify the gene.)*
3. **Review the JSON output carefully before running the pipeline:**
   - **MANE Select WT sequence audit (`canonical_check`):** Expect `status == "PASS"` (`100%` identity, 0 mismatches, 0 truncations). If `status == "MISMATCH"`, `probe` emits a stderr `[WARNING]` and embeds `# MANE_SELECT_CHECK=MISMATCH ...` into `parameters.txt` (which offline `subassembly-lite run` carries straight into `qc/summary.json` and `qc_report.html` without any network calls!). Inspect `mismatch_labels` (e.g., plasmid background mutations like ETV6 `D311E`) and `truncated_n_term_aa` / `truncated_c_term_aa` and confirm with the user **before** launching SGE jobs.
   - **N-/C-terminal fusions (`aa_before`, `aa_after`, `has_stop_after`):** `probe` aligns strictly to the target protein and strips linkers/tags (e.g., HaloTag, MS2, 3×FLAG, `GSGGS` linkers). It automatically adds `+3 bp` to `ORFEND` if a stop codon immediately follows (`has_stop_after: true`) and excludes it for C-terminal fusions (`has_stop_after: false`). Confirm with the user if they want the fusion tag excluded (standard).
   - **Barcodes (`barcodes`):** Verify count (1 = `uptag`, 2 = `virtual`), length, entropy (`~1.7–2.0` for `N`, `~0.95–1.0` for `S`/`W`), and inferred IUPAC motif (`NNNN...` vs. `SWSW...`).
   - **Full-gene ORF vs. mutagenized tile (`mutagenized_tile`):** `probe` reports the exact AA range with elevated mutation rate (e.g., `AA 1–299` on an N-terminal tile vs. `AA 1–484` full-ORF). Confirm whether the user wants `ORFSTART..ORFEND` kept at the full gene ORF (recommended, matches Simon et al. IGVF maps) or restricted to the tile.
   - **Q-score scale:** Confirm `median_read_q` (~40 Revio → `32/27`; ~93 Sequel II CCS → `70/40`).
4. **Smoke-test the generated `parameters.txt` (10k reads) before running the full library:**
   - Run `subassembly-lite run <OUTPUT_PARAMS_TXT> --max-reads 10000 --skip-qc`.
   - Note: if the FASTQ is sorted with gDNA/unmapped reads at the very start (as seen in some Revio demux outputs), check `probe`'s `near_mode_reads_in_scan / scanned_reads` ratio rather than assuming the first 10k reads reflect the whole file.
5. **Commit or hand over `<OUTPUT_PARAMS_TXT>`** so anyone in the lab can reproduce the run directly with `subassembly-lite run <OUTPUT_PARAMS_TXT>` — with or without an AI assistant.

## 5. Workflow B: Helping a User Run an Existing Config or Sample Sheet

When a user already has a `parameters.txt` or `pacybara_prep` CSV sample sheet, follow this checklist:

1. **Gather & validate the construct sequence:**
   - You need: (a) the FASTQ (`.fastq.gz`), (b) the full linearized amplicon/plasmid sequence containing the literal barcode motif (e.g., `NNNNNNNNNNNNNNNN` or `SWSWSW...`), and (c) the coding sequence coordinates (`ORFSTART`..`ORFEND`, 1-based inclusive, length divisible by 3) — OR a `pacybara_prep` CSV with `fiveprime`, `target`, `threeprime`.
   - **Critical check (full gene ORF vs. mutagenized tile):** Ask or verify whether the user wants variants numbered relative to the **full gene ORF** (`ATG..stop`, matching published Simon et al. IGVF maps) or only a sub-region `target` tile. `ORFSTART..ORFEND` must be in-frame and divisible by 3; `config.py` enforces this and raises `ValueError` otherwise.
   - Verify the barcode motif appears **exactly once** (single-tag: `CLUSTERMODE=uptag`) or **exactly twice** (dual-tag: `CLUSTERMODE=virtual` or `uptag`/`downtag`).
2. **Check Q-score scale first:**
   - Run `subassembly-lite inspect` on 5,000 reads.
   - Revio / DeepConsensus FASTQs typically have median barcode base Q ≈ 40 → use `MINBCQ=32`, `MINQUAL=27` (or pass `--auto-qual`).
   - Legacy Sequel II CCS FASTQs have median Q ≈ 93 → use `MINBCQ=70`, `MINQUAL=40` (or pass `--auto-qual`).
3. **Always do a 10k-read smoke test before a multi-million-read run:**
   - Run with `--max-reads 10000` first.
   - Verify in `qc/summary.json` that `pass_rate` is healthy (typically 70–92%), `missingBarcode` is small (<5%), and `insufficientCoverage` is small (<10%).
   - If `missingBarcode` or `insufficientCoverage` is high (>20%), STOP and check the amplicon orientation, barcode motif length/position, or whether the reads are truncated.
4. **Run the full library & report key QC numbers:**
   - For libraries with >8M reads or tight RAM (<16 GB), consider `--omit-read-ids` (omits the `reads` pipe-delimited ID column from CSVs to save significant RAM/disk).
   - After completion, inspect `<workspace>/<prefix>_clustering/qc/summary.json` and point the user to:
     - Main final map: `clusters_transl_softfilter.csv.gz`
     - Strict collision-free map: `clusters_transl_filtered.csv.gz`
     - Interactive HTML QC summary: `qc/qc_report.html`

## 6. Workflow C: Running on an HPC Cluster (UW GS SGE)

No pipeline code changes are required to run `subassembly_lite` on a headless Linux SGE cluster (`qc.py` lazily sets `matplotlib.use("Agg")`, native `.bam` streaming needs no `samtools`, and `uv` manages all wheels). See [docs/cluster.md](docs/cluster.md) for the shared cluster directory convention (read-only raw PacBio reads in `/net/fowler/vol1/shared/raw_data/pacbio/<run_id>/`; all generated BC LUTs, configs, and `qc/` outputs in `/net/fowler/vol1/shared/pipeline_outputs/SUBASSEMBLY/<run_id>/` — never write BC LUTs into `raw_data/`), `pipeline_notes` (`pipeline=library_build`), and ready-to-submit single-job and SGE array templates.

### Cluster Rules (Strict)
- **Never write outside `$HOME` or `/net/fowler/vol1/shared/pipeline_outputs/`** (except approved dataset-local `AGENTS.md` notes under `raw_data/` / `reference_data/`; keep all data files strictly read-only and keep shared outputs group-writable via `chmod -R g+rwX`).
- **Never run heavy subassembly on a login node** (`nexus3`). Submit compute work via **SGE (`qsub`)** (loading `/opt/sge/bin/lx-amd64` + `/opt/sge/default/common/settings.sh` in non-login SSH shells, and `-P <project>` if required) or use an allocated `qlogin` compute node for lightweight `probe` / smoke tests.
- **Never ask the user to paste passwords or Duo codes into chat.** Use an SSH `ControlMaster` session authenticated once by the user (`ssh -MNf gs`) with `ssh -o BatchMode=yes gs`.
- **Always pass `--cpus "${NSLOTS:-8}"` and `MPLCONFIGDIR="${TMPDIR:-/tmp}/mpl_cache"`** inside SGE job scripts so `subassembly-lite` respects granted SGE slots (instead of `os.cpu_count() - 1`) and keeps Matplotlib caches off NFS.

1. **User authenticates once in their own terminal** (`ssh -MNf gs`).
2. **Agent inspects `raw_data/pacbio/<run_id>/` read-only** (checking for any dataset-local `AGENTS.md` notes first, preferring `.bam` over `.fastq.gz` when both exist, and reading any `SampleSheet` / `pipeline_notes` metadata).
3. **Agent probes each library** (via `qlogin` or a short SGE probe job) to generate `<run_out>/configs/<lib>_parameters.txt` and audits every probe JSON for anomalies (isoforms, engineered backgrounds, multi-peak empty-vector/fragment reads, truncated ORFs).
4. **Mandatory Pre-Launch Confirmation Gate:** Before submitting SGE array jobs (or launching a full multi-library run), show the user a concise summary table of all libraries to be run (input file, target gene/UniProt identity & mismatches, barcode motif/position, ORF coordinates, length peaks, output workspace, SGE resources) and wait for explicit user confirmation.
5. **Agent writes `configs_list.txt` and submits an SGE array job** (`-pe serial 8`, `-l mfree=2G` per slot [4G or `--omit-read-ids` for >8M reads], `-l h_rt=02:00:00`):
   ```bash
   ssh -o BatchMode=yes gs "cd <approved_dir> && qsub -t 1-\$(wc -l < <out>/configs_list.txt) <out>/sge_jobs/run_array.sge <out>/configs_list.txt"
   ```
6. **Monitor with `qstat`**, then inspect each `<out>/runs/<lib>/<prefix>_clustering/qc/summary.json` and summarize read pass rate, soft/strict clones, Top-50% barcode usability, single-AA coverage, and notable QC diagnostics (and link `qc/qc_report.html`).
7. **Post-Run Slack Summary to `#ngs_sequencing` (Bot Token + QC PDF):** Check whether a Slack bot token is configured (`~/.config/fowlerlab/slack_bot_token`, `~/.config/seqtoscore/slack_bot_token`, `$SUBASSEMBLY_SLACK_BOT_TOKEN`, `$SEQTOSCORE_SLACK_BOT_TOKEN`, or `$SLACK_BOT_TOKEN`):
   - **If configured:** Pull the small `qc/{summary.json,qc_report.html}` files locally (since cluster compute nodes lack outbound HTTPS) and run `subassembly-lite notify-slack <local_stage> --run-label <RUN_ID> --cluster-path <cluster_out_dir>` in default **dry-run preview** mode (messages include `@channel` / `<!channel>` by default; pass `--no-channel-mention` to suppress). Show the user the exact drafted summary and compiled QC PDF attachment; post with `--send` **only after explicit user confirmation** (see [docs/slack_notifications.md](docs/slack_notifications.md)).
   - **If not configured:** Check `~/.config/fowlerlab/slack_prompted` and `~/.config/seqtoscore/slack_prompted`. If neither marker exists, prompt the user **once** with concise setup instructions from [docs/slack_notifications.md](docs/slack_notifications.md); if skipped, touch `~/.config/fowlerlab/slack_prompted`.

## 7. Critical Invariants & Gotchas (Read Before Editing Code)

- **Do NOT "re-introduce" original Pacybara's deletion bug:** Original Pacybara (`yogiseq::varcallCandidates` + `pacybara_extractBCORF.R` line 349) has a verified bug that shifts every multi-base deletion of length $L \ge 2$ downstream by $+(L-1)$ bases. `subassembly_lite` calls true 1-based deletion coordinates directly from the alignment. If a benchmark comparison against an old Pacybara CSV shows ~12% raw mismatch exclusively on multi-base deletions, check `+(L-1)` shift before assuming `subassembly_lite` is wrong.
- **Active window (`[BC..ORF] ± 200 bp`) is intentional:** By default, `align_extract.py` aligns only `[min(BC, ORF) - 200 .. max(BC, ORF) + 200]`. This gives a 3–5× speedup on 8–12 kb plasmids AND prevents noisy backbone indels on low-pass CCS reads from dropping full-amplicon Jaccard below `0.2` and creating fake collision clusters. Users who explicitly want off-target backbone variants can pass `--full-amplicon`.
- **Fast-path anchor invariants (`align_extract.py`):** The gap-free fast-path allows up to 12 total SNVs (including 2–3 bp single-codon MNVs common in DMS oligo pools) and falls back to `mappy` whenever indels, anchor mismatches, or `>= 4` clustered diffs within 8 bp occur. Never loosen fast-path checks without running full alignment-parity checks against `mappy`.
- **Barcode shift repair (`align_extract.py`):** When a barcode edge matches flanking bases (e.g., homopolymer runs), minimap2 can left- or right-shift the insertion by up to ±5 bp. Shift repair must verify that the intervening reference bases match verbatim before accepting.
- **Lazy Matplotlib import (`qc.py`):** Keep `matplotlib` imported inside `generate_qc_outputs()` (not at module top-level) so CLI startup, `inspect`, and `--skip-qc` runs stay fast and never touch Matplotlib caches unnecessarily.
- **Deterministic tests:** Any bug fix in `align_extract.py`, `barcode_graph.py`, `cluster.py`, or `translate.py` MUST include a focused unit test in `tests/test_subassembly_lite.py` and pass `uv run pytest -v`.

## 8. Key Output Files

Inside `<workspace>/<fastq_stem>_clustering/`:
- `clusters_transl_softfilter.csv.gz` — **Primary barcode-to-variant map** (`size >= 2`, clean clusters + dominant collision clusters with `> 66.6%` of barcode reads).
- `clusters_transl_filtered.csv.gz` — Strict map (`size >= 2`, zero collisions; compact 9-column schema).
- `clusters_transl.csv.gz` — All clusters prior to size/collision filtering (14 columns).
- `clusters.csv.gz` — Pre-translation raw clusters (`virtualBarcode,upBarcode,reads,size,geno`).
- `qc/summary.json` — Machine-readable run metrics (read counts, exception counts, cluster fates, timings).
- `qc/qc_report.html` — Self-contained HTML report with all embedded QC plots (including `bcFrequencyUsability` decile usability & coverage).
