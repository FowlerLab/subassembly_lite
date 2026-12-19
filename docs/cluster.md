# Running `subassembly_lite` on an HPC Cluster (UW GS SGE)

Although `subassembly_lite` runs comfortably on a laptop or desktop, it also scales cleanly onto a headless Linux HPC cluster (such as the UW Genome Sciences SGE cluster) with **zero pipeline code changes** — and pairs directly with [`bclconvert`](https://github.com/FowlerLab/bclconvert) (Illumina demux) and [`seqtoscore`](https://github.com/FowlerLab/seqtoscore) (downstream barcode counting & variant scoring).

Using an SGE array job, an entire 10–30 library PacBio Revio flowcell finishes in **~10–20 minutes of wall-clock time** instead of running sequentially on a laptop.

---

## Why No Code Changes Are Needed

- **Headless Linux native:** Pure Python + manylinux PyPI wheels managed by [`uv`](https://docs.astral.sh/uv/) (zero Conda, Docker, R, `samtools`, or `minimap2` module loads required).
- **Native `.bam` streaming:** Reads unaligned `.hifi_reads.bam` and aligned `.bam` files directly without converting to FASTQ first.
- **Headless Matplotlib:** `qc.py` lazily selects the non-interactive `Agg` backend inside `generate_qc_outputs()`, so no X11 display is needed.
- **Two cluster flags to always set in job scripts:**
  1. Pass `--cpus "${NSLOTS:-8}"` so worker processes match your granted SGE slot count (otherwise `subassembly-lite` defaults to `os.cpu_count() - 1`, which would oversubscribe a shared compute node).
  2. Set `MPLCONFIGDIR="${TMPDIR:-/tmp}/mpl_cache"` so Matplotlib caches fonts on local node scratch rather than contended NFS home directories.

---

## Shared Cluster Directory Convention

Aligned with [`bclconvert`](https://github.com/FowlerLab/bclconvert) and [`seqtoscore`'s shared layout](https://github.com/FowlerLab/seqtoscore/blob/main/docs/agentic_manifest_workflow.md):

```text
/net/fowler/vol1/shared/
├── raw_data/                                  # Immutable per-instrument-run inputs (READ-ONLY)
│   ├── pacbio/<run_id>/                       #   SampleSheet + raw .hifi_reads.bam / .fastq.gz ONLY (never write LUTs here)
│   └── illumina/<run_id>/demux/               #   Demuxed short-read FASTQs from bclconvert (for seqtoscore)
├── reference_data/                            # Versioned reference files (e.g. standards CSVs)
└── pipeline_outputs/                          # Group-writable (`chmod g+ws`) for multi-user fowlerlab access
    ├── SUBASSEMBLY/<run_id>/                  # Canonical home for subassembly_lite BC LUTs + qc/
    │   ├── configs/                           #   Probed & audited <library>_parameters.txt + probe JSONs
    │   ├── runs/<library>/                    #   <prefix>_clustering/clusters_transl_softfilter.csv.gz + qc/
    │   └── sge_jobs/                          #   SGE array scripts, job list, and sge_logs/
    ├── LABELSEQ/<experiment_id>/              # Downstream seqtoscore runs consuming the BC LUTs
    ├── SORTSEQ/<experiment_id>/
    ├── GROWTH/<experiment_id>/
    └── LibraryBuild/<experiment_id>/
```

### Optional `pipeline_notes` Column on PacBio Sample Sheets

If your PacBio run sample sheet includes the shared `pipeline_notes` column (`pipeline=library_build`), agents can extract gene symbols, UniProt accessions, and tag orientations without manual guessing:

```text
pipeline=library_build; library=RET_SB1; gene=RET; uniprot=P07949; tag_position=C-terminal; stage=pacbio_subassembly
```

---

## One-Time Cluster Setup (Inside Your Approved Directory)

Install `uv` (if not already on `PATH`) and sync `subassembly_lite` once inside your approved project directory:

```bash
git clone https://github.com/FowlerLab/subassembly_lite.git
cd subassembly_lite
uv sync
uv run subassembly-lite --help
```

> **Resource guidelines (UW GS SGE):**
> - Typical Revio library (1–5M reads): `-pe serial 8`, `-l mfree=2G` (16 GB total across 8 slots), `-l h_rt=01:30:00` — finishes in ~5–15 min with 2–5 GB peak RSS.
> - Very large library (8–15M reads): `-pe serial 8`, `-l mfree=4G` (or pass `--omit-read-ids` to keep peak RSS well under 6 GB), `-l h_rt=03:00:00`.
> - Add `#$ -P <project>` (e.g., `#$ -P shendure_bbi`) if required by your queue.

---

## Ready-to-Submit SGE Templates

### 1. Single-Library Job (`run_one.sge`)

```bash
#!/usr/bin/env bash
#$ -S /bin/bash
#$ -N subasm_one
#$ -pe serial 8
#$ -l mfree=2G
#$ -l h_rt=02:00:00
#$ -cwd
#$ -j y
#$ -o sge_logs/subasm.$JOB_ID.log

set -euo pipefail
mkdir -p sge_logs

PARAM_FILE="${1:?Usage: qsub run_one.sge /path/to/library_parameters.txt}"
export MPLCONFIGDIR="${TMPDIR:-/tmp}/mpl_cache"

uv run subassembly-lite run "$PARAM_FILE" \
  --cpus "${NSLOTS:-8}"
```

Submit with:

```bash
qsub run_one.sge /path/to/configs/bc2015_EGFR_SB2_act_parameters.txt
```

### 2. Multi-Library SGE Array Job (`run_array.sge`)

Write one `parameters.txt` path per line into `configs_list.txt`:

```bash
ls -1 /path/to/pipeline_outputs/SUBASSEMBLY/<run_id>/configs/*_parameters.txt > configs_list.txt
N_LIBS=$(wc -l < configs_list.txt)
```

Create `run_array.sge`:

```bash
#!/usr/bin/env bash
#$ -S /bin/bash
#$ -N subasm_batch
#$ -pe serial 8
#$ -l mfree=2G
#$ -l h_rt=02:00:00
#$ -cwd
#$ -j y
#$ -o sge_logs/subasm.$JOB_ID.$TASK_ID.log

set -euo pipefail
mkdir -p sge_logs

LIST_FILE="${1:?Usage: qsub -t 1-N run_array.sge configs_list.txt}"
PARAM_FILE=$(sed -n "${SGE_TASK_ID}p" "$LIST_FILE")
if [[ -z "$PARAM_FILE" ]]; then
  echo "No parameter file for SGE_TASK_ID=$SGE_TASK_ID" >&2
  exit 1
fi

export MPLCONFIGDIR="${TMPDIR:-/tmp}/mpl_cache"

echo "[Task $SGE_TASK_ID] Running $PARAM_FILE with ${NSLOTS:-8} slots on $(hostname)"
uv run subassembly-lite run "$PARAM_FILE" \
  --cpus "${NSLOTS:-8}"
```

Submit the whole flowcell in parallel:

```bash
qsub -t 1-"$N_LIBS" run_array.sge configs_list.txt
```

*(If your queue requires a project allocation, add `-P shendure_bbi` to `qsub` or `#\$ -P shendure_bbi` in the script header.)*

---

## Agentic Cluster Workflow (SSH `ControlMaster` + Duo 2FA)

AI agents (Antigravity, Claude Code, Codex, Cursor) can run the full discover → audit → SGE submit → QC report loop remotely without ever handling passwords or Duo codes:

### Strict Cluster Rules
1. **Never write outside the user's approved target directory** (keep `uv`, caches, repo checkout, SGE logs, and `pipeline_outputs/` strictly inside approved paths; treat `raw_data/` as strictly read-only).
2. **Never run heavy subassembly on a login node (`nexus3`).** Submit compute jobs with `qsub` (or run lightweight `probe` / 10k-read smoke tests inside an allocated `qlogin` compute session or short SGE job).
3. **Never ask the user to paste passwords or Duo codes into chat.** Have the user authenticate once in their own terminal via SSH `ControlMaster`:
   ```bash
   ssh -MNf gs
   ```

### Plain-Language Example Prompts

- **Subassemble a full PacBio Revio flowcell on SGE:**
  > *"Using `AGENTS.md` and `docs/cluster.md`, inspect the PacBio Revio `.bam` files in `raw_data/pacbio/261004` on `gs`. Probe each library against its canonical human UniProt protein, show me a quick table of detected ORFs, barcodes, isoforms, and length peaks for confirmation, then submit an SGE array job to write outputs into `pipeline_outputs/SUBASSEMBLY/261004` and summarize QC when done."*
- **Run a single library with a known config on SGE:**
  > *"Submit `pipeline_outputs/SUBASSEMBLY/261004/configs/RET_SB1_parameters.txt` via `qsub` on `gs` (`-pe serial 8`, `-l mfree=2G`), monitor `qstat`, and report the summary metrics and `qc_report.html` path when finished."*

---

## Handoff to `seqtoscore`

Each finished library writes its primary barcode-to-variant lookup table and QC bundle to:

```text
<workspace>/<input_stem>_clustering/
├── clusters_transl_softfilter.csv.gz   # Pass directly to `seqtoscore --map lib=<path>`
├── clusters_transl_filtered.csv.gz     # Strict collision-free alternative
└── qc/
    ├── qc_report.html                  # Automatically bundled by `seqtoscore` into downstream QC
    └── summary.json
```
