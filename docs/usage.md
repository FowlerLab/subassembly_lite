# User Guide & CLI Reference

This guide covers input formats, every CLI command and option, output table schemas, QC interpretation, and common troubleshooting scenarios.

---

## 1. Input Formats

`subassembly-lite` supports both of the standard Pacybara input formats used in DMS labs.

### Option A: Fowler Lab CSV Sample Sheet (`subassembly-lite batch`)

Drop-in compatible with `FowlerLab/pacbio-pipeline-nf` / `pacybara_prep` CSV sample sheets.

**Required columns:**
- `gene` — Gene symbol (e.g., `ARAF`, `KSR1`, `SOS1`)
- `assay` — Assay identifier (e.g., `act`, `abu`, `vampseq`)
- `fragment` — Library / tile / fragment ID (e.g., `nterm`, `F1`)
- `fiveprime` — Constant sequence upstream of `target`, **containing the literal barcode motif** (e.g., `...TGTACANNNNNNNNNNNNNNNNTGTACA...`)
- `target` — Coding sequence of interest (length must be divisible by 3)
- `threeprime` — Constant sequence downstream of `target` (for dual-tag libraries, also contains the second barcode motif)
- `fastq` — Path to the `.fastq.gz`, `.fastq`, or `.bam` file (unaligned PacBio `.hifi_reads.bam` or aligned `.bam`; absolute or relative to `--data-dir`)

**Optional per-row override columns** (fall back to `--defaults params.yaml` or built-in Revio defaults):
`barcode`, `maxqdrops`, `minbcq`, `minjaccard`, `minmatches`, `maxdiff`, `minqual`, `clustermode`.

How coordinates are computed from a CSV row:
- `amplicon = fiveprime + target + threeprime`
- `ORFSTART = len(fiveprime) + 1` (1-based inclusive)
- `ORFEND = len(fiveprime) + len(target)` (1-based inclusive)
- Output title: `<YYYYMMDD>_<gene>_<assay>_<fragment>`

> **Tip — Full gene ORF vs. mutagenized sub-tile:**
> If your mutagenesis only targeted part of a gene (e.g., an N-terminal tile), putting the **full gene ORF** (`ATG..stop`) in `target` (with `fiveprime` ending right before `ATG`) ensures that (1) amino acid numbers match the full-length protein, and (2) off-tile PCR/cloning mutations elsewhere in the gene are still translated and caught rather than hidden in `offTarget`. If you only put a sub-tile in `target`, `subassembly-lite` still works cleanly as long as `len(target)` is a multiple of 3, and numbering starts at codon 1 of `target`.

**Optional `params.yaml` defaults file** (compatible with `pacbio-pipeline-nf`):
```yaml
pacybara_defaults:
  barcode: NNNNNNNNNNNNNNNN
  maxqdrops: 4
  minbcq: 32
  minjaccard: 0.2
  minmatches: 1
  maxdiff: 1
  minqual: 27
  clustermode: uptag
```

---

### Option B: Classic Pacybara Parameter File (`subassembly-lite run`)

Exact same format as original `rothlab/pacybara`:

```text
#BEGIN ARGUMENTS
TITLE=ARAF_nterm_act
INFASTQ=/path/to/ARAF_nterm_act.fastq.gz
WORKSPACE=/path/to/output/ARAF_nterm_act
BARCODE=NNNNNNNNNNNNNNNN
ORFSTART=5504
ORFEND=7324
MAXQDROPS=4
MINBCQ=32
MINJACCARD=0.2
MINMATCHES=1
MAXDIFF=1
MINQUAL=27
CLUSTERMODE=uptag
#END ARGUMENTS

#BEGIN AMPLICON SEQUENCE
>ARAF_nterm_act
CTAGCGCCGGTCTTAA...TGTACANNNNNNNNNNNNNNNNTGTACA...ATGGAGCCACCACGG...TAGGAGCTCGCTGACTCCG
#END AMPLICON SEQUENCE
```

#### Parameter Reference

| Key | Default (Revio) | Description |
| :--- | :--- | :--- |
| `TITLE` | *(required)* | Library name shown in logs and QC report. |
| `INFASTQ` | *(required)* | Path to PacBio CCS / HiFi `.fastq.gz`, `.fastq`, or `.bam` (unaligned or aligned; overrideable with `--fastq`). |
| `WORKSPACE` | *(required)* | Output workspace directory (overrideable with `--workspace`). |
| `BARCODE` | `NNNNNNNNNNNNNNNN` | Literal IUPAC degeneracy motif placed inside the amplicon sequence (1 occurrence for single-tag, 2 for dual-tag, e.g., `SWSWSWSWSWSWSWSW`). |
| `ORFSTART` | *(required)* | 1-based inclusive start position of the coding sequence in the amplicon. |
| `ORFEND` | *(required)* | 1-based inclusive end position of the coding sequence (`(ORFEND - ORFSTART + 1) % 3 == 0`). |
| `MINBCQ` | `32` | Minimum mean Phred quality across the extracted barcode bases. |
| `MINQUAL` | `27` | Minimum base Phred quality for a variant call (variants below this count as quality drops). |
| `MAXQDROPS` | `5` (`run`) / `4` (`batch`) | Maximum low-quality variant drops allowed per read before failing `failQC`. |
| `MAXDIFF` | `1` | Maximum Levenshtein edit distance for merging barcode clusters (`0`–`3`). |
| `MINJACCARD` | `0.2` | Minimum genotype Jaccard similarity required to merge two clusters/reads. |
| `MINMATCHES` | `1` | Minimum number of shared mutations required to merge two non-WT genotypes. |
| `CLUSTERMODE` | `uptag` | `uptag` (first barcode), `downtag` (second barcode), or `virtual` (concatenated dual-tag). |

---

## 2. CLI Commands

### `subassembly-lite run`

Run a single library from a classic Pacybara parameter file:

```bash
uv run subassembly-lite run pacybara_parameters.txt [OPTIONS]
```

| Option | Description |
| :--- | :--- |
| `--fastq PATH` | Override `INFASTQ` from the parameter file. |
| `--workspace PATH` | Override `WORKSPACE` output directory. |
| `--cluster-mode [uptag\|downtag\|virtual]` | Override `CLUSTERMODE`. |
| `-c, --cpus INT` | Number of worker processes (default: `CPU count - 1`). |
| `--auto-qual` | Automatically calibrate `MINBCQ` and `MINQUAL` from the read Q-score distribution. |
| `--max-reads INT` | Process only the first `N` reads (great for 2-second smoke tests with `--max-reads 10000`). |
| `--omit-read-ids` | Omit pipe-delimited read IDs from output CSVs to save RAM/disk on 10M+ read runs. |
| `--full-amplicon` | Align the entire plasmid/amplicon instead of the default active `[barcode .. ORF] ± 200 bp` window. |
| `--keep-extract` | Also write intermediate `genoExtract.csv.gz` per-read extraction file. |
| `--skip-qc` | Skip generating the `qc/` bundle (`qc_report.html`, QC PDFs, `summary.json`) and skip auto-updating `subassemblies.tsv` (useful for fast 10k-read smoke tests). |

### `subassembly-lite batch`

Run all libraries listed in a Fowler Lab CSV sample sheet:

```bash
uv run subassembly-lite batch sample_sheet.csv \
  --output-dir /path/to/output \
  --data-dir /path/to/fastqs \
  --defaults params.yaml \
  --resume
```

| Option | Description |
| :--- | :--- |
| `-o, --output-dir PATH` | *(required)* Root directory; each library gets `<output-dir>/<TITLE>/`. |
| `-d, --data-dir PATH` | Base directory for resolving relative `fastq` paths in the CSV. |
| `--defaults PATH` | YAML file with default parameters (`pacybara_defaults:` or flat keys). |
| `--run-date TEXT` | `YYYYMMDD` prefix for library titles (default: today's date). |
| `-c, --cpus INT` | Worker processes per library. |
| `--auto-qual` | Auto-calibrate `MINBCQ`/`MINQUAL` independently per library. |
| `--resume` | Skip any library that already has `clusters_transl_softfilter.csv.gz`. |
| `--omit-read-ids` | Omit read IDs from output CSVs to save RAM/disk. |

### `subassembly-lite probe`

De novo read-only discovery of the plasmid consensus, barcode motif(s), `+`-strand ORF coordinates, mutagenized tile, and Q-score scale directly from a raw PacBio HiFi/Revio `.fastq.gz`, `.fastq`, or `.bam` — **no SnapGene map, `samtools`, or pre-existing config required**. Outputs a clean JSON report and can optionally draft a ready-to-review `pacybara_parameters.txt` artifact.

```bash
uv run subassembly-lite probe reads.fastq.gz \
  --protein-fasta target_protein.fa \
  --title MyGene_abu \
  --workspace results/MyGene_abu \
  --write-params mygene_parameters.txt
```

| Option | Description |
| :--- | :--- |
| `--protein-seq TEXT` | Canonical target protein amino acid sequence (mutually exclusive with `--protein-fasta`). |
| `--protein-fasta PATH` | FASTA file containing the canonical target protein sequence. |
| `--write-consensus PATH` | Write the polished `+`-strand consensus amplicon (with inferred barcode motifs inserted) to FASTA. |
| `--write-params PATH` | Write a draft `pacybara_parameters.txt` with provenance comments (requires `--protein-seq` or `--protein-fasta`). |
| `--title TEXT` | Library title used in written FASTA / parameters file. |
| `--workspace PATH` | Output workspace directory embedded in written parameters file. |
| `--cluster-mode [uptag\|downtag\|virtual]` | Override inferred `CLUSTERMODE` (`uptag` for 1 barcode, `virtual` for 2 barcodes). |
| `--scan-reads INT` | Max reads scanned for the modal read-length histogram (default `250000`, handles sorted gDNA chunks). |
| `--sample-reads INT` | Modal-length reads sampled for 2-pass consensus pileup (default `1200`). |

> **AI-Assisted Workflow:** If you only have a FASTQ and a gene symbol (e.g., `SUFU`, `ARAF`, `KSR1`), see **[AGENTS.md](../AGENTS.md#4-workflow-a-auto-discover-config-from-raw-fastq-no-plasmid-map-needed)** — any coding agent (Antigravity, Claude Code, Codex, Cursor) can look up the canonical protein sequence, run `subassembly-lite probe`, review fusions/isoforms/tiles with you, and generate a reproducible `pacybara_parameters.txt` that anyone in the lab can re-run without AI.

### `subassembly-lite inspect`

Sample reads (default 5,000) to inspect the FASTQ Phred Q-score scale and get recommended `MINBCQ` / `MINQUAL` thresholds:

```bash
uv run subassembly-lite inspect pacybara_parameters.txt --fastq reads.fastq.gz
```

Example output on a PacBio Revio FASTQ:
```json
{
  "title": "ARAF_nterm_act",
  "sampled_reads": 5000,
  "median_barcode_base_q": 40.0,
  "recommended_min_bcq": 32,
  "recommended_min_qual": 27,
  "percentiles": { "p5": 35.0, "p10": 40.0, "p25": 40.0, "p50": 40.0, "p75": 40.0, "p90": 40.0 }
}
```

---

## 3. Quality Score Scales (Revio vs. Sequel II CCS)

| Platform / Basecaller | Typical Median Q | Recommended `MINBCQ` | Recommended `MINQUAL` |
| :--- | :---: | :---: | :---: |
| **PacBio Revio / DeepConsensus** | ~40 | `32` | `27` |
| **PacBio Sequel II CCS (v5/v6)** | ~93 | `70` | `40` |

If you are unsure which scale your FASTQ uses, run `subassembly-lite inspect` or pass `--auto-qual`.

---

## 4. Output Files & Table Schemas

All outputs for a run are written under `<WORKSPACE>/<fastq_stem>_clustering/`:

```text
<fastq_stem>_clustering/
├── clusters.csv.gz                    # Raw clusters before translation
├── clusters_transl.csv.gz             # All translated clusters (including singletons & collisions)
├── clusters_transl_filtered.csv.gz    # Strict filter: size >= 2, zero collisions (9 columns)
├── clusters_transl_softfilter.csv.gz  # Main final map: size >= 2, clean + dominant collisions (14 columns)
└── qc/
    ├── qc_report.html                 # Self-contained HTML report with all embedded plots + summary stats
    ├── summary.json                   # Machine-readable metrics (reads, exceptions, clusters, barcode_frequency, timings)
    ├── extractionQC.pdf               # Read pass rate and exception breakdown
    ├── clusterSizes.pdf               # Pre-filter cluster size & uptag multiplicity distribution
    ├── clusterSizes_softFilter.pdf    # Soft-filtered cluster size distribution
    ├── compromisedBC.pdf              # Clean vs. dominant (>66.6%) vs. discarded collision clusters
    ├── bcFrequencyUsability.pdf       # Ranked barcode usability, depth-binned fate (most → least frequent), and decile summary table
    ├── pb_census.pdf                  # Wild-type / silent / missense / frameshift / in-frame indel breakdown
    ├── pb_coverage.pdf                # Amino acid substitution coverage heatmap across the ORF
    ├── jackpots.pdf                   # Ranked variant frequency check for jackpot clones
    ├── nuclBias.pdf                   # Single- and multi-nucleotide substitution bias by codon position
    └── barcodeBias_1.pdf              # Per-position base composition of extracted barcodes (and _2 for dual-tag)
```

### Column Schema — `clusters_transl_softfilter.csv.gz` & `clusters_transl.csv.gz`

| Column | Description |
| :--- | :--- |
| `virtualBarcode` | Consensus barcode used for clustering (identical to `upBarcode` in `uptag` mode; `up+down` in `virtual` mode). |
| `upBarcode` | Upstream barcode sequence. |
| `reads` | Pipe-delimited (`\|`) PacBio read IDs in the cluster (empty if `--omit-read-ids` was passed). |
| `size` | Number of reads supporting this cluster. |
| `collision` | `"collision"` if `virtualBarcode` appears in >1 cluster before filtering, else empty (`""`). |
| `upTagCollision` | `"collision"` if `upBarcode` appears in >1 cluster before filtering, else empty (`""`). |
| `geno` | Semicolon-delimited consensus DNA edits relative to `ORFSTART` (e.g., `349A>G`, `157del;158del;159del`, `738insACG`). |
| `hgvsc` | Coding HGVS DNA notation (e.g., `c.=`, `c.349A>G`, `c.778_780delinsTAA`, `c.[31G>T;35_36delinsAG]`). |
| `hgvsp` | Protein HGVS notation (e.g., `p.=`, `p.Lys117Glu`, `p.Pro260Ter`, `p.Gly53del`, `p.Val71fs`). |
| `codonChanges` | Pipe-delimited codon changes (`AAG117GAG`, `CCG260TAA`, `GGT53` for deletions). |
| `codonHGVS` | Codon-level HGVS DNA string. |
| `aaChanges` | Compact 1-letter amino acid changes (`K117E`, `P260*`, `G53-`, `V71fs`, `WT`, `A201A` for silent). |
| `aaChangeHGVS` | Per-residue protein HGVS string. |
| `offTarget` | Consensus edits falling outside `ORFSTART..ORFEND` within the aligned window (`NA` if none). |

### Filtering Rules
- **Strict (`clusters_transl_filtered.csv.gz`):** `size >= 2` and no `collision` flag (outputs compact 9-column schema: `barcode, hgvsc, hgvsp, codonChanges, codonHGVS, aaChanges, aaChangeHGVS, offTarget, size`).
- **Soft (`clusters_transl_softfilter.csv.gz`):** `size >= 2`, keeping all clean clusters **plus** any collision barcode where a single dominant cluster accounts for **> 66.6%** of all reads carrying that barcode (matching original Pacybara's soft-filter rule).

---

## 5. Troubleshooting

| Symptom | Likely Cause | Fix |
| :--- | :--- | :--- |
| `ValueError: ORF length (...) is not divisible by 3` | `ORFSTART` / `ORFEND` (or `target` column) is off by 1–2 bp. | Double-check 1-based inclusive coordinates; `ORFEND - ORFSTART + 1` must be a multiple of 3 (typically starting with `ATG` and ending with a stop codon). |
| `ValueError: Amplicon must contain barcode motif ... once or twice, found 0` | `BARCODE` motif string does not appear verbatim in the amplicon sequence. | Check barcode length (e.g., 16 `N`s vs. 18 `N`s) and degeneracy code (`N` vs. `SWSW...`). |
| Very high `lowQualBarcode` or `failQC` (>40%) | Using Sequel II thresholds (`MINBCQ=70`, `MINQUAL=40`) on a Revio Q40 FASTQ. | Run `subassembly-lite inspect` and set `MINBCQ=32`, `MINQUAL=27` (or pass `--auto-qual`). |
| Very high `missingBarcode` or `insufficientCoverage` (>20%) | Amplicon sequence does not match the actual sequenced library, or reads do not span `[barcode .. ORF]`. | Inspect a few reads with `--max-reads 1000` and verify plasmid orientation/flanking sequences around the barcode and ORF. |
| High RAM usage on >10M read libraries | Storing millions of full PacBio read-ID strings in memory. | Pass `--omit-read-ids` to drop the `reads` column from output CSVs. |
| `mappy` build error mentioning `sse2neon` / `vld1q_s32` on Apple Silicon macOS | `uv` picked up a `universal2` (`/Library/Frameworks/Python.framework`) Python, forcing `-arch arm64 -arch x86_64` on `mappy`. | Run `uv sync --python-preference only-managed` (or `ARCHFLAGS="-arch arm64" uv sync`). |
| Oversubscribing CPU cores or slow Matplotlib font-cache locks on an HPC cluster | Default `--cpus` uses `os.cpu_count() - 1` and Matplotlib writes cache to `$HOME` on NFS. | Always pass `--cpus "${NSLOTS:-8}"` and `MPLCONFIGDIR="${TMPDIR:-/tmp}/mpl_cache"` inside SGE jobs. See [docs/cluster.md](cluster.md) for ready-to-submit single-job and array templates. |
