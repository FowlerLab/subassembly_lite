# Benchmarks & Validation

All benchmarks below were executed locally on a single **Apple M4** (10 CPU cores, 32 GB RAM, macOS) using `--cpus 9`, with zero HPC cluster, zero Docker, and zero external alignment binaries.

---

## Summary Across 4 Published PacBio Libraries (17.8M Reads)

| Library | Source / Accession | Reads | Amplicon / ORF | Runtime | Peak RAM | Soft-Filtered Clones (Ours vs. GT) | Shared BCs (% of GT) | Non-Del `aaChanges` Match | All Shared Exact Variant Match\* |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **`ARAF_nterm_act`** | Simon et al. (2026)<br>FASTQ: `IGVFFI3087JIVH`<br>GT: `IGVFFI9421OSJX` | 3,752,065<br>(2.28 GB) | 7,340 bp / 1,821 bp | **7m 19s** | **4.22 GB** | 340,121 vs. 339,730 | **336,864 (99.16%)** | **99.90%**<br>(289,659 / 289,949) | **99.48%** |
| **`KSR1_nterm_abu`** | Simon et al. (2026)<br>FASTQ: `IGVFFI4256POPM`<br>GT: `IGVFFI5589VBDP` | 7,039,636<br>(6.64 GB) | 9,116 bp / 2,772 bp | **12m 24s** | **4.73 GB** | 326,918 vs. 323,751 | **321,038 (99.16%)** | **99.81%**<br>(277,107 / 277,637) | **99.55%** |
| **`SOS1_abundance`** | Simon et al. (2026)<br>FASTQ: `IGVFFI3208LLDE`<br>GT: `IGVFFI0809XDBI` | 5,504,708<br>(7.51 GB) | 10,331 bp / 4,002 bp | **19m 38s** | **3.44 GB** | 262,788 vs. 257,807 | **255,587 (99.14%)** | **99.63%**<br>(212,680 / 213,467) | **99.03%** |
| **`LDLR` R01** | Weile et al. (2024)<br>FASTQ: `SRR27176476` | 1,524,467<br>(0.59 GB) | 3,015 bp dual-BC | **4m 24s** | **1.25 GB** | 78,989<br>(paper: ~80k) | — | — | 17.4% remediable collisions<br>(paper: 17.3%) |

*\*Exact `aaChanges` on non-deletion clones (~85% of each library) combined with exact DNA match on deletion clones after accounting for legacy Pacybara's `+(L − 1)` multi-base deletion coordinate bug (detailed below).*

---

## Per-Stage Runtime Breakdown (Revio Libraries)

| Stage | `ARAF_nterm_act` (3.75M) | `KSR1_nterm_abu` (7.04M) |
| :--- | ---: | ---: |
| 1–2. Streaming alignment & extraction (9 workers) | 346.3 s | 684.8 s |
| 3. Exact barcode graph (`max_diff=1`, ~385k–391k BCs) | 46.3 s | 16.0 s |
| 4. $O(N)$ joint clustering & consensus | 25.0 s | 26.5 s |
| 5. HGVS translation & CSV output | 15.3 s | 12.5 s |
| 6. QC plots (8 PDFs + HTML report) | 4.6 s | 2.5 s |
| **Total wall-clock time** | **437.5 s (7m 19s)** | **742.3 s (12m 24s)** |

---

## Concordance Breakdown on All 913,489 Shared MAPK Barcodes

| Metric | `SOS1_abundance` | `ARAF_nterm_act` | `KSR1_nterm_abu` |
| :--- | ---: | ---: | ---: |
| Shared soft-filtered barcodes | 255,587 (99.14%) | 336,864 (99.16%) | 321,038 (99.16%) |
| Mean `\|cluster size diff\|` | 0.63 reads | 0.19 reads | 0.56 reads |
| Non-deletion `aaChanges` / `codonChanges` exact | 99.63% | **99.90%** | **99.81%** |
| Non-deletion `hgvsc` exact | 99.67% | **99.79%** | **99.47%** |
| Non-deletion `hgvsp` exact | 99.49% | **99.77%** | **99.45%** |
| Deletions: exact + legacy Pacybara `+(L − 1)` shift | 95.98% (40,426 / 42,120) | 96.86% (45,444 / 46,915) | **97.88%** (42,480 / 43,401) |
| **All shared BCs: exact underlying DNA variant** | **99.06%** | **99.39%** | **99.25%** |

### Sources of the Remaining ~0.5–0.9% Differences
1. **Legacy Pacybara shifted-deletion + SNV collisions (~0.3–0.5%):** When original Pacybara shifts a large deletion downstream by `+(L − 1)` bp, it occasionally overlaps a genuine downstream SNV and collapses both into a single erroneous `delins` (e.g., true `c.[762_873del;881_882delinsGG]` miscalled as `c.873_984delinsGG` in `ARAF`).
2. **Low-depth (`size = 2–3`) homopolymer consensus ties (~0.1–0.2%):** Because `subassembly_lite` recovers +0.2–0.5 more reads per cluster (avoiding backbone-noise splits), a 1-of-2 read tie in legacy Pacybara becomes a 1-of-3 minority in `subassembly_lite`, generally resolving spurious frameshifts back to clean missense calls.
3. **Backbone-noise collision flags:** On `ARAF` and `KSR1`, low-pass Revio CCS reads with 50–65 noisy 1-bp indels scattered across the 5 kb vector backbone fail full-amplicon Jaccard (`< 0.2`) in legacy Pacybara and split into fake size-1 collision clusters. Active-window alignment keeps those reads in their true cluster and avoids tens of thousands of false `collision` flags.

---

## Verification of the Legacy Pacybara `+(L − 1)` Deletion Bug

While auditing deletion discrepancies on `SOS1_abundance`, direct inspection of the raw PacBio CCS reads in `IGVFFI3208LLDE` confirmed that legacy Pacybara (`yogiseq::varcallCandidates` + `pacybara_extractBCORF.R` line 349) systematically shifts every multi-base deletion of length $L \ge 2$ downstream by $+(L - 1)$ nucleotides:

| Barcode (`SOS1`) | Deletion Length ($L$) | True Coordinates (Raw PacBio Read & `subassembly_lite`) | Legacy Pacybara Published Map (`IGVFFI0809XDBI`) | Downstream Shift |
| :--- | ---: | :--- | :--- | ---: |
| `TTCTTGTTTGGCTTGT` | 167 bp | `c.2036_2202del` | `c.2202_2368del` | `+166` ($L - 1$) |
| `TGATTGTTGAATAGTT` | 3 bp | `c.2582_2584del` | `c.2584_2586del` | `+2` ($L - 1$) |
| `TGGCTATAGTTTATGC` | 3 bp | `F648-` (true codon deletion) | `F648*\|E649-` (false nonsense!) | `+2` ($L - 1$) |

Across all three Simon et al. MAPK libraries, 83–85% of all deletion clones (every $L \ge 2$ deletion) exhibit this exact $+(L - 1)$ shift in the legacy maps, while 1-bp deletions ($L = 1$, shift $= 0$) match verbatim.
