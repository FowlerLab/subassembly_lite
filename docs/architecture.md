# Architecture & Algorithms

`subassembly_lite` implements the exact statistical and biological logic of [Pacybara](https://github.com/rothlab/pacybara) (Weile et al., *Bioinformatics* 2024) while replacing every cluster/subprocess bottleneck with vectorized in-process algorithms that run on a single laptop or desktop.

---

## End-to-End Pipeline

```mermaid
flowchart LR
    A["PacBio HiFi / Revio FASTQ.gz"] --> B["1. Q-score Calibration & Active Window Slicing"]
    B --> C["2. Parallel Extraction (Anchor Fast-Path + mappy Fallback)"]
    C --> D["3. Exact Barcode Graph (Pigeonhole + rapidfuzz)"]
    D --> E["4. O(N) Joint BC + Genotype Clustering & Consensus"]
    E --> F["5. HGVS Translation & Strict/Soft Filtering"]
    F --> G["Pacybara CSVs + 8 QC PDFs + qc_report.html"]
```

---

## Stage 1 & 2: Active Window & Hybrid Alignment (`align_extract.py`)

### How the Barcode and ORF Are Located
1. **Excised reference (`ref_nobc`):** Starting from the user's amplicon containing the literal barcode motif (e.g., `NNNNNNNNNNNNNNNN`), `config.py` finds the 1 or 2 motif positions and deletes them from the reference. In any true PacBio read, the barcode then manifests as a single ~16 bp insertion at that exact reference coordinate.
2. **Active window (`[BC .. ORF] ± 200 bp`):** Full-plasmid Revio libraries are often 7–11 kb, while the barcode + ORF only spans 2–4.5 kb. By default (`full_amplicon=False`), `align_extract.py` slices the reference to `[min(BC, ORF) - 200 .. max(BC, ORF) + 200]`.
   - Eliminates 50–70% of wasted alignment work on the vector backbone.
   - Prevents noisy 1-bp indels in the 5 kb plasmid backbone of low-pass CCS reads from lowering genotype Jaccard similarity and creating spurious size-1 collision clusters.
   - Users who need off-target backbone variants can pass `--full-amplicon`.

### Dual-Path Read Extraction
Reads are streamed directly via `isal.igzip` (SIMD-accelerated gzip) in parallel across worker processes (`multiprocessing`), using two extraction paths:

1. **Vectorized gap-free fast-path (~43–75% of Revio reads):**
   - Uses unique 16 bp flanking anchors immediately left and right of the barcode plus outer `[BC .. ORF]` core boundary anchors.
   - Automatically checks both forward and reverse-complement orientations.
   - Verifies exact gap-free length across the core, slices the barcode directly between its flanking anchors, and computes all mismatches in one vectorized NumPy byte comparison.
   - Handles up to 12 SNVs, including **2–3 bp single-codon MNVs** (the dominant variant class in oligo-pool DMS libraries). Any read with an indel, anchor mismatch, or `>= 4` diffs clustered within 8 bp automatically falls back to `mappy`.
2. **Exact alignment fallback (`mappy` / minimap2 `map-hifi`):**
   - Slices the oriented sub-read around the active window (when anchors locate it) and aligns with `mappy.Aligner(..., preset="map-hifi")`.
   - Extracts all SNVs, insertions, and deletions from the `cs` tag, enforcing `min_qual` / `max_qdrops` and `min_bcq`.
   - **±5 bp barcode shift repair:** If a barcode edge matches adjacent flanking bases (e.g., homopolymer runs), aligners can shift the insertion left or right. `align_extract.py` detects shifted insertions within `dist <= 5` bp and repairs them only when the intervening shifted bases match the reference verbatim.

### Compact In-Memory Storage
Rather than writing gigabytes of intermediate TSVs and spawning R processes, extracted reads are stored in compact typed C arrays (`array('I')`, `array('B')`, interned barcode and mutation string tables). This holds **5–7 million Revio reads in ~3.5–4.7 GB peak RSS**.

---

## Stage 3: Exact Barcode Neighborhood Graph (`barcode_graph.py`)

Legacy Pacybara converts barcodes to FASTA (`seqret`), runs heuristic `bowtie2` all-vs-all alignment, and recomputes Levenshtein distances in R (`pacybara_calcEdits.R`).

`subassembly_lite` replaces all three steps with a **100% exact** pigeonhole algorithm:
- Every unique barcode of length $L$ is partitioned into `max_diff + 1` disjoint blocks (e.g., 2 blocks of 7–8 bp for `max_diff = 1`).
- By the pigeonhole principle, any two barcodes within Levenshtein edit distance $\le d$ **must** share at least one exact block (accounting for indel length shifts across block boundaries).
- Candidate pairs from the inverted block index are verified with SIMD-accelerated `rapidfuzz.distance.Levenshtein.distance(..., score_cutoff=max_diff)`.
- **Result:** Exact mathematically guaranteed neighbor discovery on ~400,000 unique barcodes in **15–45 seconds** (no missed pairs from `bowtie2` seed heuristics).

---

## Stage 4: $O(N)$ Joint Barcode + Genotype Clustering (`cluster.py`)

Legacy Pacybara builds pairwise read-by-read similarity matrices inside each barcode neighborhood, which scales as $O(N^2)$ with cluster depth and spawns external `muscle` processes for barcode consensus.

`subassembly_lite` achieves exact Pacybara clustering semantics in $O(N)$ time:
1. **Deduplication:** Reads are first collapsed into unique `(barcode_id, sorted_genotype_tuple)` groups carrying read counts and summed quality weights.
2. **Seed clustering (`ED = 0`):** Within each exact barcode, distinct genotypes are merged via Union-Find if they share `>= min_matches` variants with Jaccard similarity `>= min_jaccard` (or both are WT). Truly distinct genotypes sharing a barcode (genuine barcode collisions) remain separate clusters.
3. **Iterative barcode merging (`ED = 1 .. max_diff`):** Across exact barcode graph edges, clusters are merged whenever their representative genotypes satisfy the same Jaccard + minimum-match criteria.
4. **In-process consensus:**
   - **Barcode consensus:** Highest-count/highest-quality barcode sequence (with in-process star-alignment majority vote if variable lengths occur).
   - **Genotype consensus:** Each mutation's quality-weighted support is summed across the cluster's reads; mutations exceeding majority support are retained in the cluster consensus `geno`.

---

## Stage 5: HGVS Translation & Collision Filtering (`translate.py`)

- Pure-Python `hgvsParseR`-compatible translator caches results per unique consensus `geno` (typically 80k–200k unique genotypes across 350k–500k clusters, translating in ~12–15 seconds).
- Splits variants into **in-ORF** (`1 .. len(ORF)`) and **`offTarget`** (outside the ORF within the aligned window).
- Handles WT (`c.=` / `p.=`), synonymous SNVs (`A201A` / `p.Ala201=`), single-codon MNVs (`c.778_780delinsTAA`), in-frame codon/multi-codon deletions (including mid-codon 3n deletions where the hybrid codon equals the reference codon), in-frame insertions, and frameshifts (`p.Val71fs`).
- Flags any barcode (`virtualBarcode` or `upBarcode`) appearing in >1 cluster as `collision`, then produces `clusters_transl_filtered.csv.gz` (strict) and `clusters_transl_softfilter.csv.gz` (soft: clean + dominant `> 66.6%` collisions).

---

## Known Differences vs. Original Pacybara

1. **Multi-base deletion coordinates (bug fix in `subassembly_lite`):**
   - Original Pacybara (`yogiseq::varcallCandidates` + `pacybara_extractBCORF.R` line 349) shifts every multi-base deletion of length $L \ge 2$ downstream by $+(L - 1)$ nucleotides (e.g., a true 3-bp deletion `c.155_157del` is misreported as `c.157_159del`, and a 167-bp deletion `c.2036_2202del` is misreported as `c.2202_2368del`).
   - `subassembly_lite` reports exact 1-based deletion coordinates verified directly against raw PacBio reads. See [benchmarks.md](benchmarks.md#verification-of-the-legacy-pacybara-l-1-deletion-bug) for raw-read examples.
2. **Fewer false `collision` flags on full-plasmid Revio libraries:**
   - Because `subassembly_lite` aligns the active `[BC .. ORF]` window by default, low-pass CCS reads carrying 50–65 noisy 1-bp indels in the 5 kb plasmid backbone are not split into spurious size-1 collision clusters. Pass `--full-amplicon` if you explicitly need legacy full-backbone variant calls.
3. **Minor HGVS cosmetic differences (zero effect on `aaChanges`):**
   - Adjacent-codon substitutions emit as `p.[Leu233Gly;Pro234Ser]` (instead of `hgvsParseR`'s merged `p.Leu233_Pro234delinsGlySer`), while `aaChanges` matches verbatim (`L233G|P234S`).
   - Single-base deletions inside multi-variant `c.[...]` strings emit as standard HGVS `14del` rather than `14_14del`.
