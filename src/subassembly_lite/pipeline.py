"""End-to-end orchestration for single and batch subassembly-lite runs."""

from __future__ import annotations

import os
import resource
import sys
import time
from pathlib import Path

from subassembly_lite.align_extract import align_and_extract
from subassembly_lite.barcode_graph import find_barcode_neighbors
from subassembly_lite.cluster import cluster_reads
from subassembly_lite.config import RunConfig
from subassembly_lite.provenance import build_subassembly_catalog
from subassembly_lite.qc import generate_qc_outputs
from subassembly_lite.translate import translate_and_filter, write_cluster_outputs


def _peak_rss_mb() -> float:
    usage = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # macOS reports ru_maxrss in bytes; Linux reports kilobytes
    if sys.platform == "darwin":
        return usage / (1024 * 1024)
    return usage / 1024.0


def run_library(
    cfg: RunConfig,
    *,
    workers: int | None = None,
    max_reads: int | None = None,
    store_read_ids: bool = True,
    keep_extract_files: bool = False,
    skip_qc: bool = False,
    log_fn=print,
) -> dict[str, object]:
    """Execute the full Pacybara pipeline for a single library."""
    t_total = time.perf_counter()
    timings: dict[str, float] = {}

    cfg.workspace.mkdir(parents=True, exist_ok=True)
    log_fn(f"=== subassembly-lite: {cfg.title} ===")
    log_fn(f"    FASTQ      : {cfg.infastq}")
    log_fn(f"    Workspace  : {cfg.workspace}")
    log_fn(
        f"    Amplicon   : {len(cfg.amplicon_seq)} bp | ORF {cfg.orf_start}..{cfg.orf_end} "
        f"| Barcodes @ {cfg.barcode_positions_1based} (len={cfg.bc_len}, mode={cfg.cluster_mode})"
    )

    # 1-2. Alignment & extraction
    t0 = time.perf_counter()
    dataset = align_and_extract(
        cfg,
        workers=workers,
        max_reads=max_reads,
        store_read_ids=store_read_ids,
        keep_extract_files=keep_extract_files,
        log_fn=log_fn,
    )
    timings["align_extract"] = time.perf_counter() - t0

    # 3. Exact barcode edit-distance graph
    t0 = time.perf_counter()
    edges = find_barcode_neighbors(dataset.bc_seqs, cfg.max_diff, log_fn=log_fn)
    timings["barcode_graph"] = time.perf_counter() - t0

    # 4. Joint barcode + genotype clustering & consensus
    t0 = time.perf_counter()
    clusters, _preclust_hist = cluster_reads(dataset, edges, cfg, log_fn=log_fn)
    timings["clustering"] = time.perf_counter() - t0

    # 5. Translation, filtering & writing CSVs
    t0 = time.perf_counter()
    translated, strict, soft, fates = translate_and_filter(clusters, cfg, log_fn=log_fn)
    cluster_dir = cfg.workspace / f"{cfg.out_prefix}_clustering"
    write_cluster_outputs(cluster_dir, clusters, translated, strict, soft)
    timings["translate_write"] = time.perf_counter() - t0

    # 6. QC plots & HTML report
    qc_dir = cluster_dir / "qc"
    if not skip_qc:
        t0 = time.perf_counter()
        summary = generate_qc_outputs(
            qc_dir, cfg, dataset, translated, soft, fates, timings, log_fn=log_fn
        )
        timings["qc"] = time.perf_counter() - t0
    else:
        summary = {
            "title": cfg.title,
            "total_reads": dataset.total_reads,
            "passing_reads": dataset.passing_reads,
            "total_clusters": len(translated),
            "strict_filtered": len(strict),
            "soft_filtered": len(soft),
        }

    total_sec = time.perf_counter() - t_total
    timings["total"] = total_sec

    # Optional auto-refresh of central subassemblies.tsv/html when SUBASSEMBLY_OUTPUTS_ROOT is set
    cat_root = os.environ.get("SUBASSEMBLY_OUTPUTS_ROOT", "").strip()
    if cat_root and not skip_qc:
        try:
            build_subassembly_catalog(Path(cat_root))
        except Exception as exc:
            log_fn(f"      WARNING: Failed to auto-refresh catalog at {cat_root}: {exc}")

    log_fn(
        f"=== Done ({cfg.title}) in {total_sec:.1f}s | Peak RSS: {_peak_rss_mb():.0f} MB ==="
    )
    return summary
