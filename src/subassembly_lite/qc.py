"""Fast vectorized QC plotting (all Pacybara PDFs + self-contained HTML summary)."""

from __future__ import annotations

import base64
import html
import io
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from subassembly_lite.align_extract import ExtractedDataset
from subassembly_lite.config import RunConfig
from subassembly_lite.translate import TranslatedCluster

_AA_ORDER = list("AVLIMFYWRHKDESTNQGCP*")
_CODON_CHG_RE = re.compile(r"^([ACGT]{3})(\d+)([ACGT]{3})$")
_AA_SUB_RE = re.compile(r"^([A-Z*])(\d+)([A-Z*])$")

# Depth bins ordered most frequent -> least frequent (matching ranked-barcode X axis)
_DEPTH_BINS: tuple[tuple[str, int, int], ...] = (
    ("31+", 31, 10**9),
    ("16–30", 16, 30),
    ("9–15", 9, 15),
    ("5–8", 5, 8),
    ("3–4", 3, 4),
    ("2", 2, 2),
    ("1", 1, 1),
)


def compute_barcode_frequency_metrics(
    translated: list[TranslatedCluster],
    cfg: RunConfig,
) -> dict[str, object]:
    """Compute barcode usability and library AA coverage stratified by barcode frequency rank and depth.

    Ranks all unique barcodes from most frequent (highest total read count) to least frequent,
    classifies each barcode into clean (strict), dominant collision (soft-rescued), ambiguous
    collision, or singleton, and computes decile + top-50% + read-depth-bin summaries.
    """
    orf_aa = max(1, len(cfg.orf_seq) // 3)
    n_poss_subs = orf_aa * 20

    by_bc: dict[str, list[tuple[int, str]]] = defaultdict(list)
    for tc in translated:
        by_bc[tc.virtual_barcode].append((tc.size, tc.aa_changes))

    if not by_bc:
        return {
            "total_unique_barcodes": 0,
            "total_reads": 0,
            "orf_aa_length": orf_aa,
            "possible_aa_subs": n_poss_subs,
            "discovered_aa_subs_soft": 0,
            "top_50_pct": {},
            "deciles": [],
            "depth_bins": [],
            "_curves": {},
        }

    min_sz = cfg.min_cluster_size
    min_ratio = cfg.softfilter_min_ratio

    rows: list[tuple[int, str, str, str | None]] = []
    for bc, cl in by_bc.items():
        tot = sum(x[0] for x in cl)
        cl.sort(key=lambda x: x[0], reverse=True)
        top_sz, top_aa = cl[0]
        if len(cl) == 1:
            fate = "clean" if top_sz >= min_sz else "singleton"
        else:
            if top_sz >= min_sz and (top_sz / tot) > min_ratio:
                fate = "dominant"
            elif tot < min_sz or top_sz < min_sz:
                fate = "singleton"
            else:
                fate = "ambiguous"

        sub: str | None = None
        if (
            fate in ("clean", "dominant")
            and "|" not in top_aa
            and "fs" not in top_aa
            and "-" not in top_aa
            and top_aa not in ("WT", "silent")
        ):
            m = _AA_SUB_RE.match(top_aa)
            if m and m.group(1) != m.group(3):
                sub = top_aa
        rows.append((tot, bc, fate, sub))

    # Deterministic unbiased rank: most frequent -> least frequent
    rows.sort(key=lambda x: (-x[0], x[1]))
    n = len(rows)
    tot_reads = sum(x[0] for x in rows)

    cum_clean = np.zeros(n, dtype=np.int32)
    cum_soft = np.zeros(n, dtype=np.int32)
    cum_reads = np.zeros(n, dtype=np.int64)
    cum_cov_soft = np.zeros(n, dtype=np.int32)

    seen_soft: set[str] = set()
    cc = cs = cr = 0
    for i, (tot, _bc, fate, sub) in enumerate(rows):
        if fate == "clean":
            cc += 1
            cs += 1
        elif fate == "dominant":
            cs += 1
        cr += tot
        if sub is not None:
            seen_soft.add(sub)
        cum_clean[i] = cc
        cum_soft[i] = cs
        cum_reads[i] = cr
        cum_cov_soft[i] = len(seen_soft)

    total_disc = max(1, len(seen_soft))
    half = max(1, n // 2)
    top_50 = {
        "n_barcodes": half,
        "min_reads": int(rows[half - 1][0]),
        "usable_soft_n": int(cum_soft[half - 1]),
        "usable_soft_fraction": round(float(cum_soft[half - 1]) / half, 4),
        "usable_strict_n": int(cum_clean[half - 1]),
        "usable_strict_fraction": round(float(cum_clean[half - 1]) / half, 4),
        "reads_fraction": round(float(cum_reads[half - 1]) / max(1, tot_reads), 4),
        "aa_subs_covered": int(cum_cov_soft[half - 1]),
        "aa_orf_coverage_fraction": round(float(cum_cov_soft[half - 1]) / n_poss_subs, 4),
        "aa_discovered_fraction": round(float(cum_cov_soft[half - 1]) / total_disc, 4) if len(seen_soft) else 0.0,
    }

    deciles: list[dict[str, object]] = []
    for d in range(10):
        lo = (d * n) // 10
        hi = ((d + 1) * n) // 10
        if hi <= lo:
            deciles.append(
                {
                    "decile": d + 1,
                    "n_barcodes": 0,
                    "min_reads": 0,
                    "max_reads": 0,
                    "decile_usable_soft_pct": 0.0,
                    "cum_usable_soft_n": int(cum_soft[min(n - 1, lo)]),
                    "cum_usable_soft_pct": 0.0,
                    "cum_usable_strict_pct": 0.0,
                    "cum_reads_pct": 0.0,
                    "cum_orf_aa_cov_pct": 0.0,
                }
            )
            continue
        sl = rows[lo:hi]
        m = len(sl)
        d_usable = sum(1 for x in sl if x[2] in ("clean", "dominant"))
        deciles.append(
            {
                "decile": d + 1,
                "n_barcodes": m,
                "min_reads": int(sl[-1][0]),
                "max_reads": int(sl[0][0]),
                "decile_usable_soft_pct": round(d_usable / m * 100.0, 2),
                "cum_usable_soft_n": int(cum_soft[hi - 1]),
                "cum_usable_soft_pct": round(float(cum_soft[hi - 1]) / hi * 100.0, 2),
                "cum_usable_strict_pct": round(float(cum_clean[hi - 1]) / hi * 100.0, 2),
                "cum_reads_pct": round(float(cum_reads[hi - 1]) / max(1, tot_reads) * 100.0, 2),
                "cum_orf_aa_cov_pct": round(float(cum_cov_soft[hi - 1]) / n_poss_subs * 100.0, 2),
            }
        )

    depth_bins: list[dict[str, object]] = []
    for label, lo_r, hi_r in _DEPTH_BINS:
        sl = [x for x in rows if lo_r <= x[0] <= hi_r]
        m = len(sl)
        if m == 0:
            depth_bins.append(
                {"label": label, "n_barcodes": 0, "clean_pct": 0.0, "dominant_pct": 0.0, "ambiguous_pct": 0.0, "singleton_pct": 0.0}
            )
        else:
            depth_bins.append(
                {
                    "label": label,
                    "n_barcodes": m,
                    "clean_pct": round(sum(1 for x in sl if x[2] == "clean") / m * 100.0, 2),
                    "dominant_pct": round(sum(1 for x in sl if x[2] == "dominant") / m * 100.0, 2),
                    "ambiguous_pct": round(sum(1 for x in sl if x[2] == "ambiguous") / m * 100.0, 2),
                    "singleton_pct": round(sum(1 for x in sl if x[2] == "singleton") / m * 100.0, 2),
                }
            )

    n_pts = min(200, n)
    start_idx = max(1, n // 200) if n >= 200 else 0
    idx = np.unique(np.linspace(start_idx, n - 1, n_pts, dtype=int))
    curves = {
        "pct_x": (idx + 1) / n * 100.0,
        "cum_soft_pct": cum_soft[idx] / (idx + 1) * 100.0,
        "cum_strict_pct": cum_clean[idx] / (idx + 1) * 100.0,
        "cum_cov_abs_pct": cum_cov_soft[idx] / n_poss_subs * 100.0,
    }

    return {
        "total_unique_barcodes": n,
        "total_reads": int(tot_reads),
        "orf_aa_length": orf_aa,
        "possible_aa_subs": n_poss_subs,
        "discovered_aa_subs_soft": len(seen_soft),
        "top_50_pct": top_50,
        "deciles": deciles,
        "depth_bins": depth_bins,
        "_curves": curves,
    }


def _plot_barcode_frequency_usability(
    metrics: dict[str, object],
    title: str,
    plt,
):
    """Build 3-panel Option C diagnostic: cumulative curves, depth-binned fate (high->low), and decile table."""
    colors = {
        "clean": "#2a9d8f",
        "dominant": "#e9c46a",
        "ambiguous": "#e76f51",
        "singleton": "#9aa5b1",
        "soft_line": "#1d3557",
        "strict_line": "#2a9d8f",
        "cov_line": "#7b2cbf",
    }
    decs: list[dict[str, object]] = metrics["deciles"]  # type: ignore[assignment]
    depth_bins: list[dict[str, object]] = metrics["depth_bins"]  # type: ignore[assignment]
    curves: dict[str, np.ndarray] = metrics["_curves"]  # type: ignore[assignment]
    n_bcs = int(metrics["total_unique_barcodes"])  # type: ignore[arg-type]

    fig = plt.figure(figsize=(14.0, 5.8), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[3.2, 1.4], width_ratios=[1.15, 1.0])
    ax1 = fig.add_subplot(gs[0, 0])
    ax2 = fig.add_subplot(gs[0, 1])
    ax_tbl = fig.add_subplot(gs[1, :])

    # Panel 1: Cumulative usability & ORF AA coverage (most frequent -> least frequent)
    px = curves["pct_x"]
    ax1.axvspan(0, 50, color="#f1f5f9", zorder=0)
    ax1.axvline(50, color="#111111", ls="--", lw=1.4, zorder=1)
    l1, = ax1.plot(px, curves["cum_soft_pct"], color=colors["soft_line"], lw=2.3, label="Cum. usable BCs (soft %)")
    l2, = ax1.plot(px, curves["cum_strict_pct"], color=colors["strict_line"], lw=1.8, ls="--", label="Cum. usable BCs (strict %)")

    valid_decs = [z for z in decs if int(z["n_barcodes"]) > 0]  # type: ignore[arg-type]
    dx = [int(z["decile"]) * 10 for z in valid_decs]  # type: ignore[arg-type]
    if dx:
        ax1.scatter(dx, [float(z["cum_usable_soft_pct"]) for z in valid_decs], color=colors["soft_line"], s=24, zorder=4)  # type: ignore[arg-type]

    ax1.set_xlim(0, 100)
    ax1.set_ylim(0, 105)
    ax1.set_xticks(range(0, 101, 10))
    ax1.set_xlabel("Ranked barcodes (%, most frequent → least frequent)")
    ax1.set_ylabel("Cumulative usable BCs (%)", color=colors["soft_line"])
    ax1.tick_params(axis="y", labelcolor=colors["soft_line"])
    ax1.spines["top"].set_visible(False)

    ax1r = ax1.twinx()
    l3, = ax1r.plot(px, curves["cum_cov_abs_pct"], color=colors["cov_line"], lw=2.3, label="ORF single-AA coverage (%)")
    if dx:
        ax1r.scatter(dx, [float(z["cum_orf_aa_cov_pct"]) for z in valid_decs], color=colors["cov_line"], s=24, marker="D", zorder=4)  # type: ignore[arg-type]
    ax1r.set_ylim(0, 105)
    ax1r.set_ylabel("ORF single-AA coverage (%)", color=colors["cov_line"])
    ax1r.tick_params(axis="y", labelcolor=colors["cov_line"])
    ax1r.spines["top"].set_visible(False)

    ax1.set_title(f"Cumulative Usability & AA Coverage (N={n_bcs:,} unique BCs)", fontsize=10.5, fontweight="bold")
    ax1.legend([l1, l2, l3], [l.get_label() for l in (l1, l2, l3)], loc="lower left", fontsize=8.0, framealpha=0.94)

    # Panel 2: Barcode fate by read-depth bin (most frequent -> least frequent: 31+ down to 1)
    bx = np.arange(len(depth_bins))
    clean = np.array([float(z["clean_pct"]) for z in depth_bins])  # type: ignore[arg-type]
    dom = np.array([float(z["dominant_pct"]) for z in depth_bins])  # type: ignore[arg-type]
    amb = np.array([float(z["ambiguous_pct"]) for z in depth_bins])  # type: ignore[arg-type]
    sng = np.array([float(z["singleton_pct"]) for z in depth_bins])  # type: ignore[arg-type]
    ax2.bar(bx, clean, color=colors["clean"], label="Clean (strict)", width=0.72)
    ax2.bar(bx, dom, bottom=clean, color=colors["dominant"], label="Dominant (soft)", width=0.72)
    ax2.bar(bx, amb, bottom=clean + dom, color=colors["ambiguous"], label="Ambiguous collision", width=0.72)
    ax2.bar(bx, sng, bottom=clean + dom + amb, color=colors["singleton"], label="Singleton", width=0.72)
    for i, z in enumerate(depth_bins):
        cnt = int(z["n_barcodes"])  # type: ignore[arg-type]
        lbl = f"{cnt / 1000:.0f}k" if cnt >= 1000 else str(cnt)
        ax2.text(i, 101.5, lbl, ha="center", va="bottom", fontsize=7.8, color="#334155")
    ax2.set_xticks(bx)
    ax2.set_xticklabels([str(z["label"]) for z in depth_bins], fontsize=8.5)
    ax2.set_ylim(0, 112)
    ax2.set_xlabel("Total reads per unique barcode (most frequent → least frequent; count above bar)")
    ax2.set_ylabel("Barcodes in depth bin (%)")
    ax2.set_title("Barcode Fate vs. Read Depth (most → least frequent)", fontsize=10.5, fontweight="bold")
    ax2.spines[["top", "right"]].set_visible(False)
    ax2.legend(loc="lower left", fontsize=7.8, framealpha=0.94, ncol=2)

    # Panel 3: Decile summary table (D5 = Top 50% highlighted)
    ax_tbl.axis("off")
    cols = ["Metric"] + [f"D{int(z['decile'])}" for z in decs]  # type: ignore[arg-type]
    cell_text = [
        ["Reads / BC"] + [f"{z['min_reads']}–{z['max_reads']}" if int(z["n_barcodes"]) > 0 else "—" for z in decs],  # type: ignore[arg-type]
        ["Decile usable (soft)"] + [f"{float(z['decile_usable_soft_pct']):.1f}%" if int(z["n_barcodes"]) > 0 else "—" for z in decs],  # type: ignore[arg-type]
        ["Cum. usable BCs (soft)"] + [f"{int(z['cum_usable_soft_n']):,} ({float(z['cum_usable_soft_pct']):.1f}%)" if int(z["n_barcodes"]) > 0 else "—" for z in decs],  # type: ignore[arg-type]
        ["Cum. reads share"] + [f"{float(z['cum_reads_pct']):.1f}%" if int(z["n_barcodes"]) > 0 else "—" for z in decs],  # type: ignore[arg-type]
        ["Cum. ORF AA cov"] + [f"{float(z['cum_orf_aa_cov_pct']):.1f}%" if int(z["n_barcodes"]) > 0 else "—" for z in decs],  # type: ignore[arg-type]
    ]
    tbl = ax_tbl.table(cellText=cell_text, colLabels=cols, loc="center", cellLoc="center")
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(7.4)
    tbl.scale(1.0, 1.35)
    for (r_idx, c_idx), cell in tbl.get_celld().items():
        if r_idx == 0:
            cell.set_facecolor("#1e293b")
            cell.set_text_props(color="white", fontweight="bold")
        elif c_idx == 5:
            cell.set_facecolor("#fef3c7")
            cell.set_text_props(fontweight="bold")
        elif r_idx % 2 == 0:
            cell.set_facecolor("#f8fafc")

    fig.suptitle(f"{title} — Barcode Frequency vs. Usability & Coverage (D5 = Top 50% Highlighted)", fontsize=12.0, fontweight="bold")
    return fig


def _save_fig(fig, plt, pdf_path: Path, png_store: dict[str, str], key: str) -> None:
    fig.savefig(pdf_path, bbox_inches="tight")
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=140, bbox_inches="tight")
    png_store[key] = base64.b64encode(buf.getvalue()).decode("ascii")
    plt.close(fig)


def generate_qc_outputs(
    qc_dir: Path,
    cfg: RunConfig,
    dataset: ExtractedDataset,
    translated: list[TranslatedCluster],
    soft_filtered: list[TranslatedCluster],
    fates: dict[str, int],
    timings: dict[str, float],
    log_fn=print,
) -> dict[str, object]:
    """Generate all Pacybara diagnostic PDFs, summary.json, and qc_report.html."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    qc_dir.mkdir(parents=True, exist_ok=True)
    pngs: dict[str, str] = {}

    # 1. Extraction QC
    exc_labels = ["success", "failQC", "insufficientCoverage", "missingBarcode", "lowQualBarcode"]
    exc_vals = [
        dataset.passing_reads,
        dataset.exceptions.get("failQC", 0),
        dataset.exceptions.get("insufficientCoverage", 0),
        dataset.exceptions.get("missingBarcode", 0),
        dataset.exceptions.get("lowQualBarcode", 0),
    ]
    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    colors = ["#4caf50", "#d9534f", "#d9534f", "#d9534f", "#d9534f"]
    ax.bar(exc_labels, exc_vals, color=colors)
    ax.set_ylabel("CCS / HiFi reads")
    ax.set_title("Barcode and genotype extraction QC")
    ax.tick_params(axis="x", rotation=30)
    for i, v in enumerate(exc_vals):
        ax.text(i, v, f"{v:,}", ha="center", va="bottom", fontsize=8)
    _save_fig(fig, plt, qc_dir / "extractionQC.pdf", pngs, "extractionQC")

    # 2. Cluster size distributions (raw vs soft-filtered)
    up_cnt = Counter(tc.up_barcode for tc in translated)
    up_size_dist = Counter(up_cnt.values())
    clust_size_dist = Counter(tc.size for tc in translated)
    bins = list(range(1, 20))
    up_bars = [up_size_dist.get(b, 0) for b in bins] + [
        sum(v for k, v in up_size_dist.items() if k >= 20)
    ]
    cl_bars = [clust_size_dist.get(b, 0) for b in bins] + [
        sum(v for k, v in clust_size_dist.items() if k >= 20)
    ]
    x_labels = [str(b) for b in bins] + [">=20"]
    x = np.arange(len(x_labels))
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.bar(x - 0.2, np.array(up_bars) + 0.1, width=0.4, label="uptag multiplicity", color="#4682b4")
    ax.bar(x + 0.2, np.array(cl_bars) + 0.1, width=0.4, label="final cluster size", color="#5cb85c")
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels(x_labels, rotation=45, fontsize=8)
    ax.set_xlabel("Size")
    ax.set_ylabel("Count (log scale)")
    ax.set_title("Cluster size distribution (all clusters)")
    ax.legend()
    _save_fig(fig, plt, qc_dir / "clusterSizes.pdf", pngs, "clusterSizes")

    # Soft-filtered cluster sizes
    soft_dist = Counter(tc.size for tc in soft_filtered)
    sf_bars = [soft_dist.get(b, 0) for b in bins] + [
        sum(v for k, v in soft_dist.items() if k >= 20)
    ]
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.bar(x, sf_bars, color="#5cb85c")
    ax.set_xticks(x)
    ax.set_xticklabels(x_labels, rotation=45, fontsize=8)
    ax.set_xlabel("Cluster size (reads)")
    ax.set_ylabel("Count")
    ax.set_title("Soft-filtered cluster size distribution")
    _save_fig(fig, plt, qc_dir / "clusterSizes_softFilter.pdf", pngs, "clusterSizes_softFilter")

    # 3. Compromised / soft-filter breakdown
    fig, ax = plt.subplots(figsize=(5, 4.5))
    fate_labels = ["clean", "has dominant\nclone", "no dominant\nclone"]
    fate_vals = [fates.get("clean", 0), fates.get("dominant", 0), fates.get("non_dominant", 0)]
    ax.bar(fate_labels, fate_vals, color=["#8bc34a", "#ffc107", "#d9534f"])
    ax.set_ylabel("Clusters with >1 read")
    ax.set_title("Barcode collision & soft-filter breakdown")
    for i, v in enumerate(fate_vals):
        ax.text(i, v, f"{v:,}", ha="center", va="bottom", fontsize=9)
    _save_fig(fig, plt, qc_dir / "compromisedBC.pdf", pngs, "compromisedBC")

    # 3b. Barcode frequency vs. usability & AA coverage (Option C 3-panel diagnostic)
    bc_freq_metrics = compute_barcode_frequency_metrics(translated, cfg)
    if int(bc_freq_metrics["total_unique_barcodes"]) > 0:  # type: ignore[arg-type]
        fig = _plot_barcode_frequency_usability(bc_freq_metrics, cfg.title, plt)
        _save_fig(fig, plt, qc_dir / "bcFrequencyUsability.pdf", pngs, "bcFrequencyUsability")

    # Use soft-filtered clusters for downstream library quality plots (matches Pacybara's final QC)
    usable = soft_filtered if soft_filtered else [tc for tc in translated if tc.size > 1]

    # 4. Mutation census & AA coverage heatmap
    fs_cnt = 0
    if_indel_cnt = 0
    wt_cnt = 0
    sub_counts: Counter[int] = Counter()
    aa_tally: Counter[str] = Counter()
    n_useful = 0

    for tc in usable:
        aa = tc.aa_changes
        if "fs" in aa:
            fs_cnt += 1
        elif "-" in aa or (aa not in ("WT", "silent") and any(not _AA_SUB_RE.match(tok) for tok in aa.split("|"))):
            if_indel_cnt += 1
        elif aa in ("WT", "silent"):
            wt_cnt += 1
        else:
            toks = aa.split("|")
            n_useful += 1
            sub_counts[len(toks)] += 1
            for tok in toks:
                aa_tally[tok] += 1

    census_labels = ["fs", "in-frame\nindel", "WT/silent"] + [str(k) for k in sorted(sub_counts)[:10]]
    census_vals = [fs_cnt, if_indel_cnt, wt_cnt] + [sub_counts[k] for k in sorted(sub_counts)[:10]]
    census_cols = ["#d9534f", "#f0ad4e", "#9e9e9e"] + ["#5cb85c"] * (len(census_labels) - 3)
    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    ax.bar(census_labels, census_vals, color=census_cols)
    ax.set_xlabel("# AA substitutions per clone")
    ax.set_ylabel("# clones")
    ax.set_title(f"Mutation census ({n_useful:,} substitution clones / {len(usable):,} usable)")
    ax.tick_params(axis="x", rotation=30)
    _save_fig(fig, plt, qc_dir / "pb_census.pdf", pngs, "pb_census")

    # Coverage heatmap
    n_aa_len = len(cfg.orf_seq) // 3
    cov_mat = np.zeros((len(_AA_ORDER), max(1, n_aa_len)), dtype=np.int32)
    aa_idx_map = {a: i for i, a in enumerate(_AA_ORDER)}
    for tok, cnt in aa_tally.items():
        m = _AA_SUB_RE.match(tok)
        if m:
            pos = int(m.group(2))
            to_aa = m.group(3)
            if 1 <= pos <= n_aa_len and to_aa in aa_idx_map:
                cov_mat[aa_idx_map[to_aa], pos - 1] += cnt
    fig_w = min(40.0, max(10.0, n_aa_len / 20.0))
    fig, ax = plt.subplots(figsize=(fig_w, 4.2))
    im = ax.imshow(
        np.log1p(cov_mat),
        aspect="auto",
        interpolation="nearest",
        cmap="YlOrRd",
    )
    ax.set_yticks(range(len(_AA_ORDER)))
    ax.set_yticklabels(_AA_ORDER, fontsize=7)
    ax.set_xlabel("Amino acid position")
    ax.set_ylabel("Mutant AA")
    ax.set_title(
        f"Variant coverage heatmap ({int(np.count_nonzero(cov_mat)):,} distinct AA substitutions)"
    )
    fig.colorbar(im, ax=ax, label="log1p(# clones)", pad=0.01)
    _save_fig(fig, plt, qc_dir / "pb_coverage.pdf", pngs, "pb_coverage")

    # 5. Jackpots plot
    cvar_tally: Counter[str] = Counter()
    for tc in usable:
        s = tc.hgvsc.replace("c.", "").strip("[]")
        if s and s != "=":
            for v in s.split(";"):
                if v and v != "=":
                    cvar_tally[v] += 1
    if cvar_tally:
        ranked_vars = cvar_tally.most_common()
        counts_arr = np.array([c for _, c in ranked_vars])
        fracs = np.linspace(0.0, 1.0, len(counts_arr))
        fig, ax = plt.subplots(figsize=(8.5, 4.2))
        ax.scatter(fracs, counts_arr, s=8, c="#4682b4", alpha=0.7)
        ax.set_xlabel("Fraction of distinct nucleotide variants (ranked)")
        ax.set_ylabel("# clones carrying variant")
        ax.set_title("Jackpot variant check")
        for idx, (vname, vcnt) in enumerate(ranked_vars[:10]):
            if vcnt > max(10, len(usable) / 5000):
                ax.annotate(vname, (fracs[idx], vcnt), fontsize=7, xytext=(4, 2), textcoords="offset points")
        _save_fig(fig, plt, qc_dir / "jackpots.pdf", pngs, "jackpots")

    # 6. Nucleotide bias (SNV vs MNV by codon position 1, 2, 3)
    bases = ["A", "C", "G", "T"]
    b_idx = {b: i for i, b in enumerate(bases)}
    single_mat = np.zeros((4, 4, 3), dtype=np.float64)
    multi_mat = np.zeros((4, 4, 3), dtype=np.float64)
    for tc in usable:
        cc = tc.codon_changes
        if cc in ("WT", "indel", "silent"):
            continue
        for tok in cc.split("|"):
            m = _CODON_CHG_RE.match(tok)
            if not m:
                continue
            ref_c, _, alt_c = m.groups()
            diffs = [k for k in range(3) if ref_c[k] != alt_c[k]]
            target = single_mat if len(diffs) == 1 else multi_mat
            for k in diffs:
                if ref_c[k] in b_idx and alt_c[k] in b_idx:
                    target[b_idx[ref_c[k]], b_idx[alt_c[k]], k] += 1

    fig, axes = plt.subplots(2, 3, figsize=(9.5, 6))
    for k in range(3):
        for row_i, (mat, label) in enumerate([(single_mat, "SNV"), (multi_mat, "MNV")]):
            ax = axes[row_i, k]
            sub = mat[:, :, k]
            row_sums = sub.sum(axis=1, keepdims=True)
            norm = np.divide(sub, row_sums, out=np.zeros_like(sub), where=row_sums > 0)
            ax.imshow(norm, vmin=0, vmax=1, cmap="Blues")
            ax.set_xticks(range(4))
            ax.set_xticklabels(bases)
            ax.set_yticks(range(4))
            ax.set_yticklabels(bases)
            ax.set_xlabel("To")
            ax.set_ylabel("From")
            ax.set_title(f"{label} codon pos {k + 1}")
            for r in range(4):
                for c in range(4):
                    ax.text(c, r, f"{norm[r, c]*100:.1f}%", ha="center", va="center", fontsize=7)
    fig.tight_layout()
    _save_fig(fig, plt, qc_dir / "nuclBias.pdf", pngs, "nuclBias")

    # 7. Barcode nucleotide bias per barcode slot
    for slot_i, mat in enumerate(dataset.bc_base_counts, start=1):
        tot = max(1, dataset.passing_reads)
        # Trim trailing all-gap columns
        non_gap = np.where(mat[:4, :].sum(axis=0) > 0)[0]
        end_col = int(non_gap[-1]) + 1 if len(non_gap) else cfg.bc_len
        sub = mat[:, :end_col] / tot
        fig, ax = plt.subplots(figsize=(max(8.0, end_col * 0.45), 3.2))
        ax.imshow(sub, vmin=0, vmax=1, cmap="Blues", aspect="auto")
        ax.set_yticks(range(5))
        ax.set_yticklabels(["A", "C", "G", "T", "-"])
        ax.set_xticks(range(end_col))
        ax.set_xticklabels([str(i + 1) for i in range(end_col)], fontsize=7)
        ax.set_xlabel("Barcode position")
        ax.set_ylabel("Base")
        ax.set_title(f"Barcode {slot_i} nucleotide bias")
        for r in range(5):
            for c in range(end_col):
                ax.text(c, r, f"{sub[r, c]*100:.0f}%", ha="center", va="center", fontsize=6)
        _save_fig(fig, plt, qc_dir / f"barcodeBias_{slot_i}.pdf", pngs, f"barcodeBias_{slot_i}")

    # Offline construct-integrity QC (100% local, zero network calls on SGE compute nodes):
    # Flag any AA substitution occurring in >50% of soft-filtered clones (indicates plasmid background
    # mutation disagreeing with the WT reference sequence in parameters.txt).
    dominant_subs: list[dict[str, object]] = []
    n_soft_total = len(soft_filtered)
    if n_soft_total >= 10:
        sub_counter: Counter[str] = Counter()
        for tc in soft_filtered:
            if tc.aa_changes in ("WT", "silent", ""):
                continue
            seen_in_clone: set[str] = set()
            for tok in tc.aa_changes.split("|"):
                if _AA_SUB_RE.match(tok):
                    seen_in_clone.add(tok)
            for tok in seen_in_clone:
                sub_counter[tok] += 1
        for sub_tok, cnt in sub_counter.most_common(5):
            frac = cnt / n_soft_total
            if frac >= 0.50:
                dominant_subs.append(
                    {"substitution": sub_tok, "n_clones": cnt, "fraction_soft_clones": round(frac, 4)}
                )

    # Build summary stats & HTML report
    n_nonunique_up = len({tc.up_barcode for tc in translated if tc.up_tag_collision == "collision"})
    n_unique_up = len({tc.up_barcode for tc in translated})
    summary: dict[str, object] = {
        "title": cfg.title,
        "fastq": str(cfg.infastq),
        "cluster_mode": cfg.cluster_mode,
        "canonical_sequence_check": cfg.canonical_check_note or None,
        "dominant_substitutions": dominant_subs,
        "parameters": {
            "barcode": cfg.barcode,
            "orf_start": cfg.orf_start,
            "orf_end": cfg.orf_end,
            "max_diff": cfg.max_diff,
            "min_jaccard": cfg.min_jaccard,
            "min_matches": cfg.min_matches,
            "max_qdrops": cfg.max_qdrops,
            "min_bcq": dataset.min_bcq_used,
            "min_qual": dataset.min_qual_used,
            "median_bc_q": round(dataset.median_bc_q, 2),
        },
        "reads": {
            "total": dataset.total_reads,
            "passing": dataset.passing_reads,
            "pass_rate": round(dataset.passing_reads / max(1, dataset.total_reads), 4),
            "exceptions": dataset.exceptions,
        },
        "clusters": {
            "unique_barcodes_extracted": len(dataset.bc_seqs),
            "total_final_clusters": len(translated),
            "clusters_size_gt1": sum(1 for tc in translated if tc.size > 1),
            "strict_filtered": sum(
                1 for tc in translated if tc.up_tag_collision == "" and tc.size >= cfg.min_cluster_size
            ),
            "soft_filtered": len(soft_filtered),
            "unique_up_barcodes": n_unique_up,
            "nonunique_up_barcodes": n_nonunique_up,
            "nonunique_up_fraction": round(n_nonunique_up / max(1, n_unique_up), 4),
            "softfilter_fates": fates,
            "distinct_aa_substitutions_covered": int(np.count_nonzero(cov_mat)),
            "orf_aa_length": n_aa_len,
            "single_aa_substitution_clones": sub_counts.get(1, 0),
            "wt_or_silent_clones": wt_cnt,
            "frameshift_clones": fs_cnt,
            "inframe_indel_clones": if_indel_cnt,
        },
        "barcode_frequency": {k: v for k, v in bc_freq_metrics.items() if not k.startswith("_")},
        "timings_sec": {k: round(v, 2) for k, v in timings.items()},
    }

    (qc_dir / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    # Write self-contained HTML report
    top50 = bc_freq_metrics.get("top_50_pct") or {}
    if top50:
        top50_val = (
            f"{int(top50['usable_soft_n']):,} / {int(top50['n_barcodes']):,} "
            f"({float(top50['usable_soft_fraction']) * 100:.1f}%)"
        )
    else:
        top50_val = "N/A"
    cards_html = "\n".join(
        f'<div class="card"><h3>{html.escape(k)}</h3>'
        f'<img src="data:image/png;base64,{v}" alt="{html.escape(k)}"></div>'
        for k, v in pngs.items()
    )
    banners: list[str] = []
    if cfg.canonical_check_note:
        if "MISMATCH" in cfg.canonical_check_note:
            banners.append(
                f'<div class="banner-warn"><strong>WARNING — Construct vs. Canonical / MANE Select Mismatch:</strong> '
                f'<code>{html.escape(cfg.canonical_check_note)}</code></div>'
            )
        else:
            banners.append(
                f'<div class="banner-ok"><strong>Canonical / MANE Select Check:</strong> '
                f'<code>{html.escape(cfg.canonical_check_note)}</code></div>'
            )
    if dominant_subs:
        dom_str = ", ".join(
            f"{d['substitution']} ({float(d['fraction_soft_clones'])*100:.1f}%)" for d in dominant_subs  # type: ignore[arg-type]
        )
        banners.append(
            f'<div class="banner-warn"><strong>WARNING — Dominant Background Substitution(s) Detected vs. Reference ORF:</strong> '
            f'{html.escape(dom_str)}. The plasmid reads appear to carry a fixed mutation relative to the reference ORF in parameters.txt.</div>'
        )
    banners_html = "\n  ".join(banners)

    html_doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>subassembly-lite QC — {html.escape(cfg.title)}</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; margin: 24px; color: #222; background: #fafafa; }}
  h1 {{ margin-bottom: 4px; }}
  .meta {{ color: #555; margin-bottom: 20px; font-size: 14px; }}
  .banner-warn {{ background: #fdf5f6; border-left: 4px solid #ca7682; color: #3a060d; padding: 12px 16px; border-radius: 0 6px 6px 0; margin-bottom: 16px; font-size: 14px; }}
  .banner-ok {{ background: #f4f9fc; border-left: 4px solid #1d7aab; color: #176082; padding: 10px 15px; border-radius: 0 6px 6px 0; margin-bottom: 16px; font-size: 13px; }}
  .grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(220px, 1fr)); gap: 12px; margin-bottom: 24px; }}
  .stat {{ background: #fff; border: 1px solid #e0e0e0; border-radius: 8px; padding: 14px; }}
  .stat .label {{ font-size: 12px; color: #666; text-transform: uppercase; }}
  .stat .val {{ font-size: 24px; font-weight: 600; margin-top: 4px; }}
  .card {{ background: #fff; border: 1px solid #e0e0e0; border-radius: 8px; padding: 16px; margin-bottom: 18px; }}
  .card img {{ max-width: 100%; height: auto; }}
  pre {{ background: #f3f3f3; padding: 12px; border-radius: 6px; overflow-x: auto; font-size: 12px; }}
</style>
</head>
<body>
  <h1>subassembly-lite QC Report: {html.escape(cfg.title)}</h1>
  <div class="meta">Input: <code>{html.escape(str(cfg.infastq))}</code> | Mode: <b>{html.escape(cfg.cluster_mode)}</b> | Runtime: <b>{sum(timings.values()):.1f}s</b></div>
  {banners_html}
  <div class="grid">
    <div class="stat"><div class="label">Total Reads</div><div class="val">{dataset.total_reads:,}</div></div>
    <div class="stat"><div class="label">Passing Reads</div><div class="val">{dataset.passing_reads:,} ({dataset.passing_reads/max(1,dataset.total_reads)*100:.1f}%)</div></div>
    <div class="stat"><div class="label">Soft-Filtered Clones</div><div class="val">{len(soft_filtered):,}</div></div>
    <div class="stat"><div class="label">Strict-Filtered Clones</div><div class="val">{summary['clusters']['strict_filtered']:,}</div></div>
    <div class="stat"><div class="label">Top 50% BCs Usable (Soft)</div><div class="val">{html.escape(top50_val)}</div></div>
    <div class="stat"><div class="label">Single-AA Clones</div><div class="val">{sub_counts.get(1, 0):,}</div></div>
    <div class="stat"><div class="label">Distinct AA Subs</div><div class="val">{int(np.count_nonzero(cov_mat)):,}</div></div>
  </div>
  {cards_html}
  <div class="card"><h3>Full Run Summary (JSON)</h3><pre>{html.escape(json.dumps(summary, indent=2))}</pre></div>
</body>
</html>
"""
    (qc_dir / "qc_report.html").write_text(html_doc, encoding="utf-8")
    log_fn(f"      QC plots + HTML report written to {qc_dir}")
    return summary
