"""Fast vectorized QC plotting (all Pacybara PDFs + self-contained HTML summary)."""

from __future__ import annotations

import base64
import html
import io
import json
import re
from collections import Counter
from pathlib import Path

import numpy as np

from subassembly_lite.align_extract import ExtractedDataset
from subassembly_lite.config import RunConfig
from subassembly_lite.translate import TranslatedCluster

_AA_ORDER = list("AVLIMFYWRHKDESTNQGCP*")
_CODON_CHG_RE = re.compile(r"^([ACGT]{3})(\d+)([ACGT]{3})$")
_AA_SUB_RE = re.compile(r"^([A-Z*])(\d+)([A-Z*])$")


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

    # Build summary stats & HTML report
    n_nonunique_up = len({tc.up_barcode for tc in translated if tc.up_tag_collision == "collision"})
    n_unique_up = len({tc.up_barcode for tc in translated})
    summary: dict[str, object] = {
        "title": cfg.title,
        "fastq": str(cfg.infastq),
        "cluster_mode": cfg.cluster_mode,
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
        "timings_sec": {k: round(v, 2) for k, v in timings.items()},
    }

    (qc_dir / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    # Write self-contained HTML report
    cards_html = "\n".join(
        f'<div class="card"><h3>{html.escape(k)}</h3>'
        f'<img src="data:image/png;base64,{v}" alt="{html.escape(k)}"></div>'
        for k, v in pngs.items()
    )
    html_doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>subassembly-lite QC — {html.escape(cfg.title)}</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; margin: 24px; color: #222; background: #fafafa; }}
  h1 {{ margin-bottom: 4px; }}
  .meta {{ color: #555; margin-bottom: 20px; font-size: 14px; }}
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
  <div class="grid">
    <div class="stat"><div class="label">Total Reads</div><div class="val">{dataset.total_reads:,}</div></div>
    <div class="stat"><div class="label">Passing Reads</div><div class="val">{dataset.passing_reads:,} ({dataset.passing_reads/max(1,dataset.total_reads)*100:.1f}%)</div></div>
    <div class="stat"><div class="label">Soft-Filtered Clones</div><div class="val">{len(soft_filtered):,}</div></div>
    <div class="stat"><div class="label">Strict-Filtered Clones</div><div class="val">{summary['clusters']['strict_filtered']:,}</div></div>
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
