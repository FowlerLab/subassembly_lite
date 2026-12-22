"""NFS-safe PacBio subassembly catalog (`subassemblies.tsv` + `subassemblies.html`)."""

from __future__ import annotations

import csv
import getpass
import html
import io
import json
import os
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

_MOVIE_RE = re.compile(r"(m\d+[a-z]?_(\d{2})(\d{2})(\d{2})_\d{6}_s\d+)", re.IGNORECASE)
_DATE8_RE = re.compile(r"(20\d{2})(\d{2})(\d{2})")
_BC_PREFIX_RE = re.compile(r"^bc\d+[_-]+", re.IGNORECASE)

SUBASSEMBLY_CATALOG_COLUMNS = [
    "subassembly_id",
    "status",
    "run_date",
    "pacbio_movie",
    "pacbio_run",
    "library",
    "gene",
    "cluster_mode",
    "barcode_len",
    "orf_aa_length",
    "total_reads",
    "passing_reads",
    "pass_rate_pct",
    "median_bc_q",
    "unique_barcodes",
    "soft_filtered_clones",
    "strict_filtered_clones",
    "nonunique_up_pct",
    "top50_usable_soft_pct",
    "top50_min_reads",
    "single_aa_clones",
    "distinct_aa_subs",
    "possible_aa_subs",
    "aa_cov_pct",
    "wt_or_silent_clones",
    "frameshift_clones",
    "inframe_indel_clones",
    "canonical_check",
    "dominant_subs",
    "warnings",
    "input_file",
    "lut_csv",
    "qc_report_html",
    "updated_at",
]


def _utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _atomic_write_shared(path: Path, text: str) -> None:
    """Write atomically with user+PID-scoped temp file and 0o664 mode for shared NFS/GPFS dirs."""
    path.parent.mkdir(parents=True, exist_ok=True)
    user = re.sub(r"[^A-Za-z0-9._-]+", "_", getpass.getuser() or "user")
    tmp = path.parent / f".{path.name}.tmp.{user}.{os.getpid()}"
    tmp.write_text(text, encoding="utf-8")
    try:
        os.chmod(tmp, 0o664)
    except OSError:
        pass
    os.replace(tmp, path)


def _infer_movie_and_date(input_file: str, rel_parts: tuple[str, ...], mtime: float) -> tuple[str, str]:
    """Extract PacBio movie name (e.g. m84046_260906_235941_s3) and YYYY-MM-DD run date."""
    haystacks = [input_file, *rel_parts]
    for h in haystacks:
        m = _MOVIE_RE.search(h)
        if m:
            movie = m.group(1)
            yy, mm, dd = m.group(2), m.group(3), m.group(4)
            return movie, f"20{yy}-{mm}-{dd}"
    for h in rel_parts:
        m = _DATE8_RE.search(h)
        if m:
            return "", f"{m.group(1)}-{m.group(2)}-{m.group(3)}"
    dt = datetime.fromtimestamp(mtime, tz=timezone.utc).strftime("%Y-%m-%d")
    return "", dt


def _infer_pacbio_run(rel_parts: tuple[str, ...]) -> str:
    """Infer logical PacBio run/collection folder name under SUBASSEMBLY/."""
    parts = [p for p in rel_parts if p not in ("qc", "summary.json")]
    if not parts:
        return ""
    if parts[0].lower() == "legacy_luts" and len(parts) >= 2:
        return parts[1]
    return parts[0]


def _infer_gene(library: str) -> str:
    """Infer target gene symbol from a library title (stripping bcNNNN_ prefix and assay/sublibrary suffix)."""
    clean = _BC_PREFIX_RE.sub("", library.strip())
    # Strip trailing __fastq_check or similar
    clean = re.sub(r"__.*$", "", clean)
    # Split on _ or -
    tok = re.split(r"[_-]+", clean)[0] if clean else ""
    if not tok:
        return "Other"
    # Handle construct-style prefixes like ARAFc -> ARAF, CRAFV492E -> CRAF (require >=2 digits so GRIN2A stays GRIN2A)
    m_mut = re.match(r"^([A-Za-z][A-Za-z0-9]{1,5}?)(?:[A-Z]\d{2,}[A-Z]|c)$", tok)
    if m_mut and m_mut.group(1).isupper() and len(m_mut.group(1)) >= 3:
        return m_mut.group(1)
    # Preserve plasmid-style lowercase prefix like pAH05
    if tok.startswith("p") and len(tok) > 1 and tok[1:].isupper():
        return tok
    return tok.upper()


def _infer_status(rel_parts: tuple[str, ...], summary: dict[str, Any]) -> str:
    explicit = str(summary.get("status") or "").strip().lower()
    if explicit:
        return explicit
    joined = "/".join(rel_parts).lower()
    if "__fastq_check" in joined or "smoke" in joined or "_test" in joined or "/test/" in joined:
        return "test"
    return "active"


def _find_lut_csv(cluster_dir: Path) -> Path | None:
    for name in (
        "clusters_transl_softfilter.csv.gz",
        "clusters_transl_softfilter.csv",
        "clusters_transl_filtered.csv.gz",
        "clusters_transl_filtered.csv",
    ):
        cand = cluster_dir / name
        if cand.is_file():
            return cand
    return None


def _render_subassemblies_html(rows: list[dict[str, Any]], root: Path, built_at: str) -> str:
    active_rows = [r for r in rows if r["status"] != "test"]
    n_libs = len(active_rows)
    n_genes = len({r["gene"] for r in active_rows if r["gene"]})
    tot_reads_m = sum(int(r["total_reads"] or 0) for r in active_rows) / 1e6
    tot_clones = sum(int(r["soft_filtered_clones"] or 0) for r in active_rows)

    statuses = sorted({r["status"] for r in rows if r["status"]})
    runs = sorted({r["pacbio_run"] for r in rows if r["pacbio_run"]})
    genes = sorted({r["gene"] for r in rows if r["gene"]})

    def _opts(vals: list[str]) -> str:
        return "".join(f'<option value="{html.escape(v)}">{html.escape(v)}</option>' for v in vals)

    row_parts: list[str] = []
    for r in rows:
        st = r["status"] or "active"
        badge_cls = f"badge badge-{re.sub(r'[^a-z]', '', st.lower())}"
        qc_link = html.escape(r["qc_report_html"])
        lut_link = html.escape(r["lut_csv"])
        search_blob = " ".join(
            str(r.get(k, ""))
            for k in (
                "subassembly_id", "library", "gene", "pacbio_run", "pacbio_movie",
                "status", "input_file", "canonical_check", "dominant_subs", "warnings",
            )
        ).lower()
        top50_s = f"{float(r['top50_usable_soft_pct']):.1f}%" if r["top50_usable_soft_pct"] not in ("", None) else "—"
        cov_s = f"{float(r['aa_cov_pct']):.1f}%" if r["aa_cov_pct"] not in ("", None) else "—"
        qc_a = f'<a href="{qc_link}">QC</a>' if qc_link else ""
        lut_a = f'<a href="{lut_link}">LUT</a>' if lut_link else ""
        links_cell = " · ".join(x for x in (qc_a, lut_a) if x)
        row_parts.append(
            f'<tr data-status="{html.escape(st)}" data-run="{html.escape(r["pacbio_run"])}" '
            f'data-gene="{html.escape(r["gene"])}" data-search="{html.escape(search_blob)}">'
            f'<td><strong class="mono">{html.escape(r["library"])}</strong>'
            + (f'<div class="sub">{html.escape(r["pacbio_movie"])}</div>' if r["pacbio_movie"] else "")
            + "</td>"
            f'<td><span class="{badge_cls}">{html.escape(st)}</span></td>'
            f'<td>{html.escape(r["gene"])}</td>'
            f'<td>{html.escape(r["run_date"])}</td>'
            f'<td class="mono">{html.escape(r["pacbio_run"])}</td>'
            f'<td class="num">{int(r["total_reads"] or 0) / 1e6:.2f}M</td>'
            f'<td class="num">{float(r["pass_rate_pct"] or 0):.1f}%</td>'
            f'<td class="num">{int(r["soft_filtered_clones"] or 0):,}<div class="sub">{int(r["strict_filtered_clones"] or 0):,} strict</div></td>'
            f'<td class="num">{top50_s}</td>'
            f'<td class="num">{int(r["distinct_aa_subs"] or 0):,}<div class="sub">{cov_s} of {int(r["orf_aa_length"] or 0)} aa</div></td>'
            f'<td class="num">{float(r["nonunique_up_pct"] or 0):.1f}%</td>'
            f'<td>{links_cell}</td>'
            "</tr>"
        )

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>Fowler Lab PacBio Subassembly Catalog (subassemblies.html)</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; margin: 24px; color: #1e293b; background: #f8fafc; }}
  h1 {{ margin: 0 0 4px 0; font-size: 22px; }}
  .meta {{ color: #64748b; font-size: 13px; margin-bottom: 18px; }}
  .kpis {{ display: flex; gap: 14px; flex-wrap: wrap; margin-bottom: 18px; }}
  .kpi {{ background: #fff; border: 1px solid #e2e8f0; border-radius: 8px; padding: 12px 18px; min-width: 140px; }}
  .kpi .val {{ font-size: 22px; font-weight: 700; color: #0f172a; }}
  .kpi .lbl {{ font-size: 12px; color: #64748b; text-transform: uppercase; letter-spacing: 0.04em; }}
  .controls {{ display: flex; gap: 10px; flex-wrap: wrap; margin-bottom: 14px; align-items: center; }}
  input, select {{ padding: 7px 10px; border: 1px solid #cbd5e1; border-radius: 6px; font-size: 13px; background: #fff; }}
  input {{ min-width: 280px; }}
  .count-lbl {{ font-size: 13px; color: #475569; margin-left: auto; }}
  .table-wrap {{ overflow-x: auto; background: #fff; border: 1px solid #e2e8f0; border-radius: 8px; }}
  table {{ border-collapse: collapse; width: 100%; font-size: 13px; }}
  th {{ background: #f1f5f9; text-align: left; padding: 9px 10px; border-bottom: 1px solid #cbd5e1; position: sticky; top: 0; white-space: nowrap; }}
  td {{ padding: 8px 10px; border-bottom: 1px solid #f1f5f9; vertical-align: top; }}
  tr:hover {{ background: #f8fafc; }}
  .num {{ text-align: right; font-variant-numeric: tabular-nums; }}
  .mono {{ font-family: ui-monospace, SFMono-Regular, Menlo, monospace; font-size: 12px; color: #0f172a; }}
  .sub {{ font-size: 11px; color: #64748b; margin-top: 2px; }}
  .badge {{ display: inline-block; padding: 2px 8px; border-radius: 999px; font-size: 11px; font-weight: 600; }}
  .badge-active {{ background: #dbeafe; color: #1e40af; }}
  .badge-canonical {{ background: #dcfce7; color: #166534; }}
  .badge-legacy {{ background: #fef3c7; color: #92400e; }}
  .badge-test {{ background: #e2e8f0; color: #475569; }}
  a {{ color: #2563eb; text-decoration: none; }}
  a:hover {{ text-decoration: underline; }}
</style>
</head>
<body>
<h1>Fowler Lab PacBio Subassembly Catalog</h1>
<div class="meta">Root: <code>{html.escape(str(root))}</code> · Built: {html.escape(built_at)} · <a href="subassemblies.tsv">Download subassemblies.tsv</a></div>
<div class="kpis">
  <div class="kpi"><div class="val">{n_libs}</div><div class="lbl">Active Subassemblies</div></div>
  <div class="kpi"><div class="val">{n_genes}</div><div class="lbl">Target Genes</div></div>
  <div class="kpi"><div class="val">{tot_reads_m:.1f}M</div><div class="lbl">PacBio HiFi Reads</div></div>
  <div class="kpi"><div class="val">{tot_clones:,}</div><div class="lbl">Usable Soft Clones</div></div>
</div>
<div class="controls">
  <input id="q" type="search" placeholder="Search library, gene, PacBio movie, run, warnings..." oninput="filterRows()">
  <select id="fStatus" onchange="filterRows()"><option value="">All statuses</option>{_opts(statuses)}</select>
  <select id="fRun" onchange="filterRows()"><option value="">All runs</option>{_opts(runs)}</select>
  <select id="fGene" onchange="filterRows()"><option value="">All genes</option>{_opts(genes)}</select>
  <span class="count-lbl" id="visCount">Showing {len(rows)} of {len(rows)}</span>
</div>
<div class="table-wrap">
<table>
  <thead>
    <tr>
      <th>Library / Movie</th><th>Status</th><th>Gene</th><th>Date</th><th>Run</th>
      <th class="num">Reads</th><th class="num">Pass %</th><th class="num">Soft Clones</th>
      <th class="num">Top-50% Usable</th><th class="num">AA Subs</th><th class="num">Collision %</th><th>Links</th>
    </tr>
  </thead>
  <tbody id="tbody">{"".join(row_parts)}</tbody>
</table>
</div>
<script>
function filterRows() {{
  const q = document.getElementById('q').value.trim().toLowerCase();
  const st = document.getElementById('fStatus').value;
  const run = document.getElementById('fRun').value;
  const gene = document.getElementById('fGene').value;
  const rows = document.querySelectorAll('#tbody tr');
  let shown = 0;
  for (const tr of rows) {{
    const ok = (!st || tr.dataset.status === st)
            && (!run || tr.dataset.run === run)
            && (!gene || tr.dataset.gene === gene)
            && (!q || tr.dataset.search.includes(q));
    tr.style.display = ok ? '' : 'none';
    if (ok) shown++;
  }}
  document.getElementById('visCount').textContent = `Showing ${{shown}} of ${{rows.length}}`;
}}
</script>
</body>
</html>
"""


def build_subassembly_catalog(
    subassembly_root: Path,
    *,
    output_dir: Path | None = None,
) -> dict[str, Any]:
    """Scan all subassembly_lite `qc/summary.json` files under `subassembly_root` and atomically emit
    `subassemblies.tsv` + searchable `subassemblies.html`."""
    root = Path(subassembly_root).resolve()
    out_dir = Path(output_dir).resolve() if output_dir is not None else root
    out_dir.mkdir(parents=True, exist_ok=True)

    summary_files = sorted(
        p
        for p in root.rglob("summary.json")
        if p.parent.name == "qc"
        and not any(part.startswith(".") or part == "__MACOSX" for part in p.relative_to(root).parts)
    )

    rows: list[dict[str, Any]] = []
    skipped: list[str] = []

    for sfile in summary_files:
        try:
            summary = json.loads(sfile.read_text(encoding="utf-8"))
        except Exception as exc:
            skipped.append(f"{sfile}: {exc}")
            continue

        # Validate this looks like a subassembly_lite summary.json (not an unrelated tool's summary.json)
        if not isinstance(summary, dict) or "clusters" not in summary or "reads" not in summary:
            skipped.append(f"{sfile}: missing subassembly_lite reads/clusters keys")
            continue

        qc_dir = sfile.parent
        cluster_dir = qc_dir.parent
        rel_parts = sfile.relative_to(root).parts
        st = sfile.stat()

        params = summary.get("parameters") or {}
        reads = summary.get("reads") or {}
        clusters = summary.get("clusters") or {}
        bc_freq = summary.get("barcode_frequency") or {}
        top50 = bc_freq.get("top_50_pct") or {}

        title = str(summary.get("title") or cluster_dir.parent.name or cluster_dir.name)
        input_path = str(summary.get("fastq") or "")
        input_file = Path(input_path).name if input_path else ""
        movie, run_date = _infer_movie_and_date(input_file, rel_parts, st.st_mtime)
        pacbio_run = _infer_pacbio_run(rel_parts)
        status = _infer_status(rel_parts, summary)

        # Unique subassembly_id preserving parent folder distinction (e.g., __fastq_check)
        lib_dir_name = cluster_dir.parent.name if cluster_dir.parent != root else cluster_dir.name
        subassembly_id = lib_dir_name if lib_dir_name else title
        if pacbio_run and pacbio_run != subassembly_id:
            subassembly_id = f"{pacbio_run}/{subassembly_id}"

        barcode_str = str(params.get("barcode") or "")
        barcode_len = len(barcode_str) if barcode_str else ""

        tot_reads = int(reads.get("total") or 0)
        pass_reads = int(reads.get("passing") or 0)
        pass_rate_pct = round(float(reads.get("pass_rate") or 0.0) * 100.0, 2)
        nonunique_up_pct = round(float(clusters.get("nonunique_up_fraction") or 0.0) * 100.0, 2)

        top50_soft_frac = top50.get("usable_soft_fraction")
        top50_soft_pct: float | str = round(float(top50_soft_frac) * 100.0, 2) if top50_soft_frac is not None else ""
        top50_min_reads: int | str = int(top50["min_reads"]) if top50.get("min_reads") is not None else ""

        orf_aa = int(clusters.get("orf_aa_length") or bc_freq.get("orf_aa_length") or 0)
        poss_subs = int(bc_freq.get("possible_aa_subs") or (orf_aa * 20))
        disc_subs = int(
            bc_freq.get("discovered_aa_subs_soft")
            if bc_freq.get("discovered_aa_subs_soft") is not None
            else (clusters.get("distinct_aa_substitutions_covered") or 0)
        )
        aa_cov_pct: float | str = round(min(100.0, disc_subs / poss_subs * 100.0), 2) if poss_subs > 0 else ""

        canon_check = str(summary.get("canonical_sequence_check") or "")
        dom_list = summary.get("dominant_substitutions") or []
        dom_str = "; ".join(
            f"{d.get('substitution')} ({float(d.get('fraction_soft_clones', 0)) * 100:.1f}%)"
            for d in dom_list
            if isinstance(d, dict) and d.get("substitution")
        )

        lut_path = _find_lut_csv(cluster_dir)
        qc_html_path = qc_dir / "qc_report.html"
        try:
            lut_rel = os.path.relpath(lut_path, out_dir) if lut_path else ""
        except ValueError:
            lut_rel = str(lut_path) if lut_path else ""
        try:
            qc_rel = os.path.relpath(qc_html_path, out_dir) if qc_html_path.is_file() else ""
        except ValueError:
            qc_rel = str(qc_html_path) if qc_html_path.is_file() else ""

        warnings: list[str] = []
        if tot_reads > 0 and pass_rate_pct < 60.0:
            warnings.append(f"Low read pass rate ({pass_rate_pct:.1f}%)")
        if isinstance(top50_soft_pct, float) and top50_soft_pct < 80.0:
            warnings.append(f"Low Top-50% barcode usability ({top50_soft_pct:.1f}%)")
        if nonunique_up_pct > 35.0:
            warnings.append(f"High barcode collision fraction ({nonunique_up_pct:.1f}%)")
        if "MISMATCH" in canon_check.upper():
            warnings.append(f"Canonical/MANE mismatch: {canon_check}")
        if dom_str:
            warnings.append(f"Dominant background substitution(s): {dom_str}")
        if not lut_path:
            warnings.append("Missing softfilter/filtered LUT CSV")

        updated_at = datetime.fromtimestamp(st.st_mtime, tz=timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

        rows.append(
            {
                "subassembly_id": subassembly_id,
                "status": status,
                "run_date": run_date,
                "pacbio_movie": movie,
                "pacbio_run": pacbio_run,
                "library": title,
                "gene": _infer_gene(title),
                "cluster_mode": str(summary.get("cluster_mode") or ""),
                "barcode_len": barcode_len,
                "orf_aa_length": orf_aa,
                "total_reads": tot_reads,
                "passing_reads": pass_reads,
                "pass_rate_pct": pass_rate_pct,
                "median_bc_q": params.get("median_bc_q", ""),
                "unique_barcodes": int(clusters.get("unique_up_barcodes") or clusters.get("unique_barcodes_extracted") or 0),
                "soft_filtered_clones": int(clusters.get("soft_filtered") or 0),
                "strict_filtered_clones": int(clusters.get("strict_filtered") or 0),
                "nonunique_up_pct": nonunique_up_pct,
                "top50_usable_soft_pct": top50_soft_pct,
                "top50_min_reads": top50_min_reads,
                "single_aa_clones": int(clusters.get("single_aa_substitution_clones") or 0),
                "distinct_aa_subs": disc_subs,
                "possible_aa_subs": poss_subs,
                "aa_cov_pct": aa_cov_pct,
                "wt_or_silent_clones": int(clusters.get("wt_or_silent_clones") or 0),
                "frameshift_clones": int(clusters.get("frameshift_clones") or 0),
                "inframe_indel_clones": int(clusters.get("inframe_indel_clones") or 0),
                "canonical_check": canon_check,
                "dominant_subs": dom_str,
                "warnings": "; ".join(warnings),
                "input_file": input_file,
                "lut_csv": lut_rel,
                "qc_report_html": qc_rel,
                "updated_at": updated_at,
            }
        )

    rows.sort(key=lambda r: (r["run_date"], r["status"] != "test", r["library"], r["subassembly_id"]), reverse=True)

    built_at = _utc_now_iso()
    tsv_path = out_dir / "subassemblies.tsv"
    html_path = out_dir / "subassemblies.html"

    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=SUBASSEMBLY_CATALOG_COLUMNS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    _atomic_write_shared(tsv_path, buf.getvalue())
    _atomic_write_shared(html_path, _render_subassemblies_html(rows, root, built_at))

    return {
        "subassembly_root": str(root),
        "tsv_path": str(tsv_path),
        "html_path": str(html_path),
        "n_subassemblies": len(rows),
        "n_active": sum(1 for r in rows if r["status"] != "test"),
        "skipped": skipped,
    }
