"""Slack bot notification helper for posting subassembly-lite summaries + native QC PDF to #ngs_sequencing.

Shares the exact Slack Bot Token architecture and pure-Python stdlib implementation (`urllib.request`)
of `seqtoscore` and `bclconvert`, so lab members configure their token once
(`~/.config/fowlerlab/slack_bot_token` or `~/.config/seqtoscore/slack_bot_token`).
"""

from __future__ import annotations

import base64
import html as html_lib
import io
import json
import os
import re
import shlex
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

SLACK_API_BASE = "https://slack.com/api"
DEFAULT_CHANNEL = "#ngs_sequencing"
DEFAULT_RSYNC_HOST = "nexus.gs.washington.edu"
CLUSTER_PATH_PREFIXES = ("/net/", "/gscratch/", "/projects/")
CONFIG_DIRS = (
    Path.home() / ".config" / "fowlerlab",
    Path.home() / ".config" / "seqtoscore",
)
TOKEN_FILENAME = "slack_bot_token"
CHANNEL_FILENAME = "slack_channel"
RSYNC_HOST_FILENAME = "rsync_host"


def resolve_slack_token(
    explicit_token: str | None = None,
    *,
    config_dirs: tuple[Path, ...] | None = None,
) -> str | None:
    """Resolve Slack bot token (`xoxb-...`) from flag, env vars, or shared Fowler Lab config."""
    if explicit_token and explicit_token.strip():
        return explicit_token.strip()

    for env_key in (
        "SUBASSEMBLY_SLACK_BOT_TOKEN",
        "SEQTOSCORE_SLACK_BOT_TOKEN",
        "SLACK_BOT_TOKEN",
    ):
        val = os.environ.get(env_key, "").strip()
        if val:
            return val

    for cfg_dir in config_dirs if config_dirs is not None else CONFIG_DIRS:
        try:
            token_file = cfg_dir / TOKEN_FILENAME
            if token_file.is_file():
                val = token_file.read_text(encoding="utf-8").strip()
                if val:
                    return val
        except OSError:
            continue

    for env_path_key in ("SUBASSEMBLY_SLACK_TOKEN_FILE", "SEQTOSCORE_SLACK_TOKEN_FILE"):
        shared_path = os.environ.get(env_path_key, "").strip()
        if shared_path:
            try:
                p = Path(shared_path)
                if p.is_file():
                    val = p.read_text(encoding="utf-8").strip()
                    if val:
                        return val
            except OSError:
                continue

    return None


def resolve_slack_channel(
    explicit_channel: str | None = None,
    *,
    config_dirs: tuple[Path, ...] | None = None,
) -> str:
    """Resolve target Slack channel ID (`C...`) or channel name (`#ngs_sequencing`)."""
    if explicit_channel and explicit_channel.strip():
        return explicit_channel.strip()

    for env_key in ("SUBASSEMBLY_SLACK_CHANNEL", "SEQTOSCORE_SLACK_CHANNEL"):
        val = os.environ.get(env_key, "").strip()
        if val:
            return val

    for cfg_dir in config_dirs if config_dirs is not None else CONFIG_DIRS:
        try:
            ch_file = cfg_dir / CHANNEL_FILENAME
            if ch_file.is_file():
                val = ch_file.read_text(encoding="utf-8").strip()
                if val:
                    return val
        except OSError:
            continue

    return DEFAULT_CHANNEL


def resolve_rsync_host(
    explicit_host: str | None = None,
    *,
    config_dirs: tuple[Path, ...] | None = None,
) -> str:
    """Resolve remote SSH host for copy-pasteable rsync download commands."""
    if explicit_host and explicit_host.strip():
        return explicit_host.strip()

    for env_key in ("SUBASSEMBLY_RSYNC_HOST", "SEQTOSCORE_RSYNC_HOST", "FOWLERLAB_RSYNC_HOST"):
        val = os.environ.get(env_key, "").strip()
        if val:
            return val

    for cfg_dir in config_dirs if config_dirs is not None else CONFIG_DIRS:
        try:
            host_file = cfg_dir / RSYNC_HOST_FILENAME
            if host_file.is_file():
                val = host_file.read_text(encoding="utf-8").strip()
                if val:
                    return val
        except OSError:
            continue

    return DEFAULT_RSYNC_HOST


def _is_cluster_path(path_str: str) -> bool:
    return path_str.strip().startswith(CLUSTER_PATH_PREFIXES)


def format_rsync_command(
    remote_path: str | Path,
    *,
    host: str = DEFAULT_RSYNC_HOST,
) -> str | None:
    """Format a copy-pasteable `rsync -avhP` command pulling a remote directory into `.`."""
    p = str(remote_path).strip().rstrip("/")
    h = host.strip()
    if not p or not h:
        return None
    return f"rsync -avhP {shlex.quote(f'{h}:{p}')} ."


def slack_setup_instructions(channel: str = DEFAULT_CHANNEL) -> str:
    return (
        f"Slack notifications to {channel} are not configured yet.\n"
        "Reuses the same Fowler Lab Slack Bot token as `seqtoscore` and `bclconvert`:\n"
        "  mkdir -p ~/.config/fowlerlab && chmod 700 ~/.config/fowlerlab\n"
        "  printf '%s\\n' 'xoxb-YOUR-LAB-TOKEN' > ~/.config/fowlerlab/slack_bot_token\n"
        "  chmod 600 ~/.config/fowlerlab/slack_bot_token\n"
        "  # (Optional channel ID, avoids channels:read scope)\n"
        "  printf '%s\\n' 'C0123456789' > ~/.config/fowlerlab/slack_channel\n"
        "See docs/slack_notifications.md for full details."
    )


def _slack_json_call(
    method: str,
    token: str,
    payload: dict[str, Any] | None = None,
    *,
    http_method: str = "POST",
    timeout: float = 30.0,
) -> dict[str, Any]:
    url = f"{SLACK_API_BASE}/{method}"
    headers = {"Authorization": f"Bearer {token}"}
    data: bytes | None = None
    if http_method.upper() == "GET":
        if payload:
            url = f"{url}?{urllib.parse.urlencode(payload)}"
    elif payload is not None:
        data = json.dumps(payload).encode("utf-8")
        headers["Content-Type"] = "application/json; charset=utf-8"

    req = urllib.request.Request(url, data=data, headers=headers, method=http_method.upper())
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            body = json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as exc:
        err_body = exc.read().decode("utf-8", errors="replace")
        raise RuntimeError(f"Slack API HTTP {exc.code} on {method}: {err_body}") from exc
    except urllib.error.URLError as exc:
        raise RuntimeError(f"Slack API network error on {method}: {exc.reason}") from exc

    if not body.get("ok"):
        err = body.get("error", "unknown_error")
        needed = body.get("needed")
        hint = f" (missing scope: {needed})" if needed else ""
        raise RuntimeError(f"Slack API `{method}` failed: {err}{hint}")
    return body


def resolve_channel_id(channel: str, token: str) -> str:
    """Return a Slack channel ID (`C...`/`G...`), resolving `#name` via conversations.list."""
    ch = channel.strip()
    if re.fullmatch(r"[CGD][A-Z0-9]{8,}", ch):
        return ch

    target_name = ch.lstrip("#").lower()
    cursor = ""
    while True:
        params: dict[str, Any] = {
            "types": "public_channel,private_channel",
            "exclude_archived": "true",
            "limit": 200,
        }
        if cursor:
            params["cursor"] = cursor
        resp = _slack_json_call("conversations.list", token, params, http_method="GET")
        for c in resp.get("channels", []):
            if str(c.get("name", "")).lower() == target_name:
                return str(c["id"])
        cursor = str(resp.get("response_metadata", {}).get("next_cursor", "")).strip()
        if not cursor:
            break

    raise RuntimeError(
        f"Could not find Slack channel {channel!r}. Ensure the bot is invited to {channel}, "
        "has `channels:read`, or pass the channel ID directly via `--channel`."
    )


def _upload_file_v2(
    file_path: Path,
    *,
    token: str,
    channel_id: str,
    title: str | None = None,
    thread_ts: str | None = None,
) -> dict[str, Any]:
    if not file_path.is_file():
        raise FileNotFoundError(f"Attachment not found: {file_path}")
    raw = file_path.read_bytes()
    filename = file_path.name

    form_data = urllib.parse.urlencode({"filename": filename, "length": len(raw)}).encode("utf-8")
    req1 = urllib.request.Request(
        f"{SLACK_API_BASE}/files.getUploadURLExternal",
        data=form_data,
        headers={
            "Authorization": f"Bearer {token}",
            "Content-Type": "application/x-www-form-urlencoded",
        },
        method="POST",
    )
    with urllib.request.urlopen(req1, timeout=30.0) as resp1:
        up_meta = json.loads(resp1.read().decode("utf-8"))
    if not up_meta.get("ok"):
        raise RuntimeError(f"Slack `files.getUploadURLExternal` failed: {up_meta.get('error', 'unknown_error')}")

    req2 = urllib.request.Request(
        up_meta["upload_url"],
        data=raw,
        headers={"Content-Type": "application/octet-stream"},
        method="POST",
    )
    with urllib.request.urlopen(req2, timeout=60.0) as resp2:
        if resp2.status >= 400:
            raise RuntimeError(f"Slack binary upload failed with HTTP {resp2.status}")

    complete_payload: dict[str, Any] = {
        "files": [{"id": up_meta["file_id"], "title": title or filename}],
        "channel_id": channel_id,
    }
    if thread_ts:
        complete_payload["thread_ts"] = thread_ts
    return _slack_json_call("files.completeUploadExternal", token, complete_payload, http_method="POST")


def _discover_qc_summaries(paths: list[Path]) -> list[Path]:
    """Find `qc/summary.json` files from one or more clustering dirs, workspaces, or batch roots."""
    found: list[Path] = []
    seen: set[Path] = set()

    def _add(p: Path) -> None:
        rp = p.resolve()
        if rp not in seen and rp.is_file():
            seen.add(rp)
            found.append(rp)

    for raw in paths:
        p = Path(raw).resolve()
        if p.is_file() and p.name == "summary.json":
            _add(p)
            continue
        if not p.is_dir():
            continue
        # Direct qc/ directory or <stem>_clustering/ directory
        if (p / "summary.json").is_file():
            _add(p / "summary.json")
            continue
        if (p / "qc" / "summary.json").is_file():
            _add(p / "qc" / "summary.json")
            continue
        # Workspace or batch root containing one or more *_clustering/qc/summary.json
        for candidate in sorted(p.glob("*_clustering/qc/summary.json")):
            _add(candidate)
        for candidate in sorted(p.glob("*/qc/summary.json")):
            _add(candidate)
        for candidate in sorted(p.glob("*/*_clustering/qc/summary.json")):
            _add(candidate)
        for candidate in sorted(p.glob("runs/*/*_clustering/qc/summary.json")):
            _add(candidate)

    if not found:
        raise FileNotFoundError(
            "No `qc/summary.json` files found under: " + ", ".join(str(p) for p in paths)
        )
    return found


def _load_library_metrics(summary_path: Path) -> dict[str, Any]:
    """Extract normalized QC metrics from one library's `qc/summary.json`."""
    qc_dir = summary_path.parent
    cluster_dir = qc_dir.parent
    s = json.loads(summary_path.read_text(encoding="utf-8"))

    reads = s.get("reads") or {}
    clusters = s.get("clusters") or {}
    bc_freq = s.get("barcode_frequency") or {}
    top50 = bc_freq.get("top_50_pct") or {}

    total_reads = int(reads.get("total", 0))
    passing_reads = int(reads.get("passing", 0))
    pass_rate = float(reads.get("pass_rate", passing_reads / max(1, total_reads)))
    soft_filtered = int(clusters.get("soft_filtered", 0))
    strict_filtered = int(clusters.get("strict_filtered", 0))
    single_aa = int(clusters.get("single_aa_substitution_clones", 0))
    aa_subs = int(clusters.get("distinct_aa_substitutions_covered", 0))
    orf_aa_len = int(clusters.get("orf_aa_length", 0))
    nonunique_frac = float(clusters.get("nonunique_up_fraction", 0.0))
    top50_frac = float(top50["usable_soft_fraction"]) if "usable_soft_fraction" in top50 else None
    top50_usable_n = int(top50["usable_soft_n"]) if "usable_soft_n" in top50 else None
    top50_total_n = int(top50["n_barcodes"]) if "n_barcodes" in top50 else None

    warnings: list[str] = []
    if soft_filtered == 0:
        warnings.append("0 soft-filtered clones")
    if total_reads > 0 and pass_rate < 0.50:
        warnings.append(f"low pass rate ({pass_rate * 100:.1f}%)")
    if top50_frac is not None and top50_frac < 0.50:
        warnings.append(f"low top-50% usability ({top50_frac * 100:.1f}%)")
    if nonunique_frac > 0.25:
        warnings.append(f"high barcode collisions ({nonunique_frac * 100:.1f}%)")
    canon_note = str(s.get("canonical_sequence_check") or "")
    if "MISMATCH" in canon_note:
        warnings.append(f"MANE Select WT mismatch ({canon_note})")
    dom_subs = s.get("dominant_substitutions") or []
    if dom_subs:
        dom_lbl = ", ".join(f"{d['substitution']} ({float(d['fraction_soft_clones'])*100:.0f}%)" for d in dom_subs)
        warnings.append(f"dominant background sub vs ref ({dom_lbl})")

    return {
        "title": str(s.get("title") or cluster_dir.name),
        "cluster_mode": str(s.get("cluster_mode") or ""),
        "fastq": str(s.get("fastq") or ""),
        "cluster_dir": str(cluster_dir),
        "qc_html": qc_dir / "qc_report.html",
        "total_reads": total_reads,
        "passing_reads": passing_reads,
        "pass_rate": pass_rate,
        "soft_filtered": soft_filtered,
        "strict_filtered": strict_filtered,
        "single_aa": single_aa,
        "aa_subs": aa_subs,
        "orf_aa_len": orf_aa_len,
        "nonunique_frac": nonunique_frac,
        "top50_frac": top50_frac,
        "top50_usable_n": top50_usable_n,
        "top50_total_n": top50_total_n,
        "warnings": warnings,
    }


def build_subassembly_slack_message(
    paths: list[Path],
    *,
    run_label: str | None = None,
    cluster_path: str | None = None,
    mention_channel: bool = True,
    include_rsync: bool = True,
    rsync_host: str | None = None,
) -> tuple[str, list[dict[str, Any]]]:
    """Build a crisp Slack mrkdwn summary across one or more `subassembly_lite` library outputs."""
    summary_paths = _discover_qc_summaries(paths)
    libs = [_load_library_metrics(p) for p in summary_paths]

    header_label = run_label or (libs[0]["title"] if len(libs) == 1 else f"{len(libs)} libraries")
    tot_reads = sum(m["total_reads"] for m in libs)
    tot_pass = sum(m["passing_reads"] for m in libs)
    tot_soft = sum(m["soft_filtered"] for m in libs)
    overall_pass_pct = (100.0 * tot_pass / tot_reads) if tot_reads > 0 else 0.0
    mention_prefix = "<!channel> " if mention_channel else ""
    explicit_host = bool(rsync_host and rsync_host.strip())
    eff_host = resolve_rsync_host(rsync_host)

    lines = [
        f"{mention_prefix}:test_tube: *subassembly-lite Run Summary — `{header_label}`*",
        (
            f"Libraries: *{len(libs)}* · Passing Reads: *{tot_pass/1e6:.2f}M* / {tot_reads/1e6:.2f}M "
            f"({overall_pass_pct:.1f}%) · Soft-Filtered Clones: *{tot_soft:,}*"
        ),
        "",
    ]

    for m in libs:
        parts = [
            f"*{m['soft_filtered']:,}* soft ({m['strict_filtered']:,} strict)",
            f"*{m['passing_reads']/1e6:.2f}M* pass ({m['pass_rate']*100:.1f}%)",
        ]
        if m["top50_frac"] is not None:
            parts.append(f"Top-50% usable: *{m['top50_frac']*100:.1f}%*")
        if m["single_aa"]:
            parts.append(f"1-AA: *{m['single_aa']:,}*")
        if m["aa_subs"]:
            parts.append(f"AA subs: *{m['aa_subs']:,}*")
        warn_str = f" :warning: {'; '.join(m['warnings'])}" if m["warnings"] else ""
        mode_bit = f" [{m['cluster_mode']}]" if m["cluster_mode"] else ""
        lines.append(f"  • `{m['title']}`{mode_bit}: " + " · ".join(parts) + warn_str)

    lines.append("")
    if cluster_path:
        eff_output_path = cluster_path
    elif len(libs) == 1:
        eff_output_path = libs[0]["cluster_dir"]
    else:
        eff_output_path = str(Path(paths[0]).resolve())

    lines.append(f"Outputs: `{eff_output_path}`")
    rsync_cmd = (
        format_rsync_command(eff_output_path, host=eff_host)
        if include_rsync and (explicit_host or _is_cluster_path(eff_output_path))
        else None
    )
    if rsync_cmd:
        lines.append("```")
        lines.append(rsync_cmd)
        lines.append("```")
        if "@" not in eff_host:
            lines.append(
                f"_Tip: prefix `<netid>@` before `{eff_host}` if your local username differs from your UW NetID._"
            )

    return "\n".join(lines).strip(), libs


_IMG_B64_RE = re.compile(
    r"<h[23]>([^<]+)</h[23]>\s*<img\s+src=['\"]data:image/png;base64,([A-Za-z0-9+/=]+)['\"]",
    re.IGNORECASE,
)


def build_subassembly_qc_pdf(
    paths: list[Path],
    output_pdf: Path,
    *,
    run_label: str | None = None,
) -> Path | None:
    """Compile a Slack-previewable multi-page QC PDF from `qc/summary.json` and `qc/qc_report.html`.

    Pure Matplotlib (`PdfPages`) — imported lazily so non-QC CLI paths stay instant.
    """
    _, libs = build_subassembly_slack_message(paths, run_label=run_label)
    if not libs:
        return None

    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.image as mpimg
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    output_pdf.parent.mkdir(parents=True, exist_ok=True)
    title_label = run_label or (libs[0]["title"] if len(libs) == 1 else f"{len(libs)} Libraries")

    with PdfPages(output_pdf) as pdf:
        # Page 1: Compact scorecard table across all libraries
        fig, ax = plt.subplots(figsize=(11, 8.5))
        ax.axis("off")
        ax.text(
            0.02, 0.96, f"subassembly-lite QC Summary — {title_label}",
            fontsize=15, fontweight="bold", color="#1a365d", va="top",
        )
        tot_pass = sum(m["passing_reads"] for m in libs)
        tot_soft = sum(m["soft_filtered"] for m in libs)
        ax.text(
            0.02, 0.92,
            f"Libraries: {len(libs)}   |   Total passing reads: {tot_pass:,}   |   Total soft-filtered clones: {tot_soft:,}",
            fontsize=9.5, color="#4a5568", va="top",
        )

        col_labels = ["Library", "Mode", "Passing Reads", "Soft / Strict", "Top-50% Usable", "1-AA Clones", "AA Subs", "Notes"]
        table_rows = []
        for m in libs:
            top50_s = f"{m['top50_frac']*100:.1f}%" if m["top50_frac"] is not None else "n/a"
            note = "; ".join(m["warnings"]) if m["warnings"] else "OK"
            table_rows.append([
                m["title"],
                m["cluster_mode"] or "n/a",
                f"{m['passing_reads']/1e6:.2f}M ({m['pass_rate']*100:.0f}%)",
                f"{m['soft_filtered']:,} / {m['strict_filtered']:,}",
                top50_s,
                f"{m['single_aa']:,}",
                f"{m['aa_subs']:,}",
                note,
            ])

        tbl = ax.table(
            cellText=table_rows,
            colLabels=col_labels,
            loc="upper center",
            bbox=[
                0.01,
                max(0.08, 0.85 - 0.08 * (len(table_rows) + 1)),
                0.98,
                min(0.77, 0.08 * (len(table_rows) + 1)),
            ],
            colWidths=[0.26, 0.08, 0.14, 0.14, 0.10, 0.08, 0.08, 0.12],
        )
        tbl.auto_set_font_size(False)
        tbl.set_fontsize(7.3)
        for (row_i, col_i), cell in tbl.get_celld().items():
            cell.set_edgecolor("#cbd5e0")
            if row_i == 0:
                cell.set_facecolor("#1a365d")
                cell.set_text_props(color="white", fontweight="bold")
            else:
                cell.set_facecolor("#f7fafc" if row_i % 2 == 0 else "white")
                cell.set_text_props(ha="left" if col_i in (0, 1, 7) else "right")
        pdf.savefig(fig, bbox_inches="tight")
        plt.close(fig)

        # Subsequent pages: 2x2 grid of embedded PNG QC plots per library from qc_report.html
        for m in libs:
            qc_html: Path = m["qc_html"]
            if not qc_html.is_file():
                continue
            raw_html = qc_html.read_text(encoding="utf-8", errors="replace")
            matches = _IMG_B64_RE.findall(raw_html)
            if not matches:
                continue

            for start in range(0, len(matches), 4):
                batch = matches[start : start + 4]
                nrows = 1 if len(batch) <= 2 else 2
                ncols = 1 if len(batch) == 1 else 2
                fig, axes = plt.subplots(nrows, ncols, figsize=(11, 8.5), squeeze=False)
                page_suffix = f" (part {start // 4 + 1})" if len(matches) > 4 else ""
                fig.suptitle(
                    f"{m['title']}{page_suffix}",
                    fontsize=12, fontweight="bold", color="#1a365d", y=0.98,
                )
                for idx_ax, ax_p in enumerate(axes.ravel()):
                    ax_p.axis("off")
                    if idx_ax < len(batch):
                        plot_title, b64_data = batch[idx_ax]
                        img = mpimg.imread(io.BytesIO(base64.b64decode(b64_data)), format="png")
                        ax_p.imshow(img)
                        ax_p.set_title(html_lib.unescape(plot_title), fontsize=9.5, color="#2d3748", pad=4)
                fig.tight_layout(rect=[0, 0, 1, 0.95])
                pdf.savefig(fig)
                plt.close(fig)

    return output_pdf


def post_subassembly_slack(
    paths: list[Path],
    *,
    token: str,
    channel: str = DEFAULT_CHANNEL,
    run_label: str | None = None,
    cluster_path: str | None = None,
    include_qc_pdf: bool = True,
    qc_pdf_path: Path | None = None,
    extra_attachments: list[Path] | None = None,
    mention_channel: bool = True,
    include_rsync: bool = True,
    rsync_host: str | None = None,
    dry_run: bool = False,
) -> dict[str, Any]:
    """Preview (dry_run=True) or post subassembly-lite summary + native QC PDF to #ngs_sequencing."""
    message, libs = build_subassembly_slack_message(
        paths,
        run_label=run_label,
        cluster_path=cluster_path,
        mention_channel=mention_channel,
        include_rsync=include_rsync,
        rsync_host=rsync_host,
    )

    attachments: list[Path] = []
    if include_qc_pdf:
        safe_label = re.sub(r"[^A-Za-z0-9._-]+", "_", (run_label or libs[0]["title"]).strip())
        default_dir = Path(libs[0]["cluster_dir"]) / "qc"
        target_pdf = qc_pdf_path or (default_dir / f"{safe_label}_qc_summary.pdf")
        built = build_subassembly_qc_pdf(paths, target_pdf, run_label=run_label)
        if built is not None:
            attachments.append(built)

    for extra in extra_attachments or []:
        ep = Path(extra)
        if not ep.is_file():
            raise FileNotFoundError(f"Attachment not found: {ep}")
        attachments.append(ep)

    if dry_run:
        return {
            "dry_run": True,
            "channel": channel,
            "libraries": [m["title"] for m in libs],
            "message": message,
            "attachments": [str(a) for a in attachments],
        }

    channel_id = resolve_channel_id(channel, token)
    post_resp = _slack_json_call(
        "chat.postMessage",
        token,
        {"channel": channel_id, "text": message, "mrkdwn": True},
        http_method="POST",
    )
    ts = str(post_resp.get("ts", ""))

    uploaded: list[dict[str, Any]] = []
    for att in attachments:
        up = _upload_file_v2(att, token=token, channel_id=channel_id, title=att.name, thread_ts=ts or None)
        uploaded.append({"file": str(att), "ok": bool(up.get("ok"))})

    return {
        "dry_run": False,
        "channel": channel,
        "channel_id": channel_id,
        "ts": ts,
        "libraries": [m["title"] for m in libs],
        "message": message,
        "attachments": uploaded,
    }
