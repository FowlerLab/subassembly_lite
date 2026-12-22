"""Command-line interface for subassembly-lite."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import click

from subassembly_lite import __version__
from subassembly_lite.align_extract import calibrate_quality_thresholds
from subassembly_lite.config import parse_parameter_file, parse_sample_sheet
from subassembly_lite.pipeline import run_library
from subassembly_lite.probe import probe_fastq
from subassembly_lite.provenance import build_subassembly_catalog
from subassembly_lite.slack import (
    DEFAULT_CHANNEL,
    DEFAULT_RSYNC_HOST,
    post_subassembly_slack,
    resolve_slack_channel,
    resolve_slack_token,
    slack_setup_instructions,
)


@click.group()
@click.version_option(__version__, prog_name="subassembly-lite")
def main() -> None:
    """Fast, cross-platform, automated Pacybara long-read barcode clustering pipeline."""


@main.command("run")
@click.argument("parameter_file", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--fastq", type=click.Path(exists=True, dir_okay=False, path_type=Path), default=None,
              help="Override INFASTQ from the parameter file (.fastq.gz, .fastq, or .bam).")
@click.option("--workspace", type=click.Path(file_okay=False, path_type=Path), default=None,
              help="Override WORKSPACE output directory.")
@click.option("--cluster-mode", type=click.Choice(["uptag", "downtag", "virtual"]), default=None,
              help="Override CLUSTERMODE.")
@click.option("-c", "--cpus", type=int, default=None, help="Number of worker processes (default: CPU count - 1).")
@click.option("--auto-qual", is_flag=True, help="Auto-calibrate MINBCQ and MINQUAL from read Q-score distribution.")
@click.option("--max-reads", type=int, default=None, help="Process only the first N reads (for quick tests).")
@click.option("--omit-read-ids", is_flag=True, help="Omit read IDs from output CSVs to reduce RAM/disk on 10M+ Revio runs.")
@click.option("--full-amplicon", is_flag=True, help="Align full plasmid/amplicon instead of active [barcode..ORF] window.")
@click.option("--keep-extract", is_flag=True, help="Also write genoExtract.csv.gz intermediate file.")
@click.option("--skip-qc", is_flag=True, help="Skip generating QC PDFs and HTML report.")
def run_cmd(
    parameter_file: Path,
    fastq: Path | None,
    workspace: Path | None,
    cluster_mode: str | None,
    cpus: int | None,
    auto_qual: bool,
    max_reads: int | None,
    omit_read_ids: bool,
    full_amplicon: bool,
    keep_extract: bool,
    skip_qc: bool,
) -> None:
    """Run subassembly-lite on a single classic Pacybara parameter sheet."""
    import dataclasses
    cfg = parse_parameter_file(
        parameter_file,
        fastq_override=fastq,
        workspace_override=workspace,
        cluster_mode_override=cluster_mode,
        auto_qual=auto_qual,
    )
    if full_amplicon:
        cfg = dataclasses.replace(cfg, full_amplicon=True)
    run_library(
        cfg,
        workers=cpus,
        max_reads=max_reads,
        store_read_ids=not omit_read_ids,
        keep_extract_files=keep_extract,
        skip_qc=skip_qc,
    )


@main.command("batch")
@click.argument("sample_sheet", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("-o", "--output-dir", required=True, type=click.Path(file_okay=False, path_type=Path),
              help="Root output directory (one subfolder per library TITLE).")
@click.option("-d", "--data-dir", type=click.Path(exists=True, file_okay=False, path_type=Path), default=None,
              help="Base directory for relative FASTQ paths in the sample sheet.")
@click.option("--defaults", "defaults_yaml", type=click.Path(exists=True, dir_okay=False, path_type=Path), default=None,
              help="YAML file of default Pacybara parameters (compatible with pacbio-pipeline-nf params.yaml).")
@click.option("--run-date", type=str, default=None, help="YYYYMMDD prefix for output titles (default: today).")
@click.option("-c", "--cpus", type=int, default=None, help="Number of worker processes per library.")
@click.option("--auto-qual", is_flag=True, help="Auto-calibrate MINBCQ/MINQUAL per library from read Q-scores.")
@click.option("--resume", is_flag=True, help="Skip libraries that already have clusters_transl_softfilter.csv.gz.")
@click.option("--omit-read-ids", is_flag=True, help="Omit read IDs from output CSVs to save RAM/disk.")
def batch_cmd(
    sample_sheet: Path,
    output_dir: Path,
    data_dir: Path | None,
    defaults_yaml: Path | None,
    run_date: str | None,
    cpus: int | None,
    auto_qual: bool,
    resume: bool,
    omit_read_ids: bool,
) -> None:
    """Run subassembly-lite across all libraries in a FowlerLab/pacybara_prep CSV sample sheet."""
    configs = parse_sample_sheet(
        sample_sheet,
        output_dir=output_dir,
        data_dir=data_dir,
        defaults_yaml=defaults_yaml,
        run_date=run_date,
        auto_qual=auto_qual,
    )
    click.echo(f"Validated sample sheet: {len(configs)} libraries queued.")
    failed: list[tuple[str, str]] = []
    for idx, cfg in enumerate(configs, start=1):
        done_marker = cfg.workspace / f"{cfg.out_prefix}_clustering" / "clusters_transl_softfilter.csv.gz"
        if resume and done_marker.exists():
            click.echo(f"[{idx}/{len(configs)}] Skipping {cfg.title} (already completed).")
            continue
        click.echo(f"\n[{idx}/{len(configs)}] Starting {cfg.title}...")
        try:
            run_library(cfg, workers=cpus, store_read_ids=not omit_read_ids)
        except Exception as exc:
            click.echo(f"WARNING: Library {cfg.title} failed: {exc}", err=True)
            failed.append((cfg.title, str(exc)))

    if failed:
        click.echo(f"\nBatch finished with {len(failed)} failure(s):", err=True)
        for title, err in failed:
            click.echo(f"  - {title}: {err}", err=True)
        sys.exit(1)
    click.echo(f"\nAll {len(configs)} libraries completed successfully!")


@main.command("inspect")
@click.argument("parameter_file", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--fastq", type=click.Path(exists=True, dir_okay=False, path_type=Path), default=None)
@click.option("--sample-reads", type=int, default=5000, help="Number of reads to sample.")
def inspect_cmd(parameter_file: Path, fastq: Path | None, sample_reads: int) -> None:
    """Inspect Q-score distributions on a sample of reads to recommend MINBCQ / MINQUAL."""
    cfg = parse_parameter_file(parameter_file, fastq_override=fastq, auto_qual=True)
    med_q, rec_bcq, rec_qual, pcts = calibrate_quality_thresholds(cfg, sample_reads=sample_reads)
    report = {
        "title": cfg.title,
        "sampled_reads": sample_reads,
        "median_barcode_base_q": med_q,
        "recommended_min_bcq": rec_bcq,
        "recommended_min_qual": rec_qual,
        "percentiles": pcts,
    }
    click.echo(json.dumps(report, indent=2))


@main.command("probe")
@click.argument("fastq", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--gene", type=str, default=None,
              help="Human gene symbol to auto-fetch Ensembl MANE Select protein sequence (requires internet; checks WT vs MANE Select).")
@click.option("--protein-seq", type=str, default=None, help="Canonical target protein amino acid sequence (offline).")
@click.option("--protein-fasta", type=click.Path(exists=True, dir_okay=False, path_type=Path), default=None,
              help="FASTA file containing canonical target protein amino acid sequence (offline).")
@click.option("--ref-label", type=str, default=None,
              help="Optional reference transcript label (e.g. 'MANE Select ENST00000396373 / NM_001987.5') for offline probes.")
@click.option("--write-consensus", type=click.Path(dir_okay=False, path_type=Path), default=None,
              help="Write polished consensus amplicon (with barcode motifs) to FASTA.")
@click.option("--write-params", type=click.Path(dir_okay=False, path_type=Path), default=None,
              help="Write a draft pacybara_parameters.txt (requires --gene, --protein-seq, or --protein-fasta).")
@click.option("--title", type=str, default=None, help="Library title for written FASTA / parameters file.")
@click.option("--workspace", type=click.Path(file_okay=False, path_type=Path), default=None,
              help="Workspace directory to embed in written parameters file.")
@click.option("--cluster-mode", type=click.Choice(["uptag", "downtag", "virtual"]), default=None,
              help="Override inferred CLUSTERMODE when writing parameters.")
@click.option("--scan-reads", type=int, default=250_000, help="Max reads to scan for length-mode histogram.")
@click.option("--sample-reads", type=int, default=1200, help="Modal-length reads to sample for consensus pileup.")
def probe_cmd(
    fastq: Path,
    gene: str | None,
    protein_seq: str | None,
    protein_fasta: Path | None,
    ref_label: str | None,
    write_consensus: Path | None,
    write_params: Path | None,
    title: str | None,
    workspace: Path | None,
    cluster_mode: str | None,
    scan_reads: int,
    sample_reads: int,
) -> None:
    """De novo probe a FASTQ/BAM to discover amplicon consensus, barcode(s), ORF coordinates, and MANE Select WT check."""
    report = probe_fastq(
        fastq,
        gene=gene,
        protein_seq=protein_seq,
        protein_fasta=protein_fasta,
        ref_label=ref_label,
        scan_reads=scan_reads,
        sample_reads=sample_reads,
        write_consensus=write_consensus,
        write_parameters=write_params,
        title=title,
        workspace=workspace,
        cluster_mode=cluster_mode,
    )
    click.echo(json.dumps(report, indent=2))


@main.command("notify-slack")
@click.argument("paths", nargs=-1, required=True, type=click.Path(exists=True, path_type=Path))
@click.option("--channel", type=str, default=None, help=f"Target Slack channel name or ID (default: {DEFAULT_CHANNEL}).")
@click.option("--run-label", type=str, default=None, help="Short run header label (e.g. 20261218_PacBio).")
@click.option("--cluster-path", type=str, default=None, help="Cluster output path to display when posting from a local staged copy.")
@click.option("--attach", "attachments", multiple=True, type=click.Path(exists=True, dir_okay=False, path_type=Path), help="Additional PDF/PNG file(s) to attach (repeatable).")
@click.option("--no-qc-pdf", is_flag=True, help="Skip compiling and attaching the multi-page QC summary PDF.")
@click.option("--qc-pdf-out", type=click.Path(path_type=Path), default=None, help="Explicit output path for the compiled QC summary PDF.")
@click.option("--no-channel-mention", is_flag=True, help="Do not prefix the message with @channel (<!channel>).")
@click.option("--rsync-host", type=str, default=None, help=f"SSH host for copy-pasteable rsync download commands (default: {DEFAULT_RSYNC_HOST}).")
@click.option("--no-rsync", is_flag=True, help="Omit copy-pasteable rsync download command from the Slack summary.")
@click.option("--token", type=str, default=None, help="Slack bot token (`xoxb-...`); prefer ~/.config/fowlerlab/slack_bot_token or ~/.config/seqtoscore/slack_bot_token.")
@click.option("--send", is_flag=True, help="Actually post to Slack (default is safe dry-run preview).")
def notify_slack_cmd(
    paths: tuple[Path, ...],
    channel: str | None,
    run_label: str | None,
    cluster_path: str | None,
    attachments: tuple[Path, ...],
    no_qc_pdf: bool,
    qc_pdf_out: Path | None,
    no_channel_mention: bool,
    rsync_host: str | None,
    no_rsync: bool,
    token: str | None,
    send: bool,
) -> None:
    """Preview (dry-run) or post subassembly-lite summary + native QC PDF to #ngs_sequencing."""
    eff_channel = resolve_slack_channel(channel)
    eff_token = resolve_slack_token(token)

    if send and not eff_token:
        click.echo(slack_setup_instructions(eff_channel), err=True)
        sys.exit(2)

    res = post_subassembly_slack(
        list(paths),
        token=eff_token or "DRY_RUN",
        channel=eff_channel,
        run_label=run_label,
        cluster_path=cluster_path,
        include_qc_pdf=not no_qc_pdf,
        qc_pdf_path=qc_pdf_out,
        extra_attachments=list(attachments),
        mention_channel=not no_channel_mention,
        include_rsync=not no_rsync,
        rsync_host=rsync_host,
        dry_run=not send,
    )
    click.echo(json.dumps(res, indent=2))


@main.command("catalog")
@click.argument("subassembly_root", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option(
    "-o",
    "--output-dir",
    type=click.Path(file_okay=False, path_type=Path),
    default=None,
    help="Output directory for subassemblies.tsv and subassemblies.html (default: SUBASSEMBLY_ROOT).",
)
def catalog_cmd(subassembly_root: Path, output_dir: Path | None) -> None:
    """Scan SUBASSEMBLY_ROOT for subassembly-lite qc/summary.json files and emit subassemblies.tsv + subassemblies.html."""
    res = build_subassembly_catalog(subassembly_root, output_dir=output_dir)
    click.echo(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
