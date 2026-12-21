"""Configuration, parameter-file, and sample-sheet parsing for subassembly-lite."""

from __future__ import annotations

import csv
import dataclasses
import datetime
import os
import re
from pathlib import Path
from typing import Mapping

import yaml

from subassembly_lite.read_io import strip_read_suffix

# FowlerLab / pacybara_prep defaults (Revio / DeepConsensus)
REVIO_DEFAULTS: dict[str, object] = {
    "barcode": "NNNNNNNNNNNNNNNN",
    "maxqdrops": 4,
    "minbcq": 32,
    "minjaccard": 0.2,
    "minmatches": 1,
    "maxdiff": 1,
    "minqual": 27,
    "clustermode": "uptag",
}

PARAMETER_KEYS = (
    "barcode",
    "maxqdrops",
    "minbcq",
    "minjaccard",
    "minmatches",
    "maxdiff",
    "minqual",
    "clustermode",
)

REQUIRED_SHEET_COLUMNS = (
    "gene",
    "assay",
    "fragment",
    "fiveprime",
    "target",
    "threeprime",
    "fastq",
)

CLUSTER_MODES = ("uptag", "downtag", "virtual")
_IUPAC_RX = re.compile(r"^[ACGTURYSWKMBDHVNacgturyswkmbdhvn]+$")


@dataclasses.dataclass(frozen=True)
class RunConfig:
    """Validated configuration for a single Pacybara library run."""

    title: str
    infastq: Path
    workspace: Path
    amplicon_name: str
    amplicon_seq: str  # uppercase, with barcode motif(s) intact
    barcode: str  # uppercase degeneracy motif (e.g. NNNNNNNNNNNNNNNN or SWSW...)
    orf_start: int  # 1-based inclusive start in amplicon_seq
    orf_end: int  # 1-based inclusive end in amplicon_seq
    max_qdrops: int = 4
    min_bcq: int = 32
    min_jaccard: float = 0.2
    min_matches: int = 1
    max_diff: int = 1
    min_qual: int = 27
    cluster_mode: str = "uptag"
    min_cluster_size: int = 2
    softfilter_min_ratio: float = 0.666
    auto_qual: bool = False
    full_amplicon: bool = False
    canonical_check_note: str = ""

    def __post_init__(self) -> None:
        if self.cluster_mode not in CLUSTER_MODES:
            raise ValueError(
                f"cluster_mode must be one of {CLUSTER_MODES}, got {self.cluster_mode!r}"
            )
        if not (0.0 < self.min_jaccard <= 1.0):
            raise ValueError(f"min_jaccard must be in (0, 1], got {self.min_jaccard}")
        if self.min_matches < 1:
            raise ValueError(f"min_matches must be >= 1, got {self.min_matches}")
        if not (0 <= self.max_diff <= 3):
            raise ValueError(f"max_diff must be between 0 and 3, got {self.max_diff}")
        if self.orf_start < 1 or self.orf_end > len(self.amplicon_seq) or self.orf_start > self.orf_end:
            raise ValueError(
                f"Invalid ORF range {self.orf_start}..{self.orf_end} for amplicon length {len(self.amplicon_seq)}"
            )
        if (self.orf_end - self.orf_start + 1) % 3 != 0:
            raise ValueError(
                f"ORF length ({self.orf_end - self.orf_start + 1}) is not divisible by 3"
            )
        bc_pos = self.barcode_positions_1based
        if len(bc_pos) not in (1, 2):
            raise ValueError(
                f"Amplicon must contain barcode motif {self.barcode!r} once or twice, found {len(bc_pos)}"
            )
        if self.cluster_mode == "downtag" and len(bc_pos) < 2:
            raise ValueError("cluster_mode='downtag' requested but amplicon only contains one barcode")

    @property
    def bc_len(self) -> int:
        return len(self.barcode)

    @property
    def barcode_positions_1based(self) -> tuple[int, ...]:
        """1-based start positions of all non-overlapping barcode motif occurrences."""
        seq = self.amplicon_seq.upper()
        bc = self.barcode.upper()
        positions: list[int] = []
        start = 0
        while True:
            idx = seq.find(bc, start)
            if idx == -1:
                break
            positions.append(idx + 1)
            start = idx + len(bc)
        return tuple(positions)

    @property
    def ref_nobc(self) -> str:
        """Amplicon reference sequence with all barcode motifs excised."""
        return self.amplicon_seq.upper().replace(self.barcode.upper(), "")

    @property
    def barcode_positions_nobc_0based(self) -> tuple[int, ...]:
        """0-based insertion indices in ref_nobc where each excised barcode belongs."""
        bc_len = self.bc_len
        return tuple(
            (pos1 - 1) - i * bc_len
            for i, pos1 in enumerate(self.barcode_positions_1based)
        )

    @property
    def orf_start_nobc_0based(self) -> int:
        """0-based inclusive ORF start in ref_nobc."""
        n_before = sum(1 for p in self.barcode_positions_1based if p < self.orf_start)
        return (self.orf_start - 1) - n_before * self.bc_len

    @property
    def orf_end_nobc_0based_excl(self) -> int:
        """0-based exclusive ORF end in ref_nobc."""
        n_before = sum(1 for p in self.barcode_positions_1based if p < self.orf_start)
        return self.orf_end - n_before * self.bc_len

    @property
    def orf_seq(self) -> str:
        """Uppercase coding sequence (from original amplicon)."""
        return self.amplicon_seq[self.orf_start - 1 : self.orf_end].upper()

    @property
    def out_prefix(self) -> str:
        return strip_read_suffix(self.infastq.name)


def _expand_path(raw: str, base_dir: Path | None = None) -> Path:
    expanded = os.path.expandvars(os.path.expanduser(raw.strip().strip('"').strip("'")))
    p = Path(expanded)
    if not p.is_absolute() and base_dir is not None:
        p = base_dir / p
    return p.resolve()


def parse_parameter_file(
    param_path: str | os.PathLike[str],
    *,
    fastq_override: str | os.PathLike[str] | None = None,
    workspace_override: str | os.PathLike[str] | None = None,
    cluster_mode_override: str | None = None,
    auto_qual: bool = False,
) -> RunConfig:
    """Parse a classic Pacybara parameter sheet without executing bash."""
    path = Path(param_path)
    lines = path.read_text(encoding="utf-8").splitlines()

    def _extract_section(name: str) -> list[str]:
        begin_idx = end_idx = None
        for idx, line in enumerate(lines):
            stripped = line.strip()
            if stripped == f"#BEGIN {name}":
                begin_idx = idx
            elif stripped == f"#END {name}":
                end_idx = idx
                break
        if begin_idx is None or end_idx is None or end_idx <= begin_idx:
            raise ValueError(f"Could not find #BEGIN/#END {name} section in {path}")
        return lines[begin_idx + 1 : end_idx]

    arg_lines = _extract_section("ARGUMENTS")
    args: dict[str, str] = {}
    for line in arg_lines:
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        if "=" not in stripped:
            continue
        key, val = stripped.split("=", 1)
        key = key.strip().upper()
        # Strip inline comments only outside quotes
        val = val.strip()
        if (val.startswith('"') and val.endswith('"')) or (val.startswith("'") and val.endswith("'")):
            val = val[1:-1]
        args[key] = val

    seq_lines = _extract_section("AMPLICON SEQUENCE")
    header = "amplicon"
    seq_parts: list[str] = []
    for line in seq_lines:
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith(">"):
            header = stripped[1:].strip()
        else:
            seq_parts.append(re.sub(r"\s+", "", stripped))
    amplicon_seq = "".join(seq_parts).upper()
    if not amplicon_seq or not _IUPAC_RX.match(amplicon_seq):
        raise ValueError(f"Invalid or empty amplicon sequence in {path}")

    required = ("INFASTQ", "WORKSPACE", "BARCODE", "ORFSTART", "ORFEND")
    for req in required:
        if req not in args and not (req == "INFASTQ" and fastq_override) and not (req == "WORKSPACE" and workspace_override):
            raise ValueError(f"Missing required parameter {req} in {path}")

    infastq = Path(fastq_override).resolve() if fastq_override else _expand_path(args["INFASTQ"], path.parent)
    workspace = (
        Path(workspace_override).resolve()
        if workspace_override
        else _expand_path(args["WORKSPACE"], Path.cwd())
    )

    canonical_check_note = ""
    for line in lines:
        stripped = line.strip()
        if stripped.startswith("#") and "MANE_SELECT_CHECK=" in stripped:
            canonical_check_note = stripped.lstrip("#").strip()
            break

    return RunConfig(
        title=args.get("TITLE", path.stem),
        infastq=infastq,
        workspace=workspace,
        amplicon_name=header,
        amplicon_seq=amplicon_seq,
        barcode=args["BARCODE"].upper(),
        orf_start=int(args["ORFSTART"]),
        orf_end=int(args["ORFEND"]),
        max_qdrops=int(args.get("MAXQDROPS", 5)),
        min_bcq=int(args.get("MINBCQ", 32)),
        min_jaccard=float(args.get("MINJACCARD", 0.2)),
        min_matches=int(args.get("MINMATCHES", 1)),
        max_diff=int(args.get("MAXDIFF", 1)),
        min_qual=int(args.get("MINQUAL", 27)),
        cluster_mode=(cluster_mode_override or args.get("CLUSTERMODE", "uptag")).lower(),
        auto_qual=auto_qual,
        canonical_check_note=canonical_check_note,
    )


def parse_sample_sheet(
    sheet_path: str | os.PathLike[str],
    *,
    output_dir: str | os.PathLike[str],
    data_dir: str | os.PathLike[str] | None = None,
    defaults_yaml: str | os.PathLike[str] | None = None,
    defaults_override: Mapping[str, object] | None = None,
    run_date: str | None = None,
    auto_qual: bool = False,
) -> list[RunConfig]:
    """Parse a FowlerLab/pacybara_prep CSV sample sheet into RunConfig objects."""
    defaults: dict[str, object] = dict(REVIO_DEFAULTS)
    if defaults_yaml is not None:
        loaded = yaml.safe_load(Path(defaults_yaml).read_text(encoding="utf-8")) or {}
        if "pacybara_defaults" in loaded and isinstance(loaded["pacybara_defaults"], Mapping):
            defaults.update(loaded["pacybara_defaults"])
        else:
            for k in PARAMETER_KEYS:
                if k in loaded:
                    defaults[k] = loaded[k]
    if defaults_override:
        for k, v in defaults_override.items():
            if v is not None:
                defaults[k.lower()] = v

    date_str = run_date or datetime.date.today().strftime("%Y%m%d")
    out_root = Path(output_dir).resolve()
    data_root = Path(data_dir).resolve() if data_dir else Path(sheet_path).resolve().parent

    configs: list[RunConfig] = []
    errors: list[str] = []
    seen_titles: set[str] = set()

    with open(sheet_path, newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        cols = [c.strip() for c in (reader.fieldnames or [])]
        missing = [c for c in REQUIRED_SHEET_COLUMNS if c not in cols]
        if missing:
            raise ValueError(f"Sample sheet {sheet_path} missing required columns: {', '.join(missing)}")

        for row_num, raw_row in enumerate(reader, start=2):
            row = {(k or "").strip(): (v or "").strip() for k, v in raw_row.items()}
            try:
                gene = row["gene"]
                assay = row["assay"]
                fragment = row["fragment"]
                fiveprime = row["fiveprime"].upper()
                target = row["target"].upper()
                threeprime = row["threeprime"].upper()
                fq_raw = row["fastq"]
                if not all((gene, assay, fragment, fiveprime, target, threeprime, fq_raw)):
                    raise ValueError("One or more required columns are empty")

                amplicon = f"{fiveprime}{target}{threeprime}"
                if not _IUPAC_RX.match(amplicon):
                    raise ValueError("Amplicon sequence contains invalid characters")

                name = f"{gene}_{assay}_{fragment}"
                title = f"{date_str}_{name}"
                if title in seen_titles:
                    raise ValueError(f"Duplicate library title {title}")
                seen_titles.add(title)

                def _get(key: str) -> object:
                    v = row.get(key, "")
                    return v if v != "" else defaults[key]

                fq_path = _expand_path(fq_raw, data_root)
                cfg = RunConfig(
                    title=title,
                    infastq=fq_path,
                    workspace=out_root / title,
                    amplicon_name=name,
                    amplicon_seq=amplicon,
                    barcode=str(_get("barcode")).upper(),
                    orf_start=len(fiveprime) + 1,
                    orf_end=len(fiveprime) + len(target),
                    max_qdrops=int(_get("maxqdrops")),
                    min_bcq=int(_get("minbcq")),
                    min_jaccard=float(_get("minjaccard")),
                    min_matches=int(_get("minmatches")),
                    max_diff=int(_get("maxdiff")),
                    min_qual=int(_get("minqual")),
                    cluster_mode=str(_get("clustermode")).lower(),
                    auto_qual=auto_qual,
                )
                configs.append(cfg)
            except Exception as exc:
                errors.append(f"row {row_num} ({row.get('gene') or '?'}): {exc}")

    if errors:
        raise ValueError("Invalid sample sheet:\n" + "\n".join(f"  - {e}" for e in errors))
    if not configs:
        raise ValueError(f"Sample sheet {sheet_path} has no data rows")
    return configs
