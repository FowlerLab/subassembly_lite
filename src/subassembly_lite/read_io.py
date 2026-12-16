"""Unified fast streaming I/O for PacBio HiFi/Revio FASTQ, FASTQ.GZ, and BAM files.

Supports both unaligned PacBio `.hifi_reads.bam` and aligned `.bam` files directly via
C-accelerated BGZF decompression (`isal.igzip`) + vectorized NumPy nibble decoding —
zero `samtools`, `pysam`, or external CLI dependencies.
"""

from __future__ import annotations

import gzip
import struct
from pathlib import Path
from typing import Iterator

import numpy as np

try:
    from isal import igzip as fast_gzip
except ImportError:  # pragma: no cover
    fast_gzip = gzip  # type: ignore[assignment]

_BAM_NT = b"=ACMGRSVTWYHKDBN"
_BAM_LUT = np.array([(_BAM_NT[b >> 4], _BAM_NT[b & 0xF]) for b in range(256)], dtype=np.uint8)
_RC_TRANS = bytes.maketrans(b"ACGTacgt=MRSVWYHKDBN", b"TGCAtgca=KYBSWRDMHVN")

READ_SUFFIXES = (".fastq.gz", ".fq.gz", ".fastq", ".fq", ".bam")


def strip_read_suffix(name: str) -> str:
    """Strip standard FASTQ / FASTQ.GZ / BAM extensions from a filename."""
    lower = name.lower()
    for suffix in READ_SUFFIXES:
        if lower.endswith(suffix):
            return name[: -len(suffix)]
    return Path(name).stem


def is_bam_file(path: Path) -> bool:
    """Return True if path is a BAM file (by .bam extension or BAM\\x01 magic header)."""
    if path.name.lower().endswith(".bam"):
        return True
    try:
        with open(path, "rb") as raw:
            sig = raw.read(2)
        if sig == b"\x1f\x8b":
            with fast_gzip.open(path, "rb") as gz:
                return gz.read(4) == b"BAM\x01"
    except OSError:
        return False
    return False


def _read_exact(fh, n: int) -> bytes:
    """Read exactly n bytes (handling short reads from compressed streams)."""
    buf = fh.read(n)
    if not buf or len(buf) == n:
        return buf
    chunks = [buf]
    rem = n - len(buf)
    while rem > 0:
        part = fh.read(rem)
        if not part:
            break
        chunks.append(part)
        rem -= len(part)
    return b"".join(chunks)


def _skip_bam_header(fh) -> None:
    magic = _read_exact(fh, 4)
    if magic != b"BAM\x01":
        raise ValueError(f"Invalid BAM magic header: {magic!r}")
    l_text = struct.unpack("<i", _read_exact(fh, 4))[0]
    if l_text > 0:
        _read_exact(fh, l_text)
    n_ref = struct.unpack("<i", _read_exact(fh, 4))[0]
    for _ in range(n_ref):
        l_name = struct.unpack("<i", _read_exact(fh, 4))[0]
        _read_exact(fh, l_name + 4)  # name (NUL-terminated) + l_ref (int32)


def _iter_bam_reads(
    bam_path: Path,
    max_reads: int | None = None,
) -> Iterator[tuple[str, str, str]]:
    """Stream primary/unmapped reads (rid, seq, qual) directly from a BAM file."""
    seen = 0
    with fast_gzip.open(bam_path, "rb") as fh:
        _skip_bam_header(fh)
        while True:
            hdr = _read_exact(fh, 4)
            if len(hdr) < 4:
                break
            bsz = struct.unpack("<i", hdr)[0]
            rec = _read_exact(fh, bsz)
            if len(rec) < 32:
                break
            _ref_id, _pos, l_rn, _mq, _bin, n_cig, flag, l_seq = struct.unpack_from("<iiBBHHHi", rec, 0)
            # Skip secondary (0x100) and supplementary (0x800) alignments so every read appears once
            if flag & 0x900:
                continue
            if l_seq <= 0:
                continue

            qname = rec[32 : 32 + l_rn - 1].decode("ascii", errors="replace")
            off = 32 + l_rn + n_cig * 4
            n_packed = (l_seq + 1) >> 1
            seq_packed = np.frombuffer(rec, dtype=np.uint8, count=n_packed, offset=off)
            seq_b = _BAM_LUT[seq_packed].reshape(-1)[:l_seq].tobytes()

            qual_off = off + n_packed
            qual_raw = np.frombuffer(rec, dtype=np.uint8, count=l_seq, offset=qual_off)
            if qual_raw[0] == 0xFF and bool(np.all(qual_raw == 0xFF)):
                qual_b = b"!" * l_seq
            else:
                qual_b = (qual_raw + 33).tobytes()

            if flag & 0x10:  # Restore original sequenced orientation for reverse-aligned reads
                seq_b = seq_b.translate(_RC_TRANS)[::-1]
                qual_b = qual_b[::-1]

            yield (qname, seq_b.decode("ascii"), qual_b.decode("ascii"))
            seen += 1
            if max_reads is not None and seen >= max_reads:
                break


def _iter_fastq_reads(
    fastq_path: Path,
    max_reads: int | None = None,
) -> Iterator[tuple[str, str, str]]:
    """Stream (rid, seq, qual) from FASTQ or FASTQ.GZ."""
    opener = fast_gzip.open if str(fastq_path).lower().endswith(".gz") else open
    seen = 0
    with opener(fastq_path, "rt", encoding="ascii", errors="replace") as fh:
        while True:
            header = fh.readline()
            if not header:
                break
            seq = fh.readline().rstrip("\r\n")
            fh.readline()  # '+'
            qual = fh.readline().rstrip("\r\n")
            if not seq or not qual:
                break
            rid = header[1:].split(None, 1)[0]
            yield (rid, seq, qual)
            seen += 1
            if max_reads is not None and seen >= max_reads:
                break


def iter_reads(
    reads_path: Path,
    max_reads: int | None = None,
) -> Iterator[tuple[str, str, str]]:
    """Stream (read_id, seq, qual) from FASTQ, FASTQ.GZ, or BAM."""
    if is_bam_file(reads_path):
        yield from _iter_bam_reads(reads_path, max_reads=max_reads)
    else:
        yield from _iter_fastq_reads(reads_path, max_reads=max_reads)


def iter_read_batches(
    reads_path: Path,
    batch_size: int = 4000,
    max_reads: int | None = None,
) -> Iterator[list[tuple[str, str, str]]]:
    """Stream reads in fixed-size batches from FASTQ, FASTQ.GZ, or BAM."""
    batch: list[tuple[str, str, str]] = []
    for item in iter_reads(reads_path, max_reads=max_reads):
        batch.append(item)
        if len(batch) >= batch_size:
            yield batch
            batch = []
    if batch:
        yield batch


def iter_read_lengths(
    reads_path: Path,
    max_reads: int | None = None,
) -> Iterator[int]:
    """Fast length-only scan (skips sequence/quality decoding for BAM files)."""
    if is_bam_file(reads_path):
        seen = 0
        with fast_gzip.open(reads_path, "rb") as fh:
            _skip_bam_header(fh)
            while True:
                hdr = _read_exact(fh, 4)
                if len(hdr) < 4:
                    break
                bsz = struct.unpack("<i", hdr)[0]
                rec = _read_exact(fh, bsz)
                if len(rec) < 32:
                    break
                _ref_id, _pos, _l_rn, _mq, _bin, _n_cig, flag, l_seq = struct.unpack_from("<iiBBHHHi", rec, 0)
                if flag & 0x900 or l_seq <= 0:
                    continue
                yield l_seq
                seen += 1
                if max_reads is not None and seen >= max_reads:
                    break
    else:
        opener = fast_gzip.open if str(reads_path).lower().endswith(".gz") else open
        seen = 0
        with opener(reads_path, "rt", encoding="ascii", errors="replace") as fh:
            while True:
                h = fh.readline()
                if not h:
                    break
                s = fh.readline().rstrip("\r\n")
                fh.readline()
                fh.readline()
                if not s:
                    break
                yield len(s)
                seen += 1
                if max_reads is not None and seen >= max_reads:
                    break
