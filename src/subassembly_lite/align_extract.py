"""Fast streaming parallel alignment and barcode/genotype extraction.

Optimized for multi-million-read PacBio HiFi / Revio libraries (including 8-12 kb full-plasmid
constructs):
  1. Focuses alignment on the active [barcode .. ORF] window (with 200 bp flanks) unless
     `full_amplicon=True`, avoiding wasted CPU and noisy vector-backbone indels.
  2. Uses an exact gap-free anchor fast-path (including single-codon 2-3 bp MNVs) that
     handles ~75-85% of Revio HiFi reads at vectorized numpy speed (~10-20x faster).
  3. Automatically falls back to mappy (minimap2 map-hifi) on sliced sub-reads for every
     read containing indels, frameshifts, anchor mutations, or complex variants.
"""

from __future__ import annotations

import concurrent.futures
import dataclasses
import gzip
import os
import re
from array import array
from pathlib import Path
from typing import Iterator

import mappy as mp
import numpy as np

try:
    from isal import igzip as fast_gzip
except ImportError:  # pragma: no cover
    fast_gzip = gzip  # type: ignore[assignment]

from subassembly_lite.config import RunConfig

_CS_TOKEN_RE = re.compile(r"(:[0-9]+|\*[a-zA-Z]{2}|\+[a-zA-Z]+|-[a-zA-Z]+)")
_ANCHOR_LEN = 16
_WINDOW_PAD = 200


@dataclasses.dataclass
class ExtractedDataset:
    """Compact in-memory representation of extracted reads, barcodes, and genotypes.

    Designed to hold 5M-10M Revio HiFi reads in ~1-3 GB RAM.
    """

    bc_seqs: list[str]
    tag_seqs: list[str]
    mut_strs: list[str]

    read_ids: list[str]
    read_bc_id: array  # 'I' uint32 index into bc_seqs
    read_tag_id: array  # 'I' uint32 index into tag_seqs
    bc_qual_sums: array  # 'd' float64 summed mean barcode Q per bc_id

    read_mut_offsets: array  # 'I' uint32 (length = n_reads + 1)
    mut_ids: array  # 'I' uint32 index into mut_strs
    mut_quals: array  # 'B' uint8 Phred quality per mutation occurrence

    total_reads: int
    passing_reads: int
    exceptions: dict[str, int]
    bc_len_histograms: list[dict[int, int]]
    combo_len_histogram: dict[int, int]
    bc_base_counts: list[np.ndarray]
    median_bc_q: float
    min_bcq_used: int
    min_qual_used: int
    q_sample_percentiles: dict[str, float]


def _compute_active_window(
    cfg: RunConfig,
) -> tuple[str, tuple[int, ...], int, int, int, int]:
    """Return (active_ref, act_bc_pos, act_orf_start, act_orf_end_excl, act_cov_start, act_cov_end)."""
    full_ref = cfg.ref_nobc
    bc_pos = cfg.barcode_positions_nobc_0based
    orf_s = cfg.orf_start_nobc_0based
    orf_e = cfg.orf_end_nobc_0based_excl
    core_s = min(orf_s, min(bc_pos) - 1)
    core_e = max(orf_e, max(bc_pos) + 1)

    if cfg.full_amplicon:
        win_s, win_e = 0, len(full_ref)
    else:
        win_s = max(0, core_s - _WINDOW_PAD)
        win_e = min(len(full_ref), core_e + _WINDOW_PAD)

    act_ref = full_ref[win_s:win_e]
    act_bc = tuple(p - win_s for p in bc_pos)
    act_orf_s = orf_s - win_s
    act_orf_e = orf_e - win_s
    act_cov_s = core_s - win_s
    act_cov_e = core_e - win_s
    return act_ref, act_bc, act_orf_s, act_orf_e, act_cov_s, act_cov_e


# ---------------------------------------------------------------------------
# Worker-global state (initialized once per worker process)
# ---------------------------------------------------------------------------
_W_ALIGNER: mp.Aligner | None = None
_W_THR_BUF: mp.ThreadBuffer | None = None
_W_REF: str = ""
_W_REF_BYTES: np.ndarray | None = None
_W_BC_POS: tuple[int, ...] = ()
_W_BC_LEN: int = 0
_W_ORF_START: int = 0
_W_ORF_END_EXCL: int = 0
_W_MIN_COV_START: int = 0
_W_MIN_COV_END: int = 0
_W_MAX_QDROPS: int = 4
_W_MIN_BCQ: int = 32
_W_MED_Q: float = 93.0
_W_CLUSTER_MODE: str = "uptag"
_W_STORE_READ_IDS: bool = True
_W_ANCHORS: list[tuple[str, str]] = []  # (left_anchor, right_anchor) per barcode
_W_RC_ANCHOR0: str = ""
_W_CORE_LEFT_ANCHOR: str = ""
_W_CORE_RIGHT_ANCHOR: str = ""
_W_USE_FAST_PATH: bool = True


def _build_anchors(
    ref: str,
    bc_pos: tuple[int, ...],
    cov_s: int,
    cov_e: int,
    enable: bool,
) -> tuple[bool, list[tuple[str, str]], str, str, str]:
    if not enable:
        return False, [], "", "", ""
    anchors: list[tuple[str, str]] = []
    for p in bc_pos:
        if p < _ANCHOR_LEN or p + _ANCHOR_LEN > len(ref):
            return False, [], "", "", ""
        la = ref[p - _ANCHOR_LEN : p]
        ra = ref[p : p + _ANCHOR_LEN]
        if ref.count(la) != 1 or ref.count(ra) != 1:
            return False, [], "", "", ""
        anchors.append((la, ra))
    # Outer boundary anchors for the active core [cov_s .. cov_e]
    if cov_s >= _ANCHOR_LEN:
        cl = ref[cov_s - _ANCHOR_LEN : cov_s]
    else:
        cl = ref[cov_s : cov_s + _ANCHOR_LEN]
    if cov_e + _ANCHOR_LEN <= len(ref):
        cr = ref[cov_e : cov_e + _ANCHOR_LEN]
    else:
        cr = ref[cov_e - _ANCHOR_LEN : cov_e]
    rc_a0 = mp.revcomp(anchors[0][0])
    return True, anchors, rc_a0, cl, cr


def _init_worker(
    act_ref: str,
    act_bc_pos: tuple[int, ...],
    bc_len: int,
    act_orf_start: int,
    act_orf_end_excl: int,
    act_cov_start: int,
    act_cov_end: int,
    max_qdrops: int,
    min_bcq: int,
    med_q: float,
    cluster_mode: str,
    store_read_ids: bool,
    use_fast_path: bool = True,
) -> None:
    global _W_ALIGNER, _W_THR_BUF, _W_REF, _W_REF_BYTES, _W_BC_POS, _W_BC_LEN
    global _W_ORF_START, _W_ORF_END_EXCL, _W_MIN_COV_START, _W_MIN_COV_END
    global _W_MAX_QDROPS, _W_MIN_BCQ, _W_MED_Q, _W_CLUSTER_MODE, _W_STORE_READ_IDS
    global _W_ANCHORS, _W_RC_ANCHOR0, _W_CORE_LEFT_ANCHOR, _W_CORE_RIGHT_ANCHOR, _W_USE_FAST_PATH

    _W_REF = act_ref
    _W_REF_BYTES = np.frombuffer(act_ref.encode("ascii"), dtype=np.uint8)
    _W_BC_POS = act_bc_pos
    _W_BC_LEN = bc_len
    _W_ORF_START = act_orf_start
    _W_ORF_END_EXCL = act_orf_end_excl
    _W_MIN_COV_START = act_cov_start
    _W_MIN_COV_END = act_cov_end
    _W_MAX_QDROPS = max_qdrops
    _W_MIN_BCQ = min_bcq
    _W_MED_Q = med_q
    _W_CLUSTER_MODE = cluster_mode
    _W_STORE_READ_IDS = store_read_ids

    ok, anchors, rc_a0, cl, cr = _build_anchors(
        act_ref, act_bc_pos, act_cov_start, act_cov_end, use_fast_path
    )
    _W_USE_FAST_PATH = ok
    _W_ANCHORS = anchors
    _W_RC_ANCHOR0 = rc_a0
    _W_CORE_LEFT_ANCHOR = cl
    _W_CORE_RIGHT_ANCHOR = cr

    _W_ALIGNER = mp.Aligner(seq=act_ref, preset="map-hifi", best_n=1)
    _W_THR_BUF = mp.ThreadBuffer()


def _try_fast_extract(
    seq: str,
    qual: str,
    ref: str,
    ref_bytes: np.ndarray,
    bc_pos: tuple[int, ...],
    bc_len: int,
    orf_start: int,
    cov_start: int,
    cov_end: int,
    anchors: list[tuple[str, str]],
    rc_anchor0: str,
    core_left_anchor: str,
    core_right_anchor: str,
) -> tuple[list[tuple[str, str]], list[tuple[str, int]]] | tuple[str, str] | None:
    """Exact gap-free core extraction using verbatim 16-bp flanking anchors.

    Returns:
      - (barcodes, variants) if the core [cov_start .. cov_end] is guaranteed gap-free;
      - (sliced_seq, sliced_qual) if BC0 anchor matched on the read (oriented forward)
        so mappy fallback only needs to align the ~5 kb sub-read instead of a 10 kb plasmid;
      - None if BC0 anchor wasn't found (run mappy on the full read).
    """
    left0, right0 = anchors[0]
    p0 = bc_pos[0]
    idx_l0 = seq.find(left0)
    if idx_l0 == -1:
        if seq.find(rc_anchor0) == -1:
            return None
        seq = mp.revcomp(seq)
        qual = qual[::-1]
        idx_l0 = seq.find(left0)
        if idx_l0 == -1:
            return None

    q_len = len(seq)
    ref_len = len(ref)

    def _fallback_slice() -> tuple[str, str]:
        # Slice a generous window around active_ref so mappy runs 2-4x faster on 10 kb plasmids
        est_start = max(0, idx_l0 - p0 - 150)
        est_end = min(q_len, est_start + ref_len + bc_len * len(bc_pos) + 400)
        if est_end - est_start < q_len - 500:
            return (seq[est_start:est_end], qual[est_start:est_end])
        return (seq, qual)

    bc0_q_start = idx_l0 + _ANCHOR_LEN
    r0_search_lo = bc0_q_start + max(1, bc_len - 3)
    r0_search_hi = bc0_q_start + bc_len + 3 + _ANCHOR_LEN
    idx_r0 = seq.find(right0, r0_search_lo, r0_search_hi)
    if idx_r0 == -1:
        return _fallback_slice()
    bc0_len = idx_r0 - bc0_q_start
    if bc0_len < bc_len - 3 or bc0_len > bc_len + 3:
        return _fallback_slice()

    bcs: list[tuple[str, str]] = [(seq[bc0_q_start:idx_r0], qual[bc0_q_start:idx_r0])]

    # Verify outer core boundaries [cov_start .. cov_end] are covered and gap-free
    # Map cov_start into query coordinates (before bc0)
    q_cov_s = idx_l0 + _ANCHOR_LEN - (p0 - cov_start)
    if q_cov_s < 0:
        return _fallback_slice()
    # Check left boundary anchor
    if cov_start >= _ANCHOR_LEN:
        if q_cov_s < _ANCHOR_LEN or seq[q_cov_s - _ANCHOR_LEN : q_cov_s] != core_left_anchor:
            return _fallback_slice()
    else:
        if seq[q_cov_s : q_cov_s + _ANCHOR_LEN] != core_left_anchor:
            return _fallback_slice()

    if len(bc_pos) == 1:
        q_cov_e = idx_r0 + (cov_end - p0)
        if q_cov_e > q_len:
            return _fallback_slice()
        # Check right boundary anchor
        if cov_end + _ANCHOR_LEN <= ref_len:
            if q_cov_e + _ANCHOR_LEN > q_len or seq[q_cov_e : q_cov_e + _ANCHOR_LEN] != core_right_anchor:
                return _fallback_slice()
        else:
            if seq[q_cov_e - _ANCHOR_LEN : q_cov_e] != core_right_anchor:
                return _fallback_slice()

        q_core_str = seq[q_cov_s:bc0_q_start] + seq[idx_r0:q_cov_e]
        q_core_qual = qual[q_cov_s:bc0_q_start] + qual[idx_r0:q_cov_e]
    else:
        p1 = bc_pos[1]
        left1, right1 = anchors[1]
        mid_len = p1 - p0
        idx_l1 = idx_r0 + mid_len - _ANCHOR_LEN
        if idx_l1 < idx_r0 or idx_l1 + _ANCHOR_LEN > q_len:
            return _fallback_slice()
        if seq[idx_l1 : idx_l1 + _ANCHOR_LEN] != left1:
            return _fallback_slice()
        bc1_q_start = idx_l1 + _ANCHOR_LEN
        r1_search_lo = bc1_q_start + max(1, bc_len - 3)
        r1_search_hi = bc1_q_start + bc_len + 3 + _ANCHOR_LEN
        idx_r1 = seq.find(right1, r1_search_lo, r1_search_hi)
        if idx_r1 == -1:
            return _fallback_slice()
        bc1_len = idx_r1 - bc1_q_start
        if bc1_len < bc_len - 3 or bc1_len > bc_len + 3:
            return _fallback_slice()
        bcs.append((seq[bc1_q_start:idx_r1], qual[bc1_q_start:idx_r1]))

        q_cov_e = idx_r1 + (cov_end - p1)
        if q_cov_e > q_len:
            return _fallback_slice()
        if cov_end + _ANCHOR_LEN <= ref_len:
            if q_cov_e + _ANCHOR_LEN > q_len or seq[q_cov_e : q_cov_e + _ANCHOR_LEN] != core_right_anchor:
                return _fallback_slice()
        else:
            if seq[q_cov_e - _ANCHOR_LEN : q_cov_e] != core_right_anchor:
                return _fallback_slice()

        q_core_str = seq[q_cov_s:bc0_q_start] + seq[idx_r0:bc1_q_start] + seq[idx_r1:q_cov_e]
        q_core_qual = qual[q_cov_s:bc0_q_start] + qual[idx_r0:bc1_q_start] + qual[idx_r1:q_cov_e]

    # Vectorized mismatch scan across [cov_start .. cov_end]
    q_arr = np.frombuffer(q_core_str.encode("ascii"), dtype=np.uint8)
    r_arr = ref_bytes[cov_start:cov_end]
    if len(q_arr) != len(r_arr):
        return _fallback_slice()
    diff_idx = np.flatnonzero(q_arr != r_arr)
    n_diff = len(diff_idx)
    if n_diff == 0:
        return bcs, []
    # Allow up to 12 total SNVs (including 2-3 bp single-codon MNVs);
    # fall back to mappy if >12 diffs or >=4 diffs cluster within an 8 bp window (possible +1/-1 indel).
    if n_diff > 12:
        return _fallback_slice()
    if n_diff >= 4:
        for k in range(n_diff - 3):
            if int(diff_idx[k + 3] - diff_idx[k]) <= 8:
                return _fallback_slice()

    variants: list[tuple[str, int]] = []
    for d in diff_idx:
        di = int(d)
        rpos = cov_start + di
        relpos = (rpos - orf_start) + 1
        qv = ord(q_core_qual[di]) - 33
        variants.append((f"{relpos}{ref[rpos]}>{q_core_str[di]}", qv))
    return bcs, variants


def _extract_single_hit(
    hit: mp.Alignment,
    seq: str,
    qual: str,
    ref: str,
    bc_pos: tuple[int, ...],
    bc_len: int,
    orf_start: int,
) -> tuple[list[tuple[str, str]], list[tuple[str, int]]] | None:
    """Parse mappy hit.cs into (barcodes[(seq, qual)], variants[(mut_str, phred_q)])."""
    if hit.strand == 1:
        qseq = seq
        qqual = qual
        qpos = hit.q_st
    else:
        qseq = mp.revcomp(seq)
        qqual = qual[::-1]
        qpos = len(seq) - hit.q_en

    rpos = hit.r_st
    qlen = len(qseq)
    num_bcs = len(bc_pos)
    found_bcs: list[tuple[str, str] | None] = [None] * num_bcs
    variants: list[tuple[str, int]] = []
    min_bc_len = bc_len - 3

    for tok in _CS_TOKEN_RE.findall(hit.cs):
        op = tok[0]
        if op == ":":
            length = int(tok[1:])
            rpos += length
            qpos += length
        elif op == "*":
            ref_b = tok[1].upper()
            alt_b = tok[2].upper()
            relpos = (rpos - orf_start) + 1
            qv = ord(qqual[qpos]) - 33
            variants.append((f"{relpos}{ref_b}>{alt_b}", qv))
            rpos += 1
            qpos += 1
        elif op == "+":
            ins_seq = tok[1:].upper()
            ins_len = len(ins_seq)
            matched_bc_idx = -1
            if ins_len >= min_bc_len:
                for b_idx, exp_rpos in enumerate(bc_pos):
                    dist = abs(rpos - exp_rpos)
                    if dist <= 2:
                        matched_bc_idx = b_idx
                        break
                    elif dist <= 5:
                        shift = rpos - exp_rpos
                        if shift < 0 and ins_seq[:-shift] == ref[exp_rpos + shift : exp_rpos]:
                            matched_bc_idx = b_idx
                            break
                        if shift > 0 and ins_seq[ins_len - shift :] == ref[exp_rpos : exp_rpos + shift]:
                            matched_bc_idx = b_idx
                            break

            if matched_bc_idx >= 0 and found_bcs[matched_bc_idx] is None:
                exp_rpos = bc_pos[matched_bc_idx]
                shift = rpos - exp_rpos
                bc_s = ins_seq
                bc_q = qqual[qpos : qpos + ins_len]
                if shift < 0:
                    prefix = ins_seq[:-shift]
                    ref_equiv = ref[exp_rpos + shift : exp_rpos]
                    if prefix == ref_equiv and qpos - shift + ins_len <= qlen:
                        bc_s = qseq[qpos - shift : qpos - shift + ins_len].upper()
                        bc_q = qqual[qpos - shift : qpos - shift + ins_len]
                elif shift > 0:
                    suffix = ins_seq[ins_len - shift :]
                    ref_equiv = ref[exp_rpos : exp_rpos + shift]
                    if suffix == ref_equiv and qpos - shift >= 0:
                        bc_s = qseq[qpos - shift : qpos - shift + ins_len].upper()
                        bc_q = qqual[qpos - shift : qpos - shift + ins_len]
                found_bcs[matched_bc_idx] = (bc_s, bc_q)
            else:
                relpos = (rpos - orf_start) + 1
                q_slice = qqual[qpos : qpos + ins_len]
                qv = int(round(sum(ord(c) - 33 for c in q_slice) / ins_len))
                variants.append((f"{relpos}ins{ins_seq}", qv))
            qpos += ins_len
        elif op == "-":
            del_len = len(tok) - 1
            q_left = ord(qqual[qpos - 1]) - 33 if qpos > 0 else ord(qqual[0]) - 33
            q_right = ord(qqual[qpos]) - 33 if qpos < qlen else ord(qqual[-1]) - 33
            qv = int(round((q_left + q_right) / 2.0))
            base_rel = (rpos - orf_start) + 1
            for offset in range(del_len):
                variants.append((f"{base_rel + offset}del", qv))
            rpos += del_len

    if any(b is None for b in found_bcs):
        return None
    return [b for b in found_bcs if b is not None], variants


def _process_batch(
    batch: list[tuple[str, str, str]],
) -> tuple[
    int,
    list[tuple[str, str, str, float, list[tuple[str, int]], tuple[str, ...]]],
    dict[str, int],
    int,
]:
    """Worker function: align & extract a batch of (read_id, seq, qual) records."""
    assert _W_ALIGNER is not None and _W_REF_BYTES is not None
    aligner = _W_ALIGNER
    thr_buf = _W_THR_BUF
    ref = _W_REF
    ref_bytes = _W_REF_BYTES
    bc_pos = _W_BC_POS
    bc_len = _W_BC_LEN
    orf_start = _W_ORF_START
    min_cov_start = _W_MIN_COV_START
    min_cov_end = _W_MIN_COV_END
    max_qdrops = _W_MAX_QDROPS
    min_bcq = _W_MIN_BCQ
    med_q = _W_MED_Q
    cluster_mode = _W_CLUSTER_MODE
    store_rids = _W_STORE_READ_IDS
    use_fast = _W_USE_FAST_PATH
    anchors = _W_ANCHORS
    rc_anchor0 = _W_RC_ANCHOR0
    cl_anchor = _W_CORE_LEFT_ANCHOR
    cr_anchor = _W_CORE_RIGHT_ANCHOR

    exc = {
        "failQC": 0,
        "insufficientCoverage": 0,
        "missingBarcode": 0,
        "lowQualBarcode": 0,
    }
    passed: list[tuple[str, str, str, float, list[tuple[str, int]], tuple[str, ...]]] = []
    fast_hits = 0
    thresh = int(med_q) + 33

    for rid, seq, qual in batch:
        extracted = None
        aln_seq, aln_qual = seq, qual

        if use_fast:
            res = _try_fast_extract(
                seq, qual, ref, ref_bytes, bc_pos, bc_len, orf_start,
                min_cov_start, min_cov_end, anchors, rc_anchor0, cl_anchor, cr_anchor,
            )
            if res is not None:
                if isinstance(res[0], list):
                    extracted = res  # type: ignore[assignment]
                    fast_hits += 1
                else:
                    # Oriented sub-read slice for faster mappy fallback
                    aln_seq, aln_qual = res  # type: ignore[misc]

        if extracted is None:
            primary_hit = None
            for hit in aligner.map(aln_seq, buf=thr_buf, cs=True):
                if hit.is_primary:
                    primary_hit = hit
                    break
            if primary_hit is None:
                exc["failQC"] += 1
                continue
            if primary_hit.r_st > min_cov_start or primary_hit.r_en < min_cov_end:
                exc["insufficientCoverage"] += 1
                continue
            extracted = _extract_single_hit(
                primary_hit, aln_seq, aln_qual, ref, bc_pos, bc_len, orf_start
            )
            if extracted is None:
                exc["missingBarcode"] += 1
                continue

        bcs, variants = extracted

        # Barcode quality filtering
        low_qual = False
        bc_mean_qs: list[float] = []
        for _, bq in bcs:
            q_bytes = bq.encode("ascii")
            n_bases = len(q_bytes)
            if n_bases == 0:
                low_qual = True
                break
            q_sum = 0
            drops = 0
            for b in q_bytes:
                q_sum += b - 33
                if b < thresh:
                    drops += 1
            mean_q = q_sum / n_bases
            bc_mean_qs.append(mean_q)
            if drops > max_qdrops or mean_q < min_bcq:
                low_qual = True
                break
        if low_qual:
            exc["lowQualBarcode"] += 1
            continue

        bc_strs = tuple(b[0] for b in bcs)
        if cluster_mode == "virtual":
            clust_bc = "".join(bc_strs)
            tag_bc = bc_strs[0]
            clust_q = sum(bc_mean_qs) / len(bc_mean_qs)
        elif cluster_mode == "downtag":
            clust_bc = bc_strs[1]
            tag_bc = bc_strs[1]
            clust_q = bc_mean_qs[1]
        else:
            clust_bc = bc_strs[0]
            tag_bc = bc_strs[0]
            clust_q = bc_mean_qs[0]

        passed.append((rid if store_rids else "", clust_bc, tag_bc, clust_q, variants, bc_strs))

    return len(batch), passed, exc, fast_hits


def iter_fastq_batches(
    fastq_path: Path,
    batch_size: int = 4000,
    max_reads: int | None = None,
) -> Iterator[list[tuple[str, str, str]]]:
    """Stream FASTQ / FASTQ.GZ in batches using C-accelerated isal decompression."""
    opener = fast_gzip.open if str(fastq_path).endswith(".gz") else open
    batch: list[tuple[str, str, str]] = []
    seen = 0
    with opener(fastq_path, "rt", encoding="ascii") as fh:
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
            batch.append((rid, seq, qual))
            seen += 1
            if len(batch) >= batch_size:
                yield batch
                batch = []
            if max_reads is not None and seen >= max_reads:
                break
    if batch:
        yield batch


def calibrate_quality_thresholds(
    cfg: RunConfig,
    sample_reads: int = 5000,
) -> tuple[float, int, int, dict[str, float]]:
    """Sample aligned reads to determine global median barcode Q and (optionally) auto-calibrate thresholds."""
    act_ref, act_bc, act_orf_s, act_orf_e, act_cov_s, act_cov_e = _compute_active_window(cfg)
    ref_bytes = np.frombuffer(act_ref.encode("ascii"), dtype=np.uint8)
    ok, anchors, rc_a0, cl, cr = _build_anchors(act_ref, act_bc, act_cov_s, act_cov_e, True)

    aligner = mp.Aligner(seq=act_ref, preset="map-hifi", best_n=1)
    buf = mp.ThreadBuffer()
    bc_qs: list[int] = []
    bc_read_means: list[float] = []
    var_qs: list[int] = []

    for batch in iter_fastq_batches(cfg.infastq, batch_size=sample_reads, max_reads=sample_reads):
        for _, seq, qual in batch:
            ext = None
            aln_seq, aln_qual = seq, qual
            if ok:
                res = _try_fast_extract(
                    seq, qual, act_ref, ref_bytes, act_bc, cfg.bc_len, act_orf_s,
                    act_cov_s, act_cov_e, anchors, rc_a0, cl, cr,
                )
                if res is not None:
                    if isinstance(res[0], list):
                        ext = res
                    else:
                        aln_seq, aln_qual = res  # type: ignore[misc]
            if ext is None:
                hit = next((h for h in aligner.map(aln_seq, buf=buf, cs=True) if h.is_primary), None)
                if hit is None or hit.r_st > act_cov_s or hit.r_en < act_cov_e:
                    continue
                ext = _extract_single_hit(hit, aln_seq, aln_qual, act_ref, act_bc, cfg.bc_len, act_orf_s)
                if ext is None:
                    continue
            bcs, variants = ext
            for _, bq in bcs:
                vals = [ord(c) - 33 for c in bq]
                if vals:
                    bc_qs.extend(vals)
                    bc_read_means.append(sum(vals) / len(vals))
            for _, vq in variants:
                var_qs.append(vq)

    if not bc_qs:
        return 93.0, cfg.min_bcq, cfg.min_qual, {}

    bc_arr = np.array(bc_qs, dtype=np.float64)
    mean_arr = np.array(bc_read_means, dtype=np.float64)
    med_bc_q = float(np.median(bc_arr))
    pcts = {
        "bc_base_p10": float(np.percentile(bc_arr, 10)),
        "bc_base_median": med_bc_q,
        "bc_base_p90": float(np.percentile(bc_arr, 90)),
        "bc_read_mean_p10": float(np.percentile(mean_arr, 10)),
        "bc_read_mean_median": float(np.median(mean_arr)),
    }
    if var_qs:
        var_arr = np.array(var_qs, dtype=np.float64)
        pcts["var_q_median"] = float(np.median(var_arr))
        pcts["var_q_p75"] = float(np.percentile(var_arr, 75))

    min_bcq = cfg.min_bcq
    min_qual = cfg.min_qual
    if cfg.auto_qual:
        if med_bc_q >= 80:
            min_bcq = max(36, int(np.percentile(mean_arr, 5)))
            min_qual = 67
        else:
            min_bcq = max(20, int(round(min(32.0, np.percentile(mean_arr, 10)))))
            min_qual = max(20, int(round(min(30.0, med_bc_q * 0.75))))

    return med_bc_q, min_bcq, min_qual, pcts


def align_and_extract(
    cfg: RunConfig,
    *,
    workers: int | None = None,
    batch_size: int = 4000,
    max_reads: int | None = None,
    store_read_ids: bool = True,
    keep_extract_files: bool = False,
    use_fast_path: bool = True,
    log_fn=print,
) -> ExtractedDataset:
    """Align all reads and extract barcodes + genotypes in parallel."""
    n_workers = workers or max(1, (os.cpu_count() or 2) - 1)
    act_ref, act_bc, act_orf_s, act_orf_e, act_cov_s, act_cov_e = _compute_active_window(cfg)
    log_fn(
        f"[1/5] Calibrating quality scores on {cfg.infastq.name} "
        f"(active window {len(act_ref):,} / {len(cfg.ref_nobc):,} bp)..."
    )
    med_q, min_bcq, min_qual, q_pcts = calibrate_quality_thresholds(cfg)
    log_fn(
        f"      Median barcode base Q={med_q:.1f} | using min_bcq={min_bcq}, min_qual={min_qual}, max_qdrops={cfg.max_qdrops}"
    )

    num_bcs = len(act_bc)
    max_track_len = cfg.bc_len + 10
    bc_base_counts = [np.zeros((5, max_track_len), dtype=np.int64) for _ in range(num_bcs)]
    bc_len_hists: list[dict[int, int]] = [{} for _ in range(num_bcs)]
    combo_len_hist: dict[int, int] = {}

    bc_to_id: dict[str, int] = {}
    bc_seqs: list[str] = []
    bc_qual_sums = array("d")
    tag_to_id: dict[str, int] = {}
    tag_seqs: list[str] = []
    mut_to_id: dict[str, int] = {}
    mut_strs: list[str] = []

    read_ids: list[str] = []
    read_bc_id = array("I")
    read_tag_id = array("I")
    read_mut_offsets = array("I", [0])
    mut_ids = array("I")
    mut_quals = array("B")

    exceptions = {
        "failQC": 0,
        "insufficientCoverage": 0,
        "missingBarcode": 0,
        "lowQualBarcode": 0,
    }
    consumed_reads = 0
    passing_reads = 0
    total_fast_hits = 0

    base_map = {"A": 0, "C": 1, "G": 2, "T": 3}

    extract_dir = cfg.workspace / f"{cfg.out_prefix}_extract"
    geno_fh = None
    if keep_extract_files:
        extract_dir.mkdir(parents=True, exist_ok=True)
        geno_fh = fast_gzip.open(extract_dir / "genoExtract.csv.gz", "wt", encoding="ascii")

    log_fn(f"[2/5] Aligning & extracting reads using {n_workers} worker(s)...")

    def _consume(n_in_batch: int, passed, exc, fast_hits: int):
        nonlocal consumed_reads, passing_reads, total_fast_hits
        consumed_reads += n_in_batch
        total_fast_hits += fast_hits
        for k, v in exc.items():
            exceptions[k] += v
        for rid, clust_bc, tag_bc, clust_q, variants, bc_strs in passed:
            passing_reads += 1
            if store_read_ids:
                read_ids.append(rid)

            cid = bc_to_id.get(clust_bc)
            if cid is None:
                cid = len(bc_seqs)
                bc_to_id[clust_bc] = cid
                bc_seqs.append(clust_bc)
                bc_qual_sums.append(clust_q)
            else:
                bc_qual_sums[cid] += clust_q
            read_bc_id.append(cid)

            tid = tag_to_id.get(tag_bc)
            if tid is None:
                tid = len(tag_seqs)
                tag_to_id[tag_bc] = tid
                tag_seqs.append(tag_bc)
            read_tag_id.append(tid)

            for m_str, qv in variants:
                mid = mut_to_id.get(m_str)
                if mid is None:
                    mid = len(mut_strs)
                    mut_to_id[m_str] = mid
                    mut_strs.append(m_str)
                mut_ids.append(mid)
                mut_quals.append(min(255, max(0, qv)))
            read_mut_offsets.append(len(mut_ids))

            combo_len = 0
            for slot_idx, bstr in enumerate(bc_strs):
                bl = len(bstr)
                combo_len += bl
                bc_len_hists[slot_idx][bl] = bc_len_hists[slot_idx].get(bl, 0) + 1
                mat = bc_base_counts[slot_idx]
                lim = min(bl, max_track_len)
                for pos_i in range(lim):
                    ch = bstr[pos_i]
                    mat[base_map.get(ch, 4), pos_i] += 1
                if lim < max_track_len:
                    mat[4, lim:max_track_len] += 1
            combo_len_hist[combo_len] = combo_len_hist.get(combo_len, 0) + 1

            if geno_fh is not None:
                gstr = "=" if not variants else ";".join(f"{m}:{q}" for m, q in variants)
                geno_fh.write(f'"{rid}","{gstr}"\n')

        if consumed_reads % 500_000 < n_in_batch:
            log_fn(
                f"      Processed {consumed_reads:,} reads ({passing_reads:,} passed, "
                f"{len(bc_seqs):,} unique BCs, {total_fast_hits / max(1, consumed_reads) * 100:.0f}% fast-path)..."
            )

    try:
        init_args = (
            act_ref,
            act_bc,
            cfg.bc_len,
            act_orf_s,
            act_orf_e,
            act_cov_s,
            act_cov_e,
            cfg.max_qdrops,
            min_bcq,
            med_q,
            cfg.cluster_mode,
            store_read_ids,
            use_fast_path,
        )

        if n_workers == 1:
            _init_worker(*init_args)
            for batch in iter_fastq_batches(cfg.infastq, batch_size=batch_size, max_reads=max_reads):
                _consume(*_process_batch(batch))
        else:
            max_inflight = n_workers * 3
            with concurrent.futures.ProcessPoolExecutor(
                max_workers=n_workers,
                initializer=_init_worker,
                initargs=init_args,
            ) as pool:
                inflight: list[concurrent.futures.Future] = []
                for batch in iter_fastq_batches(cfg.infastq, batch_size=batch_size, max_reads=max_reads):
                    inflight.append(pool.submit(_process_batch, batch))
                    if len(inflight) >= max_inflight:
                        fut = inflight.pop(0)
                        _consume(*fut.result())
                for fut in inflight:
                    _consume(*fut.result())
    finally:
        if geno_fh is not None:
            geno_fh.close()

    log_fn(
        f"      Extraction done: {passing_reads:,} / {consumed_reads:,} reads passed "
        f"({len(bc_seqs):,} unique barcodes, {len(mut_strs):,} unique variant calls, "
        f"{total_fast_hits / max(1, consumed_reads) * 100:.1f}% gap-free fast-path)."
    )

    return ExtractedDataset(
        bc_seqs=bc_seqs,
        tag_seqs=tag_seqs,
        mut_strs=mut_strs,
        read_ids=read_ids,
        read_bc_id=read_bc_id,
        read_tag_id=read_tag_id,
        bc_qual_sums=bc_qual_sums,
        read_mut_offsets=read_mut_offsets,
        mut_ids=mut_ids,
        mut_quals=mut_quals,
        total_reads=consumed_reads,
        passing_reads=passing_reads,
        exceptions=exceptions,
        bc_len_histograms=bc_len_hists,
        combo_len_histogram=combo_len_hist,
        bc_base_counts=bc_base_counts,
        median_bc_q=med_q,
        min_bcq_used=min_bcq,
        min_qual_used=min_qual,
        q_sample_percentiles=q_pcts,
    )
