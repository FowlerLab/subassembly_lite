"""Exact all-vs-all barcode edit-distance graph via pigeonhole seeding + rapidfuzz."""

from __future__ import annotations

from collections import defaultdict

from rapidfuzz.distance import Levenshtein


def find_barcode_neighbors(
    bc_seqs: list[str],
    max_diff: int,
    log_fn=print,
) -> dict[int, list[tuple[int, int]]]:
    """Find all pairs (i, j) with i < j and 1 <= Levenshtein(bc_seqs[i], bc_seqs[j]) <= max_diff.

    Uses an exact pigeonhole block-seed index:
    Partitioning any string s of length >= (k+1)*w into k+1 disjoint blocks of length w
    guarantees that any string t within Levenshtein distance <= k contains at least one
    block of s verbatim at an offset within +/- k of its start position in s.

    Returns dict mapping edit_distance (1..max_diff) -> list of (bc_id_1, bc_id_2).
    """
    edges: dict[int, list[tuple[int, int]]] = {d: [] for d in range(1, max_diff + 1)}
    n = len(bc_seqs)
    if max_diff <= 0 or n <= 1:
        return edges

    k = max_diff
    lengths = [len(s) for s in bc_seqs]
    # Use a block size w that covers the vast majority of barcodes while maximizing specificity.
    sorted_lens = sorted(lengths)
    p05_len = sorted_lens[max(0, int(0.01 * (n - 1)))]
    w = max(3, p05_len // (k + 1))
    min_indexed_len = (k + 1) * w

    log_fn(
        f"[3/5] Building exact barcode neighborhood graph for {n:,} unique barcodes "
        f"(max_diff={k}, block_size={w})..."
    )

    # Index: (block_idx, block_substr) -> list of bc_ids
    buckets: dict[tuple[int, str], list[int]] = defaultdict(list)
    short_ids: list[int] = []

    for idx, seq in enumerate(bc_seqs):
        if len(seq) < min_indexed_len:
            short_ids.append(idx)
            continue
        for r in range(k + 1):
            start = r * w
            buckets[(r, seq[start : start + w])].append(idx)

    lev_dist = Levenshtein.distance
    total_edges = 0

    # Query every barcode against indexed blocks at offsets [r*w - k .. r*w + k]
    for j, seq_j in enumerate(bc_seqs):
        len_j = len(seq_j)
        seen_cands: set[int] = set()
        for r in range(k + 1):
            lo = max(0, r * w - k)
            hi = min(len_j - w, r * w + k)
            if hi < lo:
                continue
            for pos in range(lo, hi + 1):
                cands = buckets.get((r, seq_j[pos : pos + w]))
                if cands is None:
                    continue
                for i in cands:
                    if i >= j:
                        # buckets are appended in strictly increasing id order
                        break
                    if i in seen_cands:
                        continue
                    seen_cands.add(i)
                    if abs(lengths[i] - len_j) > k:
                        continue
                    d = lev_dist(bc_seqs[i], seq_j, score_cutoff=k)
                    if 1 <= d <= k:
                        edges[d].append((i, j))
                        total_edges += 1

        if (j + 1) % 100_000 == 0:
            log_fn(f"      Scanned {j + 1:,} / {n:,} barcodes ({total_edges:,} edges found)...")

    # Handle any rare ultra-short barcodes (< min_indexed_len) exactly by length filter
    if short_ids:
        short_set = set(short_ids)
        by_len: dict[int, list[int]] = defaultdict(list)
        for idx, l in enumerate(lengths):
            by_len[l].append(idx)
        for s_idx in short_ids:
            seq_s = bc_seqs[s_idx]
            len_s = len(seq_s)
            for cand_len in range(max(1, len_s - k), len_s + k + 1):
                for other in by_len.get(cand_len, ()):
                    if other == s_idx:
                        continue
                    # Avoid double-counting pairs where both are short, or where other > s_idx was already checked
                    if other in short_set and other < s_idx:
                        continue
                    if other not in short_set and other > s_idx:
                        # s_idx wasn't in buckets, so (s_idx, other) wasn't found during main loop
                        pass
                    elif other not in short_set and other < s_idx:
                        # s_idx queried buckets containing `other` in main loop — already checked!
                        continue
                    d = lev_dist(seq_s, bc_seqs[other], score_cutoff=k)
                    if 1 <= d <= k:
                        a, b = (s_idx, other) if s_idx < other else (other, s_idx)
                        edges[d].append((a, b))
                        total_edges += 1

    edge_summary = ", ".join(f"ED={d}: {len(edges[d]):,}" for d in range(1, k + 1))
    log_fn(f"      Exact barcode graph complete: {total_edges:,} edges ({edge_summary}).")
    return edges
