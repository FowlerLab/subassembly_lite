"""Fast O(N) joint barcode + genotype clustering and consensus calling for Pacybara."""

from __future__ import annotations

import dataclasses
import math
import re
from collections import Counter, defaultdict

from rapidfuzz.distance import Levenshtein

from subassembly_lite.align_extract import ExtractedDataset
from subassembly_lite.config import RunConfig

_INT_RE = re.compile(r"-?\d+")


@dataclasses.dataclass
class ClusterRecord:
    """One final clustered clone."""

    virtual_barcode: str
    up_barcode: str
    reads: list[str]
    size: int
    geno: str


class _UnionFind:
    """Disjoint Set Union with path compression."""

    __slots__ = ("parent",)

    def __init__(self, n: int) -> None:
        self.parent = list(range(n))

    def find(self, x: int) -> int:
        parent = self.parent
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union_into(self, dst: int, src: int) -> None:
        self.parent[src] = dst


def _mut_sort_key(mut_str: str) -> tuple[int, str]:
    m = _INT_RE.search(mut_str)
    pos = int(m.group(0)) if m else 0
    return (pos, mut_str)


def _star_consensus(seqs: list[str], weights: list[float]) -> str:
    """Fast in-process star-alignment consensus for rare multi-way barcode ties (replaces muscle)."""
    # Pick highest-weight sequence as anchor; align others to anchor via Levenshtein editops
    best_idx = max(range(len(seqs)), key=lambda i: (weights[i], len(seqs[i])))
    anchor = seqs[best_idx]
    L = len(anchor)
    # Track votes at each anchor position and insertions before each anchor position
    pos_votes: list[Counter[str]] = [Counter() for _ in range(L)]
    ins_votes: list[Counter[str]] = [Counter() for _ in range(L + 1)]
    total_w = sum(weights)

    for seq, w in zip(seqs, weights):
        if seq == anchor:
            for i, ch in enumerate(anchor):
                pos_votes[i][ch] += w
            continue
        ops = Levenshtein.editops(anchor, seq)
        # Apply editops to map seq characters onto anchor coordinates
        del_positions: set[int] = set()
        rep_map: dict[int, str] = {}
        ins_map: dict[int, list[str]] = defaultdict(list)
        for op in ops:
            if op.tag == "delete":
                del_positions.add(op.src_pos)
            elif op.tag == "replace":
                rep_map[op.src_pos] = seq[op.dest_pos]
            elif op.tag == "insert":
                ins_map[op.src_pos].append(seq[op.dest_pos])
        for i in range(L):
            if i in del_positions:
                pos_votes[i]["-"] += w
            elif i in rep_map:
                pos_votes[i][rep_map[i]] += w
            else:
                pos_votes[i][anchor[i]] += w
        for ins_pos, chars in ins_map.items():
            ins_votes[ins_pos]["".join(chars)] += w

    out: list[str] = []
    for i in range(L):
        if ins_votes[i]:
            top_ins, top_w = ins_votes[i].most_common(1)[0]
            if top_w > total_w / 2.0:
                out.append(top_ins)
        top_base = pos_votes[i].most_common(1)[0][0]
        if top_base != "-":
            out.append(top_base)
    if ins_votes[L]:
        top_ins, top_w = ins_votes[L].most_common(1)[0]
        if top_w > total_w / 2.0:
            out.append(top_ins)
    return "".join(out)


def _consensus_barcode(
    id_counts: Counter[int],
    seqs: list[str],
    qual_sums: list[float] | None = None,
) -> str:
    """Choose consensus barcode: majority read count, breaking ties by quality / star consensus."""
    if len(id_counts) == 1:
        only_id = next(iter(id_counts))
        return seqs[only_id]

    ranked = id_counts.most_common()
    max_cnt = ranked[0][1]
    tied = [bid for bid, cnt in ranked if cnt == max_cnt]
    if len(tied) == 1:
        return seqs[tied[0]]

    # Tie-break by summed barcode quality if available (fixes original pacybara_cluster.py FIXME)
    if qual_sums is not None:
        best_q = max(qual_sums[bid] for bid in tied)
        q_tied = [bid for bid in tied if qual_sums[bid] == best_q]
        if len(q_tied) == 1:
            return seqs[q_tied[0]]

    total_reads = sum(id_counts.values())
    if total_reads == 2:
        return seqs[tied[0]]

    unique_seqs = [seqs[bid] for bid, _ in ranked]
    weights = [float(cnt) for _, cnt in ranked]
    return _star_consensus(unique_seqs, weights)


def cluster_reads(
    dataset: ExtractedDataset,
    edges: dict[int, list[tuple[int, int]]],
    cfg: RunConfig,
    log_fn=print,
) -> tuple[list[ClusterRecord], dict[int, int]]:
    """Run Pacybara's seed clustering, iterative barcode-genotype merging, and consensus calling.

    Returns (cluster_records, precluster_size_histogram).
    """
    min_jaccard = cfg.min_jaccard
    min_matches = cfg.min_matches
    max_diff = cfg.max_diff
    min_qual = dataset.min_qual_used

    n_reads = dataset.passing_reads
    if n_reads == 0:
        return [], {}

    read_bc_id = dataset.read_bc_id
    read_tag_id = dataset.read_tag_id
    offsets = dataset.read_mut_offsets
    mut_ids = dataset.mut_ids
    mut_quals = dataset.mut_quals
    bc_seqs = dataset.bc_seqs
    tag_seqs = dataset.tag_seqs
    mut_strs = dataset.mut_strs
    read_ids = dataset.read_ids
    has_rids = len(read_ids) == n_reads

    # 1. Group reads by exact barcode (pre-clusters)
    log_fn("[4/5] Performing seed clustering (ED=0) and iterative barcode-genotype merging...")
    preclusters: dict[int, list[int]] = defaultdict(list)
    for r in range(n_reads):
        preclusters[read_bc_id[r]].append(r)

    preclust_size_hist: dict[int, int] = Counter(len(v) for v in preclusters.values())
    bc_read_counts = {bc_id: len(rlist) for bc_id, rlist in preclusters.items()}

    # Active cluster state arrays (indexed by seed cluster id 0..C-1)
    c_reads: list[list[int]] = []
    c_size: list[int] = []
    c_bcs: list[set[int]] = []
    c_mut_cnt: list[dict[int, int]] = []
    c_mut_qsum: list[dict[int, int]] = []
    bc_to_cids: dict[int, set[int]] = defaultdict(set)

    def _add_seed_cluster(bc_id: int, rlist: list[int]) -> int:
        cid = len(c_reads)
        mcnt: dict[int, int] = {}
        mqsum: dict[int, int] = {}
        for r in rlist:
            s_off = offsets[r]
            e_off = offsets[r + 1]
            for idx in range(s_off, e_off):
                mid = mut_ids[idx]
                q = mut_quals[idx]
                mcnt[mid] = mcnt.get(mid, 0) + 1
                mqsum[mid] = mqsum.get(mid, 0) + q
        c_reads.append(rlist)
        c_size.append(len(rlist))
        c_bcs.append({bc_id})
        c_mut_cnt.append(mcnt)
        c_mut_qsum.append(mqsum)
        bc_to_cids[bc_id].add(cid)
        return cid

    # Seed clustering within each identical-barcode group
    for bc_id, rlist in preclusters.items():
        if len(rlist) == 1:
            _add_seed_cluster(bc_id, rlist)
            continue

        # Aggregate mutations across all reads sharing this exact barcode
        pc_cnt: dict[int, int] = {}
        pc_qsum: dict[int, int] = {}
        for r in rlist:
            for idx in range(offsets[r], offsets[r + 1]):
                mid = mut_ids[idx]
                pc_cnt[mid] = pc_cnt.get(mid, 0) + 1
                pc_qsum[mid] = pc_qsum.get(mid, 0) + mut_quals[idx]

        # filterSeqError: observed > 1 or sum(qual) > min_qual
        keep_muts = {
            mid for mid, cnt in pc_cnt.items() if cnt > 1 or pc_qsum[mid] > min_qual
        }

        # Collapse reads by identical filtered mutation set (eliminates O(N^2) jackpot blowup!)
        sig_to_reads: dict[frozenset[int], list[int]] = defaultdict(list)
        for r in rlist:
            s_off = offsets[r]
            e_off = offsets[r + 1]
            if s_off == e_off or not keep_muts:
                sig: frozenset[int] = frozenset()
            else:
                sig = frozenset(
                    mut_ids[idx] for idx in range(s_off, e_off) if mut_ids[idx] in keep_muts
                )
            sig_to_reads[sig].append(r)

        if len(sig_to_reads) == 1:
            _add_seed_cluster(bc_id, rlist)
            continue

        sigs = list(sig_to_reads.keys())
        groups = [sig_to_reads[s] for s in sigs]
        g_n = len(sigs)
        g_uf = _UnionFind(g_n)

        for i in range(1, g_n):
            s1 = sigs[i]
            l1 = len(s1)
            for j in range(i):
                s2 = sigs[j]
                l2 = len(s2)
                if l1 == 0 and l2 == 0:
                    accept = True
                else:
                    inters = len(s1 & s2)
                    union = l1 + l2 - inters
                    accept = (inters >= min_matches) and ((inters / union) > min_jaccard)
                if accept:
                    ri = g_uf.find(i)
                    rj = g_uf.find(j)
                    if ri != rj:
                        g_uf.union_into(ri, rj)

        comp_reads: dict[int, list[int]] = defaultdict(list)
        for idx in range(g_n):
            comp_reads[g_uf.find(idx)].extend(groups[idx])
        for comp_rlist in comp_reads.values():
            _add_seed_cluster(bc_id, comp_rlist)

    n_seed = len(c_reads)
    log_fn(f"      Seed clustering complete: {n_seed:,} seed clusters from {len(preclusters):,} unique barcodes.")

    # 2. Main iterative merging for ED = 1 .. max_diff
    uf = _UnionFind(n_seed)
    lev_dist = Levenshtein.distance
    ed_cache: dict[tuple[int, int], int] = {}
    for d, edge_list in edges.items():
        for u, v in edge_list:
            ed_cache[(u, v)] = d

    def _bc_dist(u: int, v: int, limit: int) -> int:
        if u == v:
            return 0
        key = (u, v) if u < v else (v, u)
        cached = ed_cache.get(key)
        if cached is not None:
            return cached
        d = lev_dist(bc_seqs[u], bc_seqs[v], score_cutoff=limit)
        if d <= limit:
            ed_cache[key] = d
        return d

    total_merges = 0
    for ed in range(1, max_diff + 1):
        edge_list = edges.get(ed, [])
        if not edge_list:
            continue
        # Deterministic ordering: larger anchor barcodes first
        edge_list_sorted = sorted(
            edge_list,
            key=lambda e: (-max(bc_read_counts[e[0]], bc_read_counts[e[1]]), e[0], e[1]),
        )
        max_allowed_ed = 2 * ed
        ed_merges = 0

        for bc1, bc2 in edge_list_sorted:
            cids1 = bc_to_cids.get(bc1)
            cids2 = bc_to_cids.get(bc2)
            if not cids1 or not cids2:
                continue

            roots1 = {uf.find(c) for c in cids1}
            roots2 = {uf.find(c) for c in cids2}
            bc_to_cids[bc1] = roots1
            bc_to_cids[bc2] = roots2

            for c1 in list(roots1):
                r1 = uf.find(c1)
                for c2 in list(roots2):
                    r2 = uf.find(c2)
                    if r1 == r2:
                        continue

                    # Size disproportion filter: |log2(size1 / size2)| >= ed
                    s1 = c_size[r1]
                    s2 = c_size[r2]
                    if s1 == s2:
                        continue
                    ratio = s1 / s2 if s1 > s2 else s2 / s1
                    if math.log2(ratio) < ed:
                        continue

                    # Complete-linkage transitive barcode edit-distance bound (<= 2 * ed)
                    bset1 = c_bcs[r1]
                    bset2 = c_bcs[r2]
                    too_far = False
                    for u in bset1:
                        for v in bset2:
                            if _bc_dist(u, v, max_allowed_ed) > max_allowed_ed:
                                too_far = True
                                break
                        if too_far:
                            break
                    if too_far:
                        continue

                    # Combined filterSeqError + Jaccard check in O(#unique mutations)
                    mc1 = c_mut_cnt[r1]
                    mc2 = c_mut_cnt[r2]
                    mq1 = c_mut_qsum[r1]
                    mq2 = c_mut_qsum[r2]

                    inters = 0
                    union = 0
                    if mc1 or mc2:
                        # Iterate over keys of mc1, then keys of mc2 not in mc1
                        for mid, cnt1 in mc1.items():
                            cnt2 = mc2.get(mid, 0)
                            if (cnt1 + cnt2) > 1 or (mq1[mid] + mq2.get(mid, 0)) > min_qual:
                                union += 1
                                if cnt2 > 0:
                                    inters += 1
                        for mid, cnt2 in mc2.items():
                            if mid in mc1:
                                continue
                            if cnt2 > 1 or mq2[mid] > min_qual:
                                union += 1

                    if union == 0 or (inters / union) > min_jaccard:
                        # Merge smaller into larger
                        dst, src = (r1, r2) if s1 >= s2 else (r2, r1)
                        uf.union_into(dst, src)
                        c_size[dst] += c_size[src]
                        c_reads[dst].extend(c_reads[src])
                        c_reads[src] = []
                        c_bcs[dst].update(c_bcs[src])
                        c_bcs[src] = set()
                        dst_mc = c_mut_cnt[dst]
                        dst_mq = c_mut_qsum[dst]
                        for mid, cnt in c_mut_cnt[src].items():
                            dst_mc[mid] = dst_mc.get(mid, 0) + cnt
                        for mid, qs in c_mut_qsum[src].items():
                            dst_mq[mid] = dst_mq.get(mid, 0) + qs
                        c_mut_cnt[src] = {}
                        c_mut_qsum[src] = {}
                        r1 = dst
                        ed_merges += 1
                        total_merges += 1

        log_fn(f"      ED={ed}: {ed_merges:,} cluster merges applied.")

    # 3. Form consensus genotypes & consensus barcodes for all final clusters
    log_fn("      Forming consensus genotypes and barcodes...")
    bc_qsums_list = list(dataset.bc_qual_sums)
    records: list[ClusterRecord] = []
    same_tag_as_bc = cfg.cluster_mode != "virtual"

    for cid in range(n_seed):
        if uf.find(cid) != cid:
            continue
        rlist = c_reads[cid]
        size = len(rlist)
        if size == 0:
            continue

        # Consensus genotype:
        # For clusters of size >= 2, require strict majority read support (cnt * 2 > size,
        # e.g. 2/2 for size=2 and >=2/3 for size=3) in addition to the Pacybara quality check.
        # Without strict majority, PacBio Revio HiFi Q40-Q93 single-read homopolymer indels
        # pass `mq[mid] - min_qual * (size - cnt) > 0` in size=2 (and Q>54 in size=3),
        # turning ~45-52% of size=2 clusters into false-positive frameshifts.
        mc = c_mut_cnt[cid]
        mq = c_mut_qsum[cid]
        if size == 1:
            called = [mut_strs[mid] for mid, qs in mq.items() if qs >= min_qual]
        else:
            called = [
                mut_strs[mid]
                for mid, cnt in mc.items()
                if cnt * 2 > size
                and mq[mid] >= min_qual
                and (mq[mid] - min_qual * (size - cnt)) > 0
            ]
        if not called:
            geno_str = "="
        else:
            called.sort(key=_mut_sort_key)
            geno_str = ";".join(called)

        # Consensus barcode(s)
        if len(c_bcs[cid]) == 1:
            only_bc = next(iter(c_bcs[cid]))
            cons_vbc = bc_seqs[only_bc]
        else:
            vbc_counts = Counter(read_bc_id[r] for r in rlist)
            cons_vbc = _consensus_barcode(vbc_counts, bc_seqs, bc_qsums_list)

        if same_tag_as_bc:
            cons_tag = cons_vbc
        else:
            tag_counts = Counter(read_tag_id[r] for r in rlist)
            cons_tag = _consensus_barcode(tag_counts, tag_seqs, None)

        rids_out = [read_ids[r] for r in rlist] if has_rids else []
        records.append(
            ClusterRecord(
                virtual_barcode=cons_vbc,
                up_barcode=cons_tag,
                reads=rids_out,
                size=size,
                geno=geno_str,
            )
        )

    log_fn(
        f"      Clustering complete: {len(records):,} final clusters "
        f"({total_merges:,} merges across ED=1..{max_diff})."
    )
    return records, dict(preclust_size_hist)
