"""Read-only FASTQ probe for de novo amplicon, barcode, ORF, and Q-score discovery.

Designed for deterministic signal extraction (offline, zero external binaries) to pair with
human review or an AI-agent workflow (`AGENTS.md`) that produces a reproducible, shareable
`pacybara_parameters.txt` config from raw PacBio HiFi/Revio reads + a target protein sequence.
"""

from __future__ import annotations

import datetime
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

import mappy as mp
import numpy as np

from subassembly_lite.read_io import iter_read_lengths, iter_reads, strip_read_suffix
from subassembly_lite.translate import CODON_TABLE

_CS_RE = re.compile(r"(:[0-9]+|\*[a-zA-Z]{2}|\+[a-zA-Z]+|-[a-zA-Z]+)")

_IUPAC_FROM_SET = {
    frozenset("A"): "A",
    frozenset("C"): "C",
    frozenset("G"): "G",
    frozenset("T"): "T",
    frozenset("AG"): "R",
    frozenset("CT"): "Y",
    frozenset("CG"): "S",
    frozenset("AT"): "W",
    frozenset("GT"): "K",
    frozenset("AC"): "M",
    frozenset("CGT"): "B",
    frozenset("AGT"): "D",
    frozenset("ACT"): "H",
    frozenset("ACG"): "V",
    frozenset("ACGT"): "N",
}
_RC_IUPAC = str.maketrans("ACGTRYMKWSBDHVN", "TGCAYRKMWSHDVBN")
_BASE_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}
_IDX_BASE = "ACGT"


def _translate(seq: str) -> str:
    return "".join(CODON_TABLE.get(seq[i : i + 3], "X") for i in range(0, len(seq) - 2, 3))


def fetch_mane_select_protein(
    gene: str,
    *,
    species: str = "homo_sapiens",
    timeout: float = 30.0,
) -> dict[str, object]:
    """Fetch the Ensembl MANE Select (or canonical) coding transcript & protein sequence via stdlib urllib.

    Intended strictly for interactive `subassembly-lite probe` runs on machines with outbound HTTPS
    (laptop or login node) — never called during offline SGE `run` / `batch` jobs.
    """
    sym = gene.strip()
    if not sym:
        raise ValueError("Gene symbol must be non-empty.")

    def _get_json(url: str) -> dict[str, object]:
        req = urllib.request.Request(
            url,
            headers={"Accept": "application/json", "User-Agent": "FowlerLab-subassembly-lite/0.1"},
        )
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return json.loads(resp.read().decode("utf-8"))

    sym_q = urllib.parse.quote(sym)
    sp_q = urllib.parse.quote(species)
    sym_data = _get_json(
        f"https://rest.ensembl.org/lookup/symbol/{sp_q}/{sym_q}?expand=1;mane=1;content-type=application/json"
    )
    transcripts = [
        tr
        for tr in (sym_data.get("Transcript") or [])  # type: ignore[union-attr]
        if isinstance(tr, dict) and tr.get("biotype") == "protein_coding" and tr.get("id")
    ]
    if not transcripts:
        raise ValueError(f"No protein-coding Ensembl transcripts found for gene '{sym}' ({species}).")

    def _mane_match(tr: dict[str, object]) -> tuple[bool, str]:
        for m_item in tr.get("MANE") or []:  # type: ignore[union-attr]
            if isinstance(m_item, dict) and str(m_item.get("type") or "") == "MANE_Select":
                return True, str(m_item.get("refseq_match") or "")
        return False, ""

    transcripts.sort(
        key=lambda tr: (
            0 if _mane_match(tr)[0] else 1,
            0 if tr.get("is_canonical") == 1 else 1,
            -int(tr.get("length") or 0),  # type: ignore[arg-type]
        )
    )
    chosen = transcripts[0]
    enst = str(chosen["id"]).split(".")[0]
    is_mane, refseq_tx = _mane_match(chosen)
    seq_data = _get_json(
        f"https://rest.ensembl.org/sequence/id/{urllib.parse.quote(enst)}?type=cds;content-type=application/json"
    )
    cds_seq = str(seq_data.get("seq") or "").upper()
    prot_full = _translate(cds_seq)
    prot_seq = prot_full.split("*", 1)[0]
    if not prot_seq:
        raise ValueError(f"Empty translated protein sequence for {sym} ({enst}).")
    return {
        "gene": sym,
        "ensembl_transcript_id": enst,
        "refseq_transcript_id": refseq_tx,
        "is_mane_select": is_mane,
        "chrom": str(chosen.get("seq_region_name") or ""),
        "strand": int(chosen.get("strand") or 1),  # type: ignore[arg-type]
        "protein_seq": prot_seq,
        "cds_seq": cds_seq,
    }


def _load_protein_fasta(path: Path) -> str:
    parts: list[str] = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith(">"):
                continue
            parts.append(s.upper())
    seq = re.sub(r"[^A-Z*]", "", "".join(parts)).rstrip("*")
    if not seq:
        raise ValueError(f"No amino acid sequence found in {path}")
    return seq


def _extract_distinct_length_peaks(
    bin_counts: Counter[int],
    total_scanned: int,
    max_peaks: int = 5,
    min_sep_bp: int = 300,
    min_frac: float = 0.02,
) -> list[tuple[int, int]]:
    """Return up to max_peaks distinct (center_bp, near_count) peaks separated by >= min_sep_bp."""
    # Group counts into 50-bp bins; greedily pick highest remaining peak and mask +-150 bp
    peaks: list[tuple[int, int]] = []
    for b, _cnt in bin_counts.most_common():
        center = b * 50 + 25
        if any(abs(center - pc) < min_sep_bp for pc, _ in peaks):
            continue
        near = sum(v for ob, v in bin_counts.items() if abs((ob * 50 + 25) - center) <= 150)
        if near < max(10, int(total_scanned * min_frac)) and peaks:
            continue
        peaks.append((center, near))
        if len(peaks) >= max_peaks:
            break
    return peaks


def _find_modal_reads(
    fastq_path: Path,
    *,
    protein_seq: str | None = None,
    scan_limit: int = 250_000,
    target_reads: int = 1200,
) -> tuple[int, int, int, list[tuple[str, str]], list[dict[str, object]]]:
    """Pass 1: length histogram over up to scan_limit reads; Pass 2: select target peak & sample."""
    bin_counts: Counter[int] = Counter()
    total_scanned = 0
    for rlen in iter_read_lengths(fastq_path, max_reads=scan_limit):
        total_scanned += 1
        bin_counts[rlen // 50] += 1

    if total_scanned == 0:
        raise ValueError(f"No reads found in {fastq_path}")

    peaks = _extract_distinct_length_peaks(bin_counts, total_scanned)
    peak_info = [
        {"center_bp": pc, "reads_in_scan": near, "fraction_of_scan": round(near / total_scanned, 4)}
        for pc, near in peaks
    ]

    # Collect strided reads for all candidate peaks in ONE streaming pass!
    # For the primary peak (or all peaks if protein_seq is given so we can pick the matching peak),
    # sample target_reads from each peak when protein_seq is given (only up to 4 peaks, lightweight).
    active_peaks = peaks if (protein_seq and len(peaks) > 1) else peaks[:1]
    strides = [max(1, near // target_reads) for _, near in active_peaks]
    buckets: list[list[tuple[str, str]]] = [[] for _ in active_peaks]
    seen_per_peak = [0] * len(active_peaks)

    for _rid, s, q in iter_reads(fastq_path, max_reads=total_scanned):
        slen = len(s)
        all_full = True
        for pi, (pc, _near) in enumerate(active_peaks):
            if len(buckets[pi]) >= target_reads:
                continue
            all_full = False
            if abs(slen - pc) <= 150:
                if seen_per_peak[pi] % strides[pi] == 0:
                    buckets[pi].append((s.upper(), q))
                seen_per_peak[pi] += 1
        if all_full:
            break

    # Choose the peak that best matches protein_seq (if given), otherwise largest peak.
    # Peaks are ordered by descending abundance (`reads_in_scan`). Only let a smaller secondary
    # peak override a larger peak if it improves protein match substantially (e.g. dominant peak
    # is an empty vector or restriction fragment lacking the ORF), never by 1-2 AA mismatches
    # (which can happen between single/double mutants in a mutagenized library).
    chosen_idx = 0
    best_seed: tuple[str, str] | None = None
    if protein_seq:
        best_score = -1
        strong_thresh = max(20, int(0.85 * len(protein_seq)))
        for pi, b_reads in enumerate(buckets):
            if not b_reads:
                continue
            med_l = int(np.median([len(r[0]) for r in b_reads]))
            cands = sorted(
                b_reads[:250],
                key=lambda r: (abs(len(r[0]) - med_l), -float(np.mean(np.frombuffer(r[1].encode("ascii"), dtype=np.uint8)))),
            )
            top_score_here = 0
            best_read_here: tuple[str, str] | None = None
            for seq, qual in cands[:40]:
                m = _match_protein_6frame(seq, protein_seq)
                if m and int(m["matches"]) > top_score_here:  # type: ignore[arg-type]
                    top_score_here = int(m["matches"])  # type: ignore[arg-type]
                    best_read_here = (seq, qual)
                    if top_score_here == len(protein_seq):
                        break
            # Replace previous peak only if this peak improves match meaningfully (> 5% of target)
            # or previous peak did not yet reach a strong match.
            min_gain = max(5, int(0.05 * len(protein_seq)))
            if best_score < 0 or (best_score < strong_thresh and top_score_here > best_score) or (top_score_here >= best_score + min_gain):
                best_score = top_score_here
                chosen_idx = pi
                best_seed = best_read_here
            if best_score >= strong_thresh:
                # Abundant peak already contains full-length target protein; don't let a rare tail override it
                break

    mode_center, near_total = active_peaks[chosen_idx]
    return total_scanned, mode_center, near_total, buckets[chosen_idx], peak_info, best_seed


def _pileup(ref: str, reads: list[tuple[str, str]], max_align: int = 800):
    """Align reads to ref with mappy (map-hifi) and accumulate per-column counts."""
    L = len(ref)
    counts = np.zeros((L, 5), dtype=np.int32)  # A, C, G, T, del
    ins_at: dict[int, Counter[str]] = defaultdict(Counter)
    ins_lens: dict[int, list[int]] = defaultdict(list)
    n_aligned = 0

    aligner = mp.Aligner(seq=ref, preset="map-hifi")
    for seq, _qual in reads:
        if n_aligned >= max_align:
            break
        hit = None
        for h in aligner.map(seq, cs=True):
            if h.is_primary:
                hit = h
                break
        if hit is None:
            continue
        if (hit.r_en - hit.r_st) < 0.8 * L:
            continue
        n_aligned += 1

        rpos = hit.r_st
        for tok in _CS_RE.findall(hit.cs):
            op = tok[0]
            if op == ":":
                ln = int(tok[1:])
                sub = ref[rpos : rpos + ln]
                for k, ch in enumerate(sub):
                    bi = _BASE_IDX.get(ch)
                    if bi is not None:
                        counts[rpos + k, bi] += 1
                rpos += ln
            elif op == "*":
                alt = tok[2].upper()
                bi = _BASE_IDX.get(alt)
                if bi is not None:
                    counts[rpos, bi] += 1
                rpos += 1
            elif op == "+":
                ins_seq = tok[1:].upper()
                ins_at[rpos][ins_seq] += 1
                ins_lens[rpos].append(len(ins_seq))
            elif op == "-":
                ln = len(tok) - 1
                counts[rpos : rpos + ln, 4] += 1
                rpos += ln

    return counts, ins_at, ins_lens, n_aligned


def _detect_barcode_blocks(
    counts: np.ndarray,
    ins_at: dict[int, Counter[str]],
    ins_lens: dict[int, list[int]],
    n_aligned: int,
    base_freq_cutoff: float = 0.04,
) -> tuple[list[dict[str, object]], np.ndarray]:
    """Find barcode loci via Shannon-entropy blocks (plus paired del+ins fallback)."""
    L = counts.shape[0]
    acgt = counts[:, :4].astype(np.float64)
    tot_acgt = acgt.sum(axis=1)
    tot_all = counts.sum(axis=1)

    ent = np.zeros(L, dtype=np.float64)
    for i in range(L):
        if tot_acgt[i] > 0:
            p = acgt[i] / tot_acgt[i]
            nz = p[p > 0]
            ent[i] = float(-np.sum(nz * np.log2(nz)))

    hi_cols = np.where((ent >= 0.55) & (tot_all >= 0.5 * n_aligned))[0]

    blocks: list[tuple[int, int]] = []
    if len(hi_cols) > 0:
        cur_s = int(hi_cols[0])
        cur_e = cur_s
        for c_val in hi_cols[1:]:
            c = int(c_val)
            if c <= cur_e + 3:
                cur_e = c
            else:
                if cur_e - cur_s + 1 >= 8:
                    blocks.append((cur_s, cur_e))
                cur_s = cur_e = c
        if cur_e - cur_s + 1 >= 8:
            blocks.append((cur_s, cur_e))

    results: list[dict[str, object]] = []
    for s, e in blocks:
        motif_chars: list[str] = []
        for i in range(s, e + 1):
            if tot_acgt[i] > 0:
                freqs = acgt[i] / tot_acgt[i]
                present = frozenset(_IDX_BASE[k] for k in range(4) if freqs[k] >= base_freq_cutoff)
                motif_chars.append(_IUPAC_FROM_SET.get(present, "N"))
            else:
                motif_chars.append("N")
        mean_h = float(np.mean(ent[s : e + 1]))
        if mean_h >= 0.65:
            results.append(
                {
                    "start_0": s,
                    "end_0_excl": e + 1,
                    "length": e - s + 1,
                    "motif": "".join(motif_chars),
                    "mean_entropy": round(mean_h, 3),
                    "source": "pileup_entropy",
                }
            )

    # Fallback: paired del+ins hotspot not already covered by a substitution block
    for pos, lens in ins_lens.items():
        big = [ln for ln in lens if 8 <= ln <= 40]
        if len(big) < 0.20 * n_aligned:
            continue
        if any(int(b["start_0"]) - 25 <= pos <= int(b["end_0_excl"]) + 25 for b in results):  # type: ignore[arg-type]
            continue
        med_ln = int(np.median(big))
        seqs: list[str] = []
        for p in range(pos - 5, pos + 6):
            for iseq, icnt in ins_at.get(p, {}).items():
                if len(iseq) == med_ln:
                    seqs.extend([iseq] * icnt)
        if len(seqs) >= 0.20 * n_aligned:
            mat = np.zeros((med_ln, 4), dtype=np.float64)
            for s in seqs:
                for k, ch in enumerate(s):
                    bi = _BASE_IDX.get(ch)
                    if bi is not None:
                        mat[k, bi] += 1
            motif_chars = []
            hs = []
            for k in range(med_ln):
                p = mat[k] / max(1.0, mat[k].sum())
                nz = p[p > 0]
                hs.append(float(-np.sum(nz * np.log2(nz))))
                present = frozenset(_IDX_BASE[b] for b in range(4) if p[b] >= base_freq_cutoff)
                motif_chars.append(_IUPAC_FROM_SET.get(present, "N"))
            results.append(
                {
                    "start_0": pos,
                    "end_0_excl": pos,
                    "length": med_ln,
                    "motif": "".join(motif_chars),
                    "mean_entropy": round(float(np.mean(hs)), 3),
                    "source": "paired_ins_hotspot",
                }
            )

    return results, ent


def _match_protein_6frame(consensus: str, target_prot: str) -> dict[str, object] | None:
    """Match target_prot against all 6 reading frames via 6-mer offset voting."""
    target_prot = re.sub(r"[^A-Z*]", "", target_prot.upper()).rstrip("*")
    if len(target_prot) < 6:
        return None
    kmer = 6
    target_kmers: dict[str, list[int]] = defaultdict(list)
    for i in range(len(target_prot) - kmer + 1):
        target_kmers[target_prot[i : i + kmer]].append(i)

    best: dict[str, object] | None = None
    for strand in (1, -1):
        dna = consensus if strand == 1 else mp.revcomp(consensus)
        for frame in range(3):
            aa = _translate(dna[frame:])
            offset_votes: Counter[int] = Counter()
            for j in range(len(aa) - kmer + 1):
                km = aa[j : j + kmer]
                if km in target_kmers:
                    for pi in target_kmers[km]:
                        offset_votes[j - pi] += 1
            if not offset_votes:
                continue
            off, _votes = offset_votes.most_common(1)[0]
            a_s = max(0, off)
            p_s = max(0, -off)
            ov = min(len(aa) - a_s, len(target_prot) - p_s)
            if ov <= 0:
                continue
            mismatches: list[str] = []
            n_mismatches = 0
            matches = 0
            for t in range(ov):
                if aa[a_s + t] == target_prot[p_s + t]:
                    matches += 1
                else:
                    n_mismatches += 1
                    if len(mismatches) < 25:
                        mismatches.append(f"{target_prot[p_s + t]}{p_s + t + 1}{aa[a_s + t]}")
            nt_s = frame + a_s * 3
            nt_e = frame + (a_s + ov) * 3
            has_stop_after = (a_s + ov < len(aa)) and (aa[a_s + ov] == "*")
            orf_end_1based = nt_e + (3 if has_stop_after else 0)
            cand: dict[str, object] = {
                "strand": strand,
                "frame": frame,
                "matches": matches,
                "n_mismatches": n_mismatches,
                "overlap_len": ov,
                "target_start_1based": p_s + 1,
                "target_end_1based": p_s + ov,
                "target_len": len(target_prot),
                "identity": round(matches / len(target_prot), 4),
                "orf_start_1based": nt_s + 1,
                "orf_end_1based": orf_end_1based,
                "orf_bp_len": orf_end_1based - nt_s,
                "has_stop_after": has_stop_after,
                "aa_before": aa[max(0, a_s - 12) : a_s],
                "aa_after": aa[a_s + ov : a_s + ov + 12],
                "mismatches_sample": mismatches,
            }
            if best is None or int(cand["matches"]) > int(best["matches"]):  # type: ignore[arg-type]
                best = cand
    return best


def _find_top_orfs(consensus: str, min_aa: int = 120, top_k: int = 6) -> list[dict[str, object]]:
    """Find longest ATG..stop ORFs across all 6 frames (useful when no protein is supplied)."""
    found: list[dict[str, object]] = []
    for strand in (1, -1):
        dna = consensus if strand == 1 else mp.revcomp(consensus)
        for frame in range(3):
            aa = _translate(dna[frame:])
            pos = 0
            while pos < len(aa):
                m_idx = aa.find("M", pos)
                if m_idx == -1:
                    break
                s_idx = aa.find("*", m_idx)
                if s_idx == -1:
                    s_idx = len(aa)
                aa_len = s_idx - m_idx
                if aa_len >= min_aa:
                    nt_s = frame + m_idx * 3 + 1
                    nt_e = frame + min(len(aa), s_idx + 1) * 3
                    found.append(
                        {
                            "strand": strand,
                            "orf_start_1based": nt_s,
                            "orf_end_1based": nt_e,
                            "aa_len": aa_len,
                            "preview": aa[m_idx : m_idx + 20] + "..." + aa[max(m_idx, s_idx - 10) : s_idx],
                        }
                    )
                pos = s_idx + 1
    found.sort(key=lambda x: int(x["aa_len"]), reverse=True)  # type: ignore[arg-type]
    return found[:top_k]


def _refine_barcodes_via_flanks(
    consensus_fwd: str,
    bc_fwd: list[dict[str, object]],
    reads: list[tuple[str, str]],
    base_freq_cutoff: float = 0.04,
) -> list[dict[str, object]]:
    """Refine each barcode's exact modal length and unbiased IUPAC motif directly from constant flanks.

    Eliminates seed-read barcode indel errors (e.g. a 15-bp barcode in a single seed read when the
    true barcode is 16 bp) and eliminates aligner match bias toward the seed barcode's bases.
    """
    flank_len = 12
    refined: list[dict[str, object]] = []
    for b in bc_fwd:
        s0 = int(b["start_0"])  # type: ignore[arg-type]
        e0 = int(b["end_0_excl"])  # type: ignore[arg-type]
        if s0 < flank_len or e0 + flank_len > len(consensus_fwd):
            refined.append(b)
            continue
        lf = consensus_fwd[s0 - flank_len : s0]
        rf = consensus_fwd[e0 : e0 + flank_len]
        lf_rc = mp.revcomp(rf)
        rf_rc = mp.revcomp(lf)

        extracted: list[str] = []
        for seq, _ in reads:
            i = seq.find(lf)
            if i != -1:
                j = seq.find(rf, i + flank_len, i + flank_len + 45)
                if j != -1:
                    extracted.append(seq[i + flank_len : j])
                    continue
            i = seq.find(lf_rc)
            if i != -1:
                j = seq.find(rf_rc, i + flank_len, i + flank_len + 45)
                if j != -1:
                    extracted.append(mp.revcomp(seq[i + flank_len : j]))

        if len(extracted) < 20:
            refined.append(b)
            continue

        len_counts = Counter(len(x) for x in extracted if 6 <= len(x) <= 40)
        if not len_counts:
            refined.append(b)
            continue
        modal_len, _ = len_counts.most_common(1)[0]
        good = [x for x in extracted if len(x) == modal_len]
        mat = np.zeros((modal_len, 4), dtype=np.float64)
        for x in good:
            for k, ch in enumerate(x):
                bi = _BASE_IDX.get(ch)
                if bi is not None:
                    mat[k, bi] += 1.0
        motif_chars: list[str] = []
        hs: list[float] = []
        for k in range(modal_len):
            tot = mat[k].sum()
            if tot > 0:
                p = mat[k] / tot
                nz = p[p > 0]
                hs.append(float(-np.sum(nz * np.log2(nz))))
                present = frozenset(_IDX_BASE[bi] for bi in range(4) if p[bi] >= base_freq_cutoff)
                motif_chars.append(_IUPAC_FROM_SET.get(present, "N"))
            else:
                motif_chars.append("N")
        refined.append(
            {
                **b,
                "length": modal_len,
                "motif": "".join(motif_chars),
                "mean_entropy": round(float(np.mean(hs)), 3) if hs else b["mean_entropy"],
                "source": "flank_refined",
            }
        )
    return refined


def _build_amplicon_with_motifs(consensus_fwd: str, bc_fwd: list[dict[str, object]]) -> tuple[str, list[dict[str, object]]]:
    """Substitute each detected barcode block into consensus_fwd with its inferred IUPAC motif."""
    out_parts: list[str] = []
    cursor = 0
    shift = 0
    updated_bcs: list[dict[str, object]] = []
    for b in bc_fwd:
        s0 = int(b["start_0"])  # type: ignore[arg-type]
        e0 = int(b["end_0_excl"])  # type: ignore[arg-type]
        motif = str(b["motif"])
        out_parts.append(consensus_fwd[cursor:s0])
        new_s0 = s0 + shift
        out_parts.append(motif)
        shift += len(motif) - (e0 - s0)
        cursor = e0
        updated_bcs.append(
            {
                "start_1based": new_s0 + 1,
                "end_1based": new_s0 + len(motif),
                "length": len(motif),
                "motif": motif,
                "mean_entropy": b["mean_entropy"],
                "source": b["source"],
            }
        )
    out_parts.append(consensus_fwd[cursor:])
    return "".join(out_parts), updated_bcs


def _write_parameters_txt(
    out_path: Path,
    *,
    title: str,
    fastq_path: Path,
    workspace: Path,
    amplicon_seq: str,
    barcode_motif: str,
    orf_start: int,
    orf_end: int,
    min_bcq: int,
    min_qual: int,
    cluster_mode: str,
    provenance_lines: list[str],
) -> None:
    lines = [
        "#########################",
        "# Pacybara / subassembly-lite parameter file (generated via `subassembly-lite probe`)",
        f"# Generated: {datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}",
    ]
    for p in provenance_lines:
        lines.append(f"# {p}")
    lines.extend(
        [
            "#########################",
            "",
            "#BEGIN ARGUMENTS",
            f"TITLE={title}",
            f"INFASTQ={fastq_path.resolve()}",
            f"WORKSPACE={workspace.resolve()}",
            f"BARCODE={barcode_motif}",
            f"ORFSTART={orf_start}",
            f"ORFEND={orf_end}",
            "MAXQDROPS=4",
            f"MINBCQ={min_bcq}",
            "MINJACCARD=0.2",
            "MINMATCHES=1",
            "MAXDIFF=1",
            f"MINQUAL={min_qual}",
            f"CLUSTERMODE={cluster_mode}",
            "#END ARGUMENTS",
            "",
            "#BEGIN AMPLICON SEQUENCE",
            f">{title}",
            amplicon_seq,
            "#END AMPLICON SEQUENCE",
            "",
        ]
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(lines), encoding="utf-8")


def probe_fastq(
    fastq_path: str | Path,
    *,
    gene: str | None = None,
    protein_seq: str | None = None,
    protein_fasta: str | Path | None = None,
    ref_label: str | None = None,
    scan_reads: int = 250_000,
    sample_reads: int = 1200,
    max_align: int = 800,
    write_consensus: str | Path | None = None,
    write_parameters: str | Path | None = None,
    title: str | None = None,
    workspace: str | Path | None = None,
    cluster_mode: str | None = None,
) -> dict[str, object]:
    """Probe a PacBio HiFi/Revio FASTQ to discover amplicon consensus, barcodes, ORF, and Q scale."""
    t0 = time.perf_counter()
    fq = Path(fastq_path).resolve()
    n_ref_sources = sum(x is not None for x in (gene, protein_seq, protein_fasta))
    if n_ref_sources > 1:
        raise ValueError("Specify at most one of gene, protein_seq, or protein_fasta")

    mane_meta: dict[str, object] | None = None
    if gene is not None:
        mane_meta = fetch_mane_select_protein(gene)
        protein_seq = str(mane_meta["protein_seq"])
    elif protein_fasta is not None:
        protein_seq = _load_protein_fasta(Path(protein_fasta))

    scanned, mode_len, near_cnt, reads, length_peaks, best_seed = _find_modal_reads(
        fq, protein_seq=protein_seq, scan_limit=scan_reads, target_reads=sample_reads
    )
    if not reads:
        raise ValueError(f"Could not sample modal-length reads from {fq}")

    if best_seed is not None:
        seed_seq = best_seed[0]
    else:
        lens = [len(s) for s, _ in reads]
        med_len = int(np.median(lens))
        cands = [r for r in reads if abs(len(r[0]) - med_len) <= 5] or reads
        seed_seq, _ = max(
            cands[:200],
            key=lambda r: float(np.mean(np.frombuffer(r[1].encode("ascii"), dtype=np.uint8))),
        )

    # Pass 1: polish seed sequence into clean WT consensus
    counts1, ins1, _ins_lens1, n_aln1 = _pileup(seed_seq, reads, max_align=min(600, max_align))
    L1 = len(seed_seq)
    tot1 = counts1.sum(axis=1)
    max_cov1 = int(np.max(tot1)) if L1 else 1
    pol_chars: list[str] = []
    for i in range(L1):
        if i in ins1:
            top_ins, top_cnt = ins1[i].most_common(1)[0]
            if top_cnt > 0.5 * max(1, n_aln1):
                pol_chars.append(top_ins)
        if tot1[i] < 0.5 * max_cov1:
            continue
        if counts1[i, 4] > 0.6 * max(1, tot1[i]):
            continue
        acgt = counts1[i, :4]
        pol_chars.append(_IDX_BASE[int(np.argmax(acgt))] if acgt.sum() > 0 else seed_seq[i])
    consensus = "".join(pol_chars)

    # Pass 2: clean pileup on polished consensus
    counts2, ins2, ins_lens2, n_aln2 = _pileup(consensus, reads, max_align=max_align)
    bc_blocks, _ent2 = _detect_barcode_blocks(counts2, ins2, ins_lens2, n_aln2)

    match = _match_protein_6frame(consensus, protein_seq) if protein_seq else None
    L_cons = len(consensus)

    # Orient consensus, counts, and barcode coordinates to the + strand of the matched ORF
    if match and int(match["strand"]) == -1:  # type: ignore[arg-type]
        consensus_fwd = mp.revcomp(consensus)
        counts_fwd = counts2[::-1, [3, 2, 1, 0, 4]]
        bc_fwd = []
        for b in bc_blocks:
            s_new = L_cons - int(b["end_0_excl"])  # type: ignore[arg-type]
            e_new = L_cons - int(b["start_0"])  # type: ignore[arg-type]
            bc_fwd.append(
                {
                    **b,
                    "start_0": s_new,
                    "end_0_excl": e_new,
                    "motif": str(b["motif"]).translate(_RC_IUPAC)[::-1],
                }
            )
        bc_fwd.sort(key=lambda x: int(x["start_0"]))  # type: ignore[arg-type]
    else:
        consensus_fwd = consensus
        counts_fwd = counts2
        bc_fwd = sorted(bc_blocks, key=lambda x: int(x["start_0"]))  # type: ignore[arg-type]

    # Refine exact barcode length and unbiased IUPAC motif directly from constant flanking sequences
    bc_fwd = _refine_barcodes_via_flanks(consensus_fwd, bc_fwd, reads)

    # Insert barcode motif(s) into consensus_fwd and compute final 1-based coordinates
    amplicon_with_bc, final_bcs = _build_amplicon_with_motifs(consensus_fwd, bc_fwd)

    # Adjust ORF 1-based coordinates if any paired_ins_hotspot was inserted before the ORF
    if match:
        orf_s1 = int(match["orf_start_1based"])  # type: ignore[arg-type]
        orf_e1 = int(match["orf_end_1based"])  # type: ignore[arg-type]
        extra_before = 0
        for b in bc_fwd:
            if int(b["start_0"]) < orf_s1 - 1:  # type: ignore[arg-type]
                extra_before += len(str(b["motif"])) - (int(b["end_0_excl"]) - int(b["start_0"]))  # type: ignore[arg-type]
        match["orf_start_1based"] = orf_s1 + extra_before
        match["orf_end_1based"] = orf_e1 + extra_before

    # Detect mutagenized tile inside matched ORF
    mut_tile: dict[str, object] | None = None
    if match:
        # Use pre-insertion counts_fwd coordinates
        orf_s0 = int(match["orf_start_1based"]) - 1  # type: ignore[arg-type]
        # Shift back to counts_fwd frame
        extra_before = 0
        for b in bc_fwd:
            if int(b["start_0"]) < orf_s0:  # type: ignore[arg-type]
                extra_before += len(str(b["motif"])) - (int(b["end_0_excl"]) - int(b["start_0"]))  # type: ignore[arg-type]
        c_s0 = orf_s0 - extra_before
        n_codons = int(match["overlap_len"])  # type: ignore[arg-type]
        codon_rates = np.zeros(n_codons, dtype=np.float64)
        for ci in range(n_codons):
            r_sum = 0.0
            for k in range(3):
                col = c_s0 + ci * 3 + k
                if 0 <= col < len(consensus_fwd):
                    tot_c = counts_fwd[col, :4].sum()
                    if tot_c > 0:
                        ref_bi = _BASE_IDX.get(consensus_fwd[col])
                        if ref_bi is not None:
                            r_sum += float(tot_c - counts_fwd[col, ref_bi]) / float(tot_c)
            codon_rates[ci] = r_sum
        win = min(15, max(1, n_codons))
        sm = np.convolve(codon_rates, np.ones(win) / win, mode="same")
        mut_idx = np.where(sm >= 0.0025)[0]
        if len(mut_idx) > 0:
            lo_aa, hi_aa = int(mut_idx[0]), int(mut_idx[-1])
            in_rate = float(np.mean(codon_rates[lo_aa : hi_aa + 1]))
            out_arr = np.concatenate([codon_rates[:lo_aa], codon_rates[hi_aa + 1 :]])
            out_rate = float(np.mean(out_arr)) if len(out_arr) > 0 else 0.0
            mut_tile = {
                "aa_start_1based": lo_aa + 1,
                "aa_end_1based": hi_aa + 1,
                "mean_codon_mut_rate_in_tile": round(in_rate, 5),
                "mean_codon_mut_rate_outside": round(out_rate, 5),
            }

    # Q-score scale detection
    sample_qs = [
        float(np.median(np.frombuffer(q.encode("ascii"), dtype=np.uint8) - 33))
        for _, q in reads[:200]
        if q
    ]
    med_read_q = float(np.median(sample_qs)) if sample_qs else 0.0
    rec_minbcq = 70 if med_read_q >= 65 else 32
    rec_minqual = 40 if med_read_q >= 65 else 27

    # Infer recommended cluster mode & unified barcode motif
    rec_mode = cluster_mode or ("virtual" if len(final_bcs) == 2 else "uptag")
    rec_motif = str(final_bcs[0]["motif"]) if final_bcs else None

    if write_consensus is not None:
        cons_path = Path(write_consensus)
        cons_path.parent.mkdir(parents=True, exist_ok=True)
        cons_name = title or strip_read_suffix(fq.name)
        cons_path.write_text(f">{cons_name}\n{amplicon_with_bc}\n", encoding="utf-8")

    # Build structured canonical / MANE Select check against the consensus ORF
    canonical_check: dict[str, object] | None = None
    canonical_prov_line: str | None = None
    if protein_seq and match:
        n_mm = int(match.get("n_mismatches", len(match.get("mismatches_sample") or [])))  # type: ignore[arg-type]
        ov_len = int(match["overlap_len"])  # type: ignore[arg-type]
        tgt_len = int(match["target_len"])  # type: ignore[arg-type]
        t_start = int(match.get("target_start_1based", 1))  # type: ignore[arg-type]
        t_end = int(match.get("target_end_1based", ov_len))  # type: ignore[arg-type]
        trunc_n = t_start - 1
        trunc_c = max(0, tgt_len - t_end)
        mm_labels = list(match.get("mismatches_sample") or [])  # type: ignore[arg-type]
        if mane_meta:
            enst_id = str(mane_meta.get("ensembl_transcript_id") or "")
            rs_id = str(mane_meta.get("refseq_transcript_id") or "")
            is_ms = bool(mane_meta.get("is_mane_select"))
            r_lbl = (
                f"{'MANE Select' if is_ms else 'Ensembl canonical'} {enst_id}"
                + (f" / {rs_id}" if rs_id else "")
            )
        else:
            enst_id = ""
            rs_id = ""
            is_ms = False
            r_lbl = ref_label or (Path(protein_fasta).name if protein_fasta else "supplied reference protein")

        status = "PASS" if (n_mm == 0 and trunc_n == 0 and trunc_c == 0) else "MISMATCH"
        canonical_check = {
            "status": status,
            "reference_label": r_lbl,
            "ensembl_transcript_id": enst_id,
            "refseq_transcript_id": rs_id,
            "is_mane_select": is_ms,
            "matches": int(match["matches"]),  # type: ignore[arg-type]
            "target_len": tgt_len,
            "overlap_len": ov_len,
            "n_mismatches": n_mm,
            "mismatch_labels": mm_labels,
            "truncated_n_term_aa": trunc_n,
            "truncated_c_term_aa": trunc_c,
        }
        if status == "MISMATCH":
            diff_parts: list[str] = []
            if mm_labels:
                diff_parts.append(f"diffs={','.join(mm_labels[:10])}")
            if trunc_n or trunc_c:
                diff_parts.append(f"truncation=N-{trunc_n}aa/C-{trunc_c}aa")
            diff_summary = " | ".join(diff_parts) or "mismatch"
            canonical_prov_line = (
                f"MANE_SELECT_CHECK=MISMATCH | ref={r_lbl} | {diff_summary} "
                f"| identity={match['matches']}/{tgt_len}"
            )
            sys.stderr.write(
                f"[WARNING] Consensus ORF differs from {r_lbl}: "
                f"{n_mm} AA mismatch(es) {mm_labels[:10]}"
                + (f", truncation N-{trunc_n}/C-{trunc_c} aa" if (trunc_n or trunc_c) else "")
                + f" ({match['matches']}/{tgt_len} exact). Verify plasmid sequence before running SGE subassembly.\n"
            )
        else:
            canonical_prov_line = f"MANE_SELECT_CHECK=PASS | ref={r_lbl} | identity={match['matches']}/{tgt_len}"

    params_written: str | None = None
    if write_parameters is not None:
        if not final_bcs:
            raise ValueError("Cannot write parameter file: no barcode motif detected")
        if not match:
            raise ValueError("Cannot write parameter file: provide --gene, --protein-seq, or --protein-fasta to locate ORF")
        # If dual-tag barcodes have slightly different inferred motifs of same length, unify to common motif
        if len(final_bcs) == 2 and final_bcs[0]["motif"] != final_bcs[1]["motif"]:
            if final_bcs[0]["length"] != final_bcs[1]["length"]:
                raise ValueError("Detected two barcodes with different lengths; inspect manually before writing parameters")
            rec_motif = "N" * int(final_bcs[0]["length"])  # type: ignore[arg-type]
            for b in bc_fwd:
                b["motif"] = rec_motif
            amplicon_with_bc, final_bcs = _build_amplicon_with_motifs(consensus_fwd, bc_fwd)

        out_p = Path(write_parameters)
        lib_title = title or strip_read_suffix(fq.name)
        ws_path = Path(workspace) if workspace else out_p.resolve().parent / f"{lib_title}_out"
        prov = [
            f"Probe summary: {scanned:,} reads scanned, modal len ~{mode_len} bp, {n_aln2} aligned reads",
            f"Protein match: {match['matches']}/{match['target_len']} aa ({float(match['identity'])*100:.2f}% identity), stop_after={match['has_stop_after']}",
            f"Q-score scale: median read Q={med_read_q:.1f} -> MINBCQ={rec_minbcq}, MINQUAL={rec_minqual}",
        ]
        if canonical_prov_line:
            prov.append(canonical_prov_line)
        if mut_tile:
            prov.append(
                f"Detected mutagenized region: AA {mut_tile['aa_start_1based']}..{mut_tile['aa_end_1based']} "
                f"(rate={mut_tile['mean_codon_mut_rate_in_tile']} vs outside={mut_tile['mean_codon_mut_rate_outside']})"
            )
        _write_parameters_txt(
            out_p,
            title=lib_title,
            fastq_path=fq,
            workspace=ws_path,
            amplicon_seq=amplicon_with_bc,
            barcode_motif=str(rec_motif),
            orf_start=int(match["orf_start_1based"]),  # type: ignore[arg-type]
            orf_end=int(match["orf_end_1based"]),  # type: ignore[arg-type]
            min_bcq=rec_minbcq,
            min_qual=rec_minqual,
            cluster_mode=rec_mode,
            provenance_lines=prov,
        )
        params_written = str(out_p.resolve())

    report: dict[str, object] = {
        "fastq": str(fq),
        "elapsed_sec": round(time.perf_counter() - t0, 2),
        "scanned_reads": scanned,
        "modal_read_len": mode_len,
        "near_mode_reads_in_scan": near_cnt,
        "length_peaks": length_peaks,
        "aligned_reads": n_aln2,
        "amplicon_len": len(amplicon_with_bc),
        "barcodes": final_bcs,
        "recommended_barcode_motif": rec_motif,
        "recommended_cluster_mode": rec_mode,
        "orf_match": match,
        "canonical_check": canonical_check,
        "mutagenized_tile": mut_tile,
        "top_6frame_orfs": None if match else _find_top_orfs(consensus_fwd),
        "median_read_q": round(med_read_q, 1),
        "recommended_minbcq": rec_minbcq,
        "recommended_minqual": rec_minqual,
        "parameters_written": params_written,
    }
    return report
