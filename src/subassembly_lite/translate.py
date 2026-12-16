"""Pure-Python HGVS nucleotide/protein translator (hgvsParseR-compatible), collision tagging, and soft-filtering."""

from __future__ import annotations

import csv
import dataclasses
import gzip
import re
from collections import Counter, defaultdict
from pathlib import Path

try:
    from isal import igzip as fast_gzip
except ImportError:  # pragma: no cover
    fast_gzip = gzip  # type: ignore[assignment]

from subassembly_lite.cluster import ClusterRecord
from subassembly_lite.config import RunConfig

CODON_TABLE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

AA1_TO_AA3: dict[str, str] = {
    "A": "Ala", "C": "Cys", "D": "Asp", "E": "Glu", "F": "Phe",
    "G": "Gly", "H": "His", "I": "Ile", "K": "Lys", "L": "Leu",
    "M": "Met", "N": "Asn", "P": "Pro", "Q": "Gln", "R": "Arg",
    "S": "Ser", "T": "Thr", "V": "Val", "W": "Trp", "Y": "Tyr",
    "*": "Ter",
}

_SUB_RE = re.compile(r"^(-?\d+)([ACGTN])>([ACGTN])$")
_INS_RE = re.compile(r"^(-?\d+)ins([ACGTN]+)$")
_DEL_RE = re.compile(r"^(-?\d+)del$")


@dataclasses.dataclass
class TranslatedCluster:
    virtual_barcode: str
    up_barcode: str
    reads: list[str]
    size: int
    collision: str
    up_tag_collision: str
    geno: str
    hgvsc: str
    hgvsp: str
    codon_changes: str
    codon_hgvs: str
    aa_changes: str
    aa_change_hgvs: str
    off_target: str


def _translate_dna(seq: str) -> str:
    n_codons = len(seq) // 3
    return "".join(CODON_TABLE.get(seq[i * 3 : i * 3 + 3], "X") for i in range(n_codons))


def _format_hgvs_list(prefix: str, items: list[str]) -> str:
    if not items:
        return f"{prefix}="
    if len(items) == 1:
        return f"{prefix}{items[0]}"
    return f"{prefix}[{';'.join(items)}]"


def _aa3(aa1: str) -> str:
    return AA1_TO_AA3.get(aa1, "Xaa")


def _parse_and_split_geno(
    geno: str,
    orf_len: int,
) -> tuple[list[tuple[str, int, str, str]], list[str]]:
    """Split a Pacybara geno string into (in-ORF structured edits, off-target formatted strings)."""
    if geno == "=" or not geno:
        return [], []

    in_orf: list[tuple[str, int, str, str]] = []
    off_target: list[str] = []

    for tok in geno.split(";"):
        m_sub = _SUB_RE.match(tok)
        if m_sub:
            pos = int(m_sub.group(1))
            if 1 <= pos <= orf_len:
                in_orf.append(("sub", pos, m_sub.group(2), m_sub.group(3)))
            else:
                off_target.append(tok)
            continue
        m_ins = _INS_RE.match(tok)
        if m_ins:
            pos = int(m_ins.group(1))
            ins_seq = m_ins.group(2)
            if 1 <= pos <= orf_len:
                in_orf.append(("ins", pos, "", ins_seq))
            else:
                off_target.append(f"{pos - 1}_{pos}ins{ins_seq}")
            continue
        m_del = _DEL_RE.match(tok)
        if m_del:
            pos = int(m_del.group(1))
            if 1 <= pos <= orf_len:
                in_orf.append(("del", pos, "", ""))
            else:
                off_target.append(tok)
            continue
        off_target.append(tok)

    return in_orf, off_target


def _build_hgvsc_items(
    in_orf: list[tuple[str, int, str, str]],
    orf_seq: str,
) -> tuple[list[tuple[int, str]], list[tuple[int, int]], bool]:
    """Build hgvsParseR-compatible c. items, collapsing same-codon MNVs into delins and contiguous dels."""
    dels = sorted(pos for kind, pos, _, _ in in_orf if kind == "del")
    del_runs: list[tuple[int, int]] = []
    for p in dels:
        if del_runs and p == del_runs[-1][1] + 1:
            del_runs[-1] = (del_runs[-1][0], p)
        else:
            del_runs.append((p, p))

    has_indel = bool(del_runs)
    # Group substitutions by codon to collapse same-codon MNVs into start_enddelinsSEQ
    subs_by_codon: dict[int, list[tuple[int, str, str]]] = defaultdict(list)
    c_items: list[tuple[int, str]] = []

    for kind, pos, ref_b, alt_b in in_orf:
        if kind == "sub":
            subs_by_codon[(pos - 1) // 3].append((pos, ref_b, alt_b))
        elif kind == "ins":
            has_indel = True
            c_items.append((pos, f"{pos - 1}_{pos}ins{alt_b}"))

    for c_idx, edits in subs_by_codon.items():
        edits.sort(key=lambda x: x[0])
        if len(edits) == 1:
            pos, rb, ab = edits[0]
            c_items.append((pos, f"{pos}{rb}>{ab}"))
        else:
            p_lo = edits[0][0]
            p_hi = edits[-1][0]
            alt_map = {p: ab for p, _, ab in edits}
            alt_span = "".join(alt_map.get(p, orf_seq[p - 1]) for p in range(p_lo, p_hi + 1))
            c_items.append((p_lo, f"{p_lo}_{p_hi}delins{alt_span}"))

    for s_pos, e_pos in del_runs:
        if s_pos == e_pos:
            c_items.append((s_pos, f"{s_pos}del"))
        else:
            c_items.append((s_pos, f"{s_pos}_{e_pos}del"))

    c_items.sort(key=lambda x: x[0])
    return c_items, del_runs, has_indel


def translate_genotype(
    geno: str,
    orf_seq: str,
    ref_protein: str,
) -> tuple[str, str, str, str, str, str, str]:
    """Translate a Pacybara genotype string into hgvsParseR-compatible columns:
    (hgvsc, hgvsp, codonChanges, codonHGVS, aaChanges, aaChangeHGVS, offTarget).
    """
    orf_len = len(orf_seq)
    in_orf, off_target = _parse_and_split_geno(geno, orf_len)
    off_str = ";".join(off_target) if off_target else ""

    if not in_orf:
        return ("c.=", "p.=", "WT", "c.=", "WT", "p.=", off_str)

    c_items, del_runs, has_indel = _build_hgvsc_items(in_orf, orf_seq)
    hgvsc = _format_hgvs_list("c.", [s for _, s in c_items])

    # 1. Pure substitution path (SNVs & MNVs)
    if not has_indel:
        codon_edits: dict[int, list[tuple[int, str, str]]] = defaultdict(list)
        for _, pos, ref_b, alt_b in in_orf:
            c_idx = (pos - 1) // 3
            codon_edits[c_idx].append(((pos - 1) % 3, ref_b, alt_b))

        codon_changes_list: list[str] = []
        codon_hgvs_list: list[str] = []
        aa_changes_list: list[str] = []
        hgvsp_list: list[str] = []

        for c_idx in sorted(codon_edits):
            aa_pos = c_idx + 1
            ref_codon = orf_seq[c_idx * 3 : c_idx * 3 + 3]
            alt_chars = list(ref_codon)
            for offset, _, alt_b in codon_edits[c_idx]:
                alt_chars[offset] = alt_b
            alt_codon = "".join(alt_chars)
            if alt_codon == ref_codon:
                continue

            codon_changes_list.append(f"{ref_codon}{aa_pos}{alt_codon}")
            if len(codon_edits[c_idx]) == 1:
                off0, rb, ab = codon_edits[c_idx][0]
                codon_hgvs_list.append(f"{c_idx * 3 + off0 + 1}{rb}>{ab}")
            else:
                codon_hgvs_list.append(f"{c_idx * 3 + 1}_{c_idx * 3 + 3}delins{alt_codon}")

            ref_aa = CODON_TABLE.get(ref_codon, "X")
            alt_aa = CODON_TABLE.get(alt_codon, "X")
            if ref_aa == alt_aa:
                aa_changes_list.append(f"{ref_aa}{aa_pos}{alt_aa}")
                hgvsp_list.append(f"{_aa3(ref_aa)}{aa_pos}=")
            else:
                aa_changes_list.append(f"{ref_aa}{aa_pos}{alt_aa}")
                hgvsp_list.append(f"{_aa3(ref_aa)}{aa_pos}{_aa3(alt_aa)}")

        if not codon_changes_list:
            return ("c.=", "p.=", "WT", "c.=", "WT", "p.=", off_str)

        hgvsp_str = _format_hgvs_list("p.", hgvsp_list)
        return (
            hgvsc,
            hgvsp_str,
            "|".join(codon_changes_list),
            _format_hgvs_list("c.", codon_hgvs_list),
            "|".join(aa_changes_list),
            hgvsp_str,
            off_str,
        )

    # 2. Indel path: check net reading-frame shift first
    del_set = {pos for kind, pos, _, _ in in_orf if kind == "del"}
    subs_by_pos = {pos: alt_b for kind, pos, _, alt_b in in_orf if kind == "sub"}
    ins_by_pos: dict[int, list[str]] = defaultdict(list)
    for kind, pos, _, alt_b in in_orf:
        if kind == "ins":
            ins_by_pos[pos].append(alt_b)

    total_ins = sum(len(s) for seqs in ins_by_pos.values() for s in seqs)
    total_del = len(del_set)
    delta_nt = total_ins - total_del

    # Frameshift if net length isn't 3n OR any individual indel is non-3n (e.g. 3 distant +1bp insertions)
    has_non3n_del = any((e_pos - s_pos + 1) % 3 != 0 for s_pos, e_pos in del_runs)
    has_non3n_ins = any(sum(len(s) for s in seqs) % 3 != 0 for seqs in ins_by_pos.values())
    if delta_nt % 3 != 0 or has_non3n_del or has_non3n_ins:
        # First frameshifting indel position determines the fs codon (matching hgvsParseR)
        fs_positions: list[int] = []
        for s_pos, e_pos in del_runs:
            if (e_pos - s_pos + 1) % 3 != 0:
                fs_positions.append(s_pos)
        for pos, seqs in ins_by_pos.items():
            if sum(len(s) for s in seqs) % 3 != 0:
                fs_positions.append(max(1, pos - 1))
        first_nt = min(fs_positions) if fs_positions else min(pos for _, pos, _, _ in in_orf)
        c_idx = min(len(ref_protein) - 1, max(0, (first_nt - 1) // 3))
        aa_pos = c_idx + 1
        ref_codon = orf_seq[c_idx * 3 : c_idx * 3 + 3]
        ref_a = ref_protein[c_idx]
        p_fs = f"p.{_aa3(ref_a)}{aa_pos}fs"
        return (
            hgvsc,
            p_fs,
            f"{ref_codon}{aa_pos}indel",
            hgvsc,
            f"{ref_a}{aa_pos}fs",
            p_fs,
            off_str,
        )

    # In-frame indels (possibly combined with substitutions)
    # Handle clean in-frame 3n deletions and/or 3n insertions + independent substitutions codon-by-codon
    all_dels_inframe = all((e - s + 1) % 3 == 0 for s, e in del_runs)
    all_ins_inframe = all(len(seqs) == 1 and len(seqs[0]) % 3 == 0 and (pos - 1) % 3 == 0 for pos, seqs in ins_by_pos.items())
    if all_dels_inframe and all_ins_inframe:
        del_codon_ranges: list[tuple[int, int, int, int]] = []
        indel_covered_codons: set[int] = set()
        for s_pos, e_pos in del_runs:
            cs = (s_pos - 1) // 3
            ce = (e_pos - 1) // 3
            del_codon_ranges.append((cs, ce, s_pos, e_pos))
            for ci in range(cs, ce + 1):
                indel_covered_codons.add(ci)
        for pos in ins_by_pos:
            ci = max(0, (pos - 1) // 3 - 1)
            indel_covered_codons.add(ci)

        sub_codons: dict[int, list[tuple[int, str, str]]] = defaultdict(list)
        overlap_sub = False
        for pos, alt_b in subs_by_pos.items():
            ci = (pos - 1) // 3
            if ci in indel_covered_codons:
                overlap_sub = True
                break
            sub_codons[ci].append(((pos - 1) % 3, orf_seq[pos - 1], alt_b))

        if not overlap_sub:
            events: list[tuple[int, str, list[str], list[str], list[str], list[str]]] = []

            for ci, edits in sub_codons.items():
                aa_pos = ci + 1
                ref_codon = orf_seq[ci * 3 : ci * 3 + 3]
                alt_chars = list(ref_codon)
                for off, _, ab in edits:
                    alt_chars[off] = ab
                alt_codon = "".join(alt_chars)
                if alt_codon == ref_codon:
                    continue
                ref_a = CODON_TABLE.get(ref_codon, "X")
                alt_a = CODON_TABLE.get(alt_codon, "X")
                if len(edits) == 1:
                    off0, rb, ab = edits[0]
                    ch = f"{ci * 3 + off0 + 1}{rb}>{ab}"
                else:
                    ch = f"{ci * 3 + 1}_{ci * 3 + 3}delins{alt_codon}"
                p_tok = f"{_aa3(ref_a)}{aa_pos}=" if ref_a == alt_a else f"{_aa3(ref_a)}{aa_pos}{_aa3(alt_a)}"
                events.append((ci, p_tok, [f"{ref_codon}{aa_pos}{alt_codon}"], [ch], [f"{ref_a}{aa_pos}{alt_a}"], [p_tok]))

            for pos, seqs in sorted(ins_by_pos.items()):
                ins_dna = seqs[0]
                ins_aa = _translate_dna(ins_dna)
                ins_3 = "".join(_aa3(a) for a in ins_aa)
                left_ci = max(0, (pos - 1) // 3 - 1)
                right_ci = min(len(ref_protein) - 1, (pos - 1) // 3)
                left_aa = ref_protein[left_ci]
                right_aa = ref_protein[right_ci]
                left_codon = orf_seq[left_ci * 3 : left_ci * 3 + 3]
                p_tok = f"{_aa3(left_aa)}{left_ci + 1}_{_aa3(right_aa)}{right_ci + 1}ins{ins_3}"
                aa_hgvs_tok = f"{_aa3(left_aa)}{left_ci + 1}_{_aa3(left_aa)}{left_ci + 1}delins{_aa3(left_aa)}{ins_3}"
                events.append((
                    left_ci,
                    p_tok,
                    [f"{left_codon}{left_ci + 1}{left_codon}{ins_dna}"],
                    [f"{pos - 1}_{pos}ins{ins_dna}"],
                    [f"{left_aa}{left_ci + 1}{left_aa}{ins_aa}"],
                    [aa_hgvs_tok],
                ))

            for cs, ce, s_pos, e_pos in del_codon_ranges:
                n_del_codons = (e_pos - s_pos + 1) // 3
                if (s_pos - 1) % 3 == 0:
                    # Exact codon-aligned deletion
                    if n_del_codons == 1:
                        p_tok = f"{_aa3(ref_protein[cs])}{cs + 1}del"
                    else:
                        p_tok = f"{_aa3(ref_protein[cs])}{cs + 1}_{_aa3(ref_protein[ce])}{ce + 1}del"
                    c_chgs = [f"{orf_seq[ci*3:ci*3+3]}{ci + 1}" for ci in range(cs, ce + 1)]
                    c_hgvs = [f"{ci*3 + 1}_{ci*3 + 3}del" for ci in range(cs, ce + 1)]
                    aa_chgs = [f"{ref_protein[ci]}{ci + 1}-" for ci in range(cs, ce + 1)]
                    aa_hgvs = [f"{_aa3(ref_protein[ci])}{ci + 1}del" for ci in range(cs, ce + 1)]
                    events.append((cs, p_tok, c_chgs, c_hgvs, aa_chgs, aa_hgvs))
                else:
                    # Mid-codon in-frame deletion (spans cs..ce; forms 1 hybrid codon + removes n_del_codons)
                    span_dna = orf_seq[cs * 3 : (ce + 1) * 3]
                    rel_s = (s_pos - 1) - cs * 3
                    rel_e = e_pos - cs * 3
                    rem_codon = span_dna[:rel_s] + span_dna[rel_e:]
                    # rem_codon has length 3 (since span is (n_del+1)*3 and we deleted n_del*3)
                    rem_aa = CODON_TABLE.get(rem_codon, "X")
                    ref_first_codon = orf_seq[cs * 3 : cs * 3 + 3]
                    ref_first_aa = ref_protein[cs]
                    if rem_codon == ref_first_codon:
                        # Hybrid codon is identical to ref codon cs -> pure deletion of cs+1..ce
                        if cs + 1 == ce:
                            p_tok = f"{_aa3(ref_protein[ce])}{ce + 1}del"
                        else:
                            p_tok = f"{_aa3(ref_protein[cs + 1])}{cs + 2}_{_aa3(ref_protein[ce])}{ce + 1}del"
                    else:
                        p_tok = f"{_aa3(ref_first_aa)}{cs + 1}_{_aa3(ref_protein[ce])}{ce + 1}delins{_aa3(rem_aa)}"
                    c_chgs: list[str] = []
                    c_hgvs: list[str] = []
                    aa_chgs: list[str] = []
                    aa_hgvs: list[str] = []
                    if rem_codon != ref_first_codon:
                        c_chgs.append(f"{ref_first_codon}{cs + 1}{rem_codon}")
                        diffs = [k for k in range(3) if ref_first_codon[k] != rem_codon[k]]
                        if len(diffs) == 1:
                            k = diffs[0]
                            c_hgvs.append(f"{cs*3 + k + 1}{ref_first_codon[k]}>{rem_codon[k]}")
                        else:
                            c_hgvs.append(f"{cs*3 + 1}_{cs*3 + 3}delins{rem_codon}")
                        aa_chgs.append(f"{ref_first_aa}{cs + 1}{rem_aa}")
                        aa_hgvs.append(
                            f"{_aa3(ref_first_aa)}{cs + 1}="
                            if ref_first_aa == rem_aa
                            else f"{_aa3(ref_first_aa)}{cs + 1}{_aa3(rem_aa)}"
                        )
                    for ci in range(cs + 1, ce + 1):
                        c_chgs.append(f"{orf_seq[ci*3:ci*3+3]}{ci + 1}")
                        c_hgvs.append(f"{ci*3 + 1}_{ci*3 + 3}del")
                        aa_chgs.append(f"{ref_protein[ci]}{ci + 1}-")
                        aa_hgvs.append(f"{_aa3(ref_protein[ci])}{ci + 1}del")
                    events.append((cs, p_tok, c_chgs, c_hgvs, aa_chgs, aa_hgvs))

            events.sort(key=lambda e: e[0])
            hgvsp_toks = [e[1] for e in events]
            all_c_chgs = [x for e in events for x in e[2]]
            all_c_hgvs = [x for e in events for x in e[3]]
            all_aa_chgs = [x for e in events for x in e[4]]
            all_aa_hgvs = [x for e in events for x in e[5]]
            return (
                hgvsc,
                _format_hgvs_list("p.", hgvsp_toks),
                "|".join(all_c_chgs),
                _format_hgvs_list("c.", all_c_hgvs),
                "|".join(all_aa_chgs),
                _format_hgvs_list("p.", all_aa_hgvs),
                off_str,
            )

    # General in-frame insertion / complex delins fallback
    mut_parts: list[str] = []
    for pos1 in range(1, orf_len + 1):
        if pos1 in ins_by_pos:
            mut_parts.extend(ins_by_pos[pos1])
        if pos1 in del_set:
            continue
        mut_parts.append(subs_by_pos.get(pos1, orf_seq[pos1 - 1]))
    if (orf_len + 1) in ins_by_pos:
        mut_parts.extend(ins_by_pos[orf_len + 1])

    mut_orf = "".join(mut_parts)
    mut_prot = _translate_dna(mut_orf)
    if mut_prot == ref_protein:
        return (hgvsc, "p.=", "indel", hgvsc, "silent", "p.=", off_str)

    min_aa = min(len(ref_protein), len(mut_prot))
    first_diff = 0
    while first_diff < min_aa and ref_protein[first_diff] == mut_prot[first_diff]:
        first_diff += 1
    r_end = len(ref_protein)
    m_end = len(mut_prot)
    while r_end > first_diff and m_end > first_diff and ref_protein[r_end - 1] == mut_prot[m_end - 1]:
        r_end -= 1
        m_end -= 1

    ref_seg = ref_protein[first_diff:r_end]
    mut_seg = mut_prot[first_diff:m_end]
    p_start = first_diff + 1
    p_end = r_end

    if not mut_seg and ref_seg:
        if len(ref_seg) == 1:
            p_hgvs = f"p.{_aa3(ref_seg[0])}{p_start}del"
            aa_chg = f"{ref_seg[0]}{p_start}-"
        else:
            p_hgvs = f"p.{_aa3(ref_seg[0])}{p_start}_{_aa3(ref_seg[-1])}{p_end}del"
            aa_chg = "|".join(f"{ref_seg[i]}{p_start + i}-" for i in range(len(ref_seg)))
    elif not ref_seg and mut_seg:
        left_p = max(1, first_diff)
        right_p = min(len(ref_protein), first_diff + 1)
        left_aa = ref_protein[left_p - 1]
        right_aa = ref_protein[right_p - 1]
        ins_3 = "".join(_aa3(a) for a in mut_seg)
        p_hgvs = f"p.{_aa3(left_aa)}{left_p}_{_aa3(right_aa)}{right_p}ins{ins_3}"
        aa_chg = f"{left_aa}{left_p}{left_aa}{mut_seg}"
    else:
        ins_3 = "".join(_aa3(a) for a in mut_seg)
        if len(ref_seg) == 1:
            p_hgvs = f"p.{_aa3(ref_seg[0])}{p_start}delins{ins_3}"
        else:
            p_hgvs = f"p.{_aa3(ref_seg[0])}{p_start}_{_aa3(ref_seg[-1])}{p_end}delins{ins_3}"
        aa_chg = f"{ref_seg[0]}{p_start}{mut_seg}"

    return (hgvsc, p_hgvs, "indel", hgvsc, aa_chg, p_hgvs, off_str)


def translate_and_filter(
    clusters: list[ClusterRecord],
    cfg: RunConfig,
    log_fn=print,
) -> tuple[list[TranslatedCluster], list[TranslatedCluster], list[TranslatedCluster], dict[str, int]]:
    """Translate clusters, tag collisions, and produce strict-filtered and soft-filtered sets."""
    log_fn(f"[5/5] Translating {len(clusters):,} clusters to HGVS/protein consequences & filtering...")
    orf_seq = cfg.orf_seq
    ref_protein = _translate_dna(orf_seq)

    vbc_counts = Counter(c.virtual_barcode for c in clusters)
    up_counts = Counter(c.up_barcode for c in clusters)

    geno_cache: dict[str, tuple[str, str, str, str, str, str, str]] = {}
    translated: list[TranslatedCluster] = []

    for c in clusters:
        res = geno_cache.get(c.geno)
        if res is None:
            res = translate_genotype(c.geno, orf_seq, ref_protein)
            geno_cache[c.geno] = res
        hgvsc, hgvsp, codon_chg, codon_hgvs, aa_chg, aa_hgvs, off_t = res
        translated.append(
            TranslatedCluster(
                virtual_barcode=c.virtual_barcode,
                up_barcode=c.up_barcode,
                reads=c.reads,
                size=c.size,
                collision="collision" if vbc_counts[c.virtual_barcode] > 1 else "",
                up_tag_collision="collision" if up_counts[c.up_barcode] > 1 else "",
                geno=c.geno,
                hgvsc=hgvsc,
                hgvsp=hgvsp,
                codon_changes=codon_chg,
                codon_hgvs=codon_hgvs,
                aa_changes=aa_chg,
                aa_change_hgvs=aa_hgvs,
                off_target=off_t,
            )
        )

    strict = [
        tc
        for tc in translated
        if tc.up_tag_collision == "" and tc.size >= cfg.min_cluster_size
    ]

    up_tot_reads: dict[str, int] = defaultdict(int)
    for tc in translated:
        up_tot_reads[tc.up_barcode] += tc.size

    soft: list[TranslatedCluster] = []
    non_dominant_gt1 = 0
    for tc in translated:
        tot = up_tot_reads[tc.up_barcode]
        is_dominant = (tc.size / tot) > cfg.softfilter_min_ratio if tot > 0 else False
        if is_dominant:
            if tc.size > 1:
                soft.append(tc)
        else:
            if tc.size > 1:
                non_dominant_gt1 += 1

    fates = {
        "clean": sum(1 for tc in soft if tc.collision == ""),
        "dominant": sum(1 for tc in soft if tc.collision == "collision"),
        "non_dominant": non_dominant_gt1,
    }
    log_fn(
        f"      Translation done ({len(geno_cache):,} unique genotypes): "
        f"{len(strict):,} strict-filtered, {len(soft):,} soft-filtered clusters."
    )
    return translated, strict, soft, fates


def write_cluster_outputs(
    cluster_dir: Path,
    clusters: list[ClusterRecord],
    translated: list[TranslatedCluster],
    strict: list[TranslatedCluster],
    soft: list[TranslatedCluster],
) -> None:
    """Write standard Pacybara gzipped CSV output files."""
    cluster_dir.mkdir(parents=True, exist_ok=True)

    with fast_gzip.open(cluster_dir / "clusters.csv.gz", "wt", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["virtualBarcode", "upBarcode", "reads", "size", "geno"])
        for c in clusters:
            w.writerow([c.virtual_barcode, c.up_barcode, "|".join(c.reads), c.size, c.geno])

    transl_header = [
        "virtualBarcode", "upBarcode", "reads", "size", "collision", "upTagCollision",
        "geno", "hgvsc", "hgvsp", "codonChanges", "codonHGVS", "aaChanges", "aaChangeHGVS",
        "offTarget",
    ]
    with fast_gzip.open(cluster_dir / "clusters_transl.csv.gz", "wt", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(transl_header)
        for tc in translated:
            w.writerow([
                tc.virtual_barcode, tc.up_barcode, "|".join(tc.reads), tc.size,
                tc.collision, tc.up_tag_collision, tc.geno, tc.hgvsc, tc.hgvsp,
                tc.codon_changes, tc.codon_hgvs, tc.aa_changes, tc.aa_change_hgvs,
                tc.off_target or "NA",
            ])

    with fast_gzip.open(cluster_dir / "clusters_transl_filtered.csv.gz", "wt", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow([
            "barcode", "hgvsc", "hgvsp", "codonChanges", "codonHGVS",
            "aaChanges", "aaChangeHGVS", "offTarget", "size",
        ])
        for tc in strict:
            w.writerow([
                tc.up_barcode, tc.hgvsc, tc.hgvsp, tc.codon_changes, tc.codon_hgvs,
                tc.aa_changes, tc.aa_change_hgvs, tc.off_target or "NA", tc.size,
            ])

    with fast_gzip.open(cluster_dir / "clusters_transl_softfilter.csv.gz", "wt", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(transl_header)
        for tc in soft:
            w.writerow([
                tc.virtual_barcode, tc.up_barcode, "|".join(tc.reads), tc.size,
                tc.collision, tc.up_tag_collision, tc.geno, tc.hgvsc, tc.hgvsp,
                tc.codon_changes, tc.codon_hgvs, tc.aa_changes, tc.aa_change_hgvs,
                tc.off_target or "NA",
            ])
