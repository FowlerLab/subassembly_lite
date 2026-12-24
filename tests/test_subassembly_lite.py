"""Unit and end-to-end verification tests for subassembly-lite."""

from __future__ import annotations

import gzip
import random
from pathlib import Path

import mappy as mp
import pytest
from rapidfuzz.distance import Levenshtein

from subassembly_lite.align_extract import _extract_single_hit
from subassembly_lite.barcode_graph import find_barcode_neighbors
from subassembly_lite.config import RunConfig, parse_sample_sheet
from subassembly_lite.pipeline import run_library
from subassembly_lite.translate import _translate_dna, translate_genotype


def _make_synthetic_amplicon() -> tuple[str, int, int, str]:
    rng = random.Random(42)
    flank5 = "".join(rng.choice("ACGT") for _ in range(120))
    bc = "NNNNNNNNNNNNNNNN"
    linker5 = "".join(rng.choice("ACGT") for _ in range(40))
    codons = ["ATG"] + [rng.choice(["GCT", "GAA", "CTG", "AAG", "CCA", "TTC", "GGT"]) for _ in range(28)] + ["TAA"]
    orf = "".join(codons)
    linker3 = "".join(rng.choice("ACGT") for _ in range(40))
    flank3 = "".join(rng.choice("ACGT") for _ in range(120))
    amplicon = flank5 + bc + linker5 + orf + linker3 + bc + flank3
    orf_start = len(flank5) + len(bc) + len(linker5) + 1
    orf_end = orf_start + len(orf) - 1
    return amplicon, orf_start, orf_end, bc


def test_config_coordinates_and_excision():
    amp, orf_s, orf_e, bc = _make_synthetic_amplicon()
    cfg = RunConfig(
        title="test",
        infastq=Path("dummy.fastq.gz"),
        workspace=Path("out"),
        amplicon_name="synth",
        amplicon_seq=amp,
        barcode=bc,
        orf_start=orf_s,
        orf_end=orf_e,
        cluster_mode="virtual",
    )
    assert cfg.barcode_positions_1based == (121, 121 + 16 + 40 + 90 + 40)
    assert cfg.orf_seq.startswith("ATG")
    assert cfg.orf_seq.endswith("TAA")
    assert cfg.ref_nobc[cfg.orf_start_nobc_0based : cfg.orf_end_nobc_0based_excl] == cfg.orf_seq


def test_extract_forward_and_revcomp_and_mutations():
    amp, orf_s, orf_e, bc = _make_synthetic_amplicon()
    cfg = RunConfig(
        title="test",
        infastq=Path("dummy.fastq.gz"),
        workspace=Path("out"),
        amplicon_name="synth",
        amplicon_seq=amp,
        barcode=bc,
        orf_start=orf_s,
        orf_end=orf_e,
        cluster_mode="virtual",
    )
    ref = cfg.ref_nobc
    p1, p2 = cfg.barcode_positions_nobc_0based
    bc1 = "ACGTACGTACGTACGT"
    bc2 = "TGCATGCATGCATGCA"

    orf_pos0 = cfg.orf_start_nobc_0based
    orig_base = ref[orf_pos0 + 3]
    alt_base = "C" if orig_base != "C" else "G"
    mut_ref = ref[: orf_pos0 + 3] + alt_base + ref[orf_pos0 + 4 :]
    read_fwd = mut_ref[:p1] + bc1 + mut_ref[p1:p2] + bc2 + mut_ref[p2:]
    qual_fwd = "I" * len(read_fwd)

    aligner = mp.Aligner(seq=ref, preset="map-hifi", best_n=1)

    hit_f = next(aligner.map(read_fwd, cs=True))
    assert hit_f.strand == 1
    bcs_f, vars_f = _extract_single_hit(
        hit_f, read_fwd, qual_fwd, ref, cfg.barcode_positions_nobc_0based, cfg.bc_len, cfg.orf_start_nobc_0based
    )
    assert [b[0] for b in bcs_f] == [bc1, bc2]
    assert vars_f == [(f"4{orig_base}>{alt_base}", ord("I") - 33)]

    read_rc = mp.revcomp(read_fwd)
    qual_rc = qual_fwd[::-1]
    hit_r = next(aligner.map(read_rc, cs=True))
    assert hit_r.strand == -1
    bcs_r, vars_r = _extract_single_hit(
        hit_r, read_rc, qual_rc, ref, cfg.barcode_positions_nobc_0based, cfg.bc_len, cfg.orf_start_nobc_0based
    )
    assert [b[0] for b in bcs_r] == [bc1, bc2]
    assert vars_r == [(f"4{orig_base}>{alt_base}", ord("I") - 33)]


def test_extract_multibase_deletion_exact_coordinates():
    """Verify multi-base deletions report exact 5' start..end positions (not shifted by L-1)."""
    amp, orf_s, orf_e, bc = _make_synthetic_amplicon()
    cfg = RunConfig(
        title="test_del",
        infastq=Path("dummy.fastq.gz"),
        workspace=Path("out"),
        amplicon_name="synth",
        amplicon_seq=amp,
        barcode=bc,
        orf_start=orf_s,
        orf_end=orf_e,
    )
    ref = cfg.ref_nobc
    p1, p2 = cfg.barcode_positions_nobc_0based
    o0 = cfg.orf_start_nobc_0based
    # Delete 9 bp at 1-based ORF positions 10..18 (codons 4..6)
    del_s0 = o0 + 9
    del_e0 = o0 + 18
    read = ref[:p1] + "ACGTACGTACGTACGT" + ref[p1:del_s0] + ref[del_e0:p2] + "TGCATGCATGCATGCA" + ref[p2:]
    aligner = mp.Aligner(seq=ref, preset="map-hifi", best_n=1)
    hit = next(aligner.map(read, cs=True))
    _, variants = _extract_single_hit(
        hit, read, "I" * len(read), ref, cfg.barcode_positions_nobc_0based, cfg.bc_len, o0
    )
    del_positions = [int(m[:-3]) for m, _ in variants if m.endswith("del")]
    assert len(del_positions) == 9
    # Reconstructed deleted sequence must reproduce exact read ORF
    mut_orf = "".join(ch for i, ch in enumerate(cfg.orf_seq, start=1) if i not in set(del_positions))
    assert mut_orf == cfg.orf_seq[:9] + cfg.orf_seq[18:]


@pytest.mark.parametrize("max_diff", [1, 2])
def test_pigeonhole_barcode_graph_matches_bruteforce(max_diff: int):
    rng = random.Random(123 + max_diff)
    bcs: list[str] = []
    for _ in range(80):
        seq = "".join(rng.choice("GC") if i % 2 == 0 else rng.choice("AT") for i in range(20))
        bcs.append(seq)
    for base_bc in bcs[:25]:
        pos = rng.randrange(len(base_bc))
        bcs.append(base_bc[:pos] + ("A" if base_bc[pos] != "A" else "T") + base_bc[pos + 1 :])
        bcs.append(base_bc[:pos] + base_bc[pos + 1 :])
        bcs.append(base_bc[:pos] + "G" + base_bc[pos:])
        p2 = (pos + 7) % (len(base_bc) - 1)
        s1 = base_bc[:pos] + base_bc[pos + 1 :]
        bcs.append(s1[:p2] + ("C" if s1[p2] != "C" else "G") + s1[p2 + 1 :])

    bcs = list(dict.fromkeys(bcs))
    got = find_barcode_neighbors(bcs, max_diff=max_diff, log_fn=lambda *_: None)
    got_pairs = {(d, i, j) for d, lst in got.items() for i, j in lst}

    expected_pairs = set()
    for i in range(len(bcs)):
        for j in range(i + 1, len(bcs)):
            d = Levenshtein.distance(bcs[i], bcs[j])
            if 1 <= d <= max_diff:
                expected_pairs.add((d, i, j))

    assert got_pairs == expected_pairs


def test_hgvs_translation_cases():
    orf = "ATGGCTGAACTGAAGTAA"  # M A E L K *
    prot = _translate_dna(orf)
    assert prot == "MAELK*"

    assert translate_genotype("=", orf, prot) == ("c.=", "p.=", "WT", "c.=", "WT", "p.=", "")

    res = translate_genotype("4G>A", orf, prot)
    assert res[0] == "c.4G>A"
    assert res[1] == "p.Ala2Thr"
    assert res[2] == "GCT2ACT"
    assert res[4] == "A2T"

    res_mnv = translate_genotype("4G>T;5C>T", orf, prot)
    assert res_mnv[0] == "c.4_5delinsTT"
    assert res_mnv[1] == "p.Ala2Phe"
    assert res_mnv[2] == "GCT2TTT"
    assert res_mnv[4] == "A2F"

    res_syn = translate_genotype("6T>C", orf, prot)
    assert res_syn[1] == "p.Ala2="
    assert res_syn[4] == "A2A"
    assert res_syn[5] == "p.Ala2="

    res_del = translate_genotype("4del;5del;6del", orf, prot)
    assert res_del[0] == "c.4_6del"
    assert res_del[1] == "p.Ala2del"
    assert res_del[4] == "A2-"

    res_fs = translate_genotype("4del", orf, prot)
    assert res_fs[0] == "c.4del"
    assert res_fs[1] == "p.Ala2fs"
    assert res_fs[4] == "A2fs"

    # Three separate 1-bp insertions (net +3) must still report frameshift at first indel
    res_3ins = translate_genotype("5insG;10insC;14insA", orf, prot)
    assert res_3ins[1] == "p.Ala2fs"
    assert res_3ins[4] == "A2fs"

    # Independent substitution + codon-aligned in-frame 3-bp insertion
    res_sub_ins = translate_genotype("4G>A;13insGGT", orf, prot)
    assert res_sub_ins[4] == "A2T|L4LG"

    res_off = translate_genotype("-10A>G;4G>A;50C>T", orf, prot)
    assert res_off[0] == "c.4G>A"
    assert res_off[6] == "-10A>G;50C>T"


def test_end_to_end_synthetic_nonunique_and_error_merge(tmp_path: Path):
    amp, orf_s, orf_e, bc = _make_synthetic_amplicon()
    cfg = RunConfig(
        title="synth_e2e",
        infastq=tmp_path / "reads.fastq.gz",
        workspace=tmp_path / "ws",
        amplicon_name="synth",
        amplicon_seq=amp,
        barcode=bc,
        orf_start=orf_s,
        orf_end=orf_e,
        max_qdrops=5,
        min_bcq=20,
        min_jaccard=0.2,
        min_matches=1,
        max_diff=1,
        min_qual=30,
        cluster_mode="uptag",
    )
    ref = cfg.ref_nobc
    p1, p2 = cfg.barcode_positions_nobc_0based
    o0 = cfg.orf_start_nobc_0based

    def _mutate(seq: str, rel1: int, alt: str) -> str:
        idx = o0 + rel1 - 1
        return seq[:idx] + alt + seq[idx + 1 :]

    def _alt(seq: str, rel1: int) -> str:
        cur = seq[o0 + rel1 - 1]
        return "C" if cur != "C" else "G"

    bc_coll = "AAAAAAAAAAAAAAAA"
    bc_main = "CCCCCCCCCCCCCCCC"
    bc_err1 = "CCCCCCCCCCCCCCCG"
    bc_down = "TTTTTTTTTTTTTTTT"

    mut_a = _mutate(ref, 4, _alt(ref, 4))
    mut_b = _mutate(ref, 16, _alt(ref, 16))
    mut_c = _mutate(ref, 28, _alt(ref, 28))

    def _make_read(body: str, ubc: str) -> str:
        return body[:p1] + ubc + body[p1:p2] + bc_down + body[p2:]

    reads: list[tuple[str, str, str]] = []
    for i in range(4):
        s = _make_read(mut_a, bc_coll)
        reads.append((f"collA_{i}", s, "I" * len(s)))
    for i in range(3):
        s = _make_read(mut_b, bc_coll)
        reads.append((f"collB_{i}", s, "I" * len(s)))

    for i in range(6):
        if i == 0:
            idx = o0 + 49
            s = mut_c[:p1] + bc_main + mut_c[p1:idx] + mut_c[idx + 1 : p2] + bc_down + mut_c[p2:]
            q = list("I" * len(s))
            q_del = p1 + len(bc_main) + (idx - p1)
            q[q_del - 1] = "!"
            q[q_del] = "!"
            reads.append((f"main_{i}", s, "".join(q)))
        else:
            s = _make_read(mut_c, bc_main)
            reads.append((f"main_{i}", s, "I" * len(s)))

    s_err = _make_read(mut_c, bc_err1)
    reads.append(("err_0", s_err, "I" * len(s_err)))

    with gzip.open(cfg.infastq, "wt", encoding="ascii") as fh:
        for rid, s, q in reads:
            fh.write(f"@{rid}\n{s}\n+\n{q}\n")

    summary = run_library(cfg, workers=1, skip_qc=False, log_fn=lambda *_: None)
    assert summary["reads"]["passing"] == 14
    assert summary["clusters"]["total_final_clusters"] == 3
    assert summary["clusters"]["nonunique_up_barcodes"] == 1
    assert (cfg.workspace / "reads_clustering" / "qc" / "qc_report.html").exists()
    assert (cfg.workspace / "reads_clustering" / "qc" / "bcFrequencyUsability.pdf").exists()
    assert "barcode_frequency" in summary
    assert summary["barcode_frequency"]["total_unique_barcodes"] == 2


def test_parse_fowlerlab_sample_sheet(tmp_path: Path):
    amp, orf_s, orf_e, bc = _make_synthetic_amplicon()
    five = amp[: orf_s - 1]
    target = amp[orf_s - 1 : orf_e]
    three = amp[orf_e:]
    sheet = tmp_path / "sheet.csv"
    sheet.write_text(
        "\ufeffgene,assay,fragment,fiveprime,target,threeprime,fastq,maxdiff\n"
        f"SOS1,abundance,na,{five},{target},{three},sos1.fastq.gz,1\n"
        f"KSR1,activity,nterm,{five},{target},{three},ksr1.fastq.gz,\n",
        encoding="utf-8",
    )
    cfgs = parse_sample_sheet(sheet, output_dir=tmp_path / "out", data_dir=tmp_path)
    assert len(cfgs) == 2
    assert cfgs[0].title.endswith("_SOS1_abundance_na")
    assert cfgs[0].bc_len == 16
    assert cfgs[0].max_diff == 1
    assert cfgs[1].title.endswith("_KSR1_activity_nterm")


def test_barcode_frequency_usability_metrics_and_plot(tmp_path: Path):
    """Verify Option C barcode-frequency metrics, top-50% counts, and high->low depth bin order."""
    from subassembly_lite.qc import _plot_barcode_frequency_usability, compute_barcode_frequency_metrics
    from subassembly_lite.translate import TranslatedCluster
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    amp, orf_s, orf_e, bc = _make_synthetic_amplicon()
    cfg = RunConfig(
        title="bc_freq_test",
        infastq=tmp_path / "r.fastq.gz",
        workspace=tmp_path / "ws",
        amplicon_name="test",
        amplicon_seq=amp,
        barcode=bc,
        orf_start=orf_s,
        orf_end=orf_e,
    )

    def _tc(bc_seq: str, size: int, aa: str, coll: str = "") -> TranslatedCluster:
        return TranslatedCluster(
            virtual_barcode=bc_seq,
            up_barcode=bc_seq,
            reads=[],
            size=size,
            collision=coll,
            up_tag_collision=coll,
            geno="",
            hgvsc="c.=",
            hgvsp="p.=",
            codon_changes="",
            codon_hgvs="",
            aa_changes=aa,
            aa_change_hgvs="",
            off_target="",
        )

    # Construct 10 unique barcodes covering all 4 fates and multiple depth bins:
    # Top 5 (D1-D5):
    #   BC01: 40 reads ambiguous collision (20 + 20) -> unusable
    #   BC02: 20 reads dominant collision (16 + 4, 80% > 66.6%) -> usable (soft)
    #   BC03..BC05: 12, 10, 8 reads clean -> usable (strict & soft)
    # Bottom 5 (D6-D10):
    #   BC06..BC07: 4, 2 reads clean -> usable
    #   BC08..BC10: 1 read singletons -> unusable
    translated = [
        _tc("AAAAAAAAAAAAAAAA", 20, "A2V", "collision"),
        _tc("AAAAAAAAAAAAAAAA", 20, "A3V", "collision"),
        _tc("CCCCCCCCCCCCCCCC", 16, "A4V", "collision"),
        _tc("CCCCCCCCCCCCCCCC", 4, "A5V", "collision"),
        _tc("GGGGGGGGGGGGGGGG", 12, "A6V"),
        _tc("TTTTTTTTTTTTTTTT", 10, "A7V"),
        _tc("ACACACACACACACAC", 8, "A8V"),
        _tc("GTGTGTGTGTGTGTGT", 4, "A9V"),
        _tc("AGAGAGAGAGAGAGAG", 2, "A10V"),
        _tc("CTCTCTCTCTCTCTCT", 1, "A11V"),
        _tc("TATATAATATATATAT", 1, "A12V"),
        _tc("CGCGCGCGCGCGCGCG", 1, "A13V"),
    ]

    metrics = compute_barcode_frequency_metrics(translated, cfg)
    assert metrics["total_unique_barcodes"] == 10
    top50 = metrics["top_50_pct"]
    assert top50["n_barcodes"] == 5
    assert top50["min_reads"] == 8
    assert top50["usable_soft_n"] == 4       # BC02 (dom) + BC03..BC05 (clean)
    assert top50["usable_strict_n"] == 3     # BC03..BC05
    assert top50["usable_soft_fraction"] == 0.8
    assert top50["usable_strict_fraction"] == 0.6
    assert top50["aa_subs_covered"] == 4     # A4V, A6V, A7V, A8V

    # Depth bins must be ordered most frequent -> least frequent ("31+" down to "1")
    bin_labels = [b["label"] for b in metrics["depth_bins"]]
    assert bin_labels == ["31+", "16–30", "9–15", "5–8", "3–4", "2", "1"]
    assert metrics["depth_bins"][0]["ambiguous_pct"] == 100.0  # BC01 (40 reads)
    assert metrics["depth_bins"][1]["dominant_pct"] == 100.0   # BC02 (20 reads)
    assert metrics["depth_bins"][-1]["singleton_pct"] == 100.0 # BC08..10 (1 read)

    fig = _plot_barcode_frequency_usability(metrics, "synthetic", plt)
    out_pdf = tmp_path / "bc_freq.pdf"
    fig.savefig(out_pdf, bbox_inches="tight")
    plt.close(fig)
    assert out_pdf.exists() and out_pdf.stat().st_size > 1000


def test_probe_fastq_discovers_barcodes_orf_and_writes_runnable_params(tmp_path: Path):
    """Blind probe recovers dual S/W barcodes, + strand ORF, and writes a valid parameters.txt."""
    import random
    import mappy as mp
    from subassembly_lite.config import parse_parameter_file
    from subassembly_lite.probe import probe_fastq
    from subassembly_lite.translate import _translate_dna

    rng = random.Random(123)
    # Build synthetic construct with dual 16-bp SWSW... barcodes and 30-codon ORF + stop codon
    amp, orf_s, orf_e, _ = _make_synthetic_amplicon()
    motif = "SWSWSWSWSWSWSWSW"
    amp = amp.replace("NNNNNNNNNNNNNNNN", motif)
    orf_dna = amp[orf_s - 1 : orf_e]
    target_prot = _translate_dna(orf_dna).rstrip("*")

    p1 = amp.find(motif)
    p2 = amp.find(motif, p1 + len(motif))
    assert p1 > 0 and p2 > p1

    def _rand_sw() -> str:
        return "".join(rng.choice("GC") if c == "S" else rng.choice("AT") for c in motif)

    fq = tmp_path / "blind_dual.fastq.gz"
    with gzip.open(fq, "wt", encoding="ascii") as fh:
        # Write 120 reads (half reverse-complemented!) + 10 random gDNA contaminant reads
        for i in range(120):
            s = list(amp[:p1] + _rand_sw() + amp[p1 + len(motif) : p2] + _rand_sw() + amp[p2 + len(motif) :])
            # Inject 1 random substitution in codons 3..20 on 40% of reads
            if i % 5 < 2:
                pos = (orf_s - 1) + rng.randint(6, 60)
                s[pos] = rng.choice([b for b in "ACGT" if b != s[pos]])
            read = "".join(s)
            if i % 2 == 1:
                read = mp.revcomp(read)
            q = "I" * len(read)  # Q40 (Revio scale)
            fh.write(f"@r{i}\n{read}\n+\n{q}\n")
        for j in range(10):
            junk = "".join(rng.choice("ACGT") for _ in range(300))
            fh.write(f"@junk{j}\n{junk}\n+\n{'I' * len(junk)}\n")

    params_out = tmp_path / "auto_params.txt"
    report = probe_fastq(
        fq,
        protein_seq=target_prot,
        sample_reads=120,
        max_align=100,
        write_parameters=params_out,
        title="blind_dual_test",
        workspace=tmp_path / "ws",
    )

    assert len(report["barcodes"]) == 2
    assert report["barcodes"][0]["motif"] == motif
    assert report["barcodes"][1]["motif"] == motif
    assert report["recommended_cluster_mode"] == "virtual"
    assert report["orf_match"]["identity"] == 1.0
    assert report["orf_match"]["orf_start_1based"] == orf_s
    assert report["orf_match"]["orf_end_1based"] == orf_e
    assert report["recommended_minbcq"] == 32
    assert report["recommended_minqual"] == 27
    assert params_out.exists()

    # Verify the generated parameters.txt parses cleanly and matches exact ORF DNA
    cfg = parse_parameter_file(params_out)
    assert cfg.barcode == motif
    assert cfg.orf_seq == orf_dna
    assert len(cfg.barcode_positions_1based) == 2
    assert cfg.cluster_mode == "virtual"


def _write_synthetic_bam(bam_path: Path, records: list[tuple[str, int, str, str]]) -> None:
    """Write a minimal valid BGZF BAM file from (qname, flag, bam_stored_seq, phred_qual_str) tuples."""
    import struct
    nt_map = {ch: idx for idx, ch in enumerate("=ACMGRSVTWYHKDBN")}
    with gzip.open(bam_path, "wb") as fh:
        # BAM header: magic + empty SAM text + 1 reference
        fh.write(b"BAM\x01")
        fh.write(struct.pack("<i", 0))
        fh.write(struct.pack("<i", 1))
        rname = b"synth_ref\x00"
        fh.write(struct.pack("<i", len(rname)) + rname + struct.pack("<i", 1000))
        for qname, flag, seq, qual in records:
            qn = qname.encode("ascii") + b"\x00"
            l_seq = len(seq)
            packed = bytearray((l_seq + 1) // 2)
            for i, ch in enumerate(seq.upper()):
                nib = nt_map.get(ch, 15)
                if i % 2 == 0:
                    packed[i // 2] |= nib << 4
                else:
                    packed[i // 2] |= nib
            if qual == "*":
                qbytes = bytes([0xFF] * l_seq)
            else:
                qbytes = bytes(ord(c) - 33 for c in qual)
            core = struct.pack("<iiBBHHHi", 0, 0, len(qn), 60, 0, 0, flag, l_seq)
            mate = struct.pack("<iii", -1, -1, 0)
            body = core + mate + qn + bytes(packed) + qbytes
            fh.write(struct.pack("<i", len(body)) + body)


def test_native_bam_reader_and_end_to_end(tmp_path: Path):
    """Verify native BAM streaming (unmapped, fwd, revcomp, sec/supp skip) + run_library on .bam."""
    from subassembly_lite.read_io import is_bam_file, iter_read_lengths, iter_reads, strip_read_suffix

    assert strip_read_suffix("m84046_s3.hifi_reads.bam") == "m84046_s3.hifi_reads"

    amp, orf_s, orf_e, bc = _make_synthetic_amplicon()
    p1 = amp.find(bc)
    p2 = amp.find(bc, p1 + len(bc))
    bc1 = "ACTGACTGACTGACTG"
    bc2 = "TGACTGACTGACTGAC"
    read_fwd = amp[:p1] + bc1 + amp[p1 + len(bc) : p2] + bc2 + amp[p2 + len(bc) :]
    # Introduce one SNV in codon 5 so cluster is non-WT
    o0 = orf_s - 1
    alt = "A" if read_fwd[o0 + 12] != "A" else "G"
    read_fwd = read_fwd[: o0 + 12] + alt + read_fwd[o0 + 13 :]
    qual_fwd = "I" * len(read_fwd)

    # Reverse-aligned BAM record stores revcomp(seq) and reversed(qual)
    read_rc = mp.revcomp(read_fwd)
    qual_rc = "H" * 10 + "I" * (len(read_fwd) - 10)  # asymmetric qual to test reversal!

    bam_path = tmp_path / "test_reads.bam"
    _write_synthetic_bam(
        bam_path,
        [
            ("r_unmapped", 4, read_fwd, qual_fwd),
            ("r_fwd", 0, read_fwd, qual_fwd),
            ("r_rev", 16, read_rc, qual_rc),
            ("r_secondary", 256, read_fwd, qual_fwd),      # must be skipped
            ("r_supplementary", 2048, read_fwd, qual_fwd),  # must be skipped
        ],
    )

    assert is_bam_file(bam_path)
    lens = list(iter_read_lengths(bam_path))
    assert lens == [len(read_fwd)] * 3

    recs = list(iter_reads(bam_path))
    assert [r[0] for r in recs] == ["r_unmapped", "r_fwd", "r_rev"]
    assert recs[2][1] == read_fwd
    assert recs[2][2] == qual_rc[::-1]

    # Run full pipeline directly on .bam input
    cfg = RunConfig(
        title="bam_e2e",
        infastq=bam_path,
        workspace=tmp_path / "ws",
        amplicon_name="synth",
        amplicon_seq=amp,
        barcode=bc,
        orf_start=orf_s,
        orf_end=orf_e,
        min_bcq=30,
        min_qual=25,
        cluster_mode="uptag",
    )
    summary = run_library(cfg, workers=1, skip_qc=True, log_fn=lambda *_: None)
    assert summary["passing_reads"] == 3
    assert summary["soft_filtered"] == 1
    assert (cfg.workspace / "test_reads_clustering" / "clusters_transl_softfilter.csv.gz").exists()


def test_probe_multipeak_and_flank_barcode_refinement(tmp_path: Path):
    """Verify probe selects the protein-matching length peak over a dominant vector fragment
    and refines exact barcode length/motif via flanking sequences even when the top-Q seed has a 1-bp BC deletion."""
    from subassembly_lite.probe import probe_fastq
    from subassembly_lite.translate import _translate_dna

    rng = random.Random(77)
    amp, orf_s, orf_e, _ = _make_synthetic_amplicon()
    # Single 16-bp N barcode
    p1 = amp.find("NNNNNNNNNNNNNNNN")
    p2 = amp.find("NNNNNNNNNNNNNNNN", p1 + 16)
    amp = amp[:p2] + "ACGTACGTACGTACGT" + amp[p2 + 16 :]
    orf_dna = amp[orf_s - 1 : orf_e]
    target_prot = _translate_dna(orf_dna).rstrip("*")

    fq = tmp_path / "multipeak.fastq.gz"
    with gzip.open(fq, "wt", encoding="ascii") as fh:
        # 240 dominant contaminant reads (~900 bp, 67% of library, >300 bp away from 442 bp amplicon) — no target protein
        for i in range(240):
            frag = "".join(rng.choice("ACGT") for _ in range(900))
            fh.write(f"@frag{i}\n{frag}\n+\n{'I' * len(frag)}\n")
        # 120 true plasmid reads (~396 bp, 33% of library); read 0 has highest Q and a 15-bp barcode deletion
        for i in range(120):
            bc_len = 15 if i == 0 else 16
            bc = "".join(rng.choice("ACGT") for _ in range(bc_len))
            s = amp[:p1] + bc + amp[p1 + 16 :]
            q_char = "~" if i == 0 else "I"
            fh.write(f"@true{i}\n{s}\n+\n{q_char * len(s)}\n")

    rep = probe_fastq(fq, protein_seq=target_prot, sample_reads=120, max_align=100)
    assert len(rep["length_peaks"]) >= 2
    assert rep["orf_match"]["identity"] == 1.0
    assert len(rep["barcodes"]) == 1
    assert rep["barcodes"][0]["length"] == 16
    assert rep["barcodes"][0]["motif"] == "NNNNNNNNNNNNNNNN"
    assert rep["barcodes"][0]["source"] == "flank_refined"


def test_slack_token_resolution_summary_pdf_and_mocked_upload(tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """Verify subassembly-lite notify-slack token resolution, <!channel> default, QC PDF build, and mocked upload."""
    import base64
    import io
    import json
    import urllib.request
    from click.testing import CliRunner
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from subassembly_lite.cli import main
    from subassembly_lite.slack import (
        DEFAULT_CHANNEL,
        build_subassembly_qc_pdf,
        build_subassembly_slack_message,
        post_subassembly_slack,
        resolve_slack_channel,
        resolve_slack_token,
    )

    for k in (
        "SUBASSEMBLY_SLACK_BOT_TOKEN",
        "SEQTOSCORE_SLACK_BOT_TOKEN",
        "SLACK_BOT_TOKEN",
        "SUBASSEMBLY_SLACK_TOKEN_FILE",
        "SEQTOSCORE_SLACK_TOKEN_FILE",
        "SUBASSEMBLY_SLACK_CHANNEL",
        "SEQTOSCORE_SLACK_CHANNEL",
    ):
        monkeypatch.delenv(k, raising=False)

    cfg_dir = tmp_path / "cfg"
    assert resolve_slack_token(config_dirs=(cfg_dir,)) is None
    assert resolve_slack_channel(config_dirs=(cfg_dir,)) == DEFAULT_CHANNEL

    cfg_dir.mkdir()
    (cfg_dir / "slack_bot_token").write_text("xoxb-from-file\n", encoding="utf-8")
    (cfg_dir / "slack_channel").write_text("C0123456789\n", encoding="utf-8")
    assert resolve_slack_token(config_dirs=(cfg_dir,)) == "xoxb-from-file"
    assert resolve_slack_channel(config_dirs=(cfg_dir,)) == "C0123456789"

    monkeypatch.setenv("SUBASSEMBLY_SLACK_BOT_TOKEN", "xoxb-from-env")
    assert resolve_slack_token(config_dirs=(cfg_dir,)) == "xoxb-from-env"
    assert resolve_slack_token("xoxb-explicit", config_dirs=(cfg_dir,)) == "xoxb-explicit"

    # Build a synthetic library output with qc/summary.json + qc/qc_report.html
    qc_dir = tmp_path / "runs" / "EGFR_SB1" / "reads_clustering" / "qc"
    qc_dir.mkdir(parents=True)
    (qc_dir / "summary.json").write_text(
        json.dumps({
            "title": "20261218_EGFR_SB1_abundance",
            "fastq": "reads.bam",
            "cluster_mode": "uptag",
            "reads": {"total": 2_000_000, "passing": 1_750_000, "pass_rate": 0.875},
            "clusters": {
                "soft_filtered": 185_000,
                "strict_filtered": 162_000,
                "total_final_clusters": 210_000,
                "nonunique_up_fraction": 0.04,
                "single_aa_substitution_clones": 94_000,
                "distinct_aa_substitutions_covered": 4_120,
                "orf_aa_length": 250,
            },
            "barcode_frequency": {
                "top_50_pct": {"n_barcodes": 90_000, "usable_soft_n": 81_000, "usable_soft_fraction": 0.90},
            },
        }),
        encoding="utf-8",
    )

    fig, ax = plt.subplots(figsize=(3, 2))
    ax.bar(["clean", "dom"], [80, 10])
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=72)
    plt.close(fig)
    b64 = base64.b64encode(buf.getvalue()).decode("ascii")
    (qc_dir / "qc_report.html").write_text(
        f'<html><body><div class="card"><h3>bcFrequencyUsability</h3>'
        f'<img src="data:image/png;base64,{b64}" alt="bcFrequencyUsability"></div></body></html>',
        encoding="utf-8",
    )

    # 1. Summary formatting includes <!channel> by default and supports opting out
    msg, libs = build_subassembly_slack_message([tmp_path / "runs"], run_label="20261218_PacBio")
    assert len(libs) == 1
    assert msg.startswith("<!channel> ")
    assert "20261218_EGFR_SB1_abundance" in msg
    assert "185,000" in msg
    assert "90.0%" in msg
    assert "rsync -avhP" not in msg

    msg_quiet, _ = build_subassembly_slack_message(
        [tmp_path / "runs"], run_label="20261218_PacBio", mention_channel=False
    )
    assert "<!channel>" not in msg_quiet

    # Cluster paths automatically include copy-pasteable rsync incantation
    cpath = "/net/fowler/vol1/shared/pipeline_outputs/SUBASSEMBLY/20261218_PacBio"
    msg_cluster, _ = build_subassembly_slack_message(
        [tmp_path / "runs"], run_label="20261218_PacBio", cluster_path=cpath
    )
    assert f"rsync -avhP nexus.gs.washington.edu:{cpath} ." in msg_cluster
    assert "<netid>@" in msg_cluster

    msg_no_rsync, _ = build_subassembly_slack_message(
        [tmp_path / "runs"], run_label="20261218_PacBio", cluster_path=cpath, include_rsync=False
    )
    assert "rsync -avhP" not in msg_no_rsync

    msg_custom_host, _ = build_subassembly_slack_message(
        [tmp_path / "runs"],
        run_label="20261218_PacBio",
        cluster_path=cpath,
        rsync_host="dfowler@nexus.gs.washington.edu",
    )
    assert f"rsync -avhP dfowler@nexus.gs.washington.edu:{cpath} ." in msg_custom_host
    assert "<netid>@" not in msg_custom_host

    # 2. Pure-Matplotlib QC PDF creation
    out_pdf = tmp_path / "sub_qc.pdf"
    built = build_subassembly_qc_pdf([tmp_path / "runs"], out_pdf, run_label="20261218_PacBio")
    assert built == out_pdf
    assert out_pdf.is_file() and out_pdf.read_bytes().startswith(b"%PDF-")

    # 3. CLI dry-run preview (default includes <!channel>; --no-channel-mention omits it)
    runner = CliRunner()
    r_dry = runner.invoke(
        main,
        ["notify-slack", str(tmp_path / "runs"), "--run-label", "20261218_PacBio", "--qc-pdf-out", str(out_pdf)],
    )
    assert r_dry.exit_code == 0, r_dry.output
    dry_data = json.loads(r_dry.output)
    assert dry_data["dry_run"] is True
    assert dry_data["message"].startswith("<!channel> ")
    assert str(out_pdf) in dry_data["attachments"]

    r_quiet = runner.invoke(
        main,
        ["notify-slack", str(tmp_path / "runs"), "--no-qc-pdf", "--no-channel-mention"],
    )
    assert r_quiet.exit_code == 0, r_quiet.output
    assert "<!channel>" not in json.loads(r_quiet.output)["message"]

    # 4. Mocked Slack v2 upload + chat.postMessage
    calls: list[tuple[str, bytes | None]] = []

    class _FakeResp:
        def __init__(self, body: dict | str, status: int = 200):
            self._raw = (json.dumps(body) if isinstance(body, dict) else body).encode("utf-8")
            self.status = status
        def read(self):
            return self._raw
        def __enter__(self):
            return self
        def __exit__(self, *a):
            return False

    def fake_urlopen(req, timeout=30.0):
        url = req.full_url if hasattr(req, "full_url") else str(req)
        calls.append((url, getattr(req, "data", None)))
        if "conversations.list" in url:
            return _FakeResp({"ok": True, "channels": [{"id": "C999999999", "name": "ngs_sequencing"}]})
        if "chat.postMessage" in url:
            return _FakeResp({"ok": True, "ts": "1700000000.000200"})
        if "files.getUploadURLExternal" in url:
            return _FakeResp({"ok": True, "upload_url": "https://files.slack.com/upload/v1/sub", "file_id": "F67890"})
        if "files.slack.com/upload" in url:
            return _FakeResp("OK", status=200)
        if "files.completeUploadExternal" in url:
            return _FakeResp({"ok": True, "files": [{"id": "F67890"}]})
        raise AssertionError(f"Unexpected URL: {url}")

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)
    res = post_subassembly_slack(
        [tmp_path / "runs"],
        token="xoxb-fake-token",
        channel="#ngs_sequencing",
        run_label="20261218_PacBio",
        qc_pdf_path=out_pdf,
        dry_run=False,
    )
    assert res["dry_run"] is False
    assert res["channel_id"] == "C999999999"
    assert res["ts"] == "1700000000.000200"
    assert len(res["attachments"]) == 1 and res["attachments"][0]["ok"] is True
    post_payloads = [json.loads(data.decode("utf-8")) for url, data in calls if "chat.postMessage" in url and data]
    assert post_payloads and post_payloads[0]["text"].startswith("<!channel> ")


def test_probe_mane_select_mismatch_propagation_and_dominant_sub_qc(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    """Verify `probe --gene` MANE Select mismatch detection, parameter-file propagation, and offline SGE QC banners."""
    import json
    import urllib.request
    from subassembly_lite.config import parse_parameter_file
    from subassembly_lite.probe import fetch_mane_select_protein, probe_fastq
    from subassembly_lite.translate import _translate_dna

    amp, orf_s, orf_e, bc = _make_synthetic_amplicon()
    # Keep single barcode
    p1 = amp.find(bc)
    p2 = amp.find(bc, p1 + len(bc))
    amp = amp[:p2] + "ACGTACGTACGTACGT" + amp[p2 + len(bc) :]
    orf_dna = amp[orf_s - 1 : orf_e]
    construct_prot = _translate_dna(orf_dna).rstrip("*")

    # Build a synthetic MANE Select CDS that differs from the plasmid at codon 6 (e.g., canonical != construct)
    c6_dna = orf_dna[15:18]
    c6_aa = _translate_dna(c6_dna)
    alt_codon = "GAC" if c6_aa != "D" else "GAA"
    mane_cds = orf_dna[:15] + alt_codon + orf_dna[18:]
    mane_prot = _translate_dna(mane_cds).rstrip("*")
    expected_diff = f"{mane_prot[5]}6{construct_prot[5]}"
    assert mane_prot[5] != construct_prot[5]

    class _FakeResp:
        def __init__(self, obj: dict):
            self._raw = json.dumps(obj).encode("utf-8")
        def read(self):
            return self._raw
        def __enter__(self):
            return self
        def __exit__(self, *a):
            return False

    def fake_urlopen(req, timeout=30.0):
        url = req.full_url if hasattr(req, "full_url") else str(req)
        if "/lookup/symbol/" in url:
            return _FakeResp(
                {
                    "Transcript": [
                        {
                            "id": "ENST00000396373",
                            "biotype": "protein_coding",
                            "is_canonical": 1,
                            "length": 6144,
                            "seq_region_name": "12",
                            "strand": 1,
                            "MANE": [{"type": "MANE_Select", "refseq_match": "NM_001987.5"}],
                        }
                    ]
                }
            )
        if "/sequence/id/ENST00000396373" in url:
            return _FakeResp({"seq": mane_cds})
        raise AssertionError(f"Unexpected URL: {url}")

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)
    mane_info = fetch_mane_select_protein("ETV6")
    assert mane_info["ensembl_transcript_id"] == "ENST00000396373"
    assert mane_info["refseq_transcript_id"] == "NM_001987.5"
    assert mane_info["is_mane_select"] is True
    assert mane_info["protein_seq"] == mane_prot

    # Generate 60 synthetic reads carrying the plasmid (construct_prot) sequence
    rng = random.Random(99)
    fq = tmp_path / "etv6_like.fastq.gz"
    with gzip.open(fq, "wt", encoding="ascii") as fh:
        for i in range(60):
            bc_val = "".join(rng.choice("ACGT") for _ in range(16))
            read = amp[:p1] + bc_val + amp[p1 + 16 :]
            fh.write(f"@r{i}\n{read}\n+\n{'I' * len(read)}\n")

    params_out = tmp_path / "etv6_params.txt"
    rep = probe_fastq(
        fq,
        gene="ETV6",
        sample_reads=60,
        max_align=60,
        write_parameters=params_out,
        title="ETV6_test",
        workspace=tmp_path / "ws",
    )
    cc = rep["canonical_check"]
    assert cc["status"] == "MISMATCH"
    assert cc["ensembl_transcript_id"] == "ENST00000396373"
    assert cc["refseq_transcript_id"] == "NM_001987.5"
    assert cc["n_mismatches"] == 1
    assert cc["mismatch_labels"] == [expected_diff]

    # Verify offline parameter-file parsing propagates the MANE_SELECT_CHECK note without network access
    cfg = parse_parameter_file(params_out)
    assert "MANE_SELECT_CHECK=MISMATCH" in cfg.canonical_check_note
    assert expected_diff in cfg.canonical_check_note

    # Now verify 100%-offline run_library + QC propagates banner AND catches dominant >50% background sub
    # Create a FASTQ where 12 barcodes (3 reads each) all carry a fixed mutation vs cfg.orf_seq
    fq_dom = tmp_path / "dom_sub.fastq.gz"
    alt_base = "A" if amp[orf_s - 1 + 9] != "A" else "G"  # codon 4
    with gzip.open(fq_dom, "wt", encoding="ascii") as fh:
        for bi in range(12):
            bc_val = f"{'ACGT'[bi % 4]}{'TGCA'[(bi // 4) % 4]}" + "".join(rng.choice("ACGT") for _ in range(14))
            read = amp[:p1] + bc_val + amp[p1 + 16 :]
            read = read[: orf_s - 1 + 9] + alt_base + read[orf_s - 1 + 10 :]
            for rj in range(3):
                fh.write(f"@b{bi}_r{rj}\n{read}\n+\n{'I' * len(read)}\n")

    cfg_dom = parse_parameter_file(params_out, fastq_override=fq_dom, workspace_override=tmp_path / "ws_dom")
    # Ensure ZERO network calls happen during run_library!
    monkeypatch.setattr(urllib.request, "urlopen", lambda *a, **kw: (_ for _ in ()).throw(AssertionError("Offline run must not call network")))
    summary = run_library(cfg_dom, workers=1, skip_qc=False, log_fn=lambda *_: None)
    assert "MANE_SELECT_CHECK=MISMATCH" in str(summary["canonical_sequence_check"])
    assert len(summary["dominant_substitutions"]) == 1
    assert summary["dominant_substitutions"][0]["fraction_soft_clones"] == 1.0

    html_txt = (tmp_path / "ws_dom" / "dom_sub_clustering" / "qc" / "qc_report.html").read_text(encoding="utf-8")
    assert "banner-warn" in html_txt
    assert expected_diff in html_txt
    assert "Dominant Background Substitution" in html_txt


def test_build_subassembly_catalog(tmp_path: Path):
    """Verify build_subassembly_catalog scans qc/summary.json, skips __MACOSX, flags __fastq_check as test, and writes TSV/HTML."""
    import csv
    import json
    from subassembly_lite.provenance import SUBASSEMBLY_CATALOG_COLUMNS, build_subassembly_catalog

    root = tmp_path / "SUBASSEMBLY"
    # Active run under legacy_LUTs/20261217_manypacbios
    c1 = root / "legacy_LUTs" / "20261217_manypacbios" / "runs" / "bc2015_EGFR_SB2_act" / "m84046_260906_235941_s3.hifi_reads.bc2015_EGFR_SB2_act_clustering"
    (c1 / "qc").mkdir(parents=True)
    (c1 / "clusters_transl_softfilter.csv.gz").write_bytes(b"fake")
    (c1 / "qc" / "qc_report.html").write_text("<html>ok</html>", encoding="utf-8")
    (c1 / "qc" / "summary.json").write_text(
        json.dumps(
            {
                "title": "bc2015_EGFR_SB2_act",
                "fastq": "/data/m84046_260906_235941_s3.hifi_reads.bc2015_EGFR_SB2_act.bam",
                "cluster_mode": "uptag",
                "parameters": {"barcode": "NNNNNNNNNNNNNNNN", "median_bc_q": 40.0},
                "reads": {"total": 2_000_000, "passing": 1_700_000, "pass_rate": 0.85},
                "clusters": {
                    "unique_up_barcodes": 150000,
                    "soft_filtered": 130000,
                    "strict_filtered": 95000,
                    "nonunique_up_fraction": 0.25,
                    "distinct_aa_substitutions_covered": 6500,
                    "orf_aa_length": 1210,
                    "single_aa_substitution_clones": 100000,
                    "wt_or_silent_clones": 200,
                    "frameshift_clones": 5000,
                    "inframe_indel_clones": 10000,
                },
                "barcode_frequency": {
                    "possible_aa_subs": 24200,
                    "top_50_pct": {"usable_soft_fraction": 0.995, "min_reads": 12},
                },
            }
        ),
        encoding="utf-8",
    )

    # __fastq_check duplicate -> status=test, plus low pass rate warning
    c2 = root / "legacy_LUTs" / "20261217_manypacbios" / "runs" / "bc2015_EGFR_SB2_act__fastq_check" / "m84046_260906_235941_s3.hifi_reads.bc2015_EGFR_SB2_act_clustering"
    (c2 / "qc").mkdir(parents=True)
    (c2 / "qc" / "summary.json").write_text(
        json.dumps(
            {
                "title": "bc2015_EGFR_SB2_act",
                "fastq": "/data/m84046_260906_235941_s3.hifi_reads.bc2015_EGFR_SB2_act.fastq.gz",
                "cluster_mode": "uptag",
                "parameters": {"barcode": "NNNNNNNNNNNNNNNN", "median_bc_q": 40.0},
                "reads": {"total": 1000, "passing": 400, "pass_rate": 0.40},
                "clusters": {"soft_filtered": 100, "strict_filtered": 80, "nonunique_up_fraction": 0.1, "orf_aa_length": 100},
                "barcode_frequency": {},
            }
        ),
        encoding="utf-8",
    )

    # __MACOSX junk must be ignored
    junk = root / "legacy_LUTs" / "20261217_manypacbios" / "__MACOSX" / "qc"
    junk.mkdir(parents=True)
    (junk / "summary.json").write_text('{"reads": {}, "clusters": {}}', encoding="utf-8")

    res = build_subassembly_catalog(root)
    assert res["n_subassemblies"] == 2
    assert res["n_active"] == 1
    tsv_path = Path(res["tsv_path"])
    html_path = Path(res["html_path"])
    assert tsv_path.is_file()
    assert html_path.is_file()

    with tsv_path.open("r", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert list(rows[0].keys()) == SUBASSEMBLY_CATALOG_COLUMNS
    active = next(r for r in rows if r["status"] == "active")
    test_row = next(r for r in rows if r["status"] == "test")
    assert active["gene"] == "EGFR"
    assert active["run_date"] == "2026-09-06"
    assert active["pacbio_movie"] == "m84046_260906_235941_s3"
    assert active["pacbio_run"] == "20261217_manypacbios"
    assert active["top50_usable_soft_pct"] == "99.5"
    assert active["warnings"] == ""
    assert "clusters_transl_softfilter.csv.gz" in active["lut_csv"]
    assert "Low read pass rate" in test_row["warnings"]
    assert "Missing softfilter/filtered LUT CSV" in test_row["warnings"]

    from subassembly_lite.provenance import _infer_gene
    assert _infer_gene("bc2068_GRIN2A_abu") == "GRIN2A"
    assert _infer_gene("bc2069_CRAFV492E_nterm_act") == "CRAF"
    assert _infer_gene("bc2016_ARAFc_V453E_abu") == "ARAF"
    assert _infer_gene("bc2062_pAH05") == "pAH05"


def test_consensus_strict_majority_blocks_size2_and_size3_revio_single_read_indels(tmp_path: Path):
    """Regression test: high-Q (Revio Q40-Q93) single-read homopolymer indels in size=2/3 clusters must not be called."""
    import csv
    amp, orf_s, orf_e, bc = _make_synthetic_amplicon()
    cfg = RunConfig(
        title="revio_size2_consensus",
        infastq=tmp_path / "reads.fastq.gz",
        workspace=tmp_path / "ws",
        amplicon_name="synth",
        amplicon_seq=amp,
        barcode=bc,
        orf_start=orf_s,
        orf_end=orf_e,
        max_qdrops=5,
        min_bcq=20,
        min_jaccard=0.2,
        min_matches=1,
        max_diff=1,
        min_qual=27,
        cluster_mode="uptag",
    )
    ref = cfg.ref_nobc
    p1, p2 = cfg.barcode_positions_nobc_0based
    o0 = cfg.orf_start_nobc_0based

    def _sub(seq: str, rel1: int) -> str:
        idx = o0 + rel1 - 1
        alt = "C" if seq[idx] != "C" else "G"
        return seq[:idx] + alt + seq[idx + 1 :]

    def _wrap(body: str, ubc: str, qchar: str = "~") -> tuple[str, str]:
        # '~' = Phred Q93 (Revio HiFi high-Q)
        s = body[:p1] + ubc + body[p1:p2] + "TTTTTTTTTTTTTTTT" + body[p2:]
        return s, qchar * len(s)

    reads: list[tuple[str, str, str]] = []

    # 1. size=2 cluster: shared missense at rel1=4, but Read 0 has Q93 1-bp del at rel1=40 and Read 1 has Q93 1-bp ins at rel1=60
    bc_sz2_art = "ACACACACACACACAC"
    body_m1 = _sub(ref, 4)
    body_m1_del = body_m1[: o0 + 39] + body_m1[o0 + 40 :]
    body_m1_ins = body_m1[: o0 + 59] + "A" + body_m1[o0 + 59 :]
    reads.append(("sz2_art_0", *_wrap(body_m1_del, bc_sz2_art, "~")))
    reads.append(("sz2_art_1", *_wrap(body_m1_ins, bc_sz2_art, "~")))

    # 2. size=3 cluster: shared missense at rel1=16, Read 0 has a Q93 1-bp del at rel1=49 (93 > 27*2 = 54)
    bc_sz3_art = "GTGTGTGTGTGTGTGT"
    body_m2 = _sub(ref, 16)
    body_m2_del = body_m2[: o0 + 48] + body_m2[o0 + 49 :]
    reads.append(("sz3_art_0", *_wrap(body_m2_del, bc_sz3_art, "~")))
    reads.append(("sz3_art_1", *_wrap(body_m2, bc_sz3_art, "~")))
    reads.append(("sz3_art_2", *_wrap(body_m2, bc_sz3_art, "~")))

    # 3. size=2 cluster: BOTH reads genuinely share a real 1-bp deletion at rel1=31 -> MUST still be called!
    bc_sz2_real_fs = "CGCGCGCGCGCGCGCG"
    body_real_fs = ref[: o0 + 30] + ref[o0 + 31 :]
    reads.append(("sz2_realfs_0", *_wrap(body_real_fs, bc_sz2_real_fs, "~")))
    reads.append(("sz2_realfs_1", *_wrap(body_real_fs, bc_sz2_real_fs, "~")))

    with gzip.open(cfg.infastq, "wt", encoding="ascii") as fh:
        for rid, s, q in reads:
            fh.write(f"@{rid}\n{s}\n+\n{q}\n")

    run_library(cfg, workers=1, skip_qc=True, log_fn=lambda *_: None)
    out_csv = cfg.workspace / "reads_clustering" / "clusters_transl_softfilter.csv.gz"
    with gzip.open(out_csv, "rt", encoding="utf-8") as fh:
        by_bc = {r["upBarcode"]: r for r in csv.DictReader(fh)}

    assert bc_sz2_art in by_bc
    assert "fs" not in (by_bc[bc_sz2_art]["aaChanges"] or "").lower()
    assert "del" not in (by_bc[bc_sz2_art]["geno"] or "") and "ins" not in (by_bc[bc_sz2_art]["geno"] or "")

    assert bc_sz3_art in by_bc
    assert "fs" not in (by_bc[bc_sz3_art]["aaChanges"] or "").lower()
    assert "del" not in (by_bc[bc_sz3_art]["geno"] or "")

    assert bc_sz2_real_fs in by_bc
    assert "fs" in (by_bc[bc_sz2_real_fs]["aaChanges"] or "").lower()

