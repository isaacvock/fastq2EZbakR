#!/usr/bin/env python3
"""Unit tests for fastq2EZbakR dev upgrades:
- quality_first vs prefer_mutant mate-overlap tie-breaking
- denominator-consistent min_end_distance across read counts and cU
- single-pass BigWig + IGV session XML track builder (including skipped qnames)
- custom NR-seq MultiQC report generator
- QNAME UMI -> RX BAM tagger
"""

import csv
import gzip
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

import pyBigWig
import pysam


REPO_ROOT = os.path.dirname(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
)


def _load_script(mod_name, rel_path):
    full_path = os.path.join(REPO_ROOT, rel_path)
    spec = importlib.util.spec_from_file_location(mod_name, full_path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[mod_name] = mod
    spec.loader.exec_module(mod)
    return mod


mut_call = _load_script(
    "mut_call", os.path.join("workflow", "scripts", "bam2bakR", "mut_call.py")
)
build_tracks = _load_script(
    "build_mutation_tracks",
    os.path.join("workflow", "scripts", "bam2bakR", "build_mutation_tracks.py"),
)
nrseq_qc = _load_script(
    "nrseq_qc", os.path.join("workflow", "scripts", "bam2bakR", "nrseq_qc.py")
)
qname_umi = _load_script(
    "qname_umi_to_rx",
    os.path.join("workflow", "scripts", "preprocess", "qname_umi_to_rx.py"),
)
tx_assign = _load_script(
    "transcript_assignment",
    os.path.join("workflow", "scripts", "features", "transcript_assignment.py"),
)
genome_tec = _load_script(
    "genome_tec_assignment",
    os.path.join("workflow", "scripts", "features", "genome_tec_assignment.py"),
)


def _make_seg(
    qname,
    seq,
    start_0,
    md,
    flag=0,
    cigar=None,
    quals=None,
):
    seg = pysam.AlignedSegment()
    seg.query_name = qname
    seg.query_sequence = seq
    seg.flag = flag
    seg.reference_id = 0
    seg.reference_start = start_0
    seg.mapping_quality = 255
    seg.cigarstring = cigar or f"{len(seq)}M"
    seg.query_qualities = pysam.qualitystring_to_array(
        "".join(chr(q + 33) for q in (quals or [37] * len(seq)))
    )
    seg.set_tag("MD", md, value_type="Z")
    return seg


def _write_qname_bam(path, chrom, chrom_len, records):
    header = {"HD": {"VN": "1.6", "SO": "queryname"}, "SQ": [{"SN": chrom, "LN": chrom_len}]}
    with pysam.AlignmentFile(path, "wb", header=header) as out_sf:
        for rec in records:
            out_sf.write(rec)


def test_quality_first_and_min_end_distance():
    with tempfile.TemporaryDirectory(prefix="nrseq_unit_") as tmp:
        bam_path = os.path.join(tmp, "pairs.bam")
        # Forward-stranded PE pair (`--strandedness F`):
        # R1 (flag 99: paired, proper, mate_rev, read1) maps + at 0..19 on all-T reference:
        #   pos 10 has reference 'T' with high quality Q40.
        #   pos 1 has T->C mutation near read 5' end (end_dist = 1) with Q40.
        # R2 (flag 147: paired, proper, is_rev, read2) maps - at 0..19 (also + RNA sense):
        #   pos 10 has T->C error with lower quality Q32 (32 + 33 = 65 > minQual 62).
        r1_seq = list("T" * 20)
        r1_seq[1] = "C"
        r1_md = "1T18"
        r1_quals = [40] * 20

        r2_seq = list("T" * 20)
        r2_seq[10] = "C"
        r2_md = "10T9"
        r2_quals = [32] * 20

        recs = [
            _make_seg("frag1", "".join(r1_seq), 0, r1_md, flag=99, quals=r1_quals),
            _make_seg("frag1", "".join(r2_seq), 0, r2_md, flag=147, quals=r2_quals),
        ]
        _write_qname_bam(bam_path, "chr1", 200, recs)

        # 1) quality_first with minDist=0: pos 10 keeps R1's Q40 reference T (not R2's Q32 C);
        #    pos 1 keeps R1's Q40 C -> TC=1, nT=20.
        out_qf = os.path.join(tmp, "qf_counts.csv.gz")
        cu_qf = os.path.join(tmp, "qf_cU.csv.gz")
        subprocess.run(
            [
                sys.executable,
                mut_call.__file__,
                "-b",
                bam_path,
                "-o",
                out_qf,
                "--cUOutput",
                cu_qf,
                "--mutType",
                "TC",
                "--minQual",
                "62",
                "--minDist",
                "0",
                "--overlapMode",
                "quality_first",
                "--strandedness",
                "F",
                "--mutPos",
            ],
            check=True,
        )
        with gzip.open(out_qf, "rt", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        assert len(rows) == 1
        assert int(rows[0]["nT"]) == 20
        assert int(rows[0]["TC"]) == 1

        # 2) prefer_mutant legacy mode: pos 10 promotes R2's Q32 C over R1's Q40 T -> TC=2, nT=20
        out_pm = os.path.join(tmp, "pm_counts.csv.gz")
        subprocess.run(
            [
                sys.executable,
                mut_call.__file__,
                "-b",
                bam_path,
                "-o",
                out_pm,
                "--mutType",
                "TC",
                "--minQual",
                "62",
                "--minDist",
                "0",
                "--overlapMode",
                "prefer_mutant",
                "--strandedness",
                "F",
            ],
            check=True,
        )
        with gzip.open(out_pm, "rt", encoding="utf-8") as fh:
            rows_pm = list(csv.DictReader(fh))
        assert int(rows_pm[0]["nT"]) == 20
        assert int(rows_pm[0]["TC"]) == 2

        # 3) minDist=5 masks 5 bases on EACH end of the 20-bp read (leaving 10 interior bases 5..14):
        #    BOTH nT denominator (20 -> 10) AND pos-1 TC mutation (1 -> 0) AND cU sites are masked!
        out_md5 = os.path.join(tmp, "md5_counts.csv.gz")
        cu_md5 = os.path.join(tmp, "md5_cU.csv.gz")
        subprocess.run(
            [
                sys.executable,
                mut_call.__file__,
                "-b",
                bam_path,
                "-o",
                out_md5,
                "--cUOutput",
                cu_md5,
                "--mutType",
                "TC",
                "--minQual",
                "62",
                "--minDist",
                "5",
                "--overlapMode",
                "quality_first",
                "--strandedness",
                "F",
                "--mutPos",
            ],
            check=True,
        )
        with gzip.open(out_md5, "rt", encoding="utf-8") as fh:
            rows_md5 = list(csv.DictReader(fh))
        assert int(rows_md5[0]["nT"]) == 10
        assert int(rows_md5[0]["TC"]) == 0

        with gzip.open(cu_md5, "rt", encoding="utf-8") as fh:
            cu_rows = list(csv.DictReader(fh))
        assert len(cu_rows) == 10
        assert {int(r["gloc"]) for r in cu_rows} == set(range(6, 16))


def test_tracks_bigwig_igv_session_and_nrseq_qc():
    with tempfile.TemporaryDirectory(prefix="nrseq_trk_") as tmp:
        bam_path = os.path.join(tmp, "samp.s.bam")
        # Include an indel-only read ('skip_me') so mut_call skips emitting it,
        # verifying lockstep skipped-qname handling in build_mutation_tracks.py!
        recs = [
            _make_seg("r_0mut", "T" * 10, 10, "10", flag=16),  # reverse lib -> + RNA sense
            _make_seg("r_2mut", "CCTTTTTTTT", 10, "0T0T8", flag=16),
            _make_seg("r_skip", "TTTT", 50, "3", flag=16, cigar="2M1I1M"),  # all within indelFlank=3
        ]
        _write_qname_bam(bam_path, "chr1", 200, recs)

        counts_gz = os.path.join(tmp, "samp_counts.csv.gz")
        mut_call.main_args = [
            "-b",
            bam_path,
            "-o",
            counts_gz,
            "--mutType",
            "TC",
            "--minQual",
            "40",
            "--strandedness",
            "R",
        ]
        subprocess.run([sys.executable, mut_call.__file__, *mut_call.main_args], check=True)

        scale_path = os.path.join(tmp, "scale")
        with open(scale_path, "w", encoding="utf-8") as fh:
            fh.write("S1 2.5\n")

        tracks_dir = os.path.join(tmp, "tracks")
        bw_dir = os.path.join(tracks_dir, "bigwig")
        build_tracks.main(
            [
                "--bam",
                bam_path,
                "--counts",
                counts_gz,
                "--sample",
                "S1",
                "--mut-types",
                "TC",
                "--strand",
                "R",
                "--format",
                "bigwig",
                "--out-dir",
                tracks_dir,
                "--scale",
                scale_path,
                "--normalize",
                "True",
            ]
        )

        # BigWigs must go into tracks/bigwig/ and never pollute top-level tracks/
        assert not [
            fn for fn in os.listdir(tracks_dir) if fn.endswith(".bw")
        ] if os.path.isdir(tracks_dir) else True

        # Verify BigWig values at 10..20: ge0 has 2 reads * 2.5 = 5.0; ge2 has 1 read * 2.5 = 2.5; ge3 has 0
        with pyBigWig.open(os.path.join(bw_dir, "S1.TC.0.pos.bw")) as bw0:
            assert bw0.values("chr1", 10, 20) == [5.0] * 10
        with pyBigWig.open(os.path.join(bw_dir, "S1.TC.2.pos.bw")) as bw2:
            assert bw2.values("chr1", 10, 20) == [2.5] * 10
        with pyBigWig.open(os.path.join(bw_dir, "S1.TC.3.pos.bw")) as bw3:
            vals3 = bw3.values("chr1", 10, 20)
            assert all(v is None or v == 0.0 or v != v for v in vals3)

        # Cluster FASTA path (/oak/.../hg38.fa) -> clean 'hg38', never raw path
        xml_path = os.path.join(bw_dir, "igv_session.xml")
        build_tracks.main(
            [
                "--write-igv-session",
                xml_path,
                "--samples",
                "S1",
                "S2",
                "--mut-types",
                "TC",
                "--genome-id",
                "/oak/stanford/refs/hg38/hg38.fa",
            ]
        )
        tree = ET.parse(xml_path)
        root = tree.getroot()
        assert root.attrib.get("genome") == "hg38"
        merged_tracks = [
            el
            for el in root.find("Panel").findall("Track")
            if el.attrib.get("clazz") == "org.broad.igv.track.MergedTracks"
        ]
        assert [el.attrib["name"] for el in merged_tracks] == [
            "S1 TC (+)",
            "S1 TC (-)",
            "S2 TC (+)",
            "S2 TC (-)",
        ]
        for mt_el in merged_tracks:
            assert mt_el.attrib.get("alpha") == "1.0"
            assert mt_el.attrib.get("autoScale") == "true"
            sub_tracks = mt_el.findall("Track")
            assert len(sub_tracks) == 6
            assert [s.attrib["color"] for s in sub_tracks] == list(
                build_tracks.TRACK_COLORS["DEFAULT"]
            )
            assert all(s.attrib.get("autoScale") == "true" for s in sub_tracks)
            assert len(mt_el.findall("DataRange")) == 1

        # Generic/custom FASTA path + bare --igv-genome -> omits genome= attribute without CLI error
        xml_custom = os.path.join(bw_dir, "igv_session_custom.xml")
        build_tracks.main(
            [
                "--write-igv-session",
                xml_custom,
                "--samples",
                "S1",
                "--mut-types",
                "TC",
                "--genome-id",
                "data/genome/genome.fasta",
                "--igv-genome",
            ]
        )
        assert "genome" not in ET.parse(xml_custom).getroot().attrib

        # Verify NR-seq MultiQC custom content files
        snp_path = os.path.join(tmp, "snp.txt")
        with open(snp_path, "w", encoding="utf-8") as fh:
            fh.write("T:C:chr1:100\nA:G:chr1:100\nT:C:chr1:150\n")

        g_out = os.path.join(tmp, "gen_mqc.yaml")
        s_out = os.path.join(tmp, "spec_mqc.yaml")
        h_out = os.path.join(tmp, "hist_mqc.yaml")
        nrseq_qc.main(
            [
                "--samples",
                "S1",
                "--counts",
                counts_gz,
                "--mut-types",
                "TC",
                "--snps",
                snp_path,
                "--out-general",
                g_out,
                "--out-spectrum",
                s_out,
                "--out-hist",
                h_out,
            ]
        )
        gen_data = json.load(open(g_out, "r", encoding="utf-8"))
        assert gen_data["namespace"] == "NR-seq"
        assert gen_data["pconfig"] == gen_data["headers"]
        assert all(isinstance(v, dict) for v in gen_data["pconfig"].values())
        assert gen_data["data"]["S1"]["nrseq_fragments"] == 2
        assert gen_data["data"]["S1"]["masked_snps"] == 2
        assert abs(gen_data["data"]["S1"]["tc_rate_pct"] - 10.0) < 1e-4

        # Verify QNAME UMI -> RX tagger
        umi_in = os.path.join(tmp, "umi_in.bam")
        umi_out = os.path.join(tmp, "umi_out.bam")
        _write_qname_bam(
            umi_in,
            "chr1",
            200,
            [_make_seg("readA_ACGTACGT", "TTTTTTTTTT", 10, "10")],
        )
        assert qname_umi.tag_bam_umis(umi_in, umi_out) == 1
        with pysam.AlignmentFile(umi_out, "rb") as sf:
            rec = next(sf)
            assert rec.get_tag("RX") == "ACGTACGT"


def test_parallel_tec_assignment():
    with tempfile.TemporaryDirectory(prefix="nrseq_tec_") as tmp:
        # 1) Verify flag_lut agrees with is_sense_transcriptome_alignment across all flags & strands
        for strand in ("reverse", "forward", "unstranded"):
            lut = tx_assign.build_flag_lut(strand)
            for flag in range(256):
                seg = pysam.AlignedSegment()
                seg.flag = flag
                if flag & 0x4:
                    assert lut[flag] == 0
                else:
                    expected = (
                        1
                        if tx_assign.is_sense_transcriptome_alignment(seg, strand)
                        else -1
                    )
                    assert lut[flag] == expected

        # 2) Multi-BGZF-block RSEM & STAR transcriptome BAMs (single-thread vs 4-worker parallel)
        tx_refs = [f"ENST{i:08d}" for i in range(1, 25)]
        header = {
            "HD": {"VN": "1.6", "SO": "unsorted"},
            "SQ": [{"SN": name, "LN": 2000} for name in tx_refs],
        }
        rsem_bam = os.path.join(tmp, "rsem_tx.bam")
        star_bam = os.path.join(tmp, "star_tx.bam")
        seq = "A" * 100
        quals = pysam.qualitystring_to_array("I" * 100)

        with pysam.AlignmentFile(rsem_bam, "wb", header=header) as r_out, pysam.AlignmentFile(
            star_bam, "wb", header=header
        ) as s_out:
            for idx in range(1200):
                qname = f"frag_{idx:05d}"
                tids = [idx % 20, (idx % 20) + 1, (idx % 20) + 2]
                zws = [0.7, 0.0, 0.3]
                # Make every 10th read antisense (incompatible under reverse strandedness)
                f1, f2 = (99, 147) if (idx % 10 == 9) else (83, 163)
                for tid, zw in zip(tids, zws):
                    for flg, pos in ((f1, 50), (f2, 150)):
                        seg = pysam.AlignedSegment(r_out.header)
                        seg.query_name = qname
                        seg.query_sequence = seq
                        seg.flag = flg
                        seg.reference_id = tid
                        seg.reference_start = pos
                        seg.mapping_quality = 255
                        seg.cigar = ((0, 100),)
                        seg.next_reference_id = tid
                        seg.next_reference_start = 150 if pos == 50 else 50
                        seg.template_length = 200 if pos == 50 else -200
                        seg.query_qualities = quals
                        s_out.write(seg)
                        seg.set_tag("ZW", float(zw), value_type="f")
                        r_out.write(seg)

        for label, b_path, expect_zw_filter in (
            ("rsem", rsem_bam, True),
            ("star", star_bam, False),
        ):
            out_t1 = os.path.join(tmp, f"{label}_t1.csv")
            out_t4 = os.path.join(tmp, f"{label}_t4.csv")
            tx_assign.run_transcript_assignment(
                b_path, out_t1, strandedness="reverse", threads=1
            )
            tx_assign.run_transcript_assignment(
                b_path,
                out_t4,
                strandedness="reverse",
                threads=4,
                min_parallel_bytes=1,
            )
            with open(out_t1, "r", encoding="utf-8") as f1_h, open(
                out_t4, "r", encoding="utf-8"
            ) as f4_h:
                txt1 = f1_h.read()
                txt4 = f4_h.read()
            assert txt1 == txt4, f"Parallel mismatch for {label}"
            rows = list(csv.DictReader(txt1.splitlines()))
            # 10% antisense fragments excluded -> 1080 sense fragments survive
            assert len(rows) == 1080
            first_tecs = rows[0]["bamfile_transcripts"].split("+")
            assert len(first_tecs) == (2 if expect_zw_filter else 3)

        # 3) Multi-worker genome_tec_assignment parity check
        gtf_p = os.path.join(tmp, "mini.gtf")
        with open(gtf_p, "w", encoding="utf-8", newline="\n") as gfh:
            gfh.write(
                'chr1\tsrc\tgene\t101\t900\t.\t+\t.\tgene_id "G1";\n'
                'chr1\tsrc\texon\t101\t300\t.\t+\t.\tgene_id "G1"; transcript_id "TX_A";\n'
                'chr1\tsrc\texon\t501\t900\t.\t+\t.\tgene_id "G1"; transcript_id "TX_A";\n'
                'chr1\tsrc\texon\t101\t900\t.\t+\t.\tgene_id "G1"; transcript_id "TX_B";\n'
            )
        g_bam = os.path.join(tmp, "genome.s.bam")
        g_hdr = {"HD": {"VN": "1.6", "SO": "queryname"}, "SQ": [{"SN": "chr1", "LN": 5000}]}
        with pysam.AlignmentFile(g_bam, "wb", header=g_hdr) as gout:
            for idx in range(1200):
                qn = f"gfrag_{idx:05d}"
                seg = pysam.AlignedSegment(gout.header)
                seg.query_name = qn
                seg.query_sequence = seq
                seg.flag = 16  # reverse SE -> '+' RNA
                seg.reference_id = 0
                seg.mapping_quality = 255
                seg.query_qualities = quals
                if idx % 2 == 0:
                    # Unspliced inside 150..250 -> fits both TX_A and TX_B
                    seg.reference_start = 150
                    seg.cigar = ((0, 100),)
                else:
                    # Spliced 250..300 + 200N + 500..550 -> fits only TX_A
                    seg.reference_start = 250
                    seg.cigar = ((0, 50), (3, 200), (0, 50))
                gout.write(seg)

        g_t1 = os.path.join(tmp, "g_t1.csv")
        g_t4 = os.path.join(tmp, "g_t4.csv")
        genome_tec.run_genome_tec_assignment(
            g_bam, gtf_p, g_t1, strandedness="reverse", threads=1
        )
        genome_tec.run_genome_tec_assignment(
            g_bam,
            gtf_p,
            g_t4,
            strandedness="reverse",
            threads=4,
            min_parallel_bytes=1,
        )
        with open(g_t1, "r", encoding="utf-8") as fh1, open(
            g_t4, "r", encoding="utf-8"
        ) as fh4:
            assert fh1.read() == fh4.read()


def run_all():
    test_quality_first_and_min_end_distance()
    test_tracks_bigwig_igv_session_and_nrseq_qc()
    test_parallel_tec_assignment()
    print("test_nrseq_upgrades.py: all tests passed.", flush=True)


if __name__ == "__main__":
    run_all()
