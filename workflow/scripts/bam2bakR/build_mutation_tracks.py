#!/usr/bin/env python3
"""Single-pass mutation-stratified browser track & IGV session builder for NR-seq.

Streams a queryname-sorted BAM (`{sample}.s.bam`) and per-read mutation counts
CSV.GZ (`{sample}_counts.csv.gz`) in lockstep (`O(1)` read-name memory), computes
strand-resolved cumulative spliced coverage across mutation bins `0..5`, and emits:
  - BigWig (`.bw`) tracks via `pyBigWig` (`--format bigwig` or `--format both`),
  - IGV `.tdf` tracks via `igvtools toTDF` (`--format tdf` or `--format both`),
  - or a portable pre-overlaid `igv_session.xml` (`--write-igv-session`).
"""

import argparse
from collections import defaultdict
import concurrent.futures
import csv
import gzip
import itertools
import os
import re
import subprocess
import sys
import tempfile
from xml.sax.saxutils import escape as xml_escape

import pyBigWig
import pysam


IGV_ASSEMBLY_ALIASES = {
    "hg38": "hg38",
    "grch38": "hg38",
    "hg19": "hg19",
    "grch37": "hg19",
    "mm39": "mm39",
    "grcm39": "mm39",
    "mm10": "mm10",
    "grcm38": "mm10",
    "dm6": "dm6",
    "bdgp6": "dm6",
    "ce11": "ce11",
    "wbcel235": "ce11",
    "danrer11": "danRer11",
    "grcz11": "danRer11",
    "rn7": "rn7",
    "mratbn7": "rn7",
    "saccer3": "sacCer3",
    "r64": "sacCer3",
    "tair10": "tair10",
}
SPIKEIN_MARKERS = frozenset(("ercc", "spike", "spikein", "sirv", "sequin"))


TRACK_COLORS = {
    "GA": (
        "200,200,200",
        "120,188,230",
        "65,125,195",
        "36,110,182",
        "27,78,165",
        "18,50,120",
    ),
    "DEFAULT": (
        "200,200,200",
        "250,150,150",
        "250,0,0",
        "150,0,0",
        "100,0,0",
        "50,0,0",
    ),
}


def palette_for_mut(mut_type):
    return TRACK_COLORS.get(mut_type, TRACK_COLORS["DEFAULT"])


def parse_bool(raw):
    return str(raw).strip().lower() in ("true", "1", "yes", "y", "on")


def load_scale_factor(scale_path, sample, normalize_enabled):
    if not normalize_enabled or not scale_path or not os.path.isfile(scale_path):
        return 1.0
    with open(scale_path, "r", encoding="utf-8") as fh:
        for raw_line in fh:
            parts = raw_line.strip().split()
            if len(parts) >= 2 and parts[0] == sample:
                try:
                    val = float(parts[1])
                    if val > 0.0:
                        return val
                except ValueError:
                    pass
    return 1.0


def accumulate_lockstep_deltas(bam_path, counts_gz_path, mut_types, strand_flag):
    """
    Stream `bam_path` and `counts_gz_path` in queryname lockstep and return
    `(chrom_header, exact_deltas)` where `exact_deltas[(ref_id, m_idx, strand_idx)][pos]`
    holds a 6-element list of exact mutation-bin coverage deltas at `pos`.
    """
    strand_check = strand_flag == "F"
    n_muts = len(mut_types)

    # Map (ref_id, m_idx, strand_idx) -> {coord_0: [d0, d1, d2, d3, d4, d5]}
    exact_deltas = defaultdict(lambda: defaultdict(lambda: [0, 0, 0, 0, 0, 0]))

    with pysam.AlignmentFile(bam_path, "rb") as sf, gzip.open(
        counts_gz_path, mode="rt", encoding="utf-8", newline=""
    ) as gz_fh:
        chrom_header = [
            (name, int(length))
            for name, length in zip(sf.references, sf.lengths)
            if int(length) > 0
        ]
        reader = csv.reader(gz_fh)
        header = next(reader, None)
        if header is None:
            return chrom_header, exact_deltas

        mut_col_indices = [header.index(mt) for mt in mut_types]
        cur_csv_row = next(reader, None)

        for qname, group in itertools.groupby(
            sf.fetch(until_eof=True), key=lambda rec: rec.query_name
        ):
            if cur_csv_row is None or qname != cur_csv_row[0]:
                # Read group had 0 countable bases in mut_call.py (e.g. indel-masked)
                continue

            exact_bins = [
                min(5, max(0, int(cur_csv_row[col_i]))) for col_i in mut_col_indices
            ]
            cur_csv_row = next(reader, None)

            for r in group:
                if r.is_unmapped or r.reference_id < 0:
                    continue
                blocks = r.get_blocks()
                if not blocks:
                    continue

                is_rev_orient = (
                    r.is_paired and (r.is_read1 == (r.is_reverse == strand_check))
                ) or (not r.is_paired and (r.is_reverse == strand_check))
                strand_idx = 1 if is_rev_orient else 0
                ref_id = r.reference_id

                for m_idx in range(n_muts):
                    k_bin = exact_bins[m_idx]
                    coord_map = exact_deltas[(ref_id, m_idx, strand_idx)]
                    for b_start, b_end in blocks:
                        if b_end > b_start:
                            coord_map[b_start][k_bin] += 1
                            coord_map[b_end][k_bin] -= 1

        if cur_csv_row is not None:
            raise RuntimeError(
                f"Counts file '{counts_gz_path}' had unmatched row '{cur_csv_row[0]}' "
                f"not encountered in queryname-sorted BAM '{bam_path}'."
            )

    return chrom_header, exact_deltas


def build_cumulative_intervals(coord_map, chrom_len, scaled_sign):
    """
    Convert sparse exact-bin deltas `coord_map` on one `(ref_id, m_idx, strand_idx)`
    into 6 lists (for `k = 0..5`) of merged `(start_0, end_0, value)` intervals.
    """
    intervals_by_k = [[] for _ in range(6)]
    if not coord_map:
        return intervals_by_k

    coords = sorted(coord_map.keys())
    running_exact = [0, 0, 0, 0, 0, 0]

    for idx in range(len(coords) - 1):
        pos = coords[idx]
        next_pos = coords[idx + 1]
        d_vec = coord_map[pos]
        for k in range(6):
            running_exact[k] += d_vec[k]

        if next_pos <= pos or pos >= chrom_len:
            continue
        seg_start = max(0, pos)
        seg_end = min(chrom_len, next_pos)
        if seg_end <= seg_start:
            continue

        cum = 0
        for k in range(5, -1, -1):
            cum += running_exact[k]
            if cum > 0:
                val = scaled_sign * cum
                k_list = intervals_by_k[k]
                if k_list and k_list[-1][1] == seg_start and k_list[-1][2] == val:
                    k_list[-1] = (k_list[-1][0], seg_end, val)
                else:
                    k_list.append((seg_start, seg_end, val))

    return intervals_by_k


def write_bigwig_track(out_path, chrom_header, intervals_per_ref):
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    bw = pyBigWig.open(out_path, "w")
    try:
        bw.addHeader(chrom_header)
        for ref_id, (chrom, _chrom_len) in enumerate(chrom_header):
            segs = intervals_per_ref[ref_id]
            if not segs:
                continue
            starts = [s[0] for s in segs]
            ends = [s[1] for s in segs]
            vals = [float(s[2]) for s in segs]
            bw.addEntries([chrom] * len(segs), starts, ends=ends, values=vals)
    finally:
        bw.close()


def bedgraph_header(sample, mut_type, k_bin, strand_name):
    colors = palette_for_mut(mut_type)
    col = colors[k_bin]
    if strand_name == "pos":
        return (
            f'track type=bedGraph name=" {sample} {mut_type} {k_bin} plus " '
            f'description=" {sample} {mut_type} {k_bin} positive strand" '
            f"visibility=full autoScale=off windowingFunction=mean "
            f"viewLimits=0:10 color={col} altColor=10,10,10 priority=20\n"
        )
    return (
        f'track type=bedGraph name=" {sample} {mut_type} {k_bin} minus " '
        f'description=" {sample} {mut_type} {k_bin} minus strand" '
        f"visibility=full negateValues=on autoScale=off windowingFunction=mean "
        f"viewLimits=-10:0 color=10,10,10 altColor={col} priority=20\n"
    )


def write_bedgraph_and_tdf(
    bg_path,
    tdf_path,
    chrom_sizes_path,
    igv_workdir,
    sample,
    mut_type,
    k_bin,
    strand_name,
    chrom_header,
    intervals_per_ref,
):
    os.makedirs(os.path.dirname(os.path.abspath(tdf_path)), exist_ok=True)
    wrote_any = False
    with open(bg_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(bedgraph_header(sample, mut_type, k_bin, strand_name))
        for ref_id, (chrom, _chrom_len) in enumerate(chrom_header):
            for seg_start, seg_end, val in intervals_per_ref[ref_id]:
                fh.write(f"{chrom}\t{seg_start}\t{seg_end}\t{val:.6g}\n")
                wrote_any = True
        if not wrote_any and chrom_header:
            fh.write(f"{chrom_header[0][0]}\t0\t1\t0\n")

    if os.path.exists(tdf_path):
        os.remove(tdf_path)

    cmd = [
        "igvtools",
        "toTDF",
        "-f",
        "mean,max",
        os.path.abspath(bg_path),
        os.path.abspath(tdf_path),
        os.path.abspath(chrom_sizes_path),
    ]
    proc = subprocess.run(
        cmd, cwd=igv_workdir, capture_output=True, text=True, check=False
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"igvtools toTDF failed for {tdf_path} (exit {proc.returncode}):\n"
            f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )


def resolve_igv_genome_id(raw_genome="", explicit_igv_genome=""):
    """
    Resolve a portable IGV built-in genome assembly ID (e.g. 'hg38', 'mm39') without
    ever emitting cluster/local filesystem FASTA paths into `igv_session.xml`.
    Returns '' when unknown or hybrid/spike-in so `<Session>` omits `genome=` and
    IGV Desktop keeps whichever genome the user already has active.
    """
    explicit = str(explicit_igv_genome or "").strip()
    if explicit:
        if explicit.lower() in ("none", "omit", "off", "false"):
            return ""
        return explicit

    raw = str(raw_genome or "").strip()
    if not raw:
        return ""

    # Strip common FASTA extensions from basename and tokenize basename + parent dir
    normalized = raw.replace("\\", "/")
    parts = [p for p in normalized.split("/") if p]
    candidates = parts[-2:] if len(parts) >= 2 else parts[-1:]

    matched_assemblies = set()
    for part in candidates:
        stem = re.sub(
            r"\.(fa|fasta|fna|fas|genome)(\.gz|\.bgz)?$",
            "",
            part,
            flags=re.IGNORECASE,
        )
        tokens = [t.lower() for t in re.split(r"[^A-Za-z0-9]+", stem) if t]
        if any(tok in SPIKEIN_MARKERS for tok in tokens):
            return ""
        for tok in tokens:
            if tok in IGV_ASSEMBLY_ALIASES:
                matched_assemblies.add(IGV_ASSEMBLY_ALIASES[tok])
            else:
                for prefix, canonical in IGV_ASSEMBLY_ALIASES.items():
                    if tok.startswith(prefix) and tok[len(prefix) :].isdigit():
                        matched_assemblies.add(canonical)

    if len(matched_assemblies) == 1:
        return next(iter(matched_assemblies))
    return ""


def write_igv_session_xml(
    out_xml_path, samples, mut_types, genome_id="", igv_genome=""
):
    """
    Write a portable IGV v8 session XML grouping cumulative bins `0..5` per
    `(sample, mut_type, strand)` into pre-overlaid, solid-color `MergedTracks`.
    """
    os.makedirs(os.path.dirname(os.path.abspath(out_xml_path)), exist_ok=True)
    resolved_genome = resolve_igv_genome_id(genome_id, igv_genome)
    genome_clause = (
        f'genome="{xml_escape(resolved_genome)}" ' if resolved_genome else ""
    )

    lines = [
        '<?xml version="1.0" encoding="UTF-8" standalone="no"?>',
        (
            f"<Session {genome_clause}"
            'hasGeneTrack="true" hasSequenceTrack="true" locus="All" version="8">'
        ),
        "    <Resources>",
    ]
    for sample in samples:
        for mt in mut_types:
            for strand_name in ("pos", "min"):
                for k in range(6):
                    rel_bw = xml_escape(f"{sample}.{mt}.{k}.{strand_name}.bw")
                    lines.append(
                        f'        <Resource name="{rel_bw}" path="{rel_bw}" type="bw"/>'
                    )
    lines.append("    </Resources>")
    lines.append('    <Panel name="DataPanel">')

    for sample in samples:
        for mt in mut_types:
            colors = palette_for_mut(mt)
            for strand_name, strand_symbol in (("pos", "+"), ("min", "-")):
                merged_id = xml_escape(f"{sample}_{mt}_{strand_name}_merged")
                merged_name = xml_escape(f"{sample} {mt} ({strand_symbol})")
                min_y, max_y = (
                    ("0.0", "10.0") if strand_name == "pos" else ("-10.0", "0.0")
                )
                lines.append(
                    f'        <Track alpha="1.0" altColor="200,200,200" '
                    f'attributeKey="{merged_name}" autoScale="true" '
                    f'clazz="org.broad.igv.track.MergedTracks" color="200,200,200" '
                    f'displayMode="COLLAPSED" fontSize="10" id="{merged_id}" '
                    f'name="{merged_name}" visible="true">'
                )
                for k in range(6):
                    col = colors[k]
                    rel_bw = xml_escape(f"{sample}.{mt}.{k}.{strand_name}.bw")
                    sub_name = xml_escape(f"{sample} {mt} >={k} ({strand_symbol})")
                    lines.append(
                        f'            <Track altColor="{col}" attributeKey="{sub_name}" '
                        f'autoScale="true" clazz="org.broad.igv.track.DataSourceTrack" '
                        f'color="{col}" displayMode="COLLAPSED" fontSize="10" '
                        f'id="{rel_bw}" name="{sub_name}" renderer="BAR_CHART" '
                        f'visible="true" windowFunction="mean"/>'
                    )
                lines.append(
                    f'            <DataRange baseline="0.0" drawBaseline="true" '
                    f'flipAxis="false" maximum="{max_y}" minimum="{min_y}" type="LINEAR"/>'
                )
                lines.append("        </Track>")

    lines.append("    </Panel>")
    lines.append("</Session>\n")

    with open(out_xml_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines))


def run_sample_tracks(args):
    mut_types = [m.strip() for m in args.mut_types.split(",") if m.strip()]
    if not mut_types:
        raise ValueError("At least one mutation type is required in --mut-types.")

    track_fmt = args.format.strip().lower()
    if track_fmt not in ("tdf", "bigwig", "both"):
        raise ValueError(
            f"Unsupported --format '{args.format}'; expected tdf, bigwig, or both."
        )
    want_bw = track_fmt in ("bigwig", "both")
    want_tdf = track_fmt in ("tdf", "both")
    bw_out_dir = (
        args.bw_out_dir.strip()
        if getattr(args, "bw_out_dir", "").strip()
        else os.path.join(args.out_dir, "bigwig")
    )

    if want_tdf:
        os.makedirs(args.out_dir, exist_ok=True)
    if want_bw:
        os.makedirs(bw_out_dir, exist_ok=True)
    norm_val = load_scale_factor(
        args.scale, args.sample, parse_bool(args.normalize)
    )
    print(
        f"* Building {track_fmt} tracks for sample '{args.sample}' "
        f"(scale={norm_val:.6g}, muts={','.join(mut_types)})",
        flush=True,
    )

    chrom_header, exact_deltas = accumulate_lockstep_deltas(
        args.bam, args.counts, mut_types, args.strand
    )
    if not chrom_header:
        raise RuntimeError(f"No @SQ reference contigs found in BAM header: {args.bam}")

    # Precompute cumulative intervals: (m_idx, strand_idx, k) -> list[ref_id] of intervals
    all_intervals = {
        (m_idx, s_idx, k): [[] for _ in range(len(chrom_header))]
        for m_idx in range(len(mut_types))
        for s_idx in (0, 1)
        for k in range(6)
    }

    for ref_id, (_chrom, chrom_len) in enumerate(chrom_header):
        for m_idx in range(len(mut_types)):
            for s_idx, sign in ((0, 1.0), (1, -1.0)):
                cmap = exact_deltas.get((ref_id, m_idx, s_idx))
                if not cmap:
                    continue
                by_k = build_cumulative_intervals(cmap, chrom_len, sign * norm_val)
                for k in range(6):
                    all_intervals[(m_idx, s_idx, k)][ref_id] = by_k[k]

    if want_bw:
        for m_idx, mt in enumerate(mut_types):
            for s_idx, s_name in ((0, "pos"), (1, "min")):
                for k in range(6):
                    bw_path = os.path.join(
                        bw_out_dir, f"{args.sample}.{mt}.{k}.{s_name}.bw"
                    )
                    write_bigwig_track(
                        bw_path, chrom_header, all_intervals[(m_idx, s_idx, k)]
                    )

    if want_tdf:
        with tempfile.TemporaryDirectory(
            prefix=f"igv_{args.sample}_", dir=args.out_dir
        ) as tmp_dir:
            chrom_sizes_path = os.path.join(tmp_dir, f"{args.sample}.chrom.sizes")
            with open(chrom_sizes_path, "w", encoding="utf-8", newline="\n") as c_fh:
                for chrom, length in chrom_header:
                    c_fh.write(f"{chrom}\t{length}\n")

            jobs = []
            for m_idx, mt in enumerate(mut_types):
                for s_idx, s_name in ((0, "pos"), (1, "min")):
                    for k in range(6):
                        job_work = os.path.join(tmp_dir, f"job_{mt}_{k}_{s_name}")
                        os.makedirs(job_work, exist_ok=True)
                        bg_path = os.path.join(
                            tmp_dir, f"{args.sample}.{mt}.{k}.{s_name}.bedGraph"
                        )
                        tdf_path = os.path.join(
                            args.out_dir, f"{args.sample}.{mt}.{k}.{s_name}.tdf"
                        )
                        jobs.append(
                            (
                                bg_path,
                                tdf_path,
                                chrom_sizes_path,
                                job_work,
                                args.sample,
                                mt,
                                k,
                                s_name,
                                chrom_header,
                                all_intervals[(m_idx, s_idx, k)],
                            )
                        )

            max_workers = max(1, min(int(args.threads), len(jobs)))
            with concurrent.futures.ThreadPoolExecutor(
                max_workers=max_workers
            ) as executor:
                futures = [
                    executor.submit(write_bedgraph_and_tdf, *job) for job in jobs
                ]
                for fut in futures:
                    fut.result()

    if args.sentinel:
        os.makedirs(os.path.dirname(os.path.abspath(args.sentinel)), exist_ok=True)
        with open(args.sentinel, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("ok\n")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description="Build mutation-stratified BigWig / TDF tracks or IGV session XML."
    )
    parser.add_argument(
        "--write-igv-session",
        default="",
        help="Write an IGV session XML to this path instead of building sample tracks.",
    )
    parser.add_argument(
        "--samples",
        nargs="*",
        default=[],
        help="Sample names for --write-igv-session.",
    )
    parser.add_argument(
        "--genome-id",
        nargs="?",
        const="",
        default="",
        help="Reference genome path or identifier used to infer built-in IGV assembly IDs.",
    )
    parser.add_argument(
        "--igv-genome",
        nargs="?",
        const="",
        default="",
        help="Explicit IGV genome ID override for --write-igv-session (or 'none' to omit).",
    )
    parser.add_argument("-b", "--bam", default="", help="Queryname-sorted sample BAM.")
    parser.add_argument(
        "-c", "--counts", default="", help="Per-read _counts.csv.gz file."
    )
    parser.add_argument("-s", "--sample", default="", help="Sample identifier.")
    parser.add_argument(
        "-m",
        "--mut-types",
        required=True,
        help="Comma-separated mutation types (e.g. TC or TC,GA).",
    )
    parser.add_argument(
        "--strand",
        default="R",
        choices=["F", "R"],
        help="Library Read 1 orientation ('R' for reverse, 'F' for forward/unstranded).",
    )
    parser.add_argument(
        "--format",
        default="tdf",
        choices=["tdf", "bigwig", "both"],
        help="Track output format: tdf, bigwig, or both (default: tdf).",
    )
    parser.add_argument(
        "-o", "--out-dir", default="results/tracks", help="Output directory for .tdf tracks."
    )
    parser.add_argument(
        "--bw-out-dir",
        default="",
        help="Output directory for .bw tracks (defaults to <out-dir>/bigwig).",
    )
    parser.add_argument(
        "--scale", default="", help="Normalization scale file path."
    )
    parser.add_argument(
        "--normalize",
        default="True",
        help="Whether to apply normalization scale factors (True/False).",
    )
    parser.add_argument(
        "-t", "--threads", type=int, default=1, help="Worker threads for toTDF."
    )
    parser.add_argument(
        "--sentinel", default="", help="Optional completion sentinel file."
    )
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    if args.write_igv_session:
        mut_types = [m.strip() for m in args.mut_types.split(",") if m.strip()]
        write_igv_session_xml(
            args.write_igv_session,
            args.samples,
            mut_types,
            genome_id=args.genome_id,
            igv_genome=args.igv_genome,
        )
        return
    if not args.bam or not args.counts or not args.sample:
        raise ValueError(
            "--bam, --counts, and --sample are required when building sample tracks."
        )
    run_sample_tracks(args)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR in build_mutation_tracks.py: {exc}", file=sys.stderr, flush=True)
        raise
