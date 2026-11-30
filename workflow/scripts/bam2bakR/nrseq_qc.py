#!/usr/bin/env python3
"""Generate MultiQC custom-content reports for NR-seq mutation & SNP diagnostics.

Produces three MultiQC custom-content files (`*_mqc.yaml`, formatted as JSON-compatible
YAML 1.2 so zero external YAML libraries are required):
  1. `nrseq_general_stats_mqc.yaml`: Per-sample target mutation rates (%), % reads with
     >=1 and >=2 target mutations, countable fragments, and masked SNP sites.
  2. `nrseq_mut_spectrum_mqc.yaml`: Grouped bar chart of all 12 nucleotide substitution
     rates (%) per sample to verify chemical recoding specificity above background.
  3. `nrseq_read_muts_mqc.yaml`: Stacked histogram of fragments bearing 0, 1, 2, 3, 4,
     and >=5 primary-type mutations per sample.
"""

import argparse
import concurrent.futures
import csv
import gzip
import json
import os


TWELVE_SUBS = (
    "TC",
    "TA",
    "TG",
    "CT",
    "CA",
    "CG",
    "AG",
    "AC",
    "AT",
    "GA",
    "GC",
    "GT",
)

REF_COL_FOR_BASE = {"A": "nA", "C": "nC", "G": "nG", "T": "nT"}

HIST_BINS = ("0_muts", "1_mut", "2_muts", "3_muts", "4_muts", "ge5_muts")


def count_masked_snps(snp_path):
    """Count unique masked genomic positions in `snp.txt` (`REF:ALT:CHR:POS`)."""
    if not snp_path or not os.path.isfile(snp_path):
        return 0
    sites = set()
    with open(snp_path, "r", encoding="utf-8") as fh:
        for line in fh:
            stripped = line.strip()
            if not stripped:
                continue
            parts = stripped.split(":")
            if len(parts) >= 4:
                sites.add((":".join(parts[2:-1]), parts[-1]))
    return len(sites)


def summarize_sample_counts(item):
    sample, counts_path, mut_types = item
    base_totals = {"A": 0, "C": 0, "G": 0, "T": 0}
    sub_totals = dict.fromkeys(TWELVE_SUBS, 0)
    ge1_by_mt = dict.fromkeys(mut_types, 0)
    ge2_by_mt = dict.fromkeys(mut_types, 0)
    primary_hist = [0, 0, 0, 0, 0, 0]
    total_reads = 0

    primary_mt = mut_types[0]
    opener = (
        (lambda p: gzip.open(p, "rt", encoding="utf-8", newline=""))
        if str(counts_path).endswith(".gz")
        else (lambda p: open(p, "r", encoding="utf-8", newline=""))
    )

    with opener(counts_path) as fh:
        reader = csv.reader(fh)
        header = next(reader, None)
        if header is not None:
            col_idx = {name: idx for idx, name in enumerate(header)}
            na_i = col_idx["nA"]
            nc_i = col_idx["nC"]
            ng_i = col_idx["nG"]
            nt_i = col_idx["nT"]
            sub_indices = [(sub, col_idx[sub]) for sub in TWELVE_SUBS if sub in col_idx]
            mt_indices = [(mt, col_idx[mt]) for mt in mut_types if mt in col_idx]
            prim_i = col_idx[primary_mt]

            for row in reader:
                total_reads += 1
                base_totals["A"] += int(row[na_i])
                base_totals["C"] += int(row[nc_i])
                base_totals["G"] += int(row[ng_i])
                base_totals["T"] += int(row[nt_i])

                for sub, s_idx in sub_indices:
                    val = int(row[s_idx])
                    if val:
                        sub_totals[sub] += val

                for mt, m_idx in mt_indices:
                    m_val = int(row[m_idx])
                    if m_val >= 1:
                        ge1_by_mt[mt] += 1
                        if m_val >= 2:
                            ge2_by_mt[mt] += 1

                p_val = int(row[prim_i])
                primary_hist[5 if p_val >= 5 else p_val] += 1

    spectrum_pct = {}
    for sub in TWELVE_SUBS:
        denom = base_totals[sub[0]]
        spectrum_pct[sub] = (100.0 * sub_totals[sub] / denom) if denom > 0 else 0.0

    gen_row = {"nrseq_fragments": total_reads}
    for mt in mut_types:
        denom = base_totals.get(mt[0], 0)
        rate_pct = (
            (100.0 * sub_totals.get(mt, 0) / denom)
            if (mt in sub_totals and denom > 0)
            else 0.0
        )
        gen_row[f"{mt.lower()}_rate_pct"] = round(rate_pct, 4)
        gen_row[f"{mt.lower()}_ge1_pct"] = (
            round(100.0 * ge1_by_mt[mt] / total_reads, 3) if total_reads > 0 else 0.0
        )
        gen_row[f"{mt.lower()}_ge2_pct"] = (
            round(100.0 * ge2_by_mt[mt] / total_reads, 3) if total_reads > 0 else 0.0
        )

    hist_row = {HIST_BINS[i]: primary_hist[i] for i in range(6)}
    return sample, gen_row, spectrum_pct, hist_row


def write_yaml_json(path, payload):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(payload, fh, indent=2)
        fh.write("\n")


def generate_nrseq_multiqc(
    samples,
    counts_paths,
    mut_types,
    snp_path,
    control_samples,
    out_general,
    out_spectrum,
    out_hist,
    threads=1,
):
    if len(samples) != len(counts_paths):
        raise ValueError(
            f"Number of --samples ({len(samples)}) must match --counts ({len(counts_paths)})."
        )

    masked_snp_count = count_masked_snps(snp_path)
    ctl_set = set(control_samples or ())

    tasks = [(s, p, mut_types) for s, p in zip(samples, counts_paths)]
    workers = max(1, min(int(threads), len(tasks)))
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        results = list(pool.map(summarize_sample_counts, tasks))

    general_data = {}
    spectrum_data = {}
    hist_data = {}

    for sample, gen_row, spectrum_pct, hist_row in results:
        gen_row["sample_role"] = "Control (-label)" if sample in ctl_set else "Labeled"
        gen_row["masked_snps"] = masked_snp_count
        general_data[sample] = gen_row
        spectrum_data[sample] = {k: round(v, 5) for k, v in spectrum_pct.items()}
        hist_data[sample] = hist_row

    headers = {
        "sample_role": {
            "title": "NR-seq Role",
            "description": "Whether sample is listed in control_samples (-label) or labeled",
            "scale": False,
        }
    }
    for mt in mut_types:
        ml = mt.lower()
        headers[f"{ml}_rate_pct"] = {
            "title": f"{mt} Rate (%)",
            "description": f"Raw {mt[0]}->{mt[1]} substitution rate across non-SNP-masked {mt[0]} bases (%)",
            "min": 0,
            "scale": "YlOrRd",
            "format": "{:,.3f}",
            "suffix": "%",
        }
        headers[f"{ml}_ge1_pct"] = {
            "title": f">=1 {mt} (%)",
            "description": f"Percentage of counted fragments bearing >= 1 {mt} mutation",
            "min": 0,
            "max": 100,
            "scale": "PuBu",
            "format": "{:,.2f}",
            "suffix": "%",
        }
        headers[f"{ml}_ge2_pct"] = {
            "title": f">=2 {mt} (%)",
            "description": f"Percentage of counted fragments bearing >= 2 {mt} mutations",
            "min": 0,
            "max": 100,
            "scale": "RdPu",
            "format": "{:,.2f}",
            "suffix": "%",
        }
    headers["nrseq_fragments"] = {
        "title": "Counted Reads",
        "description": "Number of aligned fragments/reads summarized by mutation caller",
        "min": 0,
        "scale": "Blues",
        "format": "{:,.0f}",
    }
    headers["masked_snps"] = {
        "title": "Masked SNPs",
        "description": "Number of anomalous/SNP genomic coordinates masked across run",
        "min": 0,
        "scale": "Greys",
        "format": "{:,.0f}",
        "hidden": True,
    }

    # MultiQC <1.25 reads generalstats column configs from `pconfig` (expecting a
    # `{col_id: {...}}` dict and top-level `namespace`), whereas MultiQC >=1.25
    # checks `headers` first and falls back to `pconfig`. Providing both with
    # top-level `namespace` keeps all MultiQC 1.x versions compatible.
    general_payload = {
        "id": "nrseq_general_stats",
        "plot_type": "generalstats",
        "namespace": "NR-seq",
        "pconfig": headers,
        "headers": headers,
        "data": general_data,
    }

    sub_palette = {
        "TC": "#d73027",
        "CT": "#fc8d59",
        "AG": "#4575b4",
        "GA": "#74add1",
        "TA": "#999999",
        "TG": "#b3b3b3",
        "CA": "#cccccc",
        "CG": "#8c8c8c",
        "AC": "#a6dba0",
        "AT": "#c2a5cf",
        "GC": "#fdae61",
        "GT": "#fee090",
    }
    spectrum_categories = {
        sub: {
            "name": f"{sub[0]}->{sub[1]}",
            "color": sub_palette[sub],
        }
        for sub in TWELVE_SUBS
    }
    spectrum_payload = {
        "id": "nrseq_substitution_spectrum",
        "parent_id": "nrseq_qc",
        "parent_name": "NR-seq Quality Control",
        "parent_description": (
            "Nucleotide-recoding substitution rates and per-fragment mutation count distributions."
        ),
        "section_name": "12-Base Substitution Spectrum",
        "description": (
            "Raw base-substitution rates (% of mutable reference nucleotide) across all 12 "
            "channels after anomaly/SNP and indel-flank masking."
        ),
        "plot_type": "bargraph",
        "pconfig": {
            "id": "nrseq_substitution_spectrum_plot",
            "title": "NR-seq: Base Substitution Rates (%)",
            "ylab": "Mutation Rate (%)",
            "cpswitch": False,
            "stacking": None,
            "tt_decimals": 4,
            "ysuffix": "%",
        },
        "categories": spectrum_categories,
        "data": spectrum_data,
    }

    primary_mt = mut_types[0]
    hist_categories = {
        "0_muts": {"name": f"0 {primary_mt}", "color": "#d9d9d9"},
        "1_mut": {"name": f"1 {primary_mt}", "color": "#fcbba1"},
        "2_muts": {"name": f"2 {primary_mt}", "color": "#fc9272"},
        "3_muts": {"name": f"3 {primary_mt}", "color": "#fb6a4a"},
        "4_muts": {"name": f"4 {primary_mt}", "color": "#de2d26"},
        "ge5_muts": {"name": f">=5 {primary_mt}", "color": "#a50f15"},
    }
    hist_payload = {
        "id": "nrseq_read_mutation_counts",
        "parent_id": "nrseq_qc",
        "parent_name": "NR-seq Quality Control",
        "section_name": f"Per-Fragment {primary_mt} Mutation Distribution",
        "description": (
            f"Distribution of aligned fragments stratified by number of {primary_mt} "
            "mutations (use Percentages toggle to compare labeling efficiency across depths)."
        ),
        "plot_type": "bargraph",
        "pconfig": {
            "id": "nrseq_read_mutation_counts_plot",
            "title": f"NR-seq: Fragments by {primary_mt} Count",
            "ylab": "Fragments",
            "cpswitch": True,
            "cpswitch_c_active": False,
        },
        "categories": hist_categories,
        "data": hist_data,
    }

    write_yaml_json(out_general, general_payload)
    write_yaml_json(out_spectrum, spectrum_payload)
    write_yaml_json(out_hist, hist_payload)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description="Build MultiQC custom-content YAML reports for NR-seq runs."
    )
    parser.add_argument(
        "--samples", nargs="+", required=True, help="Ordered list of sample IDs."
    )
    parser.add_argument(
        "--counts",
        nargs="+",
        required=True,
        help="Ordered list of per-sample _counts.csv(.gz) paths matching --samples.",
    )
    parser.add_argument(
        "--mut-types",
        required=True,
        help="Comma-separated mutation types (e.g. TC or TC,GA).",
    )
    parser.add_argument(
        "--snps", default="", help="Optional path to masked snp.txt file."
    )
    parser.add_argument(
        "--controls",
        nargs="*",
        default=[],
        help="Optional -label control sample IDs.",
    )
    parser.add_argument(
        "--out-general", required=True, help="Output *_mqc.yaml for General Stats."
    )
    parser.add_argument(
        "--out-spectrum",
        required=True,
        help="Output *_mqc.yaml for 12-base substitution spectrum.",
    )
    parser.add_argument(
        "--out-hist",
        required=True,
        help="Output *_mqc.yaml for per-read mutation histogram.",
    )
    parser.add_argument(
        "-t", "--threads", type=int, default=4, help="Parallel reader threads."
    )
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    mut_types = [m.strip() for m in args.mut_types.split(",") if m.strip()]
    if not mut_types:
        raise ValueError("At least one mutation type must be provided to --mut-types.")
    generate_nrseq_multiqc(
        args.samples,
        args.counts,
        mut_types,
        args.snps,
        args.controls,
        args.out_general,
        args.out_spectrum,
        args.out_hist,
        threads=args.threads,
    )


if __name__ == "__main__":
    main()
