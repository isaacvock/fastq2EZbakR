#!/usr/bin/env python3
"""Copy a QNAME-encoded UMI matched by a regex into a SAM tag (default: RX)."""

import argparse
import os
import re

import pysam


SAM_TAG_RE = re.compile(r"^[A-Za-z][A-Za-z0-9]$")


def build_parser():
    parser = argparse.ArgumentParser(
        description="Copy a QNAME-encoded UMI into a SAM tag (default RX)."
    )
    parser.add_argument("--input", required=True, help="Input BAM file")
    parser.add_argument("--output", required=True, help="Output BAM file")
    parser.add_argument(
        "--regex",
        default=r"_(?P<umi>[ACGTN]+)$",
        help="Regular expression containing a named (?P<umi>...) group",
    )
    parser.add_argument("--tag", default="RX", help="Two-character SAM tag (default: RX)")
    return parser


def tag_bam_umis(input_bam, output_bam, regex=r"_(?P<umi>[ACGTN]+)$", tag="RX"):
    if not SAM_TAG_RE.fullmatch(tag):
        raise ValueError(f"--tag must be a two-character SAM tag, got: {tag}")
    pattern = re.compile(regex)
    if "umi" not in pattern.groupindex:
        raise ValueError("--regex must contain a named group '(?P<umi>...)'")

    out_dir = os.path.dirname(os.path.abspath(output_bam))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    tagged = 0
    with pysam.AlignmentFile(input_bam, "rb") as source:
        with pysam.AlignmentFile(output_bam, "wb", template=source) as destination:
            for record in source.fetch(until_eof=True):
                qname = record.query_name or ""
                match = pattern.search(qname)
                if match is None:
                    raise ValueError(
                        f"Read name '{qname}' does not match UMI regex '{regex}'"
                    )
                record.set_tag(tag, match.group("umi"), value_type="Z", replace=True)
                destination.write(record)
                tagged += 1
    return tagged


def main(argv=None):
    args = build_parser().parse_args(argv)
    tagged = tag_bam_umis(args.input, args.output, regex=args.regex, tag=args.tag)
    print(f"Tagged {tagged} BAM records with {args.tag}", flush=True)


if __name__ == "__main__":
    main()
