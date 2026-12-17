#!/usr/bin/env python3
"""
    File name: transcript_assignment.py
    Author: Isaac Vock
    Email: isaac.vock@gmail.com
    License: GPLv3
    Description: Parallel BGZF virtual-offset assignment of strand-compatible
                 transcript equivalence classes (TECs) from a STAR or RSEM
                 transcriptome BAM file.
"""

import csv
import io
import multiprocessing as mp
import os
import shutil
import struct
import sys
import tempfile
import zlib

import pysam


MIN_PARALLEL_BAM_BYTES = 2 * 1024 * 1024
TEC_CACHE_MAX_ENTRIES = 262_144
WRITE_BUF_LINES = 16_384


def normalize_strandedness(strandedness):
    norm = str(strandedness).strip().lower()
    mapping = {
        "reverse": "reverse",
        "antisense": "reverse",
        "r": "reverse",
        "yes": "forward",
        "forward": "forward",
        "sense": "forward",
        "f": "forward",
        "no": "unstranded",
        "none": "unstranded",
        "unstranded": "unstranded",
    }
    if norm not in mapping:
        raise ValueError(
            f"Unsupported strandedness '{strandedness}'. "
            "Expected 'reverse', 'yes'/'forward', or 'no'."
        )
    return mapping[norm]


def is_sense_transcriptome_alignment(read, norm_strand):
    """
    Check whether an alignment against a 5'->3' sense transcriptome reference
    matches the library strandedness protocol.
    """
    if norm_strand == "unstranded":
        return True

    if read.is_paired:
        if read.is_read1:
            return (
                read.is_reverse if norm_strand == "reverse" else (not read.is_reverse)
            )
        if read.is_read2:
            return (
                (not read.is_reverse) if norm_strand == "reverse" else read.is_reverse
            )
        return False

    return read.is_reverse if norm_strand == "reverse" else (not read.is_reverse)


def build_flag_lut(norm_strand):
    """
    Precompute a 256-entry lookup table indexed by `flag & 0xFF`:
      0  -> unmapped (`flag & 0x4`), skip
      1  -> strand-compatible sense alignment
     -1  -> strand-incompatible antisense alignment
    """
    lut = []
    for flag in range(256):
        if flag & 0x4:
            lut.append(0)
            continue
        if norm_strand == "unstranded":
            lut.append(1)
            continue
        is_rev = bool(flag & 0x10)
        if flag & 0x1:
            if flag & 0x40:
                ok = is_rev if norm_strand == "reverse" else (not is_rev)
            elif flag & 0x80:
                ok = (not is_rev) if norm_strand == "reverse" else is_rev
            else:
                ok = False
        else:
            ok = is_rev if norm_strand == "reverse" else (not is_rev)
        lut.append(1 if ok else -1)
    return tuple(lut)


def _parse_bgzf_block_at(data, offset):
    n = len(data)
    if offset + 28 > n:
        return None
    if data[offset] != 0x1F or data[offset + 1] != 0x8B or data[offset + 2] != 0x08:
        return None
    flg = data[offset + 3]
    if (flg & 0x04) == 0 or (flg & 0xE0) != 0:
        return None

    xlen = struct.unpack_from("<H", data, offset + 10)[0]
    extra_end = offset + 12 + xlen
    if extra_end + 8 > n:
        return None

    bsize = None
    sub_pos = offset + 12
    while sub_pos + 4 <= extra_end:
        si1, si2, slen = struct.unpack_from("<BBH", data, sub_pos)
        if si1 == 66 and si2 == 67 and slen == 2 and sub_pos + 6 <= extra_end:
            bsize = struct.unpack_from("<H", data, sub_pos + 4)[0]
        sub_pos += 4 + slen

    if bsize is None:
        return None

    block_len = bsize + 1
    block_end = offset + block_len
    if block_end > n or block_len < 28:
        return None

    payload_start = extra_end
    if flg & 0x08:
        zero_idx = data.find(b"\x00", payload_start, block_end - 8)
        if zero_idx < 0:
            return None
        payload_start = zero_idx + 1
    if flg & 0x10:
        zero_idx = data.find(b"\x00", payload_start, block_end - 8)
        if zero_idx < 0:
            return None
        payload_start = zero_idx + 1
    if flg & 0x02:
        payload_start += 2

    if payload_start > block_end - 8:
        return None

    crc_expected, isize_expected = struct.unpack_from("<II", data, block_end - 8)
    if isize_expected > 65536:
        return None

    try:
        raw = zlib.decompress(data[payload_start : block_end - 8], -15)
    except zlib.error:
        return None

    if len(raw) != isize_expected:
        return None
    if (zlib.crc32(raw) & 0xFFFFFFFF) != crc_expected:
        return None

    return block_len, raw


def _is_valid_bam_record(ubuf, pos, ref_lengths):
    n = len(ubuf)
    if pos + 36 > n:
        return "TRUNCATED"

    (
        block_size,
        ref_id,
        aln_pos,
        l_read_name,
        _mapq,
        _bin,
        n_cigar_op,
        flag,
        l_seq,
        next_ref_id,
        next_pos,
        _tlen,
    ) = struct.unpack_from("<iiiBBHHHiiii", ubuf, pos)

    n_refs = len(ref_lengths)
    if l_read_name < 2 or l_seq < 0 or (flag & 0xF000) != 0:
        return None
    if ref_id < -1 or ref_id >= n_refs or next_ref_id < -1 or next_ref_id >= n_refs:
        return None
    if aln_pos < -1 or (ref_id >= 0 and aln_pos >= ref_lengths[ref_id]):
        return None
    if next_pos < -1 or (next_ref_id >= 0 and next_pos >= ref_lengths[next_ref_id]):
        return None

    min_body = 32 + l_read_name + 4 * n_cigar_op + ((l_seq + 1) // 2) + l_seq
    if block_size < min_body or block_size > 64 * 1024 * 1024:
        return None

    rec_end = pos + 4 + block_size
    cigar_end = pos + 36 + l_read_name + 4 * n_cigar_op
    if cigar_end > n:
        return "TRUNCATED"

    rname_bytes = ubuf[pos + 36 : pos + 36 + l_read_name]
    if rname_bytes[-1] != 0:
        return None
    for b_val in rname_bytes[:-1]:
        if b_val < 33 or b_val > 126:
            return None

    if n_cigar_op > 0:
        q_sum = 0
        cigar_offset = pos + 36 + l_read_name
        for idx in range(n_cigar_op):
            cigar_int = struct.unpack_from("<I", ubuf, cigar_offset + 4 * idx)[0]
            op = cigar_int & 0xF
            oplen = cigar_int >> 4
            if op > 8 or oplen <= 0:
                return None
            if op in (0, 1, 4, 7, 8):
                q_sum += oplen
        if l_seq > 0 and q_sum != l_seq:
            return None

    if rec_end > n:
        return "TRUNCATED"
    return rec_end


def _find_voffset_near(fh, file_size, min_block_offset, target_byte, ref_lengths):
    search_pos = max(min_block_offset, target_byte)
    if search_pos >= file_size - 28:
        return None

    fh.seek(search_pos)
    window = fh.read(min(512 * 1024, file_size - search_pos))

    b0_rel = None
    scan = 0
    limit = len(window) - 28
    while scan <= limit:
        idx = window.find(b"\x1f\x8b\x08", scan)
        if idx < 0 or idx > limit:
            break
        parsed0 = _parse_bgzf_block_at(window, idx)
        if parsed0 is not None:
            blen0, _ = parsed0
            next1 = idx + blen0
            if search_pos + next1 == file_size:
                b0_rel = idx
                break
            parsed1 = _parse_bgzf_block_at(window, next1)
            if parsed1 is not None:
                blen1, _ = parsed1
                next2 = next1 + blen1
                if (
                    search_pos + next2 == file_size
                    or _parse_bgzf_block_at(window, next2) is not None
                ):
                    b0_rel = idx
                    break
        scan = idx + 1

    if b0_rel is None:
        return None

    cur_file_offset = search_pos + b0_rel
    while cur_file_offset < file_size - 28:
        fh.seek(cur_file_offset)
        buf = fh.read(min(512 * 1024, file_size - cur_file_offset))
        blocks = []
        rel = 0
        reached_eof = False
        while rel < len(buf) and len(blocks) < 6:
            parsed = _parse_bgzf_block_at(buf, rel)
            if parsed is None:
                break
            blen, raw = parsed
            if len(raw) == 0 and cur_file_offset + rel + blen == file_size:
                reached_eof = True
                break
            blocks.append((cur_file_offset + rel, blen, raw))
            rel += blen
            if cur_file_offset + rel == file_size:
                reached_eof = True
                break

        if not blocks:
            return None

        first_block_offset, first_blen, first_raw = blocks[0]
        if len(first_raw) == 0:
            cur_file_offset = first_block_offset + first_blen
            continue

        ubuf = b"".join(b[2] for b in blocks)
        first_u_len = len(first_raw)

        for uoff in range(first_u_len):
            cur_p = uoff
            valid_chain = 0
            ok = True
            while valid_chain < 4:
                nxt = _is_valid_bam_record(ubuf, cur_p, ref_lengths)
                if nxt is None:
                    ok = False
                    break
                if nxt == "TRUNCATED":
                    ok = valid_chain >= 2
                    break
                valid_chain += 1
                cur_p = nxt
                if cur_p == len(ubuf) and reached_eof:
                    break
            if ok and valid_chain >= 1:
                return (first_block_offset << 16) | uoff

        cur_file_offset = first_block_offset + first_blen

    return None


def compute_bam_chunks(bam_path, threads, min_parallel_bytes=MIN_PARALLEL_BAM_BYTES):
    with pysam.AlignmentFile(bam_path, "rb") as sf:
        first_voff = sf.tell()
        try:
            next(sf)
        except StopIteration:
            return [], True
        ref_lengths = list(sf.lengths)

    file_size = os.path.getsize(bam_path)
    if threads <= 1 or file_size < min_parallel_bytes:
        return [(first_voff, None)], False

    min_block_offset = (first_voff >> 16) + 1
    split_voffs = [first_voff]

    with open(bam_path, "rb") as fh, pysam.AlignmentFile(bam_path, "rb") as verify_sf:
        for k in range(1, threads):
            target = (k * file_size) // threads
            voff = _find_voffset_near(
                fh, file_size, min_block_offset, target, ref_lengths
            )
            if voff is None or voff <= split_voffs[-1]:
                continue
            try:
                verify_sf.seek(voff)
                rec = next(verify_sf)
                if not rec.query_name:
                    continue
            except (OSError, StopIteration, ValueError):
                continue
            split_voffs.append(voff)

    chunks = []
    for idx, start_voff in enumerate(split_voffs):
        end_voff = split_voffs[idx + 1] if idx + 1 < len(split_voffs) else None
        chunks.append((start_voff, end_voff))
    return chunks, False


def _quote_csv_row(qname, tec_str):
    sio = io.StringIO()
    csv.writer(sio, lineterminator="\n").writerow([qname, tec_str])
    return sio.getvalue()


def _format_row(qname, tec_str, refs_need_quote):
    if refs_need_quote or "," in qname or '"' in qname:
        return _quote_csv_row(qname, tec_str)
    return f"{qname},{tec_str}\n"


def _process_tx_chunk_worker(task):
    worker_idx, bam_path, start_voff, end_voff, part_path, norm_strand, write_header = (
        task
    )
    flag_lut = build_flag_lut(norm_strand)
    tec_cache = {}

    with pysam.AlignmentFile(bam_path, "rb") as sf, open(
        part_path, "w", newline="\n", encoding="utf-8", buffering=4 * 1024 * 1024
    ) as out_fh:
        if write_header:
            out_fh.write("qname,bamfile_transcripts\n")

        ref_names = sf.references
        refs_need_quote = any(
            ("," in name or '"' in name or "\n" in name or "\r" in name)
            for name in ref_names
        )
        sf.seek(start_voff)

        first_rec = None
        first_voff = 0
        if worker_idx > 0:
            try:
                r0 = next(sf)
            except StopIteration:
                return
            skip_qname = r0.query_name
            while True:
                voff = sf.tell()
                try:
                    rec = next(sf)
                except StopIteration:
                    return
                if rec.query_name != skip_qname:
                    if end_voff is not None and voff > end_voff:
                        return
                    first_rec = rec
                    first_voff = voff
                    break
        else:
            voff = sf.tell()
            try:
                first_rec = next(sf)
                first_voff = voff
            except StopIteration:
                return

        cur_qname = first_rec.query_name
        tids = set()
        bad_tids = set()
        out_buf = []

        # Auto-detect whether ZW tags are present:
        #   -1 = probing first 64 mapped records
        #    0 = absent (STAR Aligned.toTranscriptome.out.bam -> skip tag scan)
        #    1 = present (RSEM transcript.bam -> single get_tag("ZW") check)
        zw_mode = -1
        probed = 0

        st0 = flag_lut[first_rec.flag & 0xFF]
        tid0 = first_rec.reference_id
        if st0 and tid0 >= 0:
            probed += 1
            keep0 = True
            try:
                zw0 = first_rec.get_tag("ZW")
                zw_mode = 1
                if zw0 <= 0.0:
                    keep0 = False
            except KeyError:
                pass
            if keep0:
                if st0 == 1:
                    tids.add(tid0)
                else:
                    bad_tids.add(tid0)

        passed_end = end_voff is not None and first_voff >= end_voff
        end_block_near = ((end_voff >> 16) - 65536) if end_voff is not None else None
        near_end = end_voff is not None and (first_voff >> 16) >= end_block_near
        rec_counter = 0

        while True:
            if end_voff is not None:
                if near_end:
                    rec_voff = sf.tell()
                else:
                    rec_counter += 1
                    if (rec_counter & 0x3FF) == 0:
                        rec_voff = sf.tell()
                        if (rec_voff >> 16) >= end_block_near:
                            near_end = True
                    else:
                        rec_voff = 0
            else:
                rec_voff = 0

            try:
                rec = next(sf)
            except StopIteration:
                break

            qname = rec.query_name
            if qname != cur_qname:
                if bad_tids:
                    tids.difference_update(bad_tids)
                    bad_tids.clear()
                n_tids = len(tids)
                if n_tids == 1:
                    tec_str = ref_names[next(iter(tids))]
                    out_buf.append(_format_row(cur_qname, tec_str, refs_need_quote))
                    tids.clear()
                elif n_tids > 1:
                    key = frozenset(tids)
                    tec_str = tec_cache.get(key)
                    if tec_str is None:
                        tec_str = "+".join(sorted(ref_names[t] for t in key))
                        if len(tec_cache) < TEC_CACHE_MAX_ENTRIES:
                            tec_cache[key] = tec_str
                    out_buf.append(_format_row(cur_qname, tec_str, refs_need_quote))
                    tids.clear()

                if len(out_buf) >= WRITE_BUF_LINES:
                    out_fh.writelines(out_buf)
                    out_buf.clear()

                if near_end and not rec_voff:
                    rec_voff = sf.tell()
                if passed_end or (end_voff is not None and rec_voff > end_voff):
                    cur_qname = None
                    break

                cur_qname = qname
                if end_voff is not None and rec_voff >= end_voff:
                    passed_end = True
            elif end_voff is not None and rec_voff >= end_voff:
                passed_end = True

            st = flag_lut[rec.flag & 0xFF]
            if not st:
                continue
            tid = rec.reference_id
            if tid < 0:
                continue

            if zw_mode == 1:
                try:
                    if rec.get_tag("ZW") <= 0.0:
                        continue
                except KeyError:
                    pass
            elif zw_mode == -1:
                probed += 1
                try:
                    zw_val = rec.get_tag("ZW")
                    zw_mode = 1
                    if zw_val <= 0.0:
                        continue
                except KeyError:
                    if probed >= 64:
                        zw_mode = 0

            if st == 1:
                tids.add(tid)
            else:
                bad_tids.add(tid)

        if cur_qname is not None:
            if bad_tids:
                tids.difference_update(bad_tids)
            n_tids = len(tids)
            if n_tids == 1:
                tec_str = ref_names[next(iter(tids))]
                out_buf.append(_format_row(cur_qname, tec_str, refs_need_quote))
            elif n_tids > 1:
                key = frozenset(tids)
                tec_str = tec_cache.get(key)
                if tec_str is None:
                    tec_str = "+".join(sorted(ref_names[t] for t in key))
                out_buf.append(_format_row(cur_qname, tec_str, refs_need_quote))

        if out_buf:
            out_fh.writelines(out_buf)


def run_transcript_assignment(
    input_bam,
    output_csv,
    strandedness="no",
    threads=1,
    min_parallel_bytes=MIN_PARALLEL_BAM_BYTES,
):
    norm_strand = normalize_strandedness(strandedness)
    threads = max(1, int(threads))
    out_dir = os.path.dirname(os.path.abspath(output_csv))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    chunks, is_empty = compute_bam_chunks(
        input_bam, threads, min_parallel_bytes=min_parallel_bytes
    )
    if is_empty:
        with open(output_csv, "w", newline="\n", encoding="utf-8") as out_fh:
            out_fh.write("qname,bamfile_transcripts\n")
        return

    if len(chunks) == 1:
        _process_tx_chunk_worker(
            (0, input_bam, chunks[0][0], chunks[0][1], output_csv, norm_strand, True)
        )
        return

    tmp_dir = tempfile.mkdtemp(prefix="tx_tec_parts_", dir=out_dir or None)
    try:
        part_paths = [
            os.path.join(tmp_dir, f"part_{idx:04d}.csv") for idx in range(len(chunks))
        ]
        tasks = [
            (
                idx,
                input_bam,
                start_voff,
                end_voff,
                part_paths[idx],
                norm_strand,
                False,
            )
            for idx, (start_voff, end_voff) in enumerate(chunks)
        ]
        with mp.Pool(processes=len(tasks)) as pool:
            pool.map(_process_tx_chunk_worker, tasks)

        with open(output_csv, "wb") as out_bin:
            out_bin.write(b"qname,bamfile_transcripts\n")
            for p_path in part_paths:
                if os.path.exists(p_path):
                    with open(p_path, "rb") as part_bin:
                        shutil.copyfileobj(part_bin, out_bin, length=4 * 1024 * 1024)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


if "snakemake" in globals():
    with open(snakemake.log[0], "w", encoding="utf-8") as log_fh:
        sys.stdout = log_fh
        sys.stderr = log_fh
        print("Started analysis")
        run_transcript_assignment(
            snakemake.input.bam,
            snakemake.output.table,
            strandedness=snakemake.params.get("strandedness", "no"),
            threads=getattr(snakemake, "threads", 1),
        )
        print("Ended analysis")
elif __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(
        description="Assign reads to strand-compatible transcripts from a transcriptome BAM"
    )
    parser.add_argument("-b", "--bam", required=True, help="Transcriptome BAM file")
    parser.add_argument("-o", "--output", required=True, help="Output CSV path")
    parser.add_argument(
        "-s",
        "--strandedness",
        default="no",
        help="Library strandedness: 'reverse', 'yes'/'forward', or 'no' (default: no)",
    )
    parser.add_argument(
        "-t", "--threads", type=int, default=1, help="Number of parallel workers"
    )
    cli_args = parser.parse_args()
    run_transcript_assignment(
        cli_args.bam,
        cli_args.output,
        strandedness=cli_args.strandedness,
        threads=cli_args.threads,
    )
