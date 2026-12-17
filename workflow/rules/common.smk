import glob
import os
import random
import re
import shlex

### Figure out if bam files or fastq files are provided
if config.get("download_fastqs", False):
    config["bam2bakr"] = False
else:
    _sample_vals = list(config.get("samples", {}).values())
    config["bam2bakr"] = bool(_sample_vals) and all(
        str(value).endswith(".bam") for value in _sample_vals
    )


### GENERAL HELPER FUNCTIONS/VARIABLES USED IN ALL CASES

if config["download_fastqs"]:
    SAMP_NAMES = [
        str(acc).strip() for acc in config["sra_accessions"] if str(acc).strip()
    ]
else:
    SAMP_NAMES = list(config["samples"].keys())

NUM_SAMPS = len(SAMP_NAMES)

# Directory containing index; used in case of certain aligners
INDEX_DIR = config["indices"]

# Strip trailing slash if provided
if str(config["indices"]).endswith("/"):
    INDEX_PATH = str(config["indices"])[:-1]
else:
    INDEX_PATH = str(config["indices"])

# Determine how many fastqs to look for
if config["PE"]:
    READS = [1, 2]
    READ_NAMES = ["r1", "r2"]
else:
    READS = [1]
    READ_NAMES = ["r1"]

VALID_FASTQ_EXTS = (".fastq", ".fq", ".fastq.gz", ".fq.gz")


### UMI EXTRACTION & DEDUPLICATION HELPERS

UMI_ENABLED = bool(config.get("umi_enabled", False))
UMI_EXTRACT_ACTIVE = (
    UMI_ENABLED and bool(config.get("umi_extract", True)) and not config["bam2bakr"]
)

UMI_QNAME_REGEX = str(config.get("umi_qname_regex", "_(?P<umi>[ACGTN]+)$")).strip()
if UMI_ENABLED:
    try:
        _umi_compiled = re.compile(UMI_QNAME_REGEX)
    except re.error as exc:
        raise ValueError(
            "Invalid umi_qname_regex '{}': {}".format(UMI_QNAME_REGEX, exc)
        ) from exc
    if "umi" not in _umi_compiled.groupindex:
        raise ValueError(
            "umi_qname_regex '{}' must define a named '(?P<umi>...)' group.".format(
                UMI_QNAME_REGEX
            )
        )

UMI_EXTRACT_METHOD = str(config.get("umi_extract_method", "string")).strip().lower()
if UMI_EXTRACT_ACTIVE:
    if UMI_EXTRACT_METHOD not in ("string", "regex"):
        raise ValueError(
            "Unsupported umi_extract_method '{}'. Expected 'string' or 'regex'.".format(
                config.get("umi_extract_method")
            )
        )
    _umi_p1 = str(config.get("umi_pattern", "") or "").strip()
    _umi_p2 = str(config.get("umi_pattern2", "") or "").strip()
    if not _umi_p1 and not _umi_p2:
        raise ValueError(
            "umi_extract=True requires umi_pattern and/or umi_pattern2 to be set."
        )
    if _umi_p2 and not config["PE"]:
        raise ValueError("umi_pattern2 cannot be used with single-end data (PE=False).")
    _umi_ext_parts = ["--extract-method", shlex.quote(UMI_EXTRACT_METHOD)]
    if _umi_p1:
        _umi_ext_parts.extend(["--bc-pattern", shlex.quote(_umi_p1)])
    if _umi_p2:
        _umi_ext_parts.extend(["--bc-pattern2", shlex.quote(_umi_p2)])
    if UMI_EXTRACT_METHOD == "string" and bool(config.get("umi_3prime", False)):
        _umi_ext_parts.append("--3prime")
    _umi_ext_extra = str(config.get("umi_extract_extra", "") or "").strip()
    if _umi_ext_extra:
        _umi_ext_parts.append(_umi_ext_extra)
    UMI_EXTRACT_ARGS = " ".join(_umi_ext_parts)
else:
    UMI_EXTRACT_ARGS = ""

UMI_DEDUP_METHOD = str(config.get("umi_dedup_method", "directional")).strip().lower()
if UMI_ENABLED:
    if UMI_DEDUP_METHOD not in (
        "unique",
        "percentile",
        "cluster",
        "adjacency",
        "directional",
    ):
        raise ValueError(
            "Unsupported umi_dedup_method '{}'. Expected unique, percentile, "
            "cluster, adjacency, or directional.".format(config.get("umi_dedup_method"))
        )
    _umi_dedup_parts = [
        "--extract-umi-method=tag",
        "--umi-tag=RX",
        "--method={}".format(shlex.quote(UMI_DEDUP_METHOD)),
    ]
    if UMI_DEDUP_METHOD != "unique":
        _umi_dedup_parts.append(
            "--edit-distance-threshold={}".format(
                int(config.get("umi_edit_distance", 1))
            )
        )
    if bool(config.get("umi_spliced_is_unique", True)):
        _umi_dedup_parts.append("--spliced-is-unique")
    if config["PE"]:
        _umi_dedup_parts.append("--paired")
    _umi_dedup_extra = str(config.get("umi_dedup_extra", "") or "").strip()
    if _umi_dedup_extra:
        _umi_dedup_parts.append(_umi_dedup_extra)
    UMI_DEDUP_ARGS = " ".join(_umi_dedup_parts)
else:
    UMI_DEDUP_ARGS = ""

TX_BAM_PATTERN = (
    "results/umi_dedup/{sample}-Aligned.toTranscriptome.out.bam"
    if (UMI_ENABLED and not config["bam2bakr"] and config["aligner"] == "star")
    else "results/align/{sample}-Aligned.toTranscriptome.out.bam"
)


# Avoid f-strings in .smk files: Python 3.12 (PEP 701) + Snakemake <8.x
# injects whitespace around f-string token boundaries during .smk parsing.
def _list_sample_fastqs(fastq_path):
    if not os.path.isdir(fastq_path):
        raise ValueError("FASTQ directory does not exist: {}".format(fastq_path))
    fastq_files = sorted(
        os.path.join(fastq_path, entry)
        for entry in os.listdir(fastq_path)
        if not entry.startswith(".") and entry.endswith(VALID_FASTQ_EXTS)
    )
    if not fastq_files:
        raise ValueError(
            "No FASTQ files ({}) found in {}".format(
                ", ".join(VALID_FASTQ_EXTS), fastq_path
            )
        )
    return fastq_files


# Define the function to get input FASTQ files
# Suggested in issue #23: https://github.com/isaacvock/fastq2EZbakR/issues/23
def get_input_fastqs(wildcards, raw_only=False):
    umi_extract_active = (
        not raw_only
        and bool(config.get("umi_enabled", False))
        and bool(config.get("umi_extract", True))
        and not bool(config.get("bam2bakr", False))
    )
    if umi_extract_active:
        reads = [1, 2] if config.get("PE", False) else [1]
        return [
            "results/umi_extracted/{}.{}.fastq.gz".format(wildcards.sample, read)
            for read in reads
        ]

    logger.debug("Resolving input for sample: {}".format(wildcards.sample))

    if config.get("download_fastqs", False):
        sra_reads = ["_1.fastq", "_2.fastq"] if config.get("PE", False) else [".fastq"]
        paths = sorted(
            "results/download_fastq/{}{}".format(wildcards.sample, read)
            for read in sra_reads
        )
        logger.debug("SRA FASTQ paths for {}: {}".format(wildcards.sample, paths))
        return paths

    fastq_path = config["samples"].get(wildcards.sample, None)
    if fastq_path is None:
        raise ValueError("No path found for sample {}".format(wildcards.sample))

    fastq_files = _list_sample_fastqs(fastq_path)
    logger.debug("Found FASTQ files for {}: {}".format(wildcards.sample, fastq_files))
    return fastq_files


def get_raw_input_fastqs(wildcards):
    return get_input_fastqs(wildcards, raw_only=True)


# Check if fastq files are gzipped
fastq_paths = config.get("samples", {})
is_gz = UMI_EXTRACT_ACTIVE

if not config["download_fastqs"] and not config["bam2bakr"] and not is_gz:
    for p in fastq_paths.values():
        fastqs = [
            path
            for path in set(
                glob.glob("{}/*.fastq*".format(p)) + glob.glob("{}/*.fq*".format(p))
            )
            if path.endswith(VALID_FASTQ_EXTS)
        ]
        if any(path.endswith((".fastq.gz", ".fq.gz")) for path in fastqs):
            is_gz = True


# Get mutation types andcalling/track parameters
MutTypes = config["mut_tracks"]
Mutation_Types = [m.strip() for m in MutTypes.split(",") if m.strip()]
Nucleotide_Types = ["n{}".format(muttype[0]) for muttype in Mutation_Types]

MIN_END_DISTANCE = int(config.get("min_end_distance", 0))
if isinstance(config.get("min_end_distance", 0), bool) or MIN_END_DISTANCE < 0:
    raise ValueError(
        "Invalid min_end_distance '{}'. Expected an integer >= 0.".format(
            config.get("min_end_distance")
        )
    )

MUT_OVERLAP_MODE = str(config.get("mut_overlap_mode", "quality_first")).strip().lower()
if MUT_OVERLAP_MODE not in ("quality_first", "prefer_mutant"):
    raise ValueError(
        "Unsupported mut_overlap_mode '{}'. Expected 'quality_first' or 'prefer_mutant'.".format(
            config.get("mut_overlap_mode")
        )
    )

TRACK_FORMAT = str(config.get("track_format", "tdf")).strip().lower()
if TRACK_FORMAT not in ("tdf", "bigwig", "both"):
    raise ValueError(
        "Unsupported track_format '{}'. Expected 'tdf', 'bigwig', or 'both'.".format(
            config.get("track_format")
        )
    )


### FASTQC HELPERS


def get_fastqc_read(wildcards):
    if config["skip_trimming"]:
        if is_gz:
            return expand(
                "results/unzipped/{SID}.{READ}.fastq",
                SID=wildcards.sample,
                READ=wildcards.read,
            )
        read_id = int(wildcards.read) - 1
        return get_input_fastqs(wildcards)[read_id]

    return expand(
        "results/trimmed/{SID}.{READ}.fastq",
        SID=wildcards.sample,
        READ=wildcards.read,
    )


### STAR / HISAT-3N READ HELPERS


def get_fastq_r1(wildcards):
    if config["skip_trimming"]:
        if is_gz:
            return expand("results/unzipped/{SID}.1.fastq", SID=wildcards.sample)
        return get_input_fastqs(wildcards)[0]

    return expand("results/trimmed/{SID}.1.fastq", SID=wildcards.sample)


def get_fastq_r2(wildcards):
    if config["skip_trimming"]:
        if is_gz:
            return expand("results/unzipped/{SID}.2.fastq", SID=wildcards.sample)
        return get_input_fastqs(wildcards)[1]

    return expand("results/trimmed/{SID}.2.fastq", SID=wildcards.sample)


# Determine whether or not indexing needs to be done
star_indices = glob.glob("{}/genomeParameters.txt".format(INDEX_PATH))

if config["aligner"] == "star":
    make_index = len(star_indices) == 0


### HISAT2 HELPERS


def get_hisat2_reads(wildcards, READS=READS):
    if config["skip_trimming"]:
        if is_gz:
            return expand(
                "results/unzipped/{SID}.{read}.fastq", SID=wildcards.sample, read=READS
            )
        return get_input_fastqs(wildcards)

    return expand(
        "results/trimmed/{SID}.{read}.fastq", SID=wildcards.sample, read=READS
    )


hisat2_indices = glob.glob("{}/*.ht2*".format(INDEX_PATH))

if config["aligner"] == "hisat2":
    make_index = len(hisat2_indices) == 0


### HISAT-3N HELPERS

hisat3n_indices = glob.glob("{}/*.3n.*.ht2*".format(INDEX_PATH))

if config["aligner"] == "hisat3n":
    make_index = len(hisat3n_indices) == 0

if str(config.get("hisat3n_base_change", "")).strip():
    HISAT3N_BASE_CHANGE = str(config["hisat3n_base_change"]).strip()
else:
    if not Mutation_Types or len(Mutation_Types[0]) != 2:
        raise ValueError(
            "Cannot derive hisat3n_base_change from mut_tracks='{}'. "
            "Specify hisat3n_base_change explicitly (e.g. 'T,C').".format(
                config.get("mut_tracks")
            )
        )
    HISAT3N_BASE_CHANGE = "{},{}".format(Mutation_Types[0][0], Mutation_Types[0][1])
    if config["aligner"] == "hisat3n" and len(Mutation_Types) > 1:
        logger.warning(
            "HISAT-3N supports a single --base-change per index/alignment run; "
            "using '{}' from first entry of mut_tracks='{}'.".format(
                HISAT3N_BASE_CHANGE, config["mut_tracks"]
            )
        )

if config.get("hisat3n_index_base"):
    HISAT3N_BASE = "{}/{}".format(INDEX_PATH, config["hisat3n_index_base"])
elif hisat3n_indices:
    _detected_h3n_prefix = os.path.basename(sorted(hisat3n_indices)[0]).split(".3n.")[0]
    HISAT3N_BASE = "{}/{}".format(INDEX_PATH, _detected_h3n_prefix)
else:
    HISAT3N_BASE = "{}/hisat3n_index".format(INDEX_PATH)

HISAT3N_REPEAT_FLAG = (
    "--repeat-index" if config.get("hisat3n_repeat_index", False) else ""
)

_h3n_user_tokens = str(config.get("hisat3n_align_params", "")).split()
_h3n_auto_flags = []
if "--rna-strandness" not in _h3n_user_tokens:
    if config["strandedness"] == "reverse":
        _h3n_auto_flags.append(
            "--rna-strandness RF" if config["PE"] else "--rna-strandness R"
        )
    elif config["strandedness"] in ("yes", "forward"):
        _h3n_auto_flags.append(
            "--rna-strandness FR" if config["PE"] else "--rna-strandness F"
        )
if (
    config.get("hisat3n_directional", True)
    and "--directional-mapping" not in _h3n_user_tokens
    and "--directional-mapping-reverse" not in _h3n_user_tokens
):
    if config["strandedness"] == "reverse":
        _h3n_auto_flags.append("--directional-mapping-reverse")
    elif config["strandedness"] in ("yes", "forward"):
        _h3n_auto_flags.append("--directional-mapping")

HISAT3N_ALIGN_EXTRA = " ".join(
    part
    for part in [
        " ".join(_h3n_auto_flags),
        str(config.get("hisat3n_align_params", "")).strip(),
    ]
    if part
)


### TEC MODE & TRANSCRIPTOME BAM HELPERS

_raw_tec_mode = str(config.get("tec_mode", "auto")).strip().lower()
if _raw_tec_mode not in ("auto", "transcriptome", "genome"):
    raise ValueError(
        "Unsupported tec_mode '{}'. "
        "Expected 'auto', 'transcriptome', or 'genome'.".format(config.get("tec_mode"))
    )
if _raw_tec_mode == "auto":
    TEC_MODE = (
        "transcriptome"
        if (config["aligner"] == "star" and not config["bam2bakr"])
        else "genome"
    )
elif _raw_tec_mode == "transcriptome":
    if config["aligner"] != "star" or config["bam2bakr"]:
        raise ValueError(
            "tec_mode='transcriptome' requires aligner='star' with FASTQ input (bam2bakr=False). "
            "Use tec_mode='auto' or tec_mode='genome'."
        )
    TEC_MODE = "transcriptome"
else:
    TEC_MODE = "genome"

RSEM_NEED_TX_BAM = (
    bool(config.get("features", {}).get("tec", False))
    and TEC_MODE == "transcriptome"
)
STAR_NEED_TX_BAM = bool(config.get("run_rsem", True)) or RSEM_NEED_TX_BAM


### Extra parameters passed to STAR alignment

STAR_PARAMS = str(config.get("star_align_params", ""))
args = STAR_PARAMS.split()

if config["features"].get("junctions", False):
    tags = list(config["star_sam_tags"])
    if "jI" not in tags:
        tags.append("jI")
    if "jM" not in tags:
        tags.append("jM")
    sam_attributes = set(tags)
else:
    sam_attributes = set(config["star_sam_tags"])


def _find_flag_span(arg_list, flag):
    idx = arg_list.index(flag)
    next_flag_idx = len(arg_list)
    for i in range(idx + 1, len(arg_list)):
        if arg_list[i].startswith("--"):
            next_flag_idx = i
            break
    return idx, next_flag_idx


# Process --outSAMattributes (sorted for deterministic command line)
if "--outSAMattributes" in args:
    idx, next_flag_idx = _find_flag_span(args, "--outSAMattributes")
    existing_attributes = set(args[idx + 1 : next_flag_idx])
    args[idx + 1 : next_flag_idx] = sorted(existing_attributes.union(sam_attributes))
else:
    args.extend(["--outSAMattributes"] + sorted(sam_attributes))

# Process --quantMode
quant_mode = (
    {"TranscriptomeSAM", "GeneCounts"} if STAR_NEED_TX_BAM else {"GeneCounts"}
)
if "--quantMode" in args:
    idx, next_flag_idx = _find_flag_span(args, "--quantMode")
    existing_modes = set(args[idx + 1 : next_flag_idx])
    args[idx + 1 : next_flag_idx] = sorted(existing_modes.union(quant_mode))
else:
    args.extend(["--quantMode"] + sorted(quant_mode))

STAR_PRODUCES_TX_BAM = "TranscriptomeSAM" in args

# Force --outSAMtype to BAM Unsorted (skipping STAR coordinate sort before sort_filter)
if "--outSAMtype" in args:
    idx, next_flag_idx = _find_flag_span(args, "--outSAMtype")
    args[idx + 1 : next_flag_idx] = ["BAM", "Unsorted"]
else:
    args.extend(["--outSAMtype", "BAM", "Unsorted"])

# Force --sjdbGTFfile to annotation without clobbering adjacent flags
if "--sjdbGTFfile" in args:
    idx, next_flag_idx = _find_flag_span(args, "--sjdbGTFfile")
    args[idx + 1 : next_flag_idx] = [str(config["annotation"])]
else:
    args.extend(["--sjdbGTFfile", str(config["annotation"])])

STAR_EXTRA = " ".join(args)


### RSEM STRANDEDNESS & BAM OUTPUT HELPER

_rsem_user_tokens = str(config.get("rsem_quant_params", "")).split()
if "--strandedness" in _rsem_user_tokens or "--forward-prob" in _rsem_user_tokens:
    _rsem_strand_flag = ""
else:
    if config["strandedness"] == "reverse":
        _rsem_strand_flag = "--strandedness reverse"
    elif config["strandedness"] in ("yes", "forward"):
        _rsem_strand_flag = "--strandedness forward"
    else:
        _rsem_strand_flag = "--strandedness none"

_rsem_no_bam_flag = (
    "--no-bam-output"
    if (
        not RSEM_NEED_TX_BAM
        and "--no-bam-output" not in _rsem_user_tokens
        and "--output-genome-bam" not in _rsem_user_tokens
    )
    else ""
)
RSEM_PRODUCES_TX_BAM = "--no-bam-output" not in (
    _rsem_user_tokens + ([_rsem_no_bam_flag] if _rsem_no_bam_flag else [])
)
RSEM_QUANT_EXTRA = " ".join(
    part
    for part in [
        _rsem_strand_flag,
        _rsem_no_bam_flag,
        str(config.get("rsem_quant_params", "")).strip(),
    ]
    if part
)


### HISAT2 STRANDEDNESS & INDEX BASE

if config["strandedness"] == "no":
    HISAT2_STRANDEDNESS = ""
elif config["strandedness"] == "reverse":
    HISAT2_STRANDEDNESS = (
        "--rna-strandness RF" if config["PE"] else "--rna-strandness R"
    )
else:
    HISAT2_STRANDEDNESS = (
        "--rna-strandness FR" if config["PE"] else "--rna-strandness F"
    )

if config["hisat2_index_base"]:
    HISAT2_BASE = "{}/{}".format(INDEX_PATH, config["hisat2_index_base"])
else:
    HISAT2_BASE = "{}/{}".format(INDEX_PATH, "hisat2_index")


### BAM2EZBAKR & MUTATIONAL ANOMALY (SNP) PARAMETERS

CTL_NAMES = list(config["control_samples"])
s4U_SAMPS = list(set(SAMP_NAMES) - set(CTL_NAMES))
nctl = len(CTL_NAMES)
nsamps = len(SAMP_NAMES)


def _parse_snp_samples(raw_value, samp_names):
    if raw_value is None or raw_value == "":
        parsed = []
    elif isinstance(raw_value, str):
        parsed = [s.strip() for s in raw_value.split(",") if s.strip()]
    elif isinstance(raw_value, (list, tuple)):
        parsed = [str(s).strip() for s in raw_value if str(s).strip()]
    else:
        raise ValueError(
            "Invalid snp_samples configuration; expected a list of sample "
            "names or a comma-separated string."
        )
    parsed = list(dict.fromkeys(parsed))
    if parsed:
        valid_set = set(samp_names)
        unknown = [s for s in parsed if s not in valid_set]
        if unknown:
            raise ValueError(
                "Unknown sample(s) in snp_samples: {}. Valid samples: {}.".format(
                    unknown, list(samp_names)
                )
            )
    return parsed


def resolve_snp_sample_selection(cfg, samp_names, ctl_names):
    raw_max = cfg.get("snp_max_samples", -1)
    if isinstance(raw_max, bool):
        raise ValueError(
            "Invalid snp_max_samples '{}'. Expected -1 or an integer >= 1.".format(
                raw_max
            )
        )
    try:
        max_samples = int(raw_max)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            "Invalid snp_max_samples '{}'. Expected -1 or an integer >= 1.".format(
                raw_max
            )
        ) from exc
    if max_samples == 0 or max_samples < -1:
        raise ValueError(
            "Invalid snp_max_samples '{}'. "
            "Expected -1 (use all samples) or an integer >= 1.".format(raw_max)
        )

    strategy = str(cfg.get("snp_sample_strategy", "random")).strip().lower()
    if strategy not in ("random", "depth"):
        raise ValueError(
            "Unsupported snp_sample_strategy '{}'. "
            "Expected 'random' or 'depth'.".format(cfg.get("snp_sample_strategy"))
        )

    raw_seed = cfg.get("snp_random_seed", 42)
    if isinstance(raw_seed, bool):
        raise ValueError(
            "Invalid snp_random_seed '{}'. Expected an integer.".format(raw_seed)
        )
    try:
        seed = int(raw_seed)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            "Invalid snp_random_seed '{}'. Expected an integer.".format(raw_seed)
        ) from exc

    explicit_samples = _parse_snp_samples(cfg.get("snp_samples", []), samp_names)

    if len(ctl_names) > 0:
        return {
            "use_depth_checkpoint": False,
            "candidate_samps": list(ctl_names),
            "selected_samps": list(ctl_names),
            "max_samples": max_samples,
            "strategy": strategy,
            "seed": seed,
            "min_depth": cfg["snp_min_depth"],
            "min_freq": cfg["snp_min_freq"],
            "err_rate": cfg["snp_err_rate"],
        }

    if cfg.get("call_snps_without_ctl", False):
        candidates = explicit_samples if explicit_samples else list(samp_names)
        if not candidates:
            selected = []
            use_ckpt = False
        elif max_samples == -1 or len(candidates) <= max_samples:
            selected = list(candidates)
            use_ckpt = False
        elif strategy == "random":
            rng = random.Random(seed)
            chosen_set = set(rng.sample(sorted(candidates), max_samples))
            selected = [s for s in candidates if s in chosen_set]
            use_ckpt = False
        else:
            selected = []
            use_ckpt = True

        return {
            "use_depth_checkpoint": use_ckpt,
            "candidate_samps": candidates,
            "selected_samps": selected,
            "max_samples": max_samples,
            "strategy": strategy,
            "seed": seed,
            "min_depth": cfg["snp_noctl_min_depth"],
            "min_freq": cfg["snp_noctl_min_freq"],
            "err_rate": cfg["snp_noctl_err_rate"],
        }

    return {
        "use_depth_checkpoint": False,
        "candidate_samps": [],
        "selected_samps": [],
        "max_samples": max_samples,
        "strategy": strategy,
        "seed": seed,
        "min_depth": cfg["snp_min_depth"],
        "min_freq": cfg["snp_min_freq"],
        "err_rate": cfg["snp_err_rate"],
    }


_SNP_CFG = resolve_snp_sample_selection(config, SAMP_NAMES, CTL_NAMES)
SNP_USE_DEPTH_CHECKPOINT = _SNP_CFG["use_depth_checkpoint"]
SNP_CANDIDATE_SAMPS = _SNP_CFG["candidate_samps"]
SNP_SAMP_NAMES = _SNP_CFG["selected_samps"]
SNP_MAX_SAMPLES = _SNP_CFG["max_samples"]
SNP_MIN_DEPTH = _SNP_CFG["min_depth"]
SNP_MIN_FREQ = _SNP_CFG["min_freq"]
SNP_ERR_RATE = _SNP_CFG["err_rate"]

SNP_BAMS = expand("results/coord_bam/{s}.bam", s=SNP_SAMP_NAMES)
SNP_BAIS = expand("results/coord_bam/{s}.bam.bai", s=SNP_SAMP_NAMES)


def _get_depth_selected_snp_samples(wildcards):
    ckpt_file = checkpoints.select_snp_samples.get(**wildcards).output.selected
    with open(ckpt_file, "r", encoding="utf-8") as handle:
        selected = [line.strip() for line in handle if line.strip()]
    if not selected:
        raise ValueError(
            "No samples were written to checkpoint file {}.".format(ckpt_file)
        )
    return selected


def get_snp_bams(wildcards):
    if SNP_USE_DEPTH_CHECKPOINT:
        return expand(
            "results/coord_bam/{s}.bam",
            s=_get_depth_selected_snp_samples(wildcards),
        )
    return SNP_BAMS


def get_snp_bais(wildcards):
    if SNP_USE_DEPTH_CHECKPOINT:
        return expand(
            "results/coord_bam/{s}.bam.bai",
            s=_get_depth_selected_snp_samples(wildcards),
        )
    return SNP_BAIS


_snp_mpileup_raw = str(config.get("snp_mpileup_params", "") or "").strip()
SNP_MPILEUP_EXTRA_ARG = (
    "--mpileup-extra={}".format(shlex.quote(_snp_mpileup_raw))
    if _snp_mpileup_raw
    else ""
)


def get_index_name():
    genome = config["genome"]
    return str(genome) + ".fai"


FORMAT = "PE" if config["PE"] else "SE"
NORMALIZE = config["normalize"]


def get_input_bams(wildcards):
    return config["samples"][wildcards.sample]


### TRACK NORMALIZATION HELPERS

if config.get("use_exons_only", True):
    NORMALIZATION_INPUT = expand(
        "results/featurecounts_exons/{sample}.featureCounts", sample=SAMP_NAMES
    )
    NORMALIZATION_EXTRA = ""
else:
    NORMALIZATION_INPUT = expand(
        "results/featurecounts_genes/{sample}.featureCounts", sample=SAMP_NAMES
    )
    NORMALIZATION_EXTRA = "--use_genes"


### 3'-UTR HELPERS

if config.get("strandedness") == "reverse":
    FC_3UTR_PARAMS = "-R CORE -t 3UTR -O --read2pos 5 -g utr_id"
else:
    FC_3UTR_PARAMS = "-R CORE -t 3UTR -O --read2pos 3 -g utr_id"

FC_3UTR_CORE_EXT = (
    "_informative.bam.featureCounts"
    if config.get("PE", False)
    else ".s.bam.featureCounts"
)
FC_3UTR_CORE_OUT = (
    "results/featurecounts_3utr/{sample}_informative.bam.featureCounts"
    if config.get("PE", False)
    else "results/featurecounts_3utr/{sample}.s.bam.featureCounts"
)

if config.get("call_threeputrs", False):
    THREEPUTR_ANNOTATION = "annotations/threepUTR_annotation.gtf"
else:
    THREEPUTR_ANNOTATION = "annotations/annotated_threepUTR_annotation.gtf"


def fetch_informative_read(wildcards):
    if config.get("PE", False):
        return expand(
            "results/informative_read/{sample}_informative.bam",
            sample=wildcards.sample,
        )
    return expand("results/sf_reads/{sample}.s.bam", sample=wildcards.sample)


### FEATURECOUNTS & MERGE HELPERS


def get_merge_input(wildcards):
    sid = wildcards.sample
    merge_input = ["results/counts/{}_counts.csv.gz".format(sid)]

    if config.get("features").get("genes", True):
        merge_input.append(
            "results/featurecounts_genes/{}.s.bam.featureCounts".format(sid)
        )

    if config.get("features").get("exons", True):
        merge_input.append(
            "results/featurecounts_exons/{}.s.bam.featureCounts".format(sid)
        )

    if config.get("features").get("transcripts", False):
        merge_input.append(
            "results/featurecounts_transcripts/{}.s.bam.featureCounts".format(sid)
        )

    if config.get("features").get("exonic_bins", False):
        merge_input.append(
            "results/featurecounts_exonbins/{}.s.bam.featureCounts".format(sid)
        )

    if config.get("features").get("tec", False):
        merge_input.append("results/read_to_transcripts/{}.csv".format(sid))

    if config.get("features").get("junctions", False):
        merge_input.append("results/read_to_junctions/{}.csv.gz".format(sid))

    if config.get("features").get("threeputr", False):
        merge_input.append(
            "results/featurecounts_3utr/{}{}".format(sid, FC_3UTR_CORE_EXT)
        )

    if config.get("features").get("eej", False):
        merge_input.append(
            "results/featurecounts_eej/{}.s.bam.featureCounts".format(sid)
        )

    if config.get("features").get("eij", False):
        merge_input.append(
            "results/featurecounts_eij/{}.s.bam.featureCounts".format(sid)
        )

    return merge_input


if config["strandedness"] == "reverse":
    FC_STRAND = 2
elif config["strandedness"] == "yes" or config["strandedness"] == "forward":
    FC_STRAND = 1
else:
    FC_STRAND = 0

if config["PE"]:
    FC_GENES_PARAMS = " -R CORE -g gene_id -t transcript -p --countReadPairs"
    FC_EXONS_PARAMS = " -R CORE -g gene_id -J -p --countReadPairs"
    FC_TRANSCRIPTS_PARAMS = " -R CORE -g transcript_id -t exon -O -p --countReadPairs"
    FC_EXONBINS_PARAMS = " -R CORE -f -g exon_id -t exonic_part -O -p --countReadPairs"
    FC_EEJ_PARAMS = (
        " -R CORE -g junction_id -t eej -O -p --countReadPairs --fracOverlapFeature 0.9"
    )
    FC_EIJ_PARAMS = " -R CORE -g junction_id -t eij -O -p --countReadPairs"
else:
    FC_GENES_PARAMS = " -R CORE -g gene_id -t transcript"
    FC_EXONS_PARAMS = " -R CORE -g gene_id -J"
    FC_TRANSCRIPTS_PARAMS = " -R CORE -g transcript_id -t exon -O"
    FC_EXONBINS_PARAMS = " -R CORE -f -g exon_id -t exonic_part -O"
    FC_EEJ_PARAMS = " -R CORE -g junction_id -t eej -O --fracOverlapFeature 0.9"
    FC_EIJ_PARAMS = " -R CORE -g junction_id -t eij -O"


### Target rule input

if not (any(config["final_output"].values()) or config.get("mutpos", False)):
    raise ValueError("One of final_output values must be True!")


def get_sample_track_outputs():
    outputs = []
    if TRACK_FORMAT in ("tdf", "both"):
        outputs.extend(
            expand(
                "results/tracks/{{sample}}.{mut}.{id}.{strand}.tdf",
                mut=Mutation_Types,
                id=[0, 1, 2, 3, 4, 5],
                strand=["pos", "min"],
            )
        )
    if TRACK_FORMAT in ("bigwig", "both"):
        outputs.extend(
            expand(
                "results/tracks/bigwig/{{sample}}.{mut}.{id}.{strand}.bw",
                mut=Mutation_Types,
                id=[0, 1, 2, 3, 4, 5],
                strand=["pos", "min"],
            )
        )
    return outputs


def get_other_output():
    target = []

    if config["final_output"].get("cB", False):
        target.append("results/cB/cB.csv.gz")

    if config["final_output"].get("cUP", False):
        target.append("results/cUP/cUP.csv.gz")

    if config["final_output"].get("arrow", False):
        target.append(
            expand(
                "results/arrow_dataset/sample={sample}/part-0.parquet",
                sample=SAMP_NAMES,
            )
        )

    if config.get("make_tracks", True):
        if TRACK_FORMAT in ("tdf", "both"):
            target.append(
                expand(
                    "results/tracks/{sample}.{mut}.{id}.{strand}.tdf",
                    sample=SAMP_NAMES,
                    mut=Mutation_Types,
                    id=[0, 1, 2, 3, 4, 5],
                    strand=["pos", "min"],
                )
            )
        if TRACK_FORMAT in ("bigwig", "both"):
            target.append(
                expand(
                    "results/tracks/bigwig/{sample}.{mut}.{id}.{strand}.bw",
                    sample=SAMP_NAMES,
                    mut=Mutation_Types,
                    id=[0, 1, 2, 3, 4, 5],
                    strand=["pos", "min"],
                )
            )
            target.append("results/tracks/bigwig/igv_session.xml")

    if config.get("features").get("threeputr", False):
        target.append(THREEPUTR_ANNOTATION)

    target.append("results/multiqc/multiqc_report.html")

    if config["aligner"] == "star" and not config["bam2bakr"] and config["run_rsem"]:
        target.append(expand("results/rsem/{SID}.isoforms.results", SID=SAMP_NAMES))

    if config.get("mutpos", False):
        target.append("results/cB/mutpos.csv.gz")
        target.append("results/cB/mutpos_filtered.csv.gz")

    return target


STRAND = "R" if config["strandedness"] == "reverse" else "F"

MAKECB_THREADS = max(1, len(SAMP_NAMES) * 4)

CBINPUT = expand(
    "results/merge_features_and_muts/{sample}_cB.csv",
    sample=SAMP_NAMES,
)

CUPINPUT = expand(
    "results/merge_features_and_muts/{sample}_cUP.csv",
    sample=SAMP_NAMES,
)


##### FEATURE SUMMARY & MULTIQC INPUTS #####


def get_feature_summary_inputs():
    summaries = []
    feats = config.get("features", {})
    if feats.get("genes", True):
        summaries.extend(
            expand(
                "results/featurecounts_genes/{sample}.featureCounts.summary",
                sample=SAMP_NAMES,
            )
        )
    if feats.get("exons", True):
        summaries.extend(
            expand(
                "results/featurecounts_exons/{sample}.featureCounts.summary",
                sample=SAMP_NAMES,
            )
        )
    if feats.get("transcripts", False):
        summaries.extend(
            expand(
                "results/featurecounts_transcripts/{sample}.featureCounts.summary",
                sample=SAMP_NAMES,
            )
        )
    if feats.get("exonic_bins", False):
        summaries.extend(
            expand(
                "results/featurecounts_exonbins/{sample}.featureCounts.summary",
                sample=SAMP_NAMES,
            )
        )
    if feats.get("threeputr", False):
        summaries.extend(
            expand(
                "results/featurecounts_3utr/{sample}.featureCounts.summary",
                sample=SAMP_NAMES,
            )
        )
    if feats.get("eej", False):
        summaries.extend(
            expand(
                "results/featurecounts_eej/{sample}.featureCounts.summary",
                sample=SAMP_NAMES,
            )
        )
    if feats.get("eij", False):
        summaries.extend(
            expand(
                "results/featurecounts_eij/{sample}.featureCounts.summary",
                sample=SAMP_NAMES,
            )
        )
    return summaries


MULTIQC_INPUT = [
    "results/nrseq_qc/nrseq_general_stats_mqc.yaml",
    "results/nrseq_qc/nrseq_mut_spectrum_mqc.yaml",
    "results/nrseq_qc/nrseq_read_muts_mqc.yaml",
]
MULTIQC_INPUT.extend(get_feature_summary_inputs())

if UMI_ENABLED:
    MULTIQC_INPUT.extend(
        expand("results/umi_dedup/{sample}_edit_distance.tsv", sample=SAMP_NAMES)
    )
    if UMI_EXTRACT_ACTIVE:
        MULTIQC_INPUT.extend(
            expand("results/umi_extract/{sample}.log", sample=SAMP_NAMES)
        )

if not config["bam2bakr"]:
    MULTIQC_INPUT.extend(
        expand(
            "results/fastqc/{sample}_r{read}_fastqc.{ext}",
            sample=SAMP_NAMES,
            read=READS,
            ext=["html", "zip"],
        )
    )
    if not config["skip_trimming"]:
        if config["PE"]:
            MULTIQC_INPUT.extend(
                expand("results/reports/{sample}.json", sample=SAMP_NAMES)
            )
        else:
            MULTIQC_INPUT.extend(
                expand("results/reports/{sample}.1.json", sample=SAMP_NAMES)
            )
    if config.get("aligner") == "star":
        MULTIQC_INPUT.extend(
            expand("results/align/{sample}-Log.final.out", sample=SAMP_NAMES)
        )
    elif config.get("aligner") == "hisat3n":
        MULTIQC_INPUT.extend(
            expand("results/align/{sample}_summary.txt", sample=SAMP_NAMES)
        )
