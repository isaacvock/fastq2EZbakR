### BAM FILTERING, UMI DEDUPLICATION, MUTATION COUNTING, MERGING, AND TRACKS

if UMI_ENABLED:

    rule prepare_umi_bam:
        input:
            get_input_bams
            if config.get("bam2bakr", False)
            else "results/align/{sample}.bam",
        output:
            bam=temp("results/umi_pre_dedup/{sample}.bam"),
            bai=temp("results/umi_pre_dedup/{sample}.bam.bai"),
        log:
            "logs/prepare_umi_bam/{sample}.log",
        conda:
            "../envs/umi_tools.yaml"
        threads: 8
        params:
            shellscript=workflow.source_path("../scripts/bam2bakR/sort_filter.sh"),
            tagscript=workflow.source_path("../scripts/preprocess/qname_umi_to_rx.py"),
            regex=UMI_QNAME_REGEX,
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.bam:q}) $(dirname {log:q})
            tmp_dir=$(mktemp -d)
            trap 'rm -rf "$tmp_dir"' EXIT
            bash {params.shellscript:q} {threads} {wildcards.sample:q} {input:q} "$tmp_dir/qname.bam" 1> {log:q} 2>&1
            samtools sort -@ {threads} -o "$tmp_dir/coord.bam" "$tmp_dir/qname.bam" 1>> {log:q} 2>&1
            python {params.tagscript:q} \
                --input "$tmp_dir/coord.bam" \
                --output {output.bam:q} \
                --regex {params.regex:q} \
                --tag RX 1>> {log:q} 2>&1
            samtools index -@ {threads} {output.bam:q} {output.bai:q} 1>> {log:q} 2>&1
            """

    rule umi_dedup:
        input:
            bam="results/umi_pre_dedup/{sample}.bam",
            bai="results/umi_pre_dedup/{sample}.bam.bai",
        output:
            bam=temp("results/coord_bam/{sample}.bam"),
            bai=temp("results/coord_bam/{sample}.bam.bai"),
            qnames=temp("results/umi_dedup/{sample}.qnames.txt"),
            edit_distance="results/umi_dedup/{sample}_edit_distance.tsv",
            per_umi="results/umi_dedup/{sample}_per_umi.tsv",
            per_pos="results/umi_dedup/{sample}_per_umi_per_position.tsv",
        log:
            "logs/umi_dedup/{sample}.log",
        conda:
            "../envs/umi_tools.yaml"
        threads: 4
        params:
            dedup_args=UMI_DEDUP_ARGS,
            stats_prefix="results/umi_dedup/{sample}",
        shell:
            """
            set -euo pipefail
            mkdir -p $(dirname {output.bam:q}) $(dirname {output.edit_distance:q}) $(dirname {log:q})
            if [ "$(samtools view -c {input.bam:q})" -eq 0 ]; then
                cp {input.bam:q} {output.bam:q}
                samtools index {output.bam:q} {output.bai:q} 1> {log:q} 2>&1
                : > {output.qnames:q}
                : > {output.edit_distance:q}
                : > {output.per_umi:q}
                : > {output.per_pos:q}
            else
                umi_tools dedup \
                    --stdin={input.bam:q} \
                    --stdout={output.bam:q} \
                    {params.dedup_args} \
                    --output-stats={params.stats_prefix:q} \
                    --log={log:q}
                samtools index -@ {threads} {output.bam:q} {output.bai:q} 1>> {log:q} 2>&1
                samtools view -@ {threads} {output.bam:q} | cut -f1 | LC_ALL=C sort -u > {output.qnames:q}
            fi
            """

    rule sort_filter:
        input:
            "results/coord_bam/{sample}.bam",
        output:
            temp("results/sf_reads/{sample}.s.bam"),
        log:
            "logs/sort_filter/{sample}.log",
        conda:
            "../envs/full.yaml"
        threads: 8
        shell:
            """
            samtools sort -@ {threads} -n -o {output:q} {input:q} 1> {log:q} 2>&1
            """

else:

    # Filter out multi-mappers and queryname-sort reads once
    rule sort_filter:
        input:
            get_input_bams
            if config.get("bam2bakr", False)
            else "results/align/{sample}.bam",
        output:
            temp("results/sf_reads/{sample}.s.bam"),
        log:
            "logs/sort_filter/{sample}.log",
        conda:
            "../envs/full.yaml"
        threads: 8
        params:
            shellscript=workflow.source_path("../scripts/bam2bakR/sort_filter.sh"),
        shell:
            """
            bash {params.shellscript:q} {threads} {wildcards.sample:q} {input:q} {output:q} 1> {log:q} 2>&1
            """

    # Shared coordinate-sorted BAM produced on demand for call_snps and de novo 3'UTR calling
    rule sort_coord_bam:
        input:
            "results/sf_reads/{sample}.s.bam",
        output:
            bam=temp("results/coord_bam/{sample}.bam"),
            bai=temp("results/coord_bam/{sample}.bam.bai"),
        log:
            "logs/sort_coord_bam/{sample}.log",
        conda:
            "../envs/full.yaml"
        threads: 8
        shell:
            """
            samtools sort -@ {threads} -o {output.bam:q} {input:q} 1> {log:q} 2>&1
            samtools index -@ {threads} {output.bam:q} 1>> {log:q} 2>&1
            """


# Calculate normalization scale factor to be applied to tracks
if NORMALIZE:

    rule normalize:
        input:
            NORMALIZATION_INPUT,
        output:
            "results/normalization/scale",
        log:
            "logs/normalize/normalize.log",
        conda:
            "../envs/normalize.yaml"
        threads: 1
        params:
            rscript=workflow.source_path("../scripts/bam2bakR/normalize.R"),
            spikename=config["spikename"],
            extra=NORMALIZATION_EXTRA,
        shell:
            r"""
            Rscript {params.rscript:q} {params.extra} --output {output:q} --spikename {params.spikename} 1> {log:q} 2>&1
            """

else:

    rule normalize:
        input:
            expand("results/sf_reads/{sample}.s.bam", sample=SAMP_NAMES),
        output:
            "results/normalization/scale",
        log:
            "logs/normalize/normalize.log",
        conda:
            "../envs/full.yaml"
        threads: 1
        shell:
            """
            touch {output:q}
            """


# Index genome fasta file for snp calling
rule genome_index:
    input:
        str(config["genome"]),
    output:
        get_index_name(),
    log:
        "logs/genome_index/genome-faidx.log",
    conda:
        "../envs/index.yaml"
    threads: 1
    script:
        "../scripts/bam2bakR/genome-faidx.py"


# Select top-coverage samples for no-control anomaly calling when strategy == "depth"
if SNP_USE_DEPTH_CHECKPOINT:

    checkpoint select_snp_samples:
        input:
            bams=expand("results/sf_reads/{s}.s.bam", s=SNP_CANDIDATE_SAMPS),
        output:
            selected="results/snps/selected_samples.txt",
            depths="results/snps/sample_depths.tsv",
        log:
            "logs/select_snp_samples/select_snp_samples.log",
        conda:
            "../envs/full.yaml"
        threads: 8
        params:
            pythonscript=workflow.source_path(
                "../scripts/bam2bakR/select_snp_samples.py"
            ),
            max_samples=SNP_MAX_SAMPLES,
        shell:
            """
            python {params.pythonscript:q} \
                --bams {input.bams:q} \
                --max-samples {params.max_samples} \
                --threads {threads} \
                --output-selected {output.selected:q} \
                --output-depths {output.depths:q} 1> {log:q} 2>&1
            """


# Identify mutational anomalies / SNPs to mask when counting mutations
if SNP_BAMS or SNP_USE_DEPTH_CHECKPOINT:

    rule call_snps:
        input:
            fasta=str(config["genome"]),
            fai=get_index_name(),
            bams=get_snp_bams if SNP_USE_DEPTH_CHECKPOINT else SNP_BAMS,
            bais=get_snp_bais if SNP_USE_DEPTH_CHECKPOINT else SNP_BAIS,
        output:
            txt="results/snps/snp.txt",
            tsv="results/snps/snp_counts.tsv",
        log:
            "logs/call_snps/ctl_samps.log",
        conda:
            "../envs/full.yaml"
        threads: 20
        params:
            pythonscript=workflow.source_path("../scripts/bam2bakR/call_snps.py"),
            minqual=config["minqual"],
            min_depth=SNP_MIN_DEPTH,
            min_alt=config["snp_min_alt"],
            min_freq=SNP_MIN_FREQ,
            err_rate=SNP_ERR_RATE,
            p_cutoff=config["snp_p_cutoff"],
            mpileup_extra_arg=SNP_MPILEUP_EXTRA_ARG,
        shell:
            """
            python {params.pythonscript:q} \
                --bam {input.bams:q} \
                --fasta {input.fasta:q} \
                --fai {input.fai:q} \
                --output-txt {output.txt:q} \
                --output-tsv {output.tsv:q} \
                --threads {threads} \
                --min-qual {params.minqual} \
                --min-depth {params.min_depth} \
                --min-alt {params.min_alt} \
                --min-freq {params.min_freq} \
                --err-rate {params.err_rate} \
                --p-cutoff {params.p_cutoff} \
                {params.mpileup_extra_arg} 1> {log:q} 2>&1
            """

else:

    rule call_snps:
        output:
            txt="results/snps/snp.txt",
            tsv="results/snps/snp_counts.tsv",
        log:
            "logs/call_snps/ctl_samps.log",
        conda:
            "../envs/full.yaml"
        threads: 1
        params:
            pythonscript=workflow.source_path("../scripts/bam2bakR/call_snps.py"),
        shell:
            """
            python {params.pythonscript:q} \
                --output-txt {output.txt:q} \
                --output-tsv {output.tsv:q} 1> {log:q} 2>&1
            """


# Count mutations directly via parallel BGZF virtual-offset streaming
if config.get("mutpos", False):

    rule cnt_muts:
        input:
            bam="results/sf_reads/{sample}.s.bam",
            snps="results/snps/snp.txt",
        output:
            counts=temp("results/counts/{sample}_counts.csv.gz"),
            cU=temp("results/counts/{sample}_cU.csv.gz"),
        log:
            "logs/cnt_muts/{sample}.log",
        conda:
            "../envs/full.yaml"
        threads: 32
        params:
            format=FORMAT,
            minqual=config["minqual"],
            mindist=MIN_END_DISTANCE,
            overlap_mode=MUT_OVERLAP_MODE,
            mut_tracks=config["mut_tracks"],
            strand=STRAND,
            pythonscript=workflow.source_path("../scripts/bam2bakR/mut_call.py"),
        shell:
            """
            python {params.pythonscript:q} \
                -b {input.bam:q} \
                -o {output.counts:q} \
                --cUOutput {output.cU:q} \
                -t {threads} \
                --mutType {params.mut_tracks:q} \
                --minQual {params.minqual} \
                --minDist {params.mindist} \
                --overlapMode {params.overlap_mode:q} \
                --SNPs {input.snps:q} \
                --strandedness {params.strand:q} \
                --reads {params.format:q} \
                --mutPos 1> {log:q} 2>&1
            """

else:

    rule cnt_muts:
        input:
            bam="results/sf_reads/{sample}.s.bam",
            snps="results/snps/snp.txt",
        output:
            counts=temp("results/counts/{sample}_counts.csv.gz"),
        log:
            "logs/cnt_muts/{sample}.log",
        conda:
            "../envs/full.yaml"
        threads: 32
        params:
            format=FORMAT,
            minqual=config["minqual"],
            mindist=MIN_END_DISTANCE,
            overlap_mode=MUT_OVERLAP_MODE,
            mut_tracks=config["mut_tracks"],
            strand=STRAND,
            pythonscript=workflow.source_path("../scripts/bam2bakR/mut_call.py"),
        shell:
            """
            python {params.pythonscript:q} \
                -b {input.bam:q} \
                -o {output.counts:q} \
                -t {threads} \
                --mutType {params.mut_tracks:q} \
                --minQual {params.minqual} \
                --minDist {params.mindist} \
                --overlapMode {params.overlap_mode:q} \
                --SNPs {input.snps:q} \
                --strandedness {params.strand:q} \
                --reads {params.format:q} 1> {log:q} 2>&1
            """


# Merge mutation counts with feature assignments via streaming DuckDB views
if config.get("final_output", {}).get("arrow", False):

    rule merge_features_and_muts:
        input:
            get_merge_input,
        output:
            cBout=temp("results/merge_features_and_muts/{sample}_cB.csv"),
            cUPout=temp("results/merge_features_and_muts/{sample}_cUP.csv"),
            Arrowout="results/arrow_dataset/sample={sample}/part-0.parquet",
        log:
            "logs/merge_features_and_muts/{sample}.log",
        conda:
            "../envs/merge.yaml"
        threads: 32
        params:
            genes_included=config.get("features").get("genes", True),
            exons_included=config.get("features").get("exons", True),
            exonbins_included=config.get("features").get("exonic_bins", False),
            transcripts_included=config.get("features").get("transcripts", False),
            bamfiletranscripts_included=config.get("features").get("tec", False),
            eej_included=config.get("features").get("eej", False),
            eij_included=config.get("features").get("eij", False),
            threeputr_included=config.get("features").get("threeputr", False),
            starjunc_included=config.get("features").get("junctions", False),
            rscript=workflow.source_path(
                "../scripts/bam2bakR/merge_features_and_muts.R"
            ),
            muttypes=config.get("mut_tracks", "TC"),
            annotation=config.get("annotation"),
            makecB=config.get("final_output").get("cB", True),
            makecUP=config.get("final_output").get("cUP", False),
            MaxMem=config.get("max_merge_mem", "8G"),
        shell:
            """
            Rscript {params.rscript:q} \
                -g {params.genes_included} -e {params.exons_included} -b {params.exonbins_included} \
                -t {params.transcripts_included} --frombam {params.bamfiletranscripts_included} -s {wildcards.sample:q} \
                -j {params.eej_included} --threeputr {params.threeputr_included} --starjunc {params.starjunc_included} --eij {params.eij_included} \
                --annotation {params.annotation:q} -c {output.cBout:q} -m {params.muttypes:q} \
                --makecB {params.makecB} --makecUP {params.makecUP} --makeArrow TRUE \
                --cUPoutput {output.cUPout:q} --Arrowoutput {output.Arrowout:q} \
                --MaxMem {params.MaxMem:q} --threads {threads} 1> {log:q} 2>&1
            """

else:

    rule merge_features_and_muts:
        input:
            get_merge_input,
        output:
            cBout=temp("results/merge_features_and_muts/{sample}_cB.csv"),
            cUPout=temp("results/merge_features_and_muts/{sample}_cUP.csv"),
        log:
            "logs/merge_features_and_muts/{sample}.log",
        conda:
            "../envs/merge.yaml"
        threads: 32
        params:
            genes_included=config.get("features").get("genes", True),
            exons_included=config.get("features").get("exons", True),
            exonbins_included=config.get("features").get("exonic_bins", False),
            transcripts_included=config.get("features").get("transcripts", False),
            bamfiletranscripts_included=config.get("features").get("tec", False),
            eej_included=config.get("features").get("eej", False),
            eij_included=config.get("features").get("eij", False),
            threeputr_included=config.get("features").get("threeputr", False),
            starjunc_included=config.get("features").get("junctions", False),
            rscript=workflow.source_path(
                "../scripts/bam2bakR/merge_features_and_muts.R"
            ),
            muttypes=config.get("mut_tracks", "TC"),
            annotation=config.get("annotation"),
            makecB=config.get("final_output").get("cB", True),
            makecUP=config.get("final_output").get("cUP", False),
            MaxMem=config.get("max_merge_mem", "8G"),
        shell:
            """
            Rscript {params.rscript:q} \
                -g {params.genes_included} -e {params.exons_included} -b {params.exonbins_included} \
                -t {params.transcripts_included} --frombam {params.bamfiletranscripts_included} -s {wildcards.sample:q} \
                -j {params.eej_included} --threeputr {params.threeputr_included} --starjunc {params.starjunc_included} --eij {params.eij_included} \
                --annotation {params.annotation:q} -c {output.cBout:q} -m {params.muttypes:q} \
                --makecB {params.makecB} --makecUP {params.makecUP} --makeArrow FALSE \
                --cUPoutput {output.cUPout:q} \
                --MaxMem {params.MaxMem:q} --threads {threads} 1> {log:q} 2>&1
            """


# Combine per-sample site-specific mutation tables (cU)
rule makecU:
    input:
        cUins=expand(
            "results/counts/{sample}_cU.csv.gz",
            sample=SAMP_NAMES,
        ),
    output:
        mutpos="results/cB/mutpos.csv.gz",
        mutposfilter="results/cB/mutpos_filtered.csv.gz",
    log:
        "logs/makecU/makecU.log",
    conda:
        "../envs/full.yaml"
    threads: MAKECB_THREADS
    params:
        shellscript=workflow.source_path("../scripts/bam2bakR/makecU.sh"),
        min_pos_coverage=config["min_pos_coverage"],
        max_pos_coverage=config["max_pos_coverage"],
    shell:
        """
        bash {params.shellscript:q} {threads} \
            {params.min_pos_coverage} {output.mutpos:q} \
            {output.mutposfilter:q} {params.max_pos_coverage} \
            {input.cUins:q} 1> {log:q} 2>&1
        """


rule makecB:
    input:
        cBins=CBINPUT,
    output:
        cB="results/cB/cB.csv.gz",
    log:
        "logs/makecB/makecB.log",
    conda:
        "../envs/full.yaml"
    threads: 8
    shell:
        """
        {{ head -n 1 {input.cBins[0]:q}; tail -q -n +2 {input.cBins:q}; }} | pigz -p {threads} > {output.cB:q} 2> {log:q}
        """


rule makecUP:
    input:
        cUPins=CUPINPUT,
    output:
        cUP="results/cUP/cUP.csv.gz",
    log:
        "logs/makecUP/makecUP.log",
    conda:
        "../envs/full.yaml"
    threads: 8
    shell:
        """
        {{ head -n 1 {input.cUPins[0]:q}; tail -q -n +2 {input.cUPins:q}; }} | pigz -p {threads} > {output.cUP:q} 2> {log:q}
        """


# Make mutation-stratified browser tracks (.tdf and/or .bw)
rule maketdf:
    input:
        counts="results/counts/{sample}_counts.csv.gz",
        bam="results/sf_reads/{sample}.s.bam",
        scale="results/normalization/scale",
    output:
        sentinel=temp("results/tracks/{sample}_success.txt"),
        tracks=get_sample_track_outputs(),
    log:
        "logs/maketdf/{sample}.log",
    conda:
        "../envs/full.yaml"
    threads: 8
    params:
        pythonscript=workflow.source_path(
            "../scripts/bam2bakR/build_mutation_tracks.py"
        ),
        mut_tracks=config["mut_tracks"],
        track_format=TRACK_FORMAT,
        normalize=config["normalize"],
        strand=STRAND,
    shell:
        """
        python {params.pythonscript:q} \
            --bam {input.bam:q} \
            --counts {input.counts:q} \
            --sample {wildcards.sample:q} \
            --mut-types {params.mut_tracks:q} \
            --strand {params.strand:q} \
            --format {params.track_format:q} \
            --out-dir results/tracks \
            --bw-out-dir results/tracks/bigwig \
            --scale {input.scale:q} \
            --normalize {params.normalize} \
            --threads {threads} \
            --sentinel {output.sentinel:q} 1> {log:q} 2>&1
        """


if TRACK_FORMAT in ("bigwig", "both"):

    rule make_igv_session:
        input:
            bws=expand(
                "results/tracks/bigwig/{sample}.{mut}.{id}.{strand}.bw",
                sample=SAMP_NAMES,
                mut=Mutation_Types,
                id=[0, 1, 2, 3, 4, 5],
                strand=["pos", "min"],
            ),
        output:
            xml="results/tracks/bigwig/igv_session.xml",
        log:
            "logs/maketdf/igv_session.log",
        conda:
            "../envs/full.yaml"
        threads: 1
        params:
            pythonscript=workflow.source_path(
                "../scripts/bam2bakR/build_mutation_tracks.py"
            ),
            samples=SAMP_NAMES,
            mut_tracks=config["mut_tracks"],
            genome_arg=(
                "--genome-id {}".format(
                    shlex.quote(str(config.get("genome", "")).strip())
                )
                if str(config.get("genome", "") or "").strip()
                else ""
            ),
            igv_genome_arg=(
                "--igv-genome {}".format(
                    shlex.quote(str(config.get("igv_genome", "")).strip())
                )
                if str(config.get("igv_genome", "") or "").strip()
                else ""
            ),
        shell:
            """
            python {params.pythonscript:q} \
                --write-igv-session {output.xml:q} \
                --samples {params.samples:q} \
                --mut-types {params.mut_tracks:q} \
                {params.genome_arg} \
                {params.igv_genome_arg} 1> {log:q} 2>&1
            """
