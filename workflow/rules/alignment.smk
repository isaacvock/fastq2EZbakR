######################################################################################
##### ALIGNMENT WITH STAR
######################################################################################


if config["aligner"] == "star":
    if make_index:

        # Build STAR index
        rule index:
            input:
                fasta=config["genome"],
                gtf=config["annotation"],
            output:
                outdir=directory(config["indices"]),
                outfile=star_indices,
            log:
                "logs/index/star_index_genome.log",
            conda:
                "../envs/star.yaml"
            threads: 24
            params:
                extra=config["star_index_params"],
            script:
                "../scripts/alignment/star-index.py"

    # Align with STAR
    if config["PE"] and STAR_PRODUCES_TX_BAM:

        rule align:
            input:
                fq1=get_fastq_r1,
                fq2=get_fastq_r2,
                index=config["indices"],
            output:
                aln="results/align/{sample}.bam",
                sj="results/align/{sample}-SJ.out.tab",
                log="results/align/{sample}-Log.out",
                log_progress="results/align/{sample}-Log.progress.out",
                log_final="results/align/{sample}-Log.final.out",
                aln_tx=temp("results/align/{sample}-Aligned.toTranscriptome.out.bam"),
            log:
                "logs/align/{sample}_star.log",
            conda:
                "../envs/star.yaml"
            threads: 24
            params:
                reads_per_gene=lambda wc: "GeneCounts" in STAR_EXTRA,
                chim_junc=lambda wc: "--chimOutType Junctions" in STAR_EXTRA,
                idx=lambda wc, input: input.index,
                extra=STAR_EXTRA,
                out_reads_per_gene="results/align/{sample}-ReadsPerGene.out.tab",
                out_chim_junc="results/align/{sample}-Chimeric.out.junction",
            script:
                "../scripts/alignment/star-align.py"

    elif config["PE"]:

        rule align:
            input:
                fq1=get_fastq_r1,
                fq2=get_fastq_r2,
                index=config["indices"],
            output:
                aln="results/align/{sample}.bam",
                sj="results/align/{sample}-SJ.out.tab",
                log="results/align/{sample}-Log.out",
                log_progress="results/align/{sample}-Log.progress.out",
                log_final="results/align/{sample}-Log.final.out",
            log:
                "logs/align/{sample}_star.log",
            conda:
                "../envs/star.yaml"
            threads: 24
            params:
                reads_per_gene=lambda wc: "GeneCounts" in STAR_EXTRA,
                chim_junc=lambda wc: "--chimOutType Junctions" in STAR_EXTRA,
                idx=lambda wc, input: input.index,
                extra=STAR_EXTRA,
                out_reads_per_gene="results/align/{sample}-ReadsPerGene.out.tab",
                out_chim_junc="results/align/{sample}-Chimeric.out.junction",
            script:
                "../scripts/alignment/star-align.py"

    elif STAR_PRODUCES_TX_BAM:

        rule align:
            input:
                fq1=get_fastq_r1,
                index=config["indices"],
            output:
                aln="results/align/{sample}.bam",
                sj="results/align/{sample}-SJ.out.tab",
                log="results/align/{sample}-Log.out",
                log_progress="results/align/{sample}-Log.progress.out",
                log_final="results/align/{sample}-Log.final.out",
                aln_tx=temp("results/align/{sample}-Aligned.toTranscriptome.out.bam"),
            log:
                "logs/align/{sample}_star.log",
            conda:
                "../envs/star.yaml"
            threads: 24
            params:
                reads_per_gene=lambda wc: "GeneCounts" in STAR_EXTRA,
                chim_junc=lambda wc: "--chimOutType Junctions" in STAR_EXTRA,
                idx=lambda wc, input: input.index,
                extra=STAR_EXTRA,
                out_reads_per_gene="results/align/{sample}-ReadsPerGene.out.tab",
                out_chim_junc="results/align/{sample}-Chimeric.out.junction",
            script:
                "../scripts/alignment/star-align.py"

    else:

        rule align:
            input:
                fq1=get_fastq_r1,
                index=config["indices"],
            output:
                aln="results/align/{sample}.bam",
                sj="results/align/{sample}-SJ.out.tab",
                log="results/align/{sample}-Log.out",
                log_progress="results/align/{sample}-Log.progress.out",
                log_final="results/align/{sample}-Log.final.out",
            log:
                "logs/align/{sample}_star.log",
            conda:
                "../envs/star.yaml"
            threads: 24
            params:
                reads_per_gene=lambda wc: "GeneCounts" in STAR_EXTRA,
                chim_junc=lambda wc: "--chimOutType Junctions" in STAR_EXTRA,
                idx=lambda wc, input: input.index,
                extra=STAR_EXTRA,
                out_reads_per_gene="results/align/{sample}-ReadsPerGene.out.tab",
                out_chim_junc="results/align/{sample}-Chimeric.out.junction",
            script:
                "../scripts/alignment/star-align.py"


######################################################################################
##### ALIGNMENT WITH HISAT2
######################################################################################


if config["aligner"] == "hisat2":
    if make_index:
        if config["annotation"]:

            # Get exons from annotation using hisat2's custom python script
            rule get_exons:
                input:
                    annotation=config["annotation"],
                output:
                    "results/get_exons/exons.exon",
                log:
                    "logs/get_exons/exons.log",
                conda:
                    "../envs/hisat2.yaml"
                threads: 1
                shell:
                    "hisat2_extract_exons.py {input.annotation:q} 1> {output:q} 2> {log:q}"

            # Get splice sites from annotation using hisat2's custom python script
            rule get_ss:
                input:
                    annotation=config["annotation"],
                output:
                    "results/get_ss/splice_sites.ss",
                log:
                    "logs/get_ss/ss.log",
                conda:
                    "../envs/hisat2.yaml"
                threads: 1
                shell:
                    "hisat2_extract_splice_sites.py {input.annotation:q} 1> {output:q} 2> {log:q}"

            # Build hisat2 index with splice sites and exons
            rule index:
                input:
                    fasta=config["genome"],
                    annotation=config["annotation"],
                    ss="results/get_ss/splice_sites.ss",
                    exons="results/get_exons/exons.exon",
                output:
                    directory(config["indices"]),
                log:
                    "logs/index/hisat2_index.log",
                threads: 20
                params:
                    prefix=HISAT2_BASE,
                    extra="{} {}".format(
                        "--ss results/get_ss/splice_sites.ss --exon results/get_exons/exons.exon",
                        config["hisat2_index_params"],
                    ),
                wrapper:
                    "v2.6.0/bio/hisat2/index"

        else:

            # Build hisat2 index without annotation
            rule index:
                input:
                    fasta=config["genome"],
                output:
                    directory(config["indices"]),
                log:
                    "logs/index/hisat2_index.log",
                threads: 20
                params:
                    prefix=HISAT2_BASE,
                    extra=config["hisat2_index_params"],
                wrapper:
                    "v2.6.0/bio/hisat2/index"

    # Align with hisat2
    rule align:
        input:
            reads=get_hisat2_reads,
            idx=config["indices"],
        output:
            "results/align/{sample}.bam",
        log:
            "logs/align/{sample}_hisat2.log",
        threads: 20
        params:
            extra="{} {}".format(HISAT2_STRANDEDNESS, config["hisat2_align_params"]),
        wrapper:
            "v2.6.0/bio/hisat2/align"


######################################################################################
##### ALIGNMENT WITH HISAT-3N
######################################################################################


if config["aligner"] == "hisat3n":
    if make_index:

        # Build standard (or optional repeat) 3N index with hisat-3n-build
        rule index:
            input:
                fasta=config["genome"],
            output:
                outdir=directory(config["indices"]),
            log:
                "logs/index/hisat3n_index.log",
            conda:
                "../envs/hisat3n.yaml"
            threads: 20
            params:
                prefix=HISAT3N_BASE,
                base_change=HISAT3N_BASE_CHANGE,
                repeat_flag=HISAT3N_REPEAT_FLAG,
                extra=config["hisat3n_index_params"],
            shell:
                """
                mkdir -p {output.outdir:q}
                hisat-3n-build --base-change {params.base_change:q} {params.repeat_flag} -p {threads} {params.extra} {input.fasta:q} {params.prefix:q} 1> {log:q} 2>&1
                """

    if config["annotation"]:

        # Extract known splice sites for alignment-time --known-splicesite-infile
        rule get_ss:
            input:
                annotation=config["annotation"],
            output:
                "results/get_ss/splice_sites.ss",
            log:
                "logs/get_ss/ss.log",
            conda:
                "../envs/hisat3n.yaml"
            threads: 1
            params:
                pythonscript=workflow.source_path(
                    "../scripts/alignment/extract_splice_sites.py"
                ),
            shell:
                """
                python {params.pythonscript:q} {input.annotation:q} 1> {output:q} 2> {log:q}
                """

        if config["PE"]:

            rule align:
                input:
                    fq1=get_fastq_r1,
                    fq2=get_fastq_r2,
                    idx=config["indices"],
                    ss="results/get_ss/splice_sites.ss",
                output:
                    aln="results/align/{sample}.bam",
                    summary="results/align/{sample}_summary.txt",
                log:
                    "logs/align/{sample}_hisat3n.log",
                conda:
                    "../envs/hisat3n.yaml"
                threads: 20
                params:
                    prefix=HISAT3N_BASE,
                    base_change=HISAT3N_BASE_CHANGE,
                    extra=HISAT3N_ALIGN_EXTRA,
                shell:
                    """
                    hisat-3n --index {params.prefix:q} \
                        -p {threads} \
                        -q \
                        -1 {input.fq1:q} \
                        -2 {input.fq2:q} \
                        --base-change {params.base_change:q} \
                        --known-splicesite-infile {input.ss:q} \
                        --new-summary --summary-file {output.summary:q} \
                        {params.extra} 2> {log:q} \
                    | samtools view -@ {threads} -b -o {output.aln:q} - 2>> {log:q}
                    """

        else:

            rule align:
                input:
                    fq1=get_fastq_r1,
                    idx=config["indices"],
                    ss="results/get_ss/splice_sites.ss",
                output:
                    aln="results/align/{sample}.bam",
                    summary="results/align/{sample}_summary.txt",
                log:
                    "logs/align/{sample}_hisat3n.log",
                conda:
                    "../envs/hisat3n.yaml"
                threads: 20
                params:
                    prefix=HISAT3N_BASE,
                    base_change=HISAT3N_BASE_CHANGE,
                    extra=HISAT3N_ALIGN_EXTRA,
                shell:
                    """
                    hisat-3n --index {params.prefix:q} \
                        -p {threads} \
                        -q \
                        -U {input.fq1:q} \
                        --base-change {params.base_change:q} \
                        --known-splicesite-infile {input.ss:q} \
                        --new-summary --summary-file {output.summary:q} \
                        {params.extra} 2> {log:q} \
                    | samtools view -@ {threads} -b -o {output.aln:q} - 2>> {log:q}
                    """

    else:
        if config["PE"]:

            rule align:
                input:
                    fq1=get_fastq_r1,
                    fq2=get_fastq_r2,
                    idx=config["indices"],
                output:
                    aln="results/align/{sample}.bam",
                    summary="results/align/{sample}_summary.txt",
                log:
                    "logs/align/{sample}_hisat3n.log",
                conda:
                    "../envs/hisat3n.yaml"
                threads: 20
                params:
                    prefix=HISAT3N_BASE,
                    base_change=HISAT3N_BASE_CHANGE,
                    extra=HISAT3N_ALIGN_EXTRA,
                shell:
                    """
                    hisat-3n --index {params.prefix:q} \
                        -p {threads} \
                        -q \
                        -1 {input.fq1:q} \
                        -2 {input.fq2:q} \
                        --base-change {params.base_change:q} \
                        --new-summary --summary-file {output.summary:q} \
                        {params.extra} 2> {log:q} \
                    | samtools view -@ {threads} -b -o {output.aln:q} - 2>> {log:q}
                    """

        else:

            rule align:
                input:
                    fq1=get_fastq_r1,
                    idx=config["indices"],
                output:
                    aln="results/align/{sample}.bam",
                    summary="results/align/{sample}_summary.txt",
                log:
                    "logs/align/{sample}_hisat3n.log",
                conda:
                    "../envs/hisat3n.yaml"
                threads: 20
                params:
                    prefix=HISAT3N_BASE,
                    base_change=HISAT3N_BASE_CHANGE,
                    extra=HISAT3N_ALIGN_EXTRA,
                shell:
                    """
                    hisat-3n --index {params.prefix:q} \
                        -p {threads} \
                        -q \
                        -U {input.fq1:q} \
                        --base-change {params.base_change:q} \
                        --new-summary --summary-file {output.summary:q} \
                        {params.extra} 2> {log:q} \
                    | samtools view -@ {threads} -b -o {output.aln:q} - 2>> {log:q}
                    """
