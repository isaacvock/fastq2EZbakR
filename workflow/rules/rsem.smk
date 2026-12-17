# Filter STAR transcriptome BAM to surviving UMI-deduplicated querynames when UMI dedup is active
if UMI_ENABLED and STAR_PRODUCES_TX_BAM:

    rule filter_tx_bam_umi:
        input:
            bam="results/align/{sample}-Aligned.toTranscriptome.out.bam",
            qnames="results/umi_dedup/{sample}.qnames.txt",
        output:
            bam=temp("results/umi_dedup/{sample}-Aligned.toTranscriptome.out.bam"),
        log:
            "logs/filter_tx_bam_umi/{sample}.log",
        conda:
            "../envs/umi_tools.yaml"
        threads: 4
        shell:
            """
            if [ -s {input.qnames:q} ]; then
                samtools view -@ {threads} -b -N {input.qnames:q} -o {output.bam:q} {input.bam:q} 1> {log:q} 2>&1
            else
                samtools view -@ {threads} -b -H -o {output.bam:q} {input.bam:q} 1> {log:q} 2>&1
            fi
            """


# Create index for RSEM
rule RSEM_index:
    input:
        reference_genome=config["genome"],
        gtf=config["annotation"],
    output:
        seq="rsem_index/reference.seq",
        grp="rsem_index/reference.grp",
        ti="rsem_index/reference.ti",
        tfa="rsem_index/reference.transcripts.fa",
        idxfa="rsem_index/reference.idx.fa",
        n2g="rsem_index/reference.n2g.idx.fa",
    log:
        "logs/RSEM_index/prepare-reference.log",
    threads: 20
    params:
        extra="--gtf {} {}".format(
            str(config["annotation"]), str(config["rsem_index_params"])
        ),
    wrapper:
        "v2.3.1/bio/rsem/prepare-reference"


# Run RSEM to quantify transcript abundances
if RSEM_PRODUCES_TX_BAM:

    rule RSEM:
        input:
            bam=TX_BAM_PATTERN,
            reference=multiext(
                "rsem_index/reference",
                ".grp",
                ".ti",
                ".transcripts.fa",
                ".seq",
                ".idx.fa",
                ".n2g.idx.fa",
            ),
        output:
            genes_results="results/rsem/{sample}.genes.results",
            isoforms_results="results/rsem/{sample}.isoforms.results",
            bam=temp("results/rsem/{sample}.transcript.bam"),
        log:
            "logs/RSEM/{sample}.log",
        conda:
            "../envs/rsem.yaml"
        threads: 20
        params:
            paired_end=config["PE"],
            extra=RSEM_QUANT_EXTRA,
        script:
            "../scripts/rsem/rsem-calc.py"

else:

    rule RSEM:
        input:
            bam=TX_BAM_PATTERN,
            reference=multiext(
                "rsem_index/reference",
                ".grp",
                ".ti",
                ".transcripts.fa",
                ".seq",
                ".idx.fa",
                ".n2g.idx.fa",
            ),
        output:
            genes_results="results/rsem/{sample}.genes.results",
            isoforms_results="results/rsem/{sample}.isoforms.results",
        log:
            "logs/RSEM/{sample}.log",
        conda:
            "../envs/rsem.yaml"
        threads: 20
        params:
            paired_end=config["PE"],
            extra=RSEM_QUANT_EXTRA,
        script:
            "../scripts/rsem/rsem-calc.py"
