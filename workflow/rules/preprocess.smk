## Extract UMIs prior to trimming/alignment when requested
if UMI_EXTRACT_ACTIVE:
    if config["PE"]:

        rule umi_extract:
            input:
                sample=get_raw_input_fastqs,
            output:
                r1=temp("results/umi_extracted/{sample}.1.fastq.gz"),
                r2=temp("results/umi_extracted/{sample}.2.fastq.gz"),
                report="results/umi_extract/{sample}.log",
            log:
                "logs/umi_extract/{sample}.log",
            conda:
                "../envs/umi_tools.yaml"
            threads: 1
            params:
                extra=UMI_EXTRACT_ARGS,
            shell:
                """
                umi_tools extract {params.extra} \
                    --stdin={input.sample[0]:q} \
                    --stdout={output.r1:q} \
                    --read2-in={input.sample[1]:q} \
                    --read2-out={output.r2:q} \
                    --log={output.report:q} 1> {log:q} 2>&1
                """

    else:

        rule umi_extract:
            input:
                sample=get_raw_input_fastqs,
            output:
                r1=temp("results/umi_extracted/{sample}.1.fastq.gz"),
                report="results/umi_extract/{sample}.log",
            log:
                "logs/umi_extract/{sample}.log",
            conda:
                "../envs/umi_tools.yaml"
            threads: 1
            params:
                extra=UMI_EXTRACT_ARGS,
            shell:
                """
                umi_tools extract {params.extra} \
                    --stdin={input.sample[0]:q} \
                    --stdout={output.r1:q} \
                    --log={output.report:q} 1> {log:q} 2>&1
                """


## Trim adapters
if config["PE"]:

    # Trim with fastp
    rule fastp:
        input:
            sample=get_input_fastqs,
        output:
            trimmed=temp(
                [
                    "results/trimmed/{sample}.1.fastq",
                    "results/trimmed/{sample}.2.fastq",
                ]
            ),
            # Unpaired reads separately
            unpaired1=temp("results/trimmed/{sample}.u1.fastq"),
            unpaired2=temp("results/trimmed/{sample}.u2.fastq"),
            failed=temp("results/trimmed/{sample}.failed.fastq"),
            html="results/reports/{sample}.html",
            json="results/reports/{sample}.json",
        log:
            "logs/fastp/{sample}.log",
        threads: 8
        params:
            adapters=config["fastp_adapters"],
            extra=config["fastp_parameters"],
        wrapper:
            "v2.2.1/bio/fastp"

else:

    # Trim with fastp
    rule fastp:
        input:
            sample=get_input_fastqs,
        output:
            trimmed=temp("results/trimmed/{sample}.1.fastq"),
            failed=temp("results/trimmed/{sample}.1.failed.fastq"),
            html="results/reports/{sample}.1.html",
            json="results/reports/{sample}.1.json",
        log:
            "logs/fastp/{sample}.log",
        threads: 8
        params:
            adapters=config["fastp_adapters"],
            extra=config["fastp_parameters"],
        wrapper:
            "v2.2.1/bio/fastp"


if config["skip_trimming"] and is_gz:

    # Decompression with pigz cannot be parallelized, so force use of 1 thread
    rule unzip:
        input:
            fastqs=get_input_fastqs,
        output:
            unzipped_fqs=temp(
                expand("results/unzipped/{{sample}}.{read}.fastq", read=READS)
            ),
        log:
            "logs/unzip/{sample}.log",
        conda:
            "../envs/full.yaml"
        threads: 1
        script:
            "../scripts/preprocess/pigz.py"


# Run fastqc on trimmed fastqs
rule fastqc:
    input:
        get_fastqc_read,
    output:
        html="results/fastqc/{sample}_r{read}_fastqc.html",
        zip="results/fastqc/{sample}_r{read}_fastqc.zip",
    log:
        "logs/fastqc/{sample}_r{read}.log",
    threads: 4
    resources:
        mem_mb=9000,
    params:
        extra=config["fastqc_params"],
    wrapper:
        "v2.2.1/bio/fastqc"
