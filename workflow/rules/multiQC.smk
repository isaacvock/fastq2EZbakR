### Build NR-seq mutation & SNP custom MultiQC summaries
rule nrseq_qc:
    input:
        counts=expand("results/counts/{sample}_counts.csv.gz", sample=SAMP_NAMES),
        snps="results/snps/snp.txt",
    output:
        general="results/nrseq_qc/nrseq_general_stats_mqc.yaml",
        spectrum="results/nrseq_qc/nrseq_mut_spectrum_mqc.yaml",
        hist="results/nrseq_qc/nrseq_read_muts_mqc.yaml",
    log:
        "logs/nrseq_qc/nrseq_qc.log",
    conda:
        "../envs/full.yaml"
    threads: 4
    params:
        pythonscript=workflow.source_path("../scripts/bam2bakR/nrseq_qc.py"),
        samples=SAMP_NAMES,
        mut_tracks=config["mut_tracks"],
        controls_arg=(
            "--controls {}".format(" ".join(shlex.quote(s) for s in CTL_NAMES))
            if CTL_NAMES
            else ""
        ),
    shell:
        """
        python {params.pythonscript:q} \
            --samples {params.samples:q} \
            --counts {input.counts:q} \
            --mut-types {params.mut_tracks:q} \
            --snps {input.snps:q} \
            {params.controls_arg} \
            --out-general {output.general:q} \
            --out-spectrum {output.spectrum:q} \
            --out-hist {output.hist:q} \
            --threads {threads} 1> {log:q} 2>&1
        """


### Compile all QC into one report
rule multiqc:
    input:
        MULTIQC_INPUT,
    output:
        "results/multiqc/multiqc_report.html",
    log:
        "logs/multiqc/multiqc.log",
    params:
        extra=config.get("multiqc_extra", ""),
    wrapper:
        "v3.5.3/bio/multiqc"
