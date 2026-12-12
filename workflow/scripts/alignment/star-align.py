__author__ = "Johannes Köster"
__copyright__ = "Copyright 2016, Johannes Köster"
__email__ = "koester@jimmy.harvard.edu"
__license__ = "MIT"


import os
import shutil
import tempfile
from snakemake.shell import shell


extra = snakemake.params.get("extra", "")
log = snakemake.log_fmt_shell(stdout=False, stderr=True)


fq1 = snakemake.input.get("fq1")
assert fq1 is not None, "input-> fq1 is a required input parameter"
fq1 = (
    [snakemake.input.fq1]
    if isinstance(snakemake.input.fq1, str)
    else snakemake.input.fq1
)
fq2 = snakemake.input.get("fq2")
if fq2:
    fq2 = (
        [snakemake.input.fq2]
        if isinstance(snakemake.input.fq2, str)
        else snakemake.input.fq2
    )
    assert len(fq1) == len(
        fq2
    ), "input-> equal number of files required for fq1 and fq2"
input_str_fq1 = ",".join(fq1)
input_str_fq2 = ",".join(fq2) if fq2 is not None else ""
input_str = " ".join([input_str_fq1, input_str_fq2])


if fq1[0].endswith(".gz"):
    readcmd = "--readFilesCommand gunzip -c"
elif fq1[0].endswith(".bz2"):
    readcmd = "--readFilesCommand bunzip2 -c"
else:
    readcmd = ""


index = snakemake.input.get("idx")
if not index:
    index = snakemake.params.get("idx", "")


if "--outSAMtype BAM SortedByCoordinate" in extra:
    stdout = "BAM_SortedByCoordinate"
elif "BAM Unsorted" in extra:
    stdout = "BAM_Unsorted"
else:
    stdout = "SAM"


with tempfile.TemporaryDirectory() as tmpdir:
    shell(
        "STAR "
        " --runThreadN {snakemake.threads}"
        " --genomeDir {index}"
        " --readFilesIn {input_str}"
        " {readcmd}"
        " {extra}"
        " --outTmpDir {tmpdir}/STARtmp"
        " --outFileNamePrefix {tmpdir}/"
        " --outStd {stdout}"
        " > {snakemake.output.aln}"
        " {log}"
    )

    def _move_out(src_name, dst_path):
        dst_dir = os.path.dirname(os.path.abspath(dst_path))
        if dst_dir:
            os.makedirs(dst_dir, exist_ok=True)
        shutil.move(os.path.join(tmpdir, src_name), dst_path)

    if snakemake.params.get("reads_per_gene"):
        _move_out("ReadsPerGene.out.tab", snakemake.params.out_reads_per_gene)
    if snakemake.params.get("chim_junc"):
        _move_out("Chimeric.out.junction", snakemake.params.out_chim_junc)
    if snakemake.output.get("sj"):
        _move_out("SJ.out.tab", snakemake.output.sj)
    if snakemake.output.get("log"):
        _move_out("Log.out", snakemake.output.log)
    if snakemake.output.get("log_progress"):
        _move_out("Log.progress.out", snakemake.output.log_progress)
    if snakemake.output.get("log_final"):
        _move_out("Log.final.out", snakemake.output.log_final)
    if snakemake.output.get("aln_tx"):
        _move_out("Aligned.toTranscriptome.out.bam", snakemake.output.aln_tx)