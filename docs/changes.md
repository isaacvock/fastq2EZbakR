## Release Notes

### Version 1.1.1

`v1.1.1` is a performance, memory, and usability patch focused on making `fastq2EZbakR` faster, lighter on disk, and much more reliable on deeply sequenced libraries (>100M reads per sample), with no changes to pipeline outputs or configuration backwards compatibility.

- **Dramatically lower RAM usage on deep libraries**
  - **Track generation (`maketdf`):** Reworked BigWig and TDF track building to stream one chromosome at a time using compact arrays instead of holding whole-genome Python structures in memory alongside `igvtools`. This cuts peak RAM by >10x and speeds up track generation by ~1.6x.
  - **Feature and mutation merging (`merge_features_and_muts`):** Fixed a DuckDB join-ordering bottleneck on `.csv.gz` inputs, scaled worker threads to `max_merge_mem`, moved temporary spill files out of `/tmp` onto the output filesystem, and added automatic read-name hash-bucketing when inputs are large relative to `max_merge_mem`. Even 150M–300M+ read libraries now merge reliably within modest memory limits (`8G`–`16G`).

- **Much faster isoform / TEC assignment (`read_to_transcripts`)**
  - Parallelized transcript equivalence class (TEC) assignment across cores for both transcriptome-BAM (`STAR` / `RSEM`) and genome-BAM (`HISAT-3N`, `HISAT2`, `bam2bakr`) modes, turning a major multi-hour bottleneck on large datasets into a few minutes.

- **Reduced temporary disk footprint**
  - Intermediate `STAR` and `RSEM` transcriptome BAMs are now marked temporary and cleaned up automatically once downstream steps finish.
  - `STAR` skips generating transcriptome BAMs altogether when neither `RSEM` nor transcriptome-mode TECs need them, and `RSEM` skips writing its posterior transcript BAM (`--no-bam-output`) unless required for TEC assignment.

- **Improved BigWig & IGV session output**
  - BigWig tracks are now written to their own `results/tracks/bigwig/` subdirectory so they never clutter `.tdf` files in `results/tracks/`.
  - Generated `igv_session.xml` files now pre-overlay and color-code mutation bins per sample and strand (matching the classic `.tdf` aesthetic) and use portable IGV assembly IDs (e.g., `hg38`, configurable via `igv_genome`) instead of cluster-specific FASTA paths.


### Version 1.1.0

Improves mutation-calling accuracy, speeds up genome browser track generation, adds built-in labeling quality control and UMI support, and streamlines pipeline configuration while remaining backwards-compatible with v1.0.0 configs.

* **More accurate mutation calling in paired-end overlaps (`mut_overlap_mode`):** When Read 1 and Read 2 overlap and disagree on a base, the pipeline now trusts the read with the higher base-quality score instead of automatically favoring the mutated base. This slightly reduces false-positive mutation calls while keeping the v1.0.0 behavior available (`"prefer_mutant"`).
* **Unbiased read-end filtering (`min_end_distance`):** Added an option to ignore bases near the ends of aligned reads (default `0`), and fixed a bug where ignored end bases were still counted toward the total number of mutable bases in a read—preventing artificial underestimation of mutation rates when end-trimming is used.
* **Faster browser tracks + BigWig and one-click IGV sessions (`track_format`):** Rebuilt genome browser track generation to run in a single pass with far fewer temporary files. Standard `.tdf` output remains the default, with new `"bigwig"` and `"both"` options that generate `.bw` files alongside a ready-to-open `igv_session.xml` file with color-graded mutation layers pre-arranged.
* **NR-seq summary plots in MultiQC:** MultiQC reports now automatically include nucleotide-recoding metrics—such as overall mutation spectra (to confirm label specificity against unlabeled controls), fraction of labeled reads, mutations-per-read distributions, masked SNP counts, and feature assignment rates.
* **Optional UMI deduplication (`umi_enabled`):** Added lightweight per-sample UMI barcode extraction and PCR duplicate removal via `umi_tools`, supporting both raw FASTQ extraction and UMIs already embedded in read names.
* **Cleaner configuration:** Removed obsolete, non-functional config flags and unused helper scripts, adding clear warnings if deprecated settings are detected so existing config files continue to work smoothly.


### Version 1.0.0

Major new features, performance improvements, and bug fixes:

1. **HISAT-3N alignment (`aligner: "hisat3n"`)**: Native 3-nucleotide conversion-aware indexing and alignment, with `hisat3n_base_change` automatically derived from `mut_tracks` by default.
2. **Aligner-agnostic `tec` and `junctions` assignment**: Both `features.tec` (`tec_mode`) and `features.junctions` now work across all aligners (`star`, `hisat3n`, `hisat2`) and external BAM inputs (`bam2bakr`), using genome-BAM splice/strand compatibility and CIGAR-`N` intron coordinates when STAR tags/transcriptome BAMs are unavailable.
3. **Redesigned mutational-anomaly ("SNP") calling**: Replaced `bcftools` with a parallel `samtools mpileup` + exact binomial and allele-frequency caller (`snp_*`), masking flagged sites from both mutation counts and reference-base denominators (e.g., `nT`). Added opt-in `+s4U` anomaly calling when `-s4U` controls are unavailable (`call_snps_without_ctl`), with tunable sample subsampling (`snp_max_samples`, `snp_samples`, `snp_sample_strategy`, `snp_random_seed`).
4. **Robust exon-bin annotation flattening**: Replaced the legacy DEXSeq/HTSeq scripts with a standalone Python flattener supporting `.gtf`/`.gtf.gz`, opposite-strand overlapping genes, and multi-locus `gene_id` disambiguation (`<gene>_loc1`, `<gene>_loc2`, ...).
5. **Improved 3'-UTR workflows**: Annotation-only mode (`call_threeputrs: False`) now supports GTFs without explicit `3UTR` records, and de novo PAS clustering (`call_threeputrs: True`) weights coverage by interval width.
6. **Performance & bug fixes**: Direct parallel BGZF streaming in `cnt_muts` (with indel-flank masking), unified streaming DuckDB `merge_features_and_muts` (deprecating `lowRAM` and retiring `RSEM_plus`), shared on-demand coordinate BAM sorting, race-free `maketdf` temp files, and fixes for `download_fastqs` + `skip_trimming` and Python 3.12 + Snakemake 7 f-string path parsing.

### Version 0.8.1 - 0.8.3

Quality-of-life and bug-fix patches:

- Fixed strand orientation of `.tdf` browser tracks for reverse-stranded libraries (`pos` and `min` tracks are no longer flipped).
- Fixed `mutpos` site-specific counting edge cases, updated config defaults/comments (including `minqual` documentation), and hardened `maketdf` against empty bedGraph crashes.

### Version 0.8.0

A new feature assignment strategy has been added: assignment to 3'-ends (`threeputr`). This strategy is only appropriate if one has 3'-end sequencing data (e.g., if you used the popular Quant-seq SLAM-seq kit).

This strategy can be run in two different ways:

1. User provides an annotation file (GTF) that includes features of type "3UTR", and assignment is done to these annotated 3'UTRs. The GTF must also contain a column called "utr_id" assigning an alphanumeric ID to each 3'-UTR.
2. A 3'-UTR annotation is generated de novo using the user's 3'-end sequencing data.

For de novo calling, 3'-ends are called with single nucleotide resolution from aligned reads, and these are clustered into called 3'-ends. Parameters in the config file control post-hoc filtering of these to remove 1) unannotated 3'-ends near polyA stretches that are likely instances of mispriming and 2) unannotated 3'-ends not near a cleavage consensus motif (AAUAAA). Alternatively, users can choose to filter out all called 3'-end clusters that don't overlap an annotated final exon. 

### Version 0.7.6

Small bug fix where an added space in the fastq file path name when downloading from the SRA would break SLURM profiles

### Version 0.7.5

Some quick bug fixes:

- Fixed list index errors plaguing the no trimming route
- Allow fastq files to have .fq or .fastq extensions (.fastq was previously only extension allowed). Files can of course be gzipped


### Version 0.7.4

Some small bug fixes:

1. If A-to-T mutations are tracked, DuckDB would throw an error due to the AT column of the counts file being interpreted as a SQL term.
2. Sometimes, DuckDB's auto-type-detection would fail for the mutation counts csv file, with the FR column (a string) being misparsed as a boolean. This is now fixed.


### Version 0.7.3

Some small bug fixes/improvements:

1. Using template-coordinate sorting to reduce disk space usage when setting `mutpos: True`. 
2. Fix bug in merge_features_and_muts when no features are set to True.
3. Small version change in environment to make bam2bakR fully ARM64 compatible (alignment with STAR will not be though in order to address Issue #38).

### Version 0.7.2

Now fully Mac-OS compatible (had to remove one linux-specific dependency that i added a while back for the mutpos branch). Might also be ARM compatible now, but if not users can install Rosetta and run within a Rosetta terminal (see #38).

[EDIT]: Should by ARM compatible unless user is running RSEM. RSEM has no ARM-compatible conda releases.

### Version 0.7.1

Cleaned up the mega-environment that the bam filtering, mutation counting, and final file creation rules run in. This means getting rid of lots of dependencies that no longer get used and pinning/updating versions of ones that do. Also, the normalization scale factor calculation also used this same environment, but this has now been spun off into its own environment as it is all R packages.

### Version 0.7.0

Changes:

1. A significant improvement to the computational performance (mainly RAM-usage, but also should be a bit faster). The merging of features and mutational data (rule merge_features_and_muts) was previously done through sequential loading of mutations/feature tables and joining them with data.table. Thus, bam file-sized tables were fully loaded into RAM, meaning that RAM-usage in this step scaled with sequencing depth, and could become untenable (> 100 GB) for deeply sequenced libraries. Switched to using DuckDB with a hard memory cutoff (set by MaxMem parameter added to config, 8GB by default) which not only solves the RAM problem, but also allows for some optimizations that means an overall speed-up of this step.
2. Had to tweak the MultiQC rule a bit to get it to run without the annoying conda issues. Easiest solution was to regress to an older wrapper version, used by a popular [RNA-seq snakemake pipeline](https://github.com/snakemake-workflows/rna-seq-star-deseq2)

MultiQC issues prevented me from also cleaning up the environments used throughout the pipeline (pinning versions and removing unneeded dependencies), but I hope to release a patch soon with these changes.

### Version 0.6.3

Added the option to use both exon and intron mapping reads for track normalization, via setting the use_exons_only parameter added to the config to False.

### Version 0.6.2

Added STAR alignment stats to MultiQC output

### Version 0.6.1

Added the missing bam2bakr parameter in the config.

### Version 0.6.0

Some bug fixes and new functionality:

1. SE fastp output is now more reasonable; there was a missing "\" before causing file names and directory names to be merged
2. Fixed a bug that could cause problems in cnt_muts if running multiple jobs in parallel, for example via HPC and a profile. Naive grepping of files could cause crossover between temp files from different samples, meaning that files being used by one instance could be deleted by another.
3. Added multiQC output. Currently only aggregating fastQC outputs for easier viewing, but hoping to expand this in the near future.


### Version 0.5.0

Changes:

- If RSEM is used for quantification, then assignment of reads to transcript equivalence class is done via the transcriptome alignment output by RSEM, as a more efficient solution to filtering out isoforms on the wrong strand. 
- Fixed a bug where junction feature assignment was not successfully auto-detected for adding the necessary SAM tags
- Slight update to config defaults

### Version 0.4.1

Fixes major bug that can randomly flip strandedness of paired-end libraries, introduced in v0.4.0.

### Version 0.4.0

1. SNP calling is now more streamlined (better use of bcftools native parallelization rather than hack involving GNU parallel)
2. Users can provide options to `bcftools mpileup` and `bcftools call` via new config parameters
3. Addressed #23 by implementing solution suggested by user (ld32)

### Version 0.3.0

New types of output can now be generated, specifically designed to facilitate analyses of larger datasets.

* In the config file, you will now see a parameter called "final_output", with three sub-parameters, "cB", "cUP", and "arrow". See [output.md] for more details as to how these differ and what combination can be set to `True`.
* A bug was also fixed where additional, optional fastp parameters were not getting passed to fastp.

### Version 0.2.0

Adds a handful of quality of life improvements meant to reduce the complexity of pipeline configuration. Namely:

* Whether or not the user has provided BAM or FASTQ files is auto-detected by looking for .bam at the end of all strings specified under `samples` in the config file.
* Old or overly experimental functionality has been removed
* TEC assignment flag has been moved from a unique parameter sub-heading ("strategies") to a new sub-heading of the "features" parameter

### Version 0.1.0

First official release of fastq2EZbakR. Also represents version used for EZbakR suite preprint analyses.