# Overview

This repo contains the source code corresponding to the full analysis in Aksenova et al., 2026.

The analyses are run through a [Snakemake](https://snakemake.readthedocs.io/en/stable/)
pipeline. The corresponding python scripts, configuration files and downstream RMarkdown
files are included.

The pipelines are broken down into sections for each experiment:

- processing of RNAseq samples raw reads
- downstream differential analyses


# Setup

## Requirements

- [conda](https://docs.conda.io/projects/conda/en/latest/user-guide/install/index.html) must
  be installed
- This code repository must be downloaded and unpacked. Below, we refer to the
  unpacked directory as `$WORKDIR`. Unless otherwise specified, paths provided
  are assumed to be relative to `$WORKDIR`.
- Either use a [snakemake profile](https://snakemake.readthedocs.io/en/stable/executing/cli.html#profiles)
  appropriate for your cluster if running on a cluster, or run on a single machine (specifying the number
  of cores; here we use the placeholder $CORES).


## Create conda environments

Create the conda environments in the top level of `$WORKDIR`:

```bash
# to run the snakemake pipeline
conda env create -y -p env --file env.yml

# to run the downstream differential gene expression analysis
conda env create -y -p env-r --file env-r.yml

# to run the downstream differential usage of exons and introns analysis
conda env create -y -p env-dexseq --file env-dexseq.yml

# to run the Isoseq long read snakemake pipeline
conda env create -y -p env-isoseq --file env-isoseq.yml

# to run the long read downstream differential transcript usage analysis
conda env create -y -p env-dtu --file env-dtu.yml
```

## Configuration files

The `workflows/rnaseq-{experiment}/config/config.yaml` and `workflows/rnaseq-{experiment}/config/sampletable.tsv`
files have already been configured, but can be edited to match other samples and experimental design.
The config.yaml files specifie parameters such as the genome reference to download, the annotation file.
See [lcdb-wf configuration](https://lcdb.github.io/lcdb-wf/config.html)
for details.

## Input data format

Short read bulk RNAseq samples should be provided as raw, demultiplexed fastq.gz files.

Isoseq long read RNAseq samples should be provided as demultiplexed, per sample CSS .BAM files.

Workflows can either use local input files by providing the full local file path to the
column(s) ``orig_filename`` (``orig_filename_R2``) in case of short run bulk RNAseq,
``merged_bam`` column in case of long read RNAseq, or the SRR ID number in the column ``Run``.


# TREX2 subunits Knock-Down analysis

## Run bulk RNAseq workflow

RNAseq samples are processed through a single snakemake pipeline, based on the
[lcdb-wf](https://github.com/lcdb/lcdb-wf) github repository. This Snakefile orchestrates the
steps of QC filtering, transcript quantification with Kallisto, alignment to the genome with Hisat2,
building the annotation reference for merged exons or merged introns (referred to as flattened annotation),
quantification in exons or introns with featureCounts, and conversion of signal to BigWig files for
visualization in genome viewer.

The Kallisto counts will then be used for the differential gene expression analysis; the exons and introns
featureCounts quantification will be used for differential exon and intron usage analysis.

To run the workflow, navigate to the `workflows/rnaseq-degrons` directory, then activate the
environment and run the Snakefile with the following commands:

```bash
# activate the environment
conda activate ../../env

# run the rnaseq workflow
snakemake --cores $CORES --use-conda
```

Workflow outputs include BigWig files found in
`workflows/rnaseq-degrons/data/rnaseq_samples/{samplename}/{samplename}.cutadapt.bam.{strand}.bigwig`,
transcript quantification files found in
`workflows/rnaseq-degrons/data/rnaseq_samples/{samplename}/{samplename}.kallisto/abundance.tsv`
and exon or intron quantification files found in
`workflows/rnaseq-degrons/data/rnaseq_aggregation/featurecounts_exons.txt` and
`workflows/rnaseq-degrons/data/rnaseq_aggregation/featurecounts_introns.txt` respectively.


## Run downstream differential expression analysis

This uses as input the files
`workflows/rnaseq-degrons/data/rnaseq_samples/{samplename}/{samplename}.kallisto/abundance.tsv` generated
by the bulk RNAseq workflow.

Transcript-level counts are loaded into a ``DESeq2`` object, converted to gene-level counts and
differential expression is performed with ``DESeq2``. Various genes metrics are calculated, such as
GC content and number of exons. Differentially expressed genes are clustered
with the R packages ``Mclust`` and ``kmeans`` and displayed as clustered heatmaps.

To run the workflow, navigate to the `workflows/rnaseq-degrons/downstream-gene-expression` directory, then
activate the environment and run the Rmarkdown script with the following commands:

```bash
# activate the environment
conda activate ../../../env-r

# run the differential expression workflow
Rscript -e "rmarkdown::render('rnaseq.Rmd')"
```

The output files are:

- summary report `workflows/rnaseq-degrons/downstream-gene-expression/rnaseq.html`

- TSV table containing the genes metrics, log2FoldChange and adjusted p-values from all contrasts and the
  cluster assignment
  `workflows/rnaseq-degrons/downstream-gene-expressioni/KD/all_samples_all_samples_significant_genes.tsv`

- clustered heatmap of significant DE genes LFCs
  `workflows/rnaseq-degrons/downstream-gene-expression/KD/Clustering_all_samples_all_samples_significant_genes.pdf`


## Run downstream differential exon and intron usage analysis

This uses as input the files `workflows/rnaseq-degrons/data/rnaseq_aggregation/featurecounts_exons.txt` and
`workflows/rnaseq-degrons/data/rnaseq_aggregation/featurecounts_introns.txt` generated by the bulk RNAseq workflow.

Flatenned-exon and flattenened-intron counts are loaded into a ``DEXSeq`` object, and tested for
differential exon - or intron - usage with ``DEXSeq``. Results for exons and introns are aggregated,
and ratios of significant exon + introns over the total number of exons and introns are clustered
with the R packages ``Mclust`` and ``kmeans`` and displayed as clustered heatmaps.

To run the workflow, navigate to the `workflows/rnaseq-degrons/downstream-differential-usage` directory,
then activate the environment and run the Rmarkdown scripts with the following commands:

```bash
# activate the environment
conda activate ../../../env-dexseq

# run the differential exon usage; this produces intermediate .Rds files
Rscript -e "rmarkdown::render('differential-exon-usage.Rmd')"

# run the differential intron usage; this produces intermediate .Rds files
Rscript -e "rmarkdown::render('differential-intron-usage.Rmd')"

# run the aggregation script
Rscript -e "rmarkdown::render('aggregation-exon-intron-results.Rmd')"
```

The output files are:

- summary report `workflows/rnaseq-degrons/downstream-differential-usage/aggregation-exon-intron-results.html`

- TSV table containing the cluster assignment and the ratio of significant exon and intron vs. total number
  in each strain
  `workflows/rnaseq-degrons/downstream-differential-usage/aggregated_results/Clustering_ratio_sig_exon_or_intron_per_gene_concatenated_per_condition_{strains}.tsv`

- clustered heatmap of significant exon and intron ratios
  `workflows/rnaseq-degrons/downstream-differential-usage/aggregated_results/Clustering_ratio_sig_exon_or_intron_per_gene_concatenated_per_condition_{strain}.pdf`


# LENG8 Knock-Down under splicing inhibitor (Plad. B) analysis


## Run bulk RNAseq workflow

RNAseq samples are processed through a single snakemake pipeline, based on the
[lcdb-wf](https://github.com/lcdb/lcdb-wf) github repository. This Snakefile orchestrates the
steps of QC filtering, alignment to the genome with Hisat2, gene expression quantification with
subRead featureCounts, and conversion of signal to BigWig files for visualization in genome viewer.

To run the workflow, navigate to the `workflows/rnaseq-PladB-IAA` directory, then activate the
environment and run the Snakefile with the following commands:

```bash
# activate the environment
conda activate ../../env

# run the rnaseq workflow
snakemake --cores $CORES --use-conda
```

Workflow outputs include BigWig files found in
`workflows/rnaseq-PladB-IAA/data/rnaseq_samples/{samplename}/{samplename}.cutadapt.bam.{strand}.bigwig`,
and gene expression quantification files found in
`workflows/rnaseq-PladB-IAA/data/rnaseq_aggregation/featurecounts.txt`.


## Run downstream differential expression analysis

This uses as input the files
`workflows/rnaseq-PladB-IAA/data/rnaseq_aggregation/featurecounts.txt` generated
by the bulk RNAseq workflow.

Gene-level counts are loaded into a ``DESeq2`` object, differential gene expression is performed
with ``DESeq2``. Differentially expressed genes are clustered
with the R packages ``Mclust`` and ``kmeans`` and displayed as clustered heatmaps.

To run the workflow, navigate to the `workflows/rnaseq-PladB-IAA/downstream-gene-expression` directory, then
activate the environment and run the Rmarkdown script with the following commands:

```bash
# activate the environment
conda activate ../../../env-r

# run the differential expression workflow
Rscript -e "rmarkdown::render('rnaseq.Rmd')"
```

The output files are:

- summary report `workflows/rnaseq-PladB-IAA/downstream-gene-expression/rnaseq.html`

- TSV table containing the genes metrics, log2FoldChange and adjusted p-values from all contrasts and the
  cluster assignment
  `workflows/rnaseq-PladB-IAA/downstream-gene-expressioni/all_contrasts_per_batch_significant_genes.tsv`

- clustered heatmap of significant DE genes LFCs
  `workflows/rnaseq-PladB-IAA/downstream-gene-expression/Clustering_all_contrasts_per_batch_significant_genes.pdff`


## Run downstream differential exon and intron usage analysis

This uses as input the files `workflows/rnaseq-PladB-IAA/data/rnaseq_aggregation/featurecounts_exons.txt` and
`workflows/rnaseq-PladB-IAA/data/rnaseq_aggregation/featurecounts_introns.txt` generated by the bulk RNAseq
workflow.

Flatenned-exon and flattenened-intron counts are loaded into a ``DEXSeq`` object, and tested for
differential exon - or intron - usage with ``DEXSeq``. Results for exons and introns are aggregated,
and ratios of significant exon + introns over the total number of exons and introns are clustered
with the R packages ``Mclust`` and ``kmeans`` and displayed as clustered heatmaps.

To run the workflow, navigate to the `workflows/rnaseq-PladB-IAA/downstream-differential-usage` directory,
then activate the environment and run the Rmarkdown scripts with the following commands:

```bash
# activate the environment
conda activate ../../../env-dexseq

# run the differential exon usage; this produces intermediate .Rds files
Rscript -e "rmarkdown::render('deu_exons.Rmd')"

# run the differential intron usage; this produces intermediate .Rds files
Rscript -e "rmarkdown::render('deu_introns.Rmd')"

# run the aggregation script
Rscript -e "rmarkdown::render('aggregation-exon-intron-results.Rmd')"
```

The output files are:

- summary report `workflows/rnaseq-PladB-IAA/downstream-differential-usage/aggregation-exon-intron-results.html`

- TSV table containing the cluster assignment and the ratio of significant exon and intron vs. total number
  in each strain
  `workflows/rnaseq-PladB-IAA/downstream-differential-usage/DEXSeqReport_aggregation/Clustering_ratio_sig_exon_or_intron_per_gene_concatenated_per_condition.tsv`

- clustered heatmap of significant exon and intron ratios
  `workflows/rnaseq-PladB-IAA/downstream-differential-usage/DEXSeqReport_aggregation/Clustering_ratio_sig_exon_or_intron_per_gene_concatenated_per_condition.pdf`


# LENG8 Knock-Down polyA usage analysis


## Run long reads RNAseq workflow

Isoseq RNAseq samples are processed through a single snakemake pipeline. This Snakefile orchestrates the
steps of filtering for Full-length nonchimeric (FLNC) reads, alignment to the genome with minimap2, and transcript
discovery and quantification with TALON.

To run the workflow, navigate to the `workflows/rnaseq-long-reads` directory, then activate the
environment and run the Snakefile with the following commands:

```bash
# activate the environment
conda activate ../../env-isoseq

# run the rnaseq workflow
snakemake --cores $CORES --use-conda
```

Workflow outputs include:

- TALON quantification files of known and newly discovered transcripts 
`workflows/rnaseq-long-reads/data/talon/talon_abundance.tsv`

- TALON transcriptome file `workflows/rnaseq-long-reads/data/talon/transcriptome_talon.gtf.gz`

- transcript usage proportions relative to the parent gene `rnaseq-long-reads/data/plots/all_genes.tsv`

- plots of specific genes transcript usage proportions `rnaseq-long-reads/data/plots/`

## Run downstream differential transcript usage analysis

This uses as input the files
`workflows/rnaseq-long-reads/data/talon/talon_abundance.tsv` and
`workflows/rnaseq-long-reads/data/talon/transcriptome_talon.gtf.gz` produced by the long read RNAseq workflow.

Counts for known and newly discovered transcripts are loaded into a ``DRIMseq`` object, and differential
transcript usage gene is performed using ``DRIMseq`` and ``DEXseq``. While either method alone would suffice
for testing, it was informative to assess the robustness of a differentially used transcript by comparing the
results from both methods.

To run the workflow, navigate to the `workflows/rnaseq-long-reads/downstream` directory, then
activate the environment and run the Rmarkdown script with the following commands:

```bash
# activate the environment
conda activate ../../../env-dtu

# run the differential expression workflow
Rscript -e "rmarkdown::render('dtu.Rmd')"
```

The output files are:

- summary report `workflows/rnaseq-long-reads/downstream/dtu.html`

- Excel files containing for each contrast the gene-level mean expressions and adjusted p-values,
  transcript-level adjusted p-values and proportion differences, and per-sample normalized abundance,
  for DRIMseq and DEXseq respectively: 
  `workflows/rnaseq-long-reads/downstream/drim_dtu.xlsx` and `workflows/rnaseq-long-reads/downstream/dex_dtu.xlsx` 



# Note on reproducibility

Despite careful use of seed in R and conda environments to freeze tools versions, we noticed
non-deterministic behaviors in some tools.

This was observed in ``Kallisto quant``, ``HISAT2`` when reporting the number of hits for multimapping
reads, and in the cluster assignment by the R package ``kmeans``. This may results in
variations in results between pipeline runs that cannot be avoided.
