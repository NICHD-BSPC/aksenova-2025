library(dplyr)
library(GenomicFeatures)
library(stringr)
library(rtracklayer)

config <- list(
  'gtf_fn' = snakemake@input[['gtf']],
  'dataSource' = "gencodegenomes",
  'organism' = "Homo sapiens",
  'seq_level_style' = 'UCSC'
)

# Make txdb from gtf
gtf <- rtracklayer::readGFF(config[['gtf_fn']])

txdb <- GenomicFeatures::makeTxDbFromGFF(file = config[['gtf_fn']], 
  dataSource = config[['dataSource']],
  organism = config[['organism']])

# Prepare a genomic ranges object with collapsed exons
flattenedAnnotation <- GenomicFeatures::exonicParts(txdb, linked.to.single.gene.only=TRUE)
names(flattenedAnnotation) <- sprintf("%s:E%0.3d", flattenedAnnotation$gene_id, flattenedAnnotation$exonic_part)
flattenedAnnotation$gene_id <- sprintf("%s:E%0.3d", flattenedAnnotation$gene_id, flattenedAnnotation$exonic_part)

# Expect 'chr' prefix for seqnames (chromosomes) == UCSC. Other option is ensembl
GenomeInfoDb::seqlevelsStyle(flattenedAnnotation) <- config[['seq_level_style']]

# save as gff3 for featurecounts use
gff_fn <- snakemake@output[['exon']]
rtracklayer::export(flattenedAnnotation, gff_fn, format = "GFF3")


# Prepare a genomic ranges object with collapsed introns
flattenedAnnotation_intron <- GenomicFeatures::intronicParts(txdb, linked.to.single.gene.only=TRUE)
names(flattenedAnnotation_intron) <- sprintf("%s:E%0.3d", flattenedAnnotation_intron$gene_id, flattenedAnnotation_intron$intronic_part)
flattenedAnnotation_intron$gene_id <- sprintf("%s:E%0.3d", flattenedAnnotation_intron$gene_id, flattenedAnnotation_intron$intronic_part)

# BUT that returns all possible introns, even the ones that are covered by an alternately spliced exon
# so get the regions in intron GRanges not overlapped by exon GRanges
flattenedAnnotation_intron <- flattenedAnnotation_intron[!flattenedAnnotation_intron %over% flattenedAnnotation,]

# Expect 'chr' prefix for seqnames (chromosomes) == UCSC. Other option is ensembl
GenomeInfoDb::seqlevelsStyle(flattenedAnnotation_intron) <- config[['seq_level_style']]

# save as gff3 for featurecounts use
gff_fn <- snakemake@output[['intron']]
rtracklayer::export(flattenedAnnotation_intron, gff_fn, format = "GFF3")

