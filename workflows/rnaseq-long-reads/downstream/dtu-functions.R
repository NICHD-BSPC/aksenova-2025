prep_sampletable <- function(samps, factors, covariates, method) {
  # Check if the factor columns and covariates are in the samps
  if (!all(factors %in% colnames(samps)) && !all(covariates %in% colnames(samps))) {
    stop("Some columns specified in config$dtu$factors or config$dtu$covariates are not present in the sampletable")
  }

  # Check that there is a single character in factors and a single character in covariates as
  # isoformSwitchAnalyzeR and Fishpond require this.
  if (!length(factors) == 1 && !length(covariates) == 1) {
    stop("Either config$dtu$factors or config$dtu$covariates does not contain a single character element.
         The is required by isoformSwitchAnalyzer and Fishpond")
  }

  # Convert specified columns to factors
  samps[factors] <- lapply(samps[factors], as.factor)
  # Remove fastq file paths as those are no longer needed
  # This makes it easier to inspect the sampletable for DRIMSeq and DEXSeq
  # and makes room for Salmon or Kallisto file paths for the Fishpond sampletable
  samps <- samps[,!names(samps) %in% c('layout', 'orig_filename', 'orig_filename_R2')]

  if (method == 'drim') {
    # DRIMSeq and DEXSeq sampletable prep
    # The column name 'samplename' was for DESeq2,
    # but here we must change that colname to sample_id for DRIMSeq
    if ('samplename' %in% colnames(samps)) {
      samps <- samps %>% dplyr::rename(sample_id = samplename)
      samps <- samps %>% dplyr::select(sample_id, everything())
    }

    # Drimseq requires sample_id rownames for the samps
    rownames(samps) <- samps$sample_id

    return(samps)

  } else if (method =='fish') {
    # Fishpond sampletable prep
    # 'samplename' column name was for DESeq2, must change that columns name to 'names' for fishpond::tximeta()
    if ('samplename' %in% colnames(samps)) {
      samps <- samps %>% dplyr::rename(names = samplename)
      samps <- samps %>% dplyr::select(names, everything())
    }

    # dds_coefs requires sample_id rownames for samps
    rownames(samps) <- samps$names

    return(samps)

  } else if (method == 'switch') {
    # isoformSwitchAnalyzeR sampletable prep
    samps <- samps %>%
      dplyr::select(samplename, all_of(factors), all_of(covariates))
    # isoformSwitchAnalyzeR requires two hardcoded column names and one non-sampleID and non-condition column
    # name to use to regress out unwanted variation.
    colnames(samps) <- c('sampleID', 'condition')
    return(samps)
  }

} # prep_sampletable



drimseq_preflight <- function(cts, txdf) {
  # ---- basic validation ----
  if (!all(rownames(cts) %in% txdf$TXNAME)) {
    stop("Found transcripts in counts matrix not present in txdf$TXNAME")
  }

  # Enforce identical ordering
  txdf <- txdf[match(rownames(cts), txdf$TXNAME), ]
  if (!all(rownames(cts) == txdf$TXNAME)) {
    stop("rownames(cts) and txdf$TXNAME do not match after reordering")
  }

  # ---- enforce DEXSeq-safe counts ----
  cts <- round(cts)
  if (any(cts < 0)) {
    stop("Counts contain negative values")
  }

  # Remove all-zero transcripts
  keep_tx <- rowSums(cts) > 0
  cts <- cts[keep_tx, , drop = FALSE]
  txdf <- txdf[keep_tx, , drop = FALSE]

  # ---- build DRIMSeq / DEXSeq-compatible table ----
  counts <- data.frame(
    gene_id    = as.character(txdf$GENEID),
    feature_id = as.character(txdf$TXNAME),
    cts,
    check.names = FALSE
  )

  # ---- critical: drop genes with <2 features ----
  gene_tab <- table(counts$gene_id)
  keep_genes <- names(gene_tab[gene_tab >= 2])
  counts <- counts[counts$gene_id %in% keep_genes, , drop = FALSE]

  # ---- sanity checks ----
  stopifnot(!anyNA(counts))
  stopifnot(all(table(counts$gene_id) >= 2))

  return(counts)
}

# Returns subset counts matrix containing only samples in sampletable
subset_drim_counts <- function(counts, sampletable) {
  cols <- c('gene_id', 'feature_id', sampletable[,1])
  counts <- counts[,cols]
}

verify_factor_level <- function(factor, level, samps) {
  if (!factor %in% colnames(samps)) {
    stop(paste("The factor", factor, "does not exist in the sample table."))
  }
  if (!level %in% unique(samps[[factor]])) {
    stop(paste("The level", level, "for factor", factor, "does not exist in the sample table."))
  }
}

verify_factor <- function(factor, samps) {
  if (!factor %in% colnames(samps)) {
    stop(paste("The factor", factor, "does not exist in the sample table."))
  }
}

verify_levels <- function(factor, levels, samps) {
  missing_levels <- levels[!levels %in% unique(samps[[factor]])]
  if (length(missing_levels) > 0) {
    stop(paste("The level(s)", paste(missing_levels, collapse=", "), "for factor", factor, "do not exist in the sample table."))
  }
}

verify_set_ref <- function(reflevel, samps) {
  if(length(reflevel) != 3) {
    stop("Each flref must be a character vector of length 3.")
  }
  if (!(reflevel[1] %in% colnames(samps))) {
    stop(paste("The factor specified", reflevel[1], "does not exist in the sample table."))
  }
  if (!(reflevel[2] %in% unique(samps[[reflevel[1]]]))) {
    stop(paste("The level specified", reflevel[2], "does not exist for the factor", reflevel[[1]], "in the sample table."))
  }
  if (!(reflevel[3] %in% unique(samps[[reflevel[1]]]))) {
    stop(paste("The reference level specified", reflevel[3], "is not a current level for the factor", reflevel[[1]], "."))
  }
  samps[[reflevel[1]]] <- relevel(samps[[reflevel[1]]], ref = reflevel[3])
  return(samps)
}

# Get the named numeric contrast vector for treatment and control
# This function supports testing interaction terms and testing
# non interaction terms but not testing for both simultaneously
# Function works with designs of ~Group, ~Group + 0, and ~Sex + Genotype + Sex:Genotype + 0
# and ~Sex + Genotype + Sex:Genotype and more

# flref[1,2] = c(factor, level, reflevel)
dds_coefs <- function(dmds, design, ..., flref1=NULL, flref2=NULL) {

  # Get sampletable and design formula from the DRIMSeq data set object
  samps <- DRIMSeq::samples(dmds)
  if (!("sample_id" %in% colnames(samps))) {
    stop("Sample table must contain a 'sample_id' column.")
  }

  # Check for an interaction term in the design formula and
  interac_term <- grepl(':', deparse(design))

  # Check if the caller has passed flref1 and 2 indicating a test for interaction is requested
  interac_test <- FALSE
  if (!is.null(flref1) && length(flref1) == 3 &&
      !is.null(flref2) && length(flref2) == 3 &&
      interac_term) {
    interac_test <- TRUE
  }

  if (!is.null(flref1) && interac_test) {
    samps <- verify_set_ref(flref1, samps)
  }

  if (!is.null(flref2) && interac_test) {
    samps <- verify_set_ref(flref2, samps)
  }

  # Processing the ... arguments
  dots <- as.list(substitute(list(...)))[-1]
  if (!is.null(dots)) {
      for (i in seq_along(dots)) {
          # Convert the filter criteria expression to a string
          expr_str <- deparse(dots[[i]])

          # Initial check for '==' or '%in%' in the argument without 'samps$'
          if (grepl("^[[:alnum:]_]+\\s*==\\s*['\"].+['\"]$", expr_str)) {
              # Handle '==' condition
              matches <- regmatches(expr_str, regexec("^([[:alnum:]_]+)\\s*==\\s*['\"](.+)['\"]$", expr_str))
              factor <- matches[[1]][2]
              level <- matches[[1]][3]
              verify_factor_level(factor, level, samps)
          } else if (grepl("^[[:alnum:]_]+\\s*%in%\\s*c\\(.+\\)$", expr_str)) {
              # Handle '%in%' condition
              matches <- regmatches(expr_str, regexec("^([[:alnum:]_]+)\\s*%in%\\s*c\\((.+)\\)$", expr_str))
              factor <- matches[[1]][2]
              levelsStr <- matches[[1]][3]
              levels <- strsplit(gsub('[\'\"]', '', levelsStr), ",\\s*")[[1]]
              verify_factor(factor, samps)
              verify_levels(factor, levels, samps)
          } else {
              stop("Unable to parse the filter criteria: ", expr_str, "\nMake sure your filter expression looks like:\n",
                   "    factor == 'level' or like: factor %in% c('level1', 'level2') if you want to combine levels")
          }
      }
  } else {
      stop("To make coefs, you must pass one or more filter criteria to the ... argument in the format: factor == 'level'\n",
           "    or factor %in% c('level1', 'level2') if you want to combine levels")
  }

  # Use wrapper function to filter columns where all rows are 0 since DRIMSeq will call that model 'Not full rank'
  mat <- get_model_matrix(design, samps)
  rownames(mat) <- samps[['sample_id']]

  # Here we create the named vector that will be returned by this function.
  # This method does not handle designs containing interaction terms
  # So the bulk of the rest of the code is implemented to accurately set
  # values for the interaction term when it is to be and is not to be tested.
  # If you need to include both interaction and non interaction terms in your
  # test, you must do so manually.
  columns <- dimnames(mat)[[2]]
  colMeans <- mat %>% as.data.frame() %>%
    tibble::rownames_to_column("sample_id") %>%
    dplyr::inner_join(samps, by = "sample_id") %>%
    dplyr::filter(...) %>%
    dplyr::select(all_of(columns)) %>%
    colMeans

  # Handle interaction term checks and setting
  if (interac_term && interac_test) {
    term <- paste(paste0(unlist(flref1[1:2]), collapse=''),
                  paste0(unlist(flref2[1:2]), collapse=''), sep=':')

    # Check for term or its reverse in colMeans
    if (!(term %in% names(colMeans))) {
      reverse_term <- paste(paste0(unlist(flref2[1:2]), collapse=''),
                            paste0(unlist(flref1[1:2]), collapse=''), sep=':')
      if (reverse_term %in% names(colMeans)) {
        term <- reverse_term
      } else {
        stop('The specified interaction term is not present in the model matrix column names.')
      }
    }
    # Set the interaction term to 1 for testing
    colMeans[term] <- 1
    # Set other terms with 1 to 0 since we are not handling both testing for regular and interaction terms
    # in dmds_coefs. This works since variables that are being regressed out will have values of x : 0 < x < 1
    # as its impossible to regress out a variable with only a single level.
    colMeans[names(colMeans) != term & colMeans == 1] <- 0
  } else {
    # Interac_test = FALSE so set all interaction terms to 0 since we are not testing for interactions
    interaction_idxs <- grep(':', names(colMeans))
    colMeans[interaction_idxs] <- 0
  }
  # if no interaction term in design or no interaction test determined by inclusion of flref1 and 2
  return(colMeans)
}

# Model Matrix will be subset to contain only the rows (samples) in samps
get_model_matrix <- function(design, samps) {
  mat <- model.matrix(design, samps)
  mat <- mat[,apply(mat, 2, function(x) !all(x == 0))]
}

replace_nas <- function(x) ifelse(is.na(x), 1, x)

make_dmds <- function(design_data, bp_param=NULL) {
  samps <- purrr::pluck(design_data, 'sampletable')
  counts <- purrr::pluck(design_data, 'counts')
  design <- purrr::pluck(design_data, 'design')
  subset_counts <- purrr::pluck(design_data, 'subset_counts', .default=FALSE)
  apply_filters <- purrr::pluck(design_data, 'apply_filters', .default=TRUE)

  # We must drop unused levels from the sampletable
  samps <- droplevels(samps)

  if (subset_counts) {
    counts <- subset_drim_counts(counts, samps)
  }

  # are filtered. If those columns are not removed from the mm the 'Design matrix not of full rank' error will ocurr
  design <- get_model_matrix(design, samps)


  d <- dmDSdata(counts=as.data.frame(counts), samples=samps)

  # Optionally apply filters
  if (apply_filters) {
    # Apply filters that improve DRIMSeq performance according to fig. 10 https://f1000research.com/articles/7-952
    # NOTE: DEXSeq will use DRIMSeq data set objects for counts and sampletables
    # Get n, number of samples
    n <- nrow(samps)
    # Get n.small, number of samples in the smallet Group
    n.small <- min(table(samps$Group))
    # We can't perform differential testing if the smallest group doesn't have at least 2 samples in it.
    stopifnot(n.small > 1)
    d <- dmFilter(d,
                  min_samps_feature_expr=n.small, min_feature_expr=10,
                  min_samps_feature_prop=n.small, min_feature_prop=0.1,
                  min_samps_gene_expr=n, min_gene_expr=10
                  )
  }
  d <- dmPrecision(d, design=design, prec_subset=1, BPPARAM=bp_param)
  d <- dmFit(d, design=design, BPPARAM=bp_param)
}

make_drim_results <- function(dmds_name, label, contrast, bp_param=NULL) {
  # Use dmds_name to get dmds object from dds_list$drim
  dmds <- dds_list$drim[[dmds_name]]
  # Perform test for DTU
  dmds <- dmTest(dmds, contrast=contrast, BPPARAM=bp_param)
  # Return both gene level results
  res <- DRIMSeq::results(dmds)
  # Replace NAs with 1s in gene level p-values
  res$pvalue <- replace_nas(res$pvalue)
  res$adj_pvalue <- replace_nas(res$adj_pvalue)
  txres <- DRIMSeq::results(dmds, level = 'feature')
  # Replace NAs with 1s in transcript level p-values
  txres$pvalue <- replace_nas(txres$pvalue)
  txres$adj_pvalue <- replace_nas(txres$adj_pvalue)
  # Save results in a list and perform post-hoc filtering on the standard deviation
  # in proportions as per https://f1000research.com/articles/7-952/v3
  # for the transcript level DRIMSeq results, pre-stageR adjustment
  results <- list(res = res, txres = txres, dds = dmds_name, label = label, dmtest = dmds)
  results <- sd_filter(results)
  # Use stageR to achieve better control of OFDR
  results <- stageR(results, method='drim')
  return(results)
}

stageR <- function(results, method) {
  # We need a conditional check for 'drim' or 'dex' since DEXSeq reports adjusted pvalues at the gene level
  # and DRIMSeq reports both adjusted and unadjusted pvalues at the gene level. The authors of
  # https://f1000research.com/articles/7-952 suggest using the adjusted pvalue for 'pScreen' for DEXSeq
  # and the unadjusted pvalue for 'pscreen' for DRIMSeq
  if (method == 'drim') {
    pScreen <- results$res$pvalue
    names(pScreen) <- results$res$gene_id
    # Make a one column matrix of the confirmation pvalues
    pConfirmation <- matrix(results$txres$pvalue, ncol=1)
    dimnames(pConfirmation) <- list(results$txres$feature_id, 'transcript')
    # Make two column data.frame with version stripped tx and gene ids
    tx2gene <- results$txres[,c('feature_id', 'gene_id')]
    stageRObj <- stageRTx(pScreen=pScreen, pConfirmation=pConfirmation,
                          pScreenAdjusted=FALSE, tx2gene=tx2gene)
    stageRObj <- stageWiseAdjustment(stageRObj, method="dtu", alpha=alpha)
    suppressWarnings({
      drimStageR <- getAdjustedPValues(stageRObj, order=FALSE,
                                      onlySignificantGenes=TRUE)
    })

    # If no significant features were found, return a NULL results object
    if (is.null(drimStageR)) {
      return(list(res = NULL, txres = NULL, dds = results$dds, label = results$label, dmtest = results$dmtest))
    } else {
      # Replace DRIMSeq results with stageR adjusted DRIMSeq results
      results <- swap_stager(drimStageR, results)
    }

    return(results)

  } else if (method == 'dex') {
    pScreen <- results$res$adj_pvalue
    names(pScreen) <- results$res$gene_id
    pConfirmation <- matrix(results$txres$pvalue, ncol=1)
    dimnames(pConfirmation) <- list(results$txres$feature_id, 'transcript')
    tx2gene <- results$txres[,c('feature_id', 'gene_id')]
    stageRObj <- stageRTx(pScreen=pScreen, pConfirmation=pConfirmation,
                          pScreenAdjusted=TRUE, tx2gene=tx2gene)
    stageRObj <- stageWiseAdjustment(stageRObj, method="dtu", alpha=alpha)
    suppressWarnings({
      dexStageR <- getAdjustedPValues(stageRObj, order=FALSE,
                                     onlySignificantGenes=TRUE)
    })

    # If no significant features were found, return a NULL results object
    if (is.null(dexStageR)) {
      return(list(res = NULL, txres = NULL, dds = results$dds, label = results$label, dmtest = results$dmtest))
    } else {
      # Replace DEXSeq results with stageR adjusted DEXSeq results
      results <- swap_stager(dexStageR, results)
    }

    return(results)
  }
}

swap_stager <- function(stager, results) {
  # Now that we have fresh results from stageR, we need to use those to replace the method's results
  # to improve control of OFDR as described in https://f1000research.com/articles/7-952/v3

  # Save a copy of the stageR results to use to replace tx level results from DRIMSeq or DEXSeq
  new_res <- stager
  # Replace gene level results with stageR adjusted gene level results
  new_res <- new_res %>%
    dplyr::select(geneID, gene) %>%
    dplyr::rename(gene_id = geneID, adj_pvalue = gene) %>%
    unique()
  results$res <- new_res

  # Replace tx level sults with stageR adjusted results
  stager <- stager %>%
    dplyr::select(geneID, txID, transcript) %>%
    dplyr::rename(gene_id = geneID, feature_id = txID, adj_pvalue = transcript)
  results$txres <- stager
  return(results)
}

# Here we perform post-hoc filtering on the standard deviation in proportions as per https://f1000research.com/articles/7-952/v3
sd_filter <- function(res) {
  # Get tx level res ready for filtering
  res.txp.filt <- res$txres
  dmtest <- res$dmtest
  # Filtering function
  smallProportionSD <- function(dmtest, filter=0.1) {
    cts <- as.matrix(subset(counts(dmtest), select=-c(gene_id, feature_id)))
    gene.cts <- rowsum(cts, counts(dmtest)$gene_id)
    total.cts <- gene.cts[match(counts(dmtest)$gene_id, rownames(gene.cts)),]
    props <- cts/total.cts
    propSD <- sqrt(rowVars(props))
    propSD < filter
  }

  # Perform filtering by setting the pvalue and adj_pvalue to 1 for transcripts with
  # standard deviations of proportions of < 0.1
  filt <- smallProportionSD(dmtest)
  res.txp.filt$pvalue[filt] <- 1
  res.txp.filt$adj_pvalue[filt] <- 1

  # Replace txres with filtered txres
  res$txres <- res.txp.filt
  return(res)
}

# ------------------------ DEXSeq Functions --------------------- #
# Load data from DRIMseq dataset object, dmDSData, for the first contrast
# We only have a single contrast for DEXSeq because DEXSeq uses LRT which
# tests for dtu across all possible combinations of factors and their levels
# that are included in the sampletable and tested in the full design vs reduced design
make_dxds <- function(design_data, bp_param = NULL) {
  dmds   <- purrr::pluck(design_data, "matching_dmds")
  design <- purrr::pluck(design_data, "design")

  dmtest <- res_list$drim[[dmds]]$dmtest

  # Extract full DRIMSeq counts table once
  cts <- as.data.frame(counts(dmtest))

  # Sanity checks
  stopifnot(
    all(c("feature_id", "gene_id") %in% colnames(cts)),
    nrow(cts) > 0
  )

  # Split metadata vs numeric counts
  feature_id <- cts$feature_id
  gene_id    <- cts$gene_id
  count.data <- round(as.matrix(cts[, -(1:2)]))

  # Ensure dimensions match
  stopifnot(
    nrow(count.data) == length(feature_id),
    nrow(count.data) == length(gene_id)
  )

  sample.data <- DRIMSeq::samples(dmtest)


  # Ensure exact ordering if your GRanges has matching names or metadata IDs
  matched_gr <- exon_rows[match(cts$feature_id, exon_rows$transcript_id)]

  dxd <- DEXSeq::DEXSeqDataSet(
    countData = count.data,
    sampleData = sample.data,
    design = design,
    featureID = feature_id,
    groupID = gene_id,
    featureRanges = matched_gr
  )

  dxd <- DEXSeq::estimateSizeFactors(dxd)
  dxd <- DEXSeq::estimateDispersions(dxd)

  dxd
}


make_dex_results <- function(dxds_name, label, reducedModel, bp_param=NULL) {
  dxd <- dds_list$dex[[dxds_name]]
  dxd <- DEXSeq::testForDEU(dxd, reducedModel=reducedModel)
  dxr <- DEXSeq::DEXSeqResults(dxd, independentFilter=FALSE)
  dxr.obj <- dxr
  qval <- DEXSeq::perGeneQValue(dxr)
  dxr.g <- data.frame(gene=names(qval), qval)
  dxr.g$qval <- replace_nas(dxr.g$qval)
  # Make columns common to all methods results
  dxr.g <- dxr.g %>%
    dplyr::rename(adj_pvalue = qval, gene_id = gene)
  columns <- c('featureID', 'groupID','pvalue', 'padj')
  dxr <- as.data.frame(dxr[,columns])
  dxr$pvalue <- replace_nas(dxr$pvalue)
  dxr$padj <- replace_nas(dxr$padj)
  dxr <- dxr %>%
    dplyr::rename(gene_id = groupID, feature_id = featureID, adj_pvalue = padj)
  results <- list(res = dxr.g, txres = dxr, dds = dxds_name, label = label, dmtest = res_list$drim[[dxds_name]]$dmtest, dxrobj = dxr.obj)
  # Use stageR to achieve better control of OFDR
  results <- stageR(results, method='dex')
  return(results)
}


# Function for getting fishpond counts prepared for dmtest object @counts slot that hosts a
# matrixList or a list of counts matrices for each gene and its transcripts
prepareCountsForDmtest <- function(counts) {
  counts <- rownames.first.col(counts, 'transcript_id')
  txs_in_counts <- ids_fasta[ids_fasta$transcript_id %in% counts$transcript_id,]
  # Make a list where genes are names and values are txs
  geneToTranscriptMap <- split(txs_in_counts$transcript_id, txs_in_counts$gene_id)
  newCountsList <- list()
  for (gene in unique(txs_in_counts$gene_id)) {
    # Find rows corresponding to the current gene
    rowsForGene <- geneToTranscriptMap[[gene]]
    # Subset the counts matrix for these rows
    geneCounts <- counts[counts$transcript_id %in% rowsForGene, ]
    # Add to the list of counts for each gene
    newCountsList[[gene]] <- geneCounts
  }
  # Concatenate all matrices into one big matrix
  all_counts <- do.call(rbind, newCountsList)
  # Rbind concatenated gene_ids (list names) with rownames of newCountsList element dataframes, lets undo that
  rownames(all_counts) <- all_counts$transcript_id
  row_partitions <- lapply(newCountsList, nrow)

  all_counts <- all_counts[, -which(names(all_counts) == "transcript_id")]

  # Prepare partitioning information similar to the original dmtest 'partitioning' slot
  partitioning <- vector("list", length(newCountsList))
  names(partitioning) <- names(newCountsList)
  cumulative_rows <- cumsum(c(0, unlist(row_partitions)))

  for(i in seq_along(partitioning)) {
    partitioning[[i]] <- (cumulative_rows[i] + 1):cumulative_rows[i + 1]
  }
  all_counts <- as.matrix(all_counts)
  newMatrixList <- new("MatrixList",
                       unlistData = all_counts,
                       partitioning = partitioning)
  return(newMatrixList)
}

# 'props' is a matrix of proportions with rownames as transcript_ids
prepareProportionsForDmtest <- function(props) {

  props_df <- as.data.frame(props)
  props_df$transcript_id <- rownames(props)

  # Use the ids_fasta dataframe to map transcripts to genes
  txs_in_props <- ids_fasta[ids_fasta$transcript_id %in% rownames(props),]

  # Make a list where genes are names and values are transcript proportions
  geneToTranscriptMap <- split(txs_in_props$transcript_id, txs_in_props$gene_id)
  newPropsList <- list()

  for (gene in unique(txs_in_props$gene_id)) {
      # Find rows corresponding to the current gene
      rowsForGene <- geneToTranscriptMap[[gene]]
      # Subset the proportions matrix for these rows
      geneProps <- props_df[props_df$transcript_id %in% rowsForGene, ]
      # Add to the list of proportions for each gene
      newPropsList[[gene]] <- geneProps
  }

  # Concatenate all dataframes into one big matrix
  all_props <- do.call(rbind, newPropsList)
  rownames(all_props) <- all_props$transcript_id

  # Remove 'transcript_id' column as it's now redundant with row names
  all_props <- all_props[, -which(names(all_props) == "transcript_id")]

  # Convert to matrix
  all_props_matrix <- as.matrix(all_props)
  rownames(all_props_matrix) <- rownames(all_props) # Ensure row names are transcript IDs

  # Prepare partitioning information similar to what you've done with counts
  partitioning <- vector("list", length(newPropsList))
  names(partitioning) <- names(newPropsList)
  row_partitions <- lapply(newPropsList, nrow)
  cumulative_rows <- cumsum(c(0, unlist(row_partitions)))

  for(i in seq_along(partitioning)) {
      partitioning[[i]] <- (cumulative_rows[i] + 1):cumulative_rows[i + 1]
  }

  # Create the MatrixList object
  newMatrixList <- new("MatrixList",
                       unlistData = all_props_matrix,
                       partitioning = partitioning)
  return(newMatrixList)
}

attach_symbol_dmtest <- function(res_list, method, label, txdf) {
  # Attach symbol to all tx level results
  # To do so we join txdf with the results and then extract back out the original columns plus symbol
  # ---------------- Add symbol to txres -------------- #
  txdf_temp_tx <- txdf[,c('feature_id','symbol')]
  orig_cols_and_symbol <- colnames(res_list[[method]][[label]]$txres)
  orig_cols_and_symbol <- c(orig_cols_and_symbol, 'symbol')
  joined_df <- res_list[[method]][[label]]$txres %>%
                 dplyr::full_join(txdf_temp_tx, by='feature_id')
  res_list[[method]][[label]]$txres <- joined_df[,orig_cols_and_symbol]
  # --------------------------------------------------- #

  # ------------------ Add symbol to res -------------- #
  txdf_temp_gene <- txdf[,c('gene_id','symbol')]
  txdf_temp_gene <- txdf_temp_gene[!duplicated(txdf_temp_gene$gene_id), ]
  orig_cols_and_symbol <- colnames(res_list[[method]][[label]]$res)
  orig_cols_and_symbol <- c(orig_cols_and_symbol, 'symbol')
  joined_df <- res_list[[method]][[label]]$res %>%
                 dplyr::full_join(txdf_temp_gene, by='gene_id')
  res_list[[method]][[label]]$res <- joined_df[,orig_cols_and_symbol]
  # --------------------------------------------------- #

  # Add gene_id rownames to drimresults because they are missing here for some reason and are needed downstream
  rownames(res_list[[method]][[label]]$res) <- res_list[[method]][[label]]$res$gene_id

  # replace_nas so they dont appear in upset plot or plotted proportions
  res_list[[method]][[label]]$txres$adj_pvalue <- replace_nas(res_list[[method]][[label]]$txres$adj_pvalue)
  res_list[[method]][[label]]$res$adj_pvalue <- replace_nas(res_list[[method]][[label]]$res$adj_pvalue)
  if (method %in% c('dex', 'fishpond')) {
    # Here we make a drimseq dmdstest object using dexseq and then fishpond results. This way,
    # we can use drimseq plotting functions on dexseq and fishpond results. Remember, dexseq results
    # were generated using drimseq counts and sample data for the same contrasts. Therefore,
    # all the data is the same except for the pvals and padjs in the results since dexseq uses nbinomLRT
    # and fishpond uses swish instead of drimseqs drichilet multinomial test
    drim_dmtest <- res_list$drim[[label]]$dmtest
    method_dmtest <- new("dmDStest", drim_dmtest)
    method_dmtest@results_gene <- res_list[[method]][[label]]$res
    method_dmtest@results_feature <- res_list[[method]][[label]]$txres
    if (method == 'fishpond') {
      # Get fishpond results counts and insert them in method_dmtest@counts so we
      # can use drimseqs plotProportions to plot all methods results
      counts <- assay(raw_results[[label]], "counts")
      method_dmtest@counts <- prepareCountsForDmtest(counts)
      props <- slot(raw_results[[label]]@assays, 'data')$isoProp
      method_dmtest@fit_full <- prepareProportionsForDmtest(props)
    }
    res_list[[method]][[label]]$dmtest <- method_dmtest
  }
  return(res_list[[method]][[label]])
} # attach_symbol_dmtest

get_sig <- function(x) {
  idx_tx <- x$txres$adj_pvalue < alpha & !is.na(x$txres$adj_pvalue)
  idx_gene <- x$res$adj_pvalue < alpha & !is.na(x$res$adj_pvalue)
  txs <- x$txres$feature_id[idx_tx]
  genes <- x$res$gene_id[idx_gene]
  list(genes=genes, transcripts=txs)
}

print_upset <- function(res_list) {
  dir.name <- '.'
  dir.create(file.path(dir.name, 'upset_plots'), showWarnings=FALSE)

  drimseq.siglist <- lapply(res_list$drim, get_sig)
  dexseq.siglist <- lapply(res_list$dex, get_sig)

  # Iterate over of the siglists names since they are aligned
  # 'label' corresponds to a contrast i.e., 'Homo_v_WT_subset'
  for (label in names(drimseq.siglist)) {
    mdcat('### ', label, ' {.tabset}')
    for (level in c('transcripts', 'genes')) {
      mdcat('#### ', level)
      # Extracting level elements and creating a named list
      if (level == 'genes') {
        level_lists <- list(
          drimseq = unlist(drimseq.siglist[[label]][[level]]),
          dexseq = unlist(dexseq.siglist[[label]][[level]])
        )
      } else if (level == 'transcripts') {
        level_lists <- list(
          drimseq = unlist(drimseq.siglist[[label]][[level]]),
          dexseq = unlist(dexseq.siglist[[label]][[level]])
        )
      }
      if (length(level_lists) > 1) {
      # Create a combined data frame for UpSet plot
      combined_df <- fromList.with.names(level_lists)
      # Plotting
      print(upset(combined_df, sets = names(level_lists)))

      # Export upset data
      outfile <- file.path(dir.name, 'upset_plots', paste0(label, '_', level, '.tsv'))
      export_df <- rownames.first.col(combined_df, 'transcript_ids')
      write.table(export_df, file=outfile, sep='\t', row.names=FALSE)
      mdcat('- [', outfile, ']', '(', outfile, ')')
      pdf.file <- file.path(dir.name, 'upset_plots', paste0(label, '_', level, '.pdf'))
      dev.copy(pdf, file=pdf.file)
      dev.off()
      mdcat('- [', pdf.file, ']', '(', pdf.file, ')')
      } else {
      mdcat('not enough contrasts with significantly changed genes')
      }
    } # For level
  } # For label
} # print_upset


build_results_tabs <- function(res_list, sample_groups,
                               group_variable, alpha, plot_n_genes #, condition_list
                               ) {

  sig_gene_df_list <- list()

  for (method in names(res_list)) {

    sig_gene_df_list[[method]] <- list()
    mdcat("## ", method, " {#", "method", method, " .tabset}")

    mdcat('Corresponding Excel file: [', method, '_dtu.xlsx](', method, '_dtu.xlsx)')

    for (label in names(res_list[[method]])) {

      mdcat("### ", label, " {#", "method", method, "contrast", label, " .tabset}")

      if (method %in% c("drim", "dex")) {

        res <- res_list[[method]][[label]]$res
        #                              gene_id  adj_pvalue   symbol
        #ENSG00000175756.13 ENSG00000175756.13 0.008677514 AURKAIP1
        #ENSG00000158747.14 ENSG00000158747.14 0.087771191     NBL1
        #ENSG00000121774.17 ENSG00000121774.17 0.001364944  KHDRBS1
        #ENSG00000117419.14 ENSG00000117419.14 0.008677514     ERI3
        #ENSG00000115758.12 ENSG00000115758.12 0.008677514     ODC1
        #ENSG00000138032.20 ENSG00000138032.20 0.009521119    PPM1B
        # dim 42240 3

        txres <- res_list[[method]][[label]]$txres
        #             gene_id         feature_id   adj_pvalue   symbol
        #1 ENSG00000175756.13  ENST00000338370.7 1.0000000000 AURKAIP1
        #2 ENSG00000175756.13  ENST00000338338.9 0.0006682166 AURKAIP1
        #3 ENSG00000175756.13  ENST00000378853.3 1.0000000000 AURKAIP1
        #4 ENSG00000158747.14  ENST00000375136.7 0.0000000000     NBL1
        #5 ENSG00000158747.14    TALONT000463076 0.0000000000     NBL1
        #6 ENSG00000121774.17 ENST00000327300.11 0.0000000000  KHDRBS1
        # dim 1080601       3

        proportions <- res_list[[method]][[label]]$dmtest@fit_full
        #numeric MatrixList of length 6 
        #$ENSG00000188976.10
        #matrixarray with 2 rows and 6 columns
        #                         DLD_Ctrl_1        DLD_Ctrl_2 ...      DLD_IAA_4h_2
        #ENST00000327044.6 0.686198800396096 0.686198800396096 ... 0.683282121141257
        #TALONT000207175   0.313801199603904 0.313801199603904 ... 0.316717878858743
        #                       DLD_IAA_4h_3
        #ENST00000327044.6 0.683282121141257
        #TALONT000207175   0.316717878858743
        #
        #$ENSG00000169972.11
        #matrixarray with 3 rows and 6 columns
        #                         DLD_Ctrl_1        DLD_Ctrl_2 ...      DLD_IAA_4h_2
        #ENST00000379031.9 0.598499949338557 0.598499949338557 ... 0.754744029686976
        #TALONT000227921   0.108203423297945 0.108203423297945 ... 0.120616820861234
        #TALONT000227996   0.293296627363498 0.293296627363498 ...  0.12463914945179
        #                       DLD_IAA_4h_3
        #ENST00000379031.9 0.754744029686976
        #TALONT000227921   0.120616820861234
        #TALONT000227996    0.12463914945179
        # dim 5835 6, length (genes nb 2455)

        expression <- mean_expression(res_list[[method]][[label]]$dmtest)
        #gene_id mean_expression
        #1 ENSG00000188976.10       533.16667
        #2 ENSG00000169972.11        70.50000
        #3 ENSG00000127054.20        71.50000
        #4 ENSG00000175756.13       114.83333
        #5 ENSG00000221978.11        95.83333
        #6  ENSG00000224870.6        51.16667
        # dim 2455 2

        precision <- genewise_precision(res_list[[method]][[label]]$dmtest)
        #gene_id genewise_precision
        #1 ENSG00000188976.10          256.75959
        #2 ENSG00000169972.11          117.11028
        #3 ENSG00000127054.20           45.16082
        #4 ENSG00000175756.13          174.92300
        #5 ENSG00000221978.11          250.97349
        #6  ENSG00000224870.6           91.25704
        # dim 2455 2

        if (label %in% names(sample_groups)) {
          group1 <- sample_groups[[label]]$group1
          group2 <- sample_groups[[label]]$group2
        } else {
          stop(paste0("your sample_groups list has a name that is not in names(res_list[[", method, "]])"))
        }

        # Filter significant genes at gene level
        sig_genes <- dplyr::filter(res, adj_pvalue < alpha & !is.na(adj_pvalue))

        # Calculate the difference in proportions for each significant gene
        gene_ids_in_proportions <- names(proportions)

        # And store them in the prop_diffs list
        prop_diffs <- list()

        for (gene_id in res$gene_id) {

          if (gene_id %in% gene_ids_in_proportions) {

            gene_proportions <- as.matrix(proportions[[gene_id]])
            proportions_group1 <- gene_proportions[, group1]
            proportions_group2 <- gene_proportions[, group2]
            avg_group1 <- rowMeans(proportions_group1, na.rm = TRUE)
            avg_group2 <- rowMeans(proportions_group2, na.rm = TRUE)
            diff_avg_proportions <- abs(avg_group2 - avg_group1)

            significant_transcripts <- names(diff_avg_proportions)
            significant_diffs <- diff_avg_proportions

            if (length(significant_transcripts) > 0) {
              prop_diffs[[gene_id]] <- data.frame(
                gene_id = rep(gene_id, length(significant_transcripts)),
                id = significant_transcripts,
                prop_diff = significant_diffs,
                stringsAsFactors = FALSE
              )
              prop_diffs[[gene_id]] <- cbind(
                prop_diffs[[gene_id]],
                gene_proportions[rownames(prop_diffs[[gene_id]]), ]
              )
            } # if there are significant transcripts
          } # if the significant gene_id has a proportion from names(proportions)

        } # for each sig_gene_id

        # Prepare an unnested prop_diffs df to join into one big df
        prop_diffs_df <- tibble::enframe(prop_diffs, name = "gene_id", value = "transcript")
        prop_diffs_df <- prop_diffs_df %>%
          tidyr::unnest(transcript, names_sep = "_")
        prop_diffs_df <- as.data.frame(prop_diffs_df)
        prop_diffs_df$transcript_gene_id <- NULL

        # Get tx level stageR adjusted pvalues for inclusion in the results DT
        # the adj_pvalue column will need a new name to join with sig_genes
        txres$tx_adj_pvalue <- txres$adj_pvalue
        txres$adj_pvalue <- NULL
        txres$transcript_id <- txres$feature_id
        txres$feature_id <- NULL
        txres <- txres[, c("gene_id", "transcript_id", "tx_adj_pvalue")]

        res$gene_adj_pvalue <- res$adj_pvalue
        res$adj_pvalue <- NULL
        res <- res[, c("gene_id", "symbol", "gene_adj_pvalue")]

        precision$gene_precision <- precision$genewise_precision
        precision$genewise_precision <- NULL

        # Prepare the dataframe including expressions, transcript prop diff, gene and tx adjpvals
        res_df <- res %>%
          dplyr::left_join(expression, by = "gene_id") %>%
          dplyr::left_join(precision, by = "gene_id") %>%
          dplyr::left_join(txres, by = "gene_id") %>%
          dplyr::left_join(prop_diffs_df, by = c("gene_id", "transcript_id"))

        # Arrange results df
        sig_gene_order <- as.data.frame(dplyr::arrange(res_df, desc(res_df$transcript_prop_diff)))
        sig_gene_order <- unique(sig_gene_order$gene_id)

        res_df <- res_df %>%
          dplyr::arrange(gene_id, desc(transcript_prop_diff)) %>% # arrange via tx_prop_diff
          dplyr::arrange(factor(gene_id, levels = sig_gene_order)) %>% # group like genes
          as.data.frame()

        # Select up to the top plot_n_genes genes
        top_genes <- unique(res_df$gene_id)
        top_genes <- head(top_genes, n = min(plot_n_genes, length(top_genes)))

        if (length(top_genes) == 0) {
          mdcat("No genes show evidence of DTU")
          next
        }

        # Print with max proportion diffs ordered datatable
        num_cols <- names(res_df)[sapply(res_df, is.numeric)]
        subchunkify(
          DT::datatable(
            res_df %>% filter(gene_id %in% sig_genes$gene_id)) %>%
            formatSignif(columns = num_cols, digits = 3), label
        )

        # Save sig genes df list for exportExcel
        sig_gene_df_list[[method]][[label]] <- res_df

        # Visualization and further processing
        for (gene_id in top_genes) {

          gene_info <- res[res$gene_id == gene_id, ]
          symbol <- gene_info$symbol

          # IMPORTANT: force unique ids for nested gene tabs to prevent collisions across methods/contrasts
          mdcat("#### ", symbol, " {#", "gene", method, label, gene_id, "}")

          dmtest <- res_list[[method]][[label]]$dmtest

          p <- ribbonplot(dmtest, gene_id, group_variable, symbol)
          p <- p + ggplot2::labs(title = symbol)

          if (!is.null(p)) {
            mdcat("##### Ribbon plot")
            print(p)
          } else {
            mdcat("- Calculated transcript proportion differences are all NA's! Ribbonplot turned off\n")
          }

          mdcat("##### Bar plot")
          p <- plotProportions(dmtest, gene_id, group_variable, "barplot")
          p <- p + ggplot2::labs(title = symbol)
          print(p)

          mdcat("##### Gene structure")
          # plot the transcripts using the talon GTF, but column called gene_id so need to change the variable name
          # color the significant transcripts
          gene_target <- gene_id
          sig_transcripts <- rownames(proportions[[gene_target]])

          exons <- as.data.frame(gr) %>%
            filter(gene_id == gene_target) %>%
            filter(type == 'exon') %>%
            mutate(
              tx_group = ifelse(transcript_id %in% sig_transcripts, "Tested", "Under testing threshold")
            )

          p <- ggplot(exons %>% filter(tx_group == 'Tested'),
              aes(xstart = start, xend = end, y = transcript_id, fill=tx_group)) +
            geom_range(height = 0.75) +
            geom_intron(data = to_intron(exons %>% filter(tx_group == 'Tested'), "transcript_id"),
              aes(strand = strand), 
              arrow = grid::arrow(ends = "last", length = grid::unit(0.04, "inches") # Default is 0.1 inches
            )) +
            scale_fill_manual(values = c("Tested" = "#E64B35", "Under testing threshold" = "grey75"), name = "Diff. usage") +
            theme_classic() +
            labs(x = "Genomic Position", y = "Transcript")
          print(p)

          p <- ggplot(exons, aes(xstart = start, xend = end, y = transcript_id, fill=tx_group)) +
            geom_range(height = 0.75) +
            geom_intron(data = to_intron(exons, "transcript_id"), aes(strand = strand), 
              arrow = grid::arrow(ends = "last", length = grid::unit(0.04, "inches") # Default is 0.1 inches
            )) +
            scale_fill_manual(values = c("Tested" = "#E64B35", "Under testing threshold" = "grey75"), name = "Diff. usage") +
            theme_classic() +
            labs(x = "Genomic Position", y = "Transcript")
          print(p)

        } # for gene_id in top genes

      } else if (method == "drim_n_dex") {

        # Build a unique results table for the intersection of methods (fishpond/rmats removed)
        intersection_df <- res_list$drim_n_dex[[label]]

        if (is.null(intersection_df) || nrow(intersection_df) == 0 || length(intersection_df$gene_id) == 0) {
          mdcat(paste("No genes found in the intersection of Drimseq and Dexseq for:", label))
          next
        }

        # Print intersection_df
        subchunkify(sig_gene_intersection_datatable(intersection_df), label)

        # Save sig genes df list for exportExcel
        sig_gene_df_list[[method]][[label]] <- intersection_df

        # Make plots (use DRIMSeq as representative model)
        dmtest <- res_list$drim[[label]]$dmtest

        top_genes <- head(unique(intersection_df$gene_id), n = min(plot_n_genes, length(unique(intersection_df$gene_id))))

        for (gene_id in top_genes) {

          gene_info <- intersection_df[intersection_df$gene_id == gene_id, , drop = FALSE]
          symbol <- gene_info$symbol[1]

          # IMPORTANT: force unique ids for nested gene tabs to prevent collisions across methods/contrasts
          mdcat("#### ", symbol, " {#", "gene", method, label, gene_id, "}")

          p <- ribbonplot(dmtest, gene_id, group_variable, symbol)
          p <- p + ggplot2::labs(title = symbol)

          if (!is.null(p)) {
            mdcat("##### Ribbon plot")
            print(p)
          } else {
            mdcat("- Calculated transcript proportion differences are all NA's! Ribbonplot turned off\n")
          }

        } # for gene_id in top genes

      } # if method == drim_n_dex

    } # for each contrast (label)

  } # for each method

  return(sig_gene_df_list)

} 



exportExcel <- function(sig_gene_df_list) {
  # Loop through each method in the list
  for (method in names(sig_gene_df_list)) {
    wb <- createWorkbook()
    # Loop through each label for the current method
    for (label in names(sig_gene_df_list[[method]])) {
      sig_gene_df <- sig_gene_df_list[[method]][[label]]
      addWorksheet(wb, label)
      writeData(wb, label, sig_gene_df)
    }
    filename <- paste0(method, "_dtu", ".xlsx")
    saveWorkbook(wb, filename, overwrite = TRUE)
    # Print link
    mdcat('- [', filename, ']', '(', filename, ')')
  }
}


sig_gene_intersection_datatable <- function(df) {
  df <- df[,c('symbol','drim_adj_pvalue','dex_adj_pvalue')]
  colnames(df) <- c('Symbol', 'Drimseq Adj P-val', 'Dexseq Adj P-val')
  sketch <- htmltools::withTags(table(
    class = 'display',
    thead(
      tr(
        th('Symbol'), th('Drimseq Adj P-val'), th('Dexseq Adj P-val')
      ) # tr
    ) # thead
  )) # table

  # Create the datatable with custom formatting
  datatable <- DT::datatable(df,
                container = sketch,
                rownames = FALSE,
                selection = 'none',
                options = list(autoWidth = TRUE,
                               columnDefs = list(list(className = 'dt-center', targets = 0:(ncol(df)-1))))
  ) %>%
    DT::formatStyle(columns = c('Symbol', 'Dexseq Adj P-val'), `font-weight` = 'bold') %>%
    DT::formatStyle(columns = c('Symbol', 'Drimseq Adj P-val', 'Dexseq Adj P-val'),
      `border-right` = 'solid 1px') %>%
    DT::formatSignif(columns = c('Drimseq Adj P-val', 'Dexseq Adj P-val'), digits = 3)
  return(datatable)
}

subchunkify <- function(g, name, fig_height=8, fig_width=12) {
  g_deparsed <- paste0(deparse(function() {g}), collapse = '')
  sub_chunk <- paste0("`","``{r subchunk_", name,
                      ", fig.height=", fig_height,
                      ", fig.width=", fig_width,
                      " , echo=FALSE}",
                      "\n(", g_deparsed, ")()", "\n`", "``")
  cat(knitr::knit(text = knitr::knit_expand(text = sub_chunk), quiet = TRUE))
}

# this is the ribbonplot code from DRIMSeq
dm_plotProportions_ribbonplot <- function(prop_fit,
                                          main = NULL, feature_colors){

  prop_fit_order <- prop_fit[order(prop_fit$feature_id, decreasing = TRUE), ]
  prop_fit_order <- prop_fit_order[order(prop_fit_order$group), ]
  breaks <- unique(prop_fit_order$feature_id)
  width  <- 0.5

  ## Get ribbons
  gr <- list()

  for (i in 1:(nlevels(prop_fit$group) - 1)){
    # i = 1

    prop_fit_ribbon <-
      prop_fit_order[prop_fit_order$group %in%
                       levels(prop_fit_order$group )[c(i, i+1)], ]

    prop_fit_ribbon$group <- factor(prop_fit_ribbon$group)
    prop_fit_ribbon$cumsum <-
      matrix(t(aggregate(prop_fit_ribbon[,"proportion"],
                         by = list(group = prop_fit_ribbon$group), cumsum)[, -1]),
             ncol = 1)
    prop_fit_ribbon$offset <-
      c(width/2, -width/2)[as.numeric(prop_fit_ribbon$group)]
    prop_fit_ribbon$xid <- i - 1
    prop_fit_ribbon$x <- as.numeric(prop_fit_ribbon$group) +
      prop_fit_ribbon$offset + prop_fit_ribbon$xid
    prop_fit_ribbon$ymin <- prop_fit_ribbon$cumsum -
      prop_fit_ribbon$proportion
    prop_fit_ribbon$ymax <- prop_fit_ribbon$cumsum

    gr[[i]] <- geom_ribbon(data = prop_fit_ribbon,
                           aes_string(x = "x", ymin = "ymin", ymax = "ymax",
                                      group = "feature_id", fill = "feature_id"),
                           alpha = 0.3)

  }

  ## Plotting
  ggp <- ggplot() +
    geom_bar(data = prop_fit_order,
             aes_string(x = "group", y = "proportion", fill = "feature_id"),
             stat = "identity", width = width, position="stack") + gr +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5),
          axis.text=element_text(size=16),
          axis.title=element_text(size=14, face="bold"),
          plot.title = element_text(size=16),
          legend.title = element_text(size = 14),
          legend.text = element_text(size = 14),
          legend.position = "right", # Legend on the right side of the plot
          legend.box.just = "center", # Center the legend in the box
          legend.box = "vertical", # Arrange legend vertically
          legend.margin = margin(t = 150, unit = "pt")) + # Adjust top margin of the legend to push it down
    ggtitle(main) +
    coord_cartesian(ylim = c(-0.1, 1.1)) +
    scale_fill_manual(name = "Features", values = feature_colors,
                      breaks = breaks) +
    guides(fill = guide_legend(nrow = 20)) +
    xlab("Groups") +
    ylab("Estimated proportions")

  return(ggp)
}

# This is my wrapper function, which includes some code from DRIMSeq
#
# @param d DRIMSeq object
# @param g gene_id
# @param group grouping variable. Must be a column in the samples() data frame
#
# @return ggplot handle with ribbon plot
ribbonplot <- function(d, g, group='group', symbol){
  # get proportions data
  prop_all <- proportions(d)
  #  prop_fit_median$feature_id <- as.factor(prop_fit_median$feature_id) pull out proportions for gene of interest g
  # here we have 'gene_id', 'feature_id' and sample columns
  prop_g <- prop_all %>% filter(gene_id == g) %>% dplyr::select(-gene_id)

  samps_all <- samples(d)
  #group <- 'group'
  feature_levels <- unique(prop_g$feature_id)
  sample_levels <- prop_g %>% dplyr::select(-feature_id) %>% colnames

  prop_fit <- reshape2::melt(prop_g, id.vars = "feature_id",
                             variable.name = "sample_id", value.name = "proportion",
                             factorsAsStrings = FALSE)
  prop_fit$feature_id <- factor(prop_fit$feature_id, levels = feature_levels)
  prop_fit[, group] <- samps_all[prop_fit$sample_id, group]
  prop_fit$sample_id <- factor(prop_fit$sample_id, levels = sample_levels)

  slist <- list()
  i <- 1
  for(gr in unique(prop_fit[,group])){
    for(f in unique(prop_fit$feature_id)){
      prop_median <- median(prop_fit$proportion[prop_fit$feature_id == f & prop_fit[,group] == gr])
      slist[[i]] <- data.frame(feature_id=f, group=gr, proportion=prop_median)
      i <- i + 1
    }
  }
  prop_fit_median <- do.call(rbind, slist)
  prop_fit_median <- prop_fit_median[!is.na(prop_fit_median$proportion),]
  prop_fit_median$feature_id <- as.factor(prop_fit_median$feature_id)
  prop_fit_median$group <- as.factor(prop_fit_median$group)

  # build title
  m <- mean_expression(d) %>% filter(gene_id == g) %>% dplyr::select(mean_expression)
  p <- genewise_precision(d) %>% filter(gene_id == g) %>% dplyr::select(genewise_precision)
  main <- paste0(symbol, '\nMean expression = ', round(m), '\nPrecision = ', round(p, digits=2))
  #cat(main,'\n')

  if(nrow(prop_fit_median) > 0){
    ggp <- dm_plotProportions_ribbonplot(prop_fit_median,
                                         feature_colors=seq(nlevels(prop_fit_median$feature_id)))
    #return(ggp + ggtitle(main) + theme(panel.grid.minor=element_blank()))
    return(ggp + ggtitle(main))
  } else {
    return(NULL)
  }
}

# Function to find the intersection of results from lists of results (DRIMSeq & DEXSeq)
intersect_res <- function(res_list, alpha = 0.10) {
  # Unpack parameter lists
  drim_res <- res_list$drim
  dex_res <- res_list$dex

  # Ensure same contrasts are stored in both lists
  if (!identical(names(drim_res), names(dex_res))) {
    stop('Contrast names do not match between DRIMSeq and DEXSeq results.')
  }

  # Make list to save results from each contrast
  lst <- list()

  # Perform gene level results intersections for each contrast
  for (label in names(drim_res)) {
    # Extract gene level results
    gene_drim_res <- drim_res[[label]]$res
    gene_dex_res <- dex_res[[label]]$res

    # Filter by significance (alpha)
    gene_drim_res <- gene_drim_res[gene_drim_res$adj_pvalue < alpha & !is.na(gene_drim_res$adj_pvalue), ]
    gene_dex_res <- gene_dex_res[gene_dex_res$adj_pvalue < alpha & !is.na(gene_dex_res$adj_pvalue), ]

    # Clean up DRIMSeq columns for joining
    gene_drim_res <- gene_drim_res %>%
      dplyr::rename(drim_adj_pvalue = adj_pvalue) %>%
      dplyr::select(gene_id, symbol, drim_adj_pvalue)

    # Clean up DEXSeq columns for joining
    gene_dex_res <- gene_dex_res %>%
      dplyr::rename(dex_adj_pvalue = adj_pvalue) %>%
      dplyr::select(gene_id, dex_adj_pvalue)

    # Perform Inner Join (the intersection)
    gene_res_intersected <- gene_drim_res %>%
      dplyr::inner_join(gene_dex_res, by = 'gene_id')

    lst[[label]] <- gene_res_intersected
  }

  return(lst)
}

