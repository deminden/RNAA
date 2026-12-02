#!/usr/bin/env Rscript
# Explain frozen differential-expression masks by rerunning the reference
# result extraction with Cook's cutoff and independent filtering disabled.
version <- as.character(packageVersion("DESeq2"))
stopifnot(as.character(getRversion()) == "4.6.2", version %in% c("1.52.0", "1.54.0"))
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
root <- args[[1]]
out <- args[[2]]

read_matrix <- function(path) {
  as.matrix(read.delim(path, row.names = 1, check.names = FALSE))
}
write_tsv <- function(value, path) {
  write.table(value, path, quote = FALSE, sep = "\t", row.names = FALSE, na = "NA")
}

panel <- function(family, fits) {
  folder <- file.path(root, family)
  destination <- file.path(out, family)
  dir.create(destination, recursive = TRUE, showWarnings = FALSE)
  marks <- list()
  models <- list()
  for (case in names(fits)) {
    fitted <- fits[[case]]
    fit <- fitted$fit
    zero <- rowSums(DESeq2::counts(fit)) == 0
    models[[case]] <- data.frame(
      fit = case, dispersion_fit = attr(DESeq2::dispersionFunction(fit), "fitType")
    )
    for (direction in names(fitted$tables)) {
      levels <- strsplit(direction, "_vs_", fixed = TRUE)[[1]]
      contrast <- c("condition", levels)
      expected <- read_matrix(file.path(folder, fitted$tables[[direction]]))
      observed <- DESeq2::results(fit, contrast = contrast)
      unfiltered <- DESeq2::results(fit, contrast = contrast, cooksCutoff = FALSE,
                                   independentFiltering = FALSE)
      stopifnot(identical(rownames(expected), rownames(observed)))
      for (field in c("pvalue", "padj")) {
        want <- unname(expected[, field])
        have <- unname(observed[[field]])
        if (!identical(is.na(want), is.na(have)) || !isTRUE(all.equal(want, have, tolerance = 1e-9))) {
          stop(paste(family, case, direction, field, "does not reproduce the frozen reference"))
        }
      }
      reason <- rep(NA_character_, nrow(observed))
      raw_missing <- is.na(observed$pvalue)
      adjusted_missing <- !raw_missing & is.na(observed$padj)
      reason[adjusted_missing] <- "adjustment_unavailable"
      reason[adjusted_missing & !is.na(unfiltered$padj)] <- "independent_filtering"
      reason[raw_missing] <- "raw_pvalue_unavailable"
      reason[raw_missing & !is.na(unfiltered$pvalue)] <- "cooks_cutoff"
      reason[raw_missing & zero] <- "all_zero_counts"
      missing <- which(!is.na(reason))
      marks[[length(marks) + 1L]] <- data.frame(
        fit = rep(case, length(missing)), contrast = rep(direction, length(missing)),
        gene_id = rownames(observed)[missing],
        reason = reason[missing]
      )
    }
  }
  write_tsv(do.call(rbind, marks), file.path(destination, "missingness.tsv"))
  write_tsv(do.call(rbind, models), file.path(destination, "missingness_models.tsv"))
}

count_data <- function(family, metadata = "metadata.tsv") {
  folder <- file.path(root, family)
  counts <- read_matrix(file.path(folder, "counts.tsv"))
  samples <- read.delim(file.path(folder, metadata), row.names = 1,
                        colClasses = "character")
  stopifnot(identical(colnames(counts), rownames(samples)))
  samples[] <- lapply(samples, factor)
  list(counts = counts, samples = samples)
}

default_contrasts <- function(directory, suffix = "") {
  directions <- c("B_vs_A", "A_vs_B")
  setNames(file.path(directory, paste0(directions, suffix, ".tsv")), directions)
}

if (version == "1.54.0") {
  airway <- count_data("airway")
  airway_fit <- function(design, directory) {
    dds <- DESeq2::DESeqDataSetFromMatrix(airway$counts, airway$samples, design)
    list(fit = DESeq2::DESeq(dds, quiet = TRUE), tables = default_contrasts(directory))
  }
  panel("airway", list(unpaired = airway_fit(~ condition, "unpaired"),
                       cell_blocked = airway_fit(~ cell + condition, "cell_blocked")))
} else {
  gtex <- count_data("gtex")
  dds <- DESeq2::DESeqDataSetFromMatrix(gtex$counts, gtex$samples, ~ condition)
  panel("gtex", list(wald = list(fit = DESeq2::DESeq(dds, quiet = TRUE),
                                tables = default_contrasts("with_replacement")),
                     lrt = list(fit = DESeq2::DESeq(dds, test = "LRT", reduced = ~ 1, quiet = TRUE),
                                tables = default_contrasts("with_replacement", "_lrt"))))

  yeast <- count_data("yeast_reads", "samples.tsv")
  kallisto <- file.path(root, "yeast_reads", "kallisto")
  mapping <- read.delim(file.path(kallisto, "tx2gene.tsv"), row.names = 1)
  abundance <- read.delim(file.path(kallisto, paste0(colnames(yeast$counts)[1L], ".tsv")), row.names = 1)
  lengths <- setNames(abundance$eff_length, mapping[rownames(abundance), "gene_id"])
  stopifnot(!anyDuplicated(names(lengths)), all(rownames(yeast$counts) %in% names(lengths)))
  average_lengths <- matrix(lengths[rownames(yeast$counts)],
                            nrow = nrow(yeast$counts), ncol = ncol(yeast$counts))
  import <- list(counts = yeast$counts, length = average_lengths, countsFromAbundance = "no")
  dds <- DESeq2::DESeqDataSetFromTximport(import, yeast$samples, ~ condition)
  panel("yeast_reads", list(wald = list(fit = DESeq2::DESeq(dds, quiet = TRUE),
                                      tables = c(Cordycepin_vs_DMSO = "wald.tsv"))))
}
