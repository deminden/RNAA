#!/usr/bin/env Rscript
# Independent DESeq2 fits over real airway smooth-muscle RNA-seq counts (GSE52778).
versions <- c(R = as.character(getRversion()),
              DESeq2 = as.character(packageVersion("DESeq2")),
              airway = as.character(packageVersion("airway")),
              ashr = as.character(packageVersion("ashr")))
stopifnot(identical(unname(versions), c("4.6.2", "1.54.0", "1.32.0", "2.2.63")))
invisible(Sys.setlocale("LC_COLLATE", "C"))
options(digits = 17)
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
out <- args[[1]]

write_tsv <- function(x, path) {
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
write_matrix <- function(x, path) {
  write_tsv(data.frame(gene_id = rownames(x), x, check.names = FALSE), path)
}

data("airway", package = "airway")
raw <- SummarizedExperiment::assay(airway)
samples <- as.data.frame(SummarizedExperiment::colData(airway))
metadata <- data.frame(run_accession = rownames(samples),
                       condition = factor(ifelse(samples$dex == "trt", "B", "A")),
                       cell = factor(samples$cell), row.names = rownames(samples))
stopifnot(identical(colnames(raw), rownames(metadata)))

# Span the observed abundance range deterministically, without selecting by
# effect size or significance. Include all-zero genes to check NA behavior.
totals <- rowSums(raw)
expressed <- which(totals > 0)
ordered <- expressed[order(totals[expressed], rownames(raw)[expressed])]
subset <- c(which(totals == 0)[seq_len(4)],
            ordered[round(seq(1, length(ordered), length.out = 512))])
values <- raw[sort(subset), , drop = FALSE]

dir.create(out, recursive = TRUE, showWarnings = FALSE)
write_matrix(values, file.path(out, "counts.tsv"))
write_tsv(metadata, file.path(out, "metadata.tsv"))
for (case in c("unpaired", "cell_blocked")) {
  directory <- file.path(out, case)
  dir.create(directory, showWarnings = FALSE)
  design <- if (case == "unpaired") ~ condition else ~ cell + condition
  fit <- DESeq2::DESeq(DESeq2::DESeqDataSetFromMatrix(values, metadata, design), quiet = TRUE)
  for (direction in c("B_vs_A", "A_vs_B")) {
    levels <- strsplit(direction, "_vs_", fixed = TRUE)[[1]]
    result <- DESeq2::results(fit, contrast = c("condition", levels))
    write_matrix(as.data.frame(result), file.path(directory, paste0(direction, ".tsv")))
    if (case == "unpaired") {
      shrink <- DESeq2::lfcShrink(fit, res = result, type = "ashr", quiet = TRUE)
      write_matrix(as.data.frame(shrink), file.path(directory, paste0(direction, "_ashr.tsv")))
    }
  }
  if (case == "unpaired") {
    for (alpha in c(0.05, 0.20)) {
      result <- DESeq2::results(fit, contrast = c("condition", "B", "A"), alpha = alpha)
      name <- sprintf("B_vs_A_alpha_%.2f.tsv", alpha)
      write_matrix(as.data.frame(result), file.path(directory, name))
    }
    for (alternative in c("greaterAbs", "lessAbs", "greater", "less")) {
      directions <- if (alternative %in% c("greater", "less")) c("B_vs_A", "A_vs_B") else "B_vs_A"
      for (direction in directions) {
        levels <- strsplit(direction, "_vs_", fixed = TRUE)[[1]]
        result <- DESeq2::results(fit, contrast = c("condition", levels),
                                  lfcThreshold = 0.5, altHypothesis = alternative)
        name <- paste0(direction, "_lfc_", alternative, ".tsv")
        write_matrix(as.data.frame(result), file.path(directory, name))
      }
    }
    lrt <- DESeq2::DESeq(DESeq2::DESeqDataSetFromMatrix(values, metadata, design),
                        test = "LRT", reduced = ~ 1, quiet = TRUE)
    for (direction in c("B_vs_A", "A_vs_B")) {
      levels <- strsplit(direction, "_vs_", fixed = TRUE)[[1]]
      result <- DESeq2::results(lrt, contrast = c("condition", levels))
      write_matrix(as.data.frame(result), file.path(directory, paste0(direction, "_lrt.tsv")))
    }
  }
  write_matrix(DESeq2::counts(fit, normalized = TRUE), file.path(directory, "normalized_counts.tsv"))
  transformed <- DESeq2::varianceStabilizingTransformation(fit, blind = FALSE)
  write_matrix(SummarizedExperiment::assay(transformed), file.path(directory, "vst.tsv"))
  write_tsv(data.frame(sample = colnames(values), size_factor = DESeq2::sizeFactors(fit)),
            file.path(directory, "size_factors.tsv"))
  writeLines(c(paste0("design\t", deparse(design)),
               paste0("fit_type\t", attr(DESeq2::dispersionFunction(fit), "fitType"))),
             file.path(directory, "fit.tsv"))
}
write_tsv(data.frame(package = names(versions), version = unname(versions)),
          file.path(out, "versions.tsv"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
