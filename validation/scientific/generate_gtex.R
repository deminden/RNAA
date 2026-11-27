#!/usr/bin/env Rscript
# Independent DESeq2 fits on public GTEx v8 Kidney Cortex gene counts.
versions <- c(R = as.character(getRversion()),
              DESeq2 = as.character(packageVersion("DESeq2")))
stopifnot(identical(unname(versions), c("4.6.2", "1.52.0")))
invisible(Sys.setlocale("LC_COLLATE", "C"))
options(digits = 17)
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
out <- args[[1]]
source <- args[[2]]
hashes <- tools::sha256sum(file.path(source, c("counts.tsv", "sample_metadata.tsv")))
stopifnot(identical(unname(hashes), c(
  "761d2d0ae9dd9b376968c6203fa55c6aa838b3338f281e76ecbe43ef9d3831ff",
  "717c43a74dd85674303ec06719226b6aa091950c895a5495136356ed04fc1c50"
)))

write_tsv <- function(x, path) {
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
write_matrix <- function(x, path) {
  write_tsv(data.frame(gene_id = rownames(x), x, check.names = FALSE), path)
}

counts <- as.matrix(read.delim(file.path(source, "counts.tsv"), row.names = 1,
                              check.names = FALSE))
samples <- read.delim(file.path(source, "sample_metadata.tsv"), colClasses = "character")
stopifnot(identical(colnames(counts), samples$sample))
samples <- subset(samples, sex == "male" & age_bin %in% c("3", "4"))
metadata <- data.frame(run_accession = samples$sample,
                       condition = factor(ifelse(samples$age_bin == "4", "B", "A")),
                       row.names = samples$sample)
stopifnot(identical(unname(as.integer(table(metadata$condition))), c(22L, 30L)))
counts <- counts[, samples$sample, drop = FALSE]
# Select by original row order, independent of the fitted effect or p-value.
expressed <- which(rowSums(counts) > 0)
rows <- sort(c(head(which(rowSums(counts) == 0), 4), expressed[seq(1, length(expressed), by = 47)]))
counts <- counts[rows, , drop = FALSE]
# RNAA publishes unversioned Ensembl IDs. No two selected rows collapse.
rownames(counts) <- sub("\\.[0-9]+(?=$|_PAR_Y$)", "", rownames(counts), perl = TRUE)
stopifnot(!anyDuplicated(rownames(counts)))
directory <- file.path(out, "without_replacement")
dir.create(directory, recursive = TRUE, showWarnings = FALSE)
replacement_dir <- file.path(out, "with_replacement")
dir.create(replacement_dir, recursive = TRUE, showWarnings = FALSE)
write_matrix(counts, file.path(out, "counts.tsv"))
write_tsv(metadata, file.path(out, "metadata.tsv"))

dds <- DESeq2::DESeqDataSetFromMatrix(counts, metadata, ~ condition)
without <- DESeq2::DESeq(dds, minReplicatesForReplace = Inf, quiet = TRUE)
with <- DESeq2::DESeq(dds, quiet = TRUE)
lrt <- DESeq2::DESeq(dds, test = "LRT", reduced = ~ 1, quiet = TRUE)
replaced <- S4Vectors::mcols(with)$replace %in% TRUE
stopifnot(any(replaced))
diagnostics <- data.frame(gene_id = rownames(dds), replaced = replaced,
                          lrt_replaced = S4Vectors::mcols(lrt)$replace %in% TRUE)
for (direction in c("B_vs_A", "A_vs_B")) {
  levels <- strsplit(direction, "_vs_", fixed = TRUE)[[1]]
  contrast <- c("condition", levels)
  original <- DESeq2::results(without, contrast = contrast)
  default <- DESeq2::results(with, contrast = contrast)
  lrt_result <- DESeq2::results(lrt, contrast = contrast)
  write_matrix(as.data.frame(original), file.path(directory, paste0(direction, ".tsv")))
  write_matrix(as.data.frame(default), file.path(replacement_dir, paste0(direction, ".tsv")))
  write_matrix(as.data.frame(lrt_result), file.path(replacement_dir, paste0(direction, "_lrt.tsv")))
}
write_tsv(diagnostics, file.path(out, "replacement.tsv"))
write_matrix(DESeq2::counts(without, normalized = TRUE), file.path(directory, "normalized_counts.tsv"))
vst <- DESeq2::varianceStabilizingTransformation(without, blind = FALSE)
write_matrix(SummarizedExperiment::assay(vst), file.path(directory, "vst.tsv"))
write_tsv(data.frame(sample = colnames(dds), size_factor = DESeq2::sizeFactors(without)),
          file.path(directory, "size_factors.tsv"))
writeLines(c("design\t~ condition",
             paste0("fit_type\t", attr(DESeq2::dispersionFunction(without), "fitType"))),
           file.path(directory, "fit.tsv"))
write_tsv(data.frame(package = names(versions), version = unname(versions)),
          file.path(out, "versions.tsv"))
writeLines(sub("[[:blank:]]+$", "", capture.output(sessionInfo())), file.path(out, "sessionInfo.txt"))
