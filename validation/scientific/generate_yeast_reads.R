#!/usr/bin/env Rscript
# Independent exact assignments and DESeq2 over the pinned yeast fixtures.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
directory <- normalizePath(args[[1]])
kallisto <- normalizePath(args[[2]])
versions <- c(R = as.character(getRversion()),
              DESeq2 = as.character(packageVersion("DESeq2")),
              tximport = as.character(packageVersion("tximport")),
              kallisto = sub("^kallisto, version ", "", system2(kallisto, "version", stdout = TRUE)))
stopifnot(identical(unname(versions), c("4.6.2", "1.52.0", "1.40.0", "0.52.0")))
invisible(Sys.setlocale("LC_COLLATE", "C"))
options(digits = 17)

generate <- function() {
  scratch <- tempfile("rnaa-yeast-reference-")
  dir.create(scratch)
  on.exit(unlink(scratch, recursive = TRUE))
  run <- function(arguments) stopifnot(system2(kallisto, shQuote(arguments)) == 0L)
  index <- file.path(scratch, "yeast.idx")
  run(c("index", "-k", "31", "-i", index, file.path(directory, "transcripts.fa")))
  samples <- read.delim(file.path(directory, "samples.tsv"))
  files <- setNames(vapply(samples$run_accession, function(id) {
    target <- file.path(scratch, id)
    run(c("quant", "--plaintext", "--single", "-l", "200", "-s", "20", "-t", "1",
          "-i", index, "-o", target, file.path(directory, paste0(id, ".fastq.gz"))))
    file.path(target, "abundance.tsv")
  }, character(1)), samples$run_accession)
  abundance <- lapply(files, read.delim)
  ids <- abundance[[1]]$target_id
  stopifnot(all(vapply(abundance, function(a) identical(a$target_id, ids), logical(1))))
  annotation <- readLines(file.path(directory, "annotation.gtf"))
  transcripts <- grep("\ttranscript\t", annotation, value = TRUE)
  mapping <- setNames(
    sub('^.*gene_id "([^"]+)".*$', '\\1', transcripts),
    sub('^.*transcript_id "([^"]+)".*$', '\\1', transcripts)
  )
  genes <- unname(mapping[ids])
  # One transcript per gene and one fixed length model for the whole cohort.
  stopifnot(!anyNA(genes), !anyDuplicated(genes))
  stopifnot(all(vapply(abundance, function(a) identical(a$eff_length, abundance[[1]]$eff_length), logical(1))))
  cpp_counts <- round(vapply(abundance, function(a) a$est_counts, numeric(length(ids))))
  # Verify the full retained read sequence on both strands without using a
  # pseudoalignment index. Match only uniquely assigned reads.
  fasta <- readLines(file.path(directory, "transcripts.fa"))
  headers <- which(startsWith(fasta, ">"))
  targets <- setNames(vapply(seq_along(headers), function(i) {
    end <- c(headers[-1], length(fasta) + 1L)[i] - 1L
    paste0(fasta[seq(headers[i] + 1L, end)], collapse = "")
  }, character(1)), sub("^>([^ ]+).*$", "\\1", fasta[headers]))[ids]
  stopifnot(!anyNA(targets))
  counts <- vapply(samples$run_accession, function(id) {
    reads <- readLines(gzfile(file.path(directory, paste0(id, ".fastq.gz"))))
    sequences <- reads[seq(2, length(reads), by = 4)]
    stopifnot(length(sequences) == 800L)
    matches <- vapply(sequences, function(sequence) {
      reverse <- paste0(rev(strsplit(chartr("ACGT", "TGCA", sequence), "", fixed = TRUE)[[1]]), collapse = "")
      matches <- union(grep(sequence, targets, fixed = TRUE), grep(reverse, targets, fixed = TRUE))
      stopifnot(length(matches) <= 1L)
      if (length(matches)) matches[1] else 0L
    }, integer(1))
    stopifnot(sum(matches > 0L) == 400L)
    tabulate(matches, nbins = length(ids))
  }, integer(length(ids)))
  dimnames(counts) <- list(genes, samples$run_accession)
  dimnames(cpp_counts) <- dimnames(counts)
  counts <- counts[order(rownames(counts)), , drop = FALSE]
  rownames(samples) <- samples$run_accession
  samples$condition <- factor(samples$condition)
  lengths <- setNames(abundance[[1]]$eff_length, genes)
  average_lengths <- matrix(lengths[rownames(counts)], nrow = nrow(counts), ncol = ncol(counts))
  transcript_import <- list(counts = counts, length = average_lengths, countsFromAbundance = "no")
  input <- DESeq2::DESeqDataSetFromTximport(transcript_import, samples, ~ condition)
  fit <- DESeq2::DESeq(input, quiet = TRUE)
  result <- DESeq2::results(fit, contrast = c("condition", "Cordycepin", "DMSO"))
  vst <- DESeq2::varianceStabilizingTransformation(fit, blind = FALSE)
  write_tsv <- function(x, file) {
    write.table(x, file.path(directory, file), quote = FALSE, sep = "\t", row.names = FALSE, na = "NA")
  }
  write_matrix <- function(x, file) write_tsv(data.frame(gene_id = rownames(x), x, check.names = FALSE), file)
  cpp_dir <- file.path(directory, "kallisto")
  dir.create(cpp_dir, showWarnings = FALSE)
  stopifnot(all(file.copy(files, file.path(cpp_dir, paste0(names(files), ".tsv")), overwrite = TRUE)))
  tx2gene <- data.frame(transcript_id = ids, gene_id = genes)
  write_tsv(tx2gene, "kallisto/tx2gene.tsv")
  for (mode in c("no", "scaledTPM", "lengthScaledTPM")) {
    imported <- tximport::tximport(files, type = "kallisto", tx2gene = tx2gene,
                                   countsFromAbundance = mode, importer = read.delim,
                                   dropInfReps = TRUE)
    ordered <- order(rownames(imported$counts))
    write_matrix(round(imported$counts[ordered, , drop = FALSE]), paste0("kallisto/", mode, "_counts.tsv"))
    if (mode == "no") {
      factors <- imported$length / exp(rowMeans(log(imported$length)))
      write_matrix(factors[ordered, , drop = FALSE], "kallisto/length_factors.tsv")
    }
  }
  write_matrix(counts, "counts.tsv")
  write_matrix(cpp_counts[rownames(counts), , drop = FALSE], "cpp_counts.tsv")
  write_matrix(DESeq2::counts(fit, normalized = TRUE), "normalized.tsv")
  write_matrix(SummarizedExperiment::assay(vst), "vst.tsv")
  transformed <- SummarizedExperiment::assay(vst)
  correlations <- suppressWarnings(stats::cor(t(transformed), method = "spearman"))
  # RNAA's declared diagonal policy is undefined for constant profiles.
  diag(correlations)[apply(transformed, 1L, stats::var) == 0] <- NA_real_
  write_matrix(correlations, "spearman.tsv")
  write_matrix(as.data.frame(result), "wald.tsv")
  write_tsv(data.frame(package = names(versions), version = unname(versions)), "versions.tsv")
}

generate()
