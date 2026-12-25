#!/usr/bin/env Rscript
# Multilevel enrichment references from fgsea itself; no native outputs are inputs.
# The rankings come from generate_modules.R.
stopifnot(getRversion() == "4.6.2", packageVersion("fgsea") == "1.38.0")
options(digits = 17)
Sys.setlocale("LC_COLLATE", "C")
out <- commandArgs(TRUE)[[1]]
source_directory <- file.path(dirname(out), "modules", "workflow")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write_table <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NaN")
enrich <- function(pathways, stats, permutations, min_size) {
  set.seed(42)
  result <- suppressWarnings(fgsea::fgseaMultilevel(pathways, stats, nPermSimple = permutations, eps = 1e-50,
                                                    minSize = min_size, maxSize = length(stats) - 1, nproc = 1))
  data.frame(pathway = result$pathway, es = result$ES, nes = result$NES, p_value = result$pval, padj = result$padj,
             log2err = result$log2err, pathway_size = result$size, leading_edge_size = lengths(result$leadingEdge))
}

# The module workflow with the default number of permutations.
rankings <- read.delim(file.path(source_directory, "rankings.tsv"))
pathways <- fgsea::gmtPathways(file.path(source_directory, "pathways.gmt"))
pathways <- pathways[names(pathways) != "NO_MATCH"]
workflow <- do.call(rbind, lapply(split(rankings, rankings$module_id), function(module) {
  data.frame(module_id = module$module_id[[1]],
             enrich(pathways, setNames(module$t_value, module$gene), 1000, 10))
}))
write_table(workflow, file.path(out, "workflow.tsv"))

# A larger ranking with weak, strong and extreme pathways of several sizes.
genes <- 2000
stats <- setNames(qnorm((genes:1 - 0.5) / genes) * 2, sprintf("G%04d", seq_len(genes)))
pick <- function(start, step, size) names(stats)[start + step * (seq_len(size) - 1)]
sets <- list(EXTREME_UP = pick(1, 1, 60), STRONG_UP = pick(1, 7, 40), WEAK_UP = pick(5, 37, 40),
             NONE = pick(11, 47, 40), STRONG_DOWN = pick(1700, 6, 50), EXTREME_DOWN = pick(1951, 1, 50),
             SMALL_UP = pick(2, 3, 10), WIDE = pick(1, 4, 300))
write_table(data.frame(gene = names(stats), score = stats), file.path(out, "large_ranking.tsv"))
writeLines(vapply(names(sets), function(name) paste(c(name, "synthetic", sets[[name]]), collapse = "\t"), ""),
           file.path(out, "large_pathways.gmt"))
write_table(enrich(sets, stats, 1000, 10), file.path(out, "large.tsv"))
write_table(data.frame(package = c("R", "fgsea"),
                       version = c(as.character(getRversion()), as.character(packageVersion("fgsea")))),
            file.path(out, "versions.tsv"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
