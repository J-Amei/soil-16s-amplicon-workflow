#!/usr/bin/env Rscript
# Soil microbiome downstream analysis with microeco
# Input: EasyAmplicon result directory (otutab.txt, taxonomy.txt, metadata.txt)
# Usage:
#   Rscript scripts/run_microeco_downstream.R --input output/EasyAmplicon/result

suppressPackageStartupMessages({
  library(optparse)
  library(microeco)
  library(ggplot2)
})

option_list <- list(
  make_option(c("-i", "--input"), type = "character", default = "output/EasyAmplicon/result",
              help = "EasyAmplicon result directory containing otutab.txt, taxonomy.txt, metadata.txt [default %default]"),
  make_option(c("-m", "--metadata"), type = "character", default = NULL,
              help = "Sample metadata file; default <input>/metadata.txt"),
  make_option(c("-t", "--taxonomy"), type = "character", default = NULL,
              help = "Taxonomy table; default <input>/taxonomy.txt"),
  make_option(c("-g", "--group"), type = "character", default = "Group",
              help = "Group column name [default %default]"),
  make_option(c("-o", "--output"), type = "character", default = NULL,
              help = "Output directory; default <input>/microeco"),
  make_option(c("--env_cols"), type = "character", default = NULL,
              help = "Comma-separated soil/environment columns; default auto-detect numeric columns"),
  make_option(c("--alpha_measures"), type = "character", default = "Observed,Chao1,Shannon,Simpson",
              help = "Comma-separated alpha diversity measures [default %default]"),
  make_option(c("--top_taxa"), type = "integer", default = 10,
              help = "Number of top taxa for stacked barplot [default %default]")
)
opts <- parse_args(OptionParser(option_list = option_list))

in_dir <- opts$input
meta_file <- if (!is.null(opts$metadata)) opts$metadata else file.path(in_dir, "metadata.txt")
tax_file <- if (!is.null(opts$taxonomy)) opts$taxonomy else file.path(in_dir, "taxonomy.txt")
out_dir <- if (!is.null(opts$output)) opts$output else file.path(in_dir, "microeco")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

save_plot <- function(plot, name, width = 7, height = 5) {
  suppressWarnings({
    ggsave(file.path(out_dir, paste0(name, ".pdf")), plot = plot, width = width, height = height, limitsize = FALSE)
    ggsave(file.path(out_dir, paste0(name, ".png")), plot = plot, width = width, height = height, dpi = 300, limitsize = FALSE, device = grDevices::png, type = "cairo")
  })
}

cat("Reading input tables ...\n")
otu <- read.delim(file.path(in_dir, "otutab.txt"), header = TRUE, row.names = 1,
                  check.names = FALSE, comment.char = "")
tax <- read.delim(tax_file, header = TRUE, row.names = 1,
                  check.names = FALSE, comment.char = "", stringsAsFactors = FALSE)
sample <- read.delim(meta_file, header = TRUE, check.names = FALSE, comment.char = "",
                     stringsAsFactors = FALSE)
if (!opts$group %in% colnames(sample)) stop("metadata 中没有分组列: ", opts$group)
sample_id_col <- colnames(sample)[1]
sample[[sample_id_col]] <- as.character(sample[[sample_id_col]])
rownames(sample) <- sample[[sample_id_col]]

common_samples <- intersect(colnames(otu), rownames(sample))
if (length(common_samples) < 2) stop("特征表与 metadata 的共同样本不足 2 个")
common_taxa <- intersect(rownames(otu), rownames(tax))
if (length(common_taxa) < 1) stop("特征表与物种表没有共同特征 ID")
otu <- otu[common_taxa, common_samples, drop = FALSE]
tax <- tax[common_taxa, , drop = FALSE]
sample <- sample[common_samples, , drop = FALSE]
sample[[opts$group]] <- as.character(sample[[opts$group]])
cat(sprintf("Samples: %d; Features: %d; Groups: %s\n", length(common_samples), length(common_taxa),
            paste(unique(sample[[opts$group]]), collapse = ", ")))

dataset <- microtable$new(otu_table = otu, tax_table = tax, sample_table = sample)
dataset$tidy_dataset()

summary_lines <- c(
  "microeco downstream analysis summary",
  paste0("Time: ", Sys.time()),
  paste0("Input: ", in_dir),
  paste0("Samples: ", nrow(sample), "; Features: ", nrow(otu)),
  paste0("Groups (", opts$group, "): ", paste(unique(sample[[opts$group]]), collapse = ", ")),
  ""
)

# ---------------- Alpha diversity ----------------
cat("Alpha diversity ...\n")
measures <- trimws(strsplit(opts$alpha_measures, ",")[[1]])
alpha_ok <- tryCatch({
  dataset$cal_alphadiv(measures = measures, PD = FALSE)
  write.csv(dataset$alpha_diversity, file.path(out_dir, "alpha_diversity.csv"), quote = FALSE)
  group_n <- length(unique(sample[[opts$group]]))
  test_method <- if (group_n == 2) "wilcox" else "KW"
  for (m in intersect(measures, colnames(dataset$alpha_diversity))) {
    ta <- trans_alpha$new(dataset = dataset, group = opts$group)
    ta$cal_diff(measure = m, method = test_method)
    if (!is.null(ta$res_diff)) {
      write.csv(ta$res_diff, file.path(out_dir, paste0("alpha_diff_", m, ".csv")), row.names = FALSE, quote = FALSE)
    }
    g <- ta$plot_alpha(measure = m)
    save_plot(g, paste0("alpha_boxplot_", m), width = 5.5, height = 4.5)
  }
  TRUE
}, error = function(e) { cat("WARN alpha:", conditionMessage(e), "\n"); FALSE })
summary_lines <- c(summary_lines, paste0("Alpha diversity: ", if (alpha_ok) "OK (alpha_diversity.csv, alpha_diff_*.csv, alpha_boxplot_*.pdf/png)" else "FAILED"))

# ---------------- Beta diversity ----------------
cat("Beta diversity (Bray-Curtis) ...\n")
beta_ok <- tryCatch({
  dataset$cal_betadiv(method = "bray")
  tb <- trans_beta$new(dataset = dataset, group = opts$group, measure = "bray")
  ncomp <- 2
  tb$cal_ordination(method = "PCoA", ncomp = ncomp)
  g <- tb$plot_ordination(plot_color = opts$group)
  save_plot(g, "beta_bray_curtis_PCoA")
  if (!is.null(tb$res_ordination)) {
    tryCatch({
      ord <- tb$res_ordination
      coords <- if (inherits(ord, "pcoa")) as.data.frame(ord$vectors[, seq_len(min(2, ncol(ord$vectors))), drop = FALSE]) else as.data.frame(ord)
      write.csv(coords, file.path(out_dir, "beta_PCoA_coordinates.csv"), row.names = TRUE, quote = FALSE)
    }, error = function(e) cat("NOTE PCoA coordinates not saved:", conditionMessage(e), "\n"))
  }
  if (length(unique(sample[[opts$group]])) >= 2) {
    tb$cal_manova(manova_all = TRUE, group = opts$group, permutations = 999)
    if (!is.null(tb$res_manova)) {
      write.csv(tb$res_manova, file.path(out_dir, "beta_PERMANOVA.csv"), row.names = TRUE, quote = FALSE)
    }
  }
  TRUE
}, error = function(e) { cat("WARN beta:", conditionMessage(e), "\n"); FALSE })
summary_lines <- c(summary_lines, paste0("Beta diversity: ", if (beta_ok) "OK (beta_bray_curtis_PCoA.pdf/png, beta_PCoA_coordinates.csv, beta_PERMANOVA.csv)" else "FAILED"))

# ---------------- Taxonomic composition ----------------
cat("Taxonomic composition ...\n")
abund_ok <- tryCatch({
  ta <- trans_abund$new(dataset = dataset, taxrank = "Phylum", ntaxa = opts$top_taxa, groupmean = opts$group)
  g <- ta$plot_bar()
  save_plot(g, "taxonomy_phylum_stackplot", width = 8, height = 5)
  TRUE
}, error = function(e) { cat("WARN abund:", conditionMessage(e), "\n"); FALSE })
summary_lines <- c(summary_lines, paste0("Phylum stackplot: ", if (abund_ok) "OK" else "FAILED"))

# ---------------- Differential abundance (Wilcoxon) ----------------
cat("Differential abundance (Genus, Wilcoxon) ...\n")
diff_ok <- tryCatch({
  td <- trans_diff$new(dataset = dataset, method = "wilcox", group = opts$group, taxa_level = "Genus", alpha = 0.05)
  if (!is.null(td$res_diff)) {
    write.csv(td$res_diff, file.path(out_dir, "diff_genus_wilcox.csv"), row.names = FALSE, quote = FALSE)
  }
  tryCatch({
    g <- td$plot_diff_bar()
    save_plot(g, "diff_genus_wilcox_barplot", width = 8, height = 5)
  }, error = function(e) cat("NOTE diff plot skipped:", conditionMessage(e), "\n"))
  TRUE
}, error = function(e) { cat("WARN diff:", conditionMessage(e), "\n"); FALSE })
summary_lines <- c(summary_lines, paste0("Differential abundance: ", if (diff_ok) "OK (diff_genus_wilcox.csv, diff_genus_wilcox_barplot.pdf/png)" else "FAILED"))

# ---------------- Soil / environmental factors ----------------
if (is.null(opts$env_cols) || trimws(opts$env_cols) == "") {
  candidate <- setdiff(colnames(sample), c(sample_id_col, opts$group, "Description"))
  env_cols <- c()
  for (cn in candidate) {
    v <- suppressWarnings(as.numeric(sample[[cn]]))
    if (sum(!is.na(v)) >= max(2, floor(0.8 * nrow(sample)))) env_cols <- c(env_cols, cn)
  }
} else {
  env_cols <- trimws(strsplit(opts$env_cols, ",")[[1]])
  env_cols <- env_cols[env_cols %in% colnames(sample)]
}

if (length(env_cols) > 0) {
  cat("Environmental factor analysis:", paste(env_cols, collapse = ", "), "\n")
  env_ok <- tryCatch({
    env_data <- sample[, env_cols, drop = FALSE]
    for (cn in env_cols) env_data[[cn]] <- as.numeric(env_data[[cn]])
    te <- trans_env$new(dataset = dataset, add_data = env_data, standardize = TRUE, complete_na = FALSE)
    te$cal_mantel(use_measure = "bray", method = "spearman")
    if (!is.null(te$res_mantel)) write.csv(te$res_mantel, file.path(out_dir, "env_mantel.csv"), row.names = FALSE, quote = FALSE)
    if (length(unique(sample[[opts$group]])) >= 2) {
      te$cal_ordination(method = "dbRDA", use_measure = "bray")
      g <- te$plot_ordination(plot_color = opts$group)
      save_plot(g, "env_dbRDA", width = 7, height = 5)
    }
    te$cal_cor(use_data = "Genus", method = "spearman", p_adjust_method = "fdr")
    if (!is.null(te$res_cor)) write.csv(te$res_cor, file.path(out_dir, "env_genus_spearman_cor.csv"), row.names = FALSE, quote = FALSE)
    g2 <- te$plot_cor()
    save_plot(g2, "env_genus_spearman_cor", width = 9, height = 7)
    TRUE
  }, error = function(e) { cat("WARN env:", conditionMessage(e), "\n"); FALSE })
  summary_lines <- c(summary_lines, paste0("Environmental analysis (", paste(env_cols, collapse = ", "), "): ",
                                           if (env_ok) "OK (env_mantel.csv, env_dbRDA.pdf/png, env_genus_spearman_cor.csv/.pdf/.png)" else "FAILED"))
} else {
  summary_lines <- c(summary_lines, "Environmental analysis: skipped (metadata 中没有数值型环境因子列)")
}

writeLines(summary_lines, file.path(out_dir, "microeco_summary.txt"))
cat("\nDone. Results in:", normalizePath(out_dir), "\n")
