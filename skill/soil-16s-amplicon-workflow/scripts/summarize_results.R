#!/usr/bin/env Rscript
# Build a Markdown summary report from EasyAmplicon + microeco outputs
# Usage: Rscript scripts/summarize_results.R --input <result_dir> --output <report.md>

suppressPackageStartupMessages(library(optparse))
option_list <- list(
  make_option(c("-i", "--input"), type = "character", default = "output/EasyAmplicon/result"),
  make_option(c("-o", "--output"), type = "character", default = NULL)
)
opts <- parse_args(OptionParser(option_list = option_list))
base <- opts$input
out_file <- if (!is.null(opts$output)) opts$output else file.path(base, "结果摘要.md")

md_table <- function(df) {
  if (is.null(df) || nrow(df) == 0) return("(无数据)")
  df[] <- lapply(df, as.character)
  header <- paste0("| ", paste(names(df), collapse = " | "), " |")
  sep <- paste0("| ", paste(rep("---", ncol(df)), collapse = " | "), " |")
  body <- apply(df, 1, function(x) paste0("| ", paste(x, collapse = " | "), " |"))
  paste(c(header, sep, body), collapse = "\n")
}

lines <- c("# 16S rRNA 扩增子演示分析结果摘要", "",
           paste0("- 输入结果目录：`", base, "`"),
           paste0("- 生成时间：", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), "")

if (file.exists(file.path(base, "analysis_summary.txt"))) {
  lines <- c(lines, "## 1. 流程运行概况", "", "```", readLines(file.path(base, "analysis_summary.txt")), "```", "")
}

meta_file <- file.path(base, "metadata.txt")
meta <- if (file.exists(meta_file)) read.delim(meta_file, check.names = FALSE, stringsAsFactors = FALSE) else NULL
if (!is.null(meta)) {
  rownames(meta) <- as.character(meta[[1]])
  group_col <- "Group"
}

# Alpha diversity
alpha_file <- file.path(base, "microeco", "alpha_diversity.csv")
if (file.exists(alpha_file) && !is.null(meta)) {
  alpha <- read.csv(alpha_file, row.names = 1, check.names = FALSE)
  g <- meta[rownames(alpha), group_col]
  metrics <- intersect(c("Observed", "Chao1", "ACE", "Shannon", "Simpson"), colnames(alpha))
  means <- aggregate(alpha[, metrics, drop = FALSE], list(Group = g), mean)
  num_cols <- setdiff(names(means), "Group")
  means[num_cols] <- lapply(means[num_cols], function(x) round(x, 3))
  lines <- c(lines, "## 2. α 多样性", "",
             "按分组计算的平均值（microeco 基于未抽平特征表计算）：", "", md_table(means), "")
  diff_tab <- do.call(rbind, lapply(metrics, function(m) {
    f <- file.path(base, "microeco", paste0("alpha_diff_", m, ".csv"))
    if (!file.exists(f)) return(NULL)
    d <- read.csv(f, check.names = FALSE)
    data.frame(Metric = m, Method = unique(d$Method)[1], Pvalue = round(min(d$P.unadj, na.rm = TRUE), 4), Significance = unique(d$Significance)[1], check.names = FALSE)
  }))
  if (!is.null(diff_tab)) { names(diff_tab) <- c("指标", "检验方法", "P值", "显著性"); lines <- c(lines, "组间差异检验（总体/两两检验，P < 0.05 为显著）：", "", md_table(diff_tab), "") }
}

# Beta diversity / PERMANOVA
perm_file <- file.path(base, "microeco", "beta_PERMANOVA.csv")
if (file.exists(perm_file)) {
  perm <- read.csv(perm_file, row.names = 1, check.names = FALSE)
  keep <- intersect(c("Df", "SumOfSqs", "R2", "F", "Pr(>F)", "Significance"), names(perm))
  pt <- data.frame(Term = rownames(perm), perm[, keep, drop = FALSE], check.names = FALSE)
  for (cn in intersect(c("SumOfSqs", "R2", "F", "Pr(>F)"), names(pt))) pt[[cn]] <- signif(as.numeric(pt[[cn]]), 4)
  lines <- c(lines, "## 3. β 多样性与组间差异（Bray-Curtis）", "",
             "PERMANOVA（999 次置换）：", "", md_table(pt), "")
}

# Phylum composition
ph_file <- file.path(base, "tax", "sum_p.txt")
if (file.exists(ph_file) && !is.null(meta)) {
  ph <- read.delim(ph_file, check.names = FALSE, row.names = 1)
  samp_cols <- intersect(colnames(ph), rownames(meta))
  if (length(samp_cols) >= 2) {
    ph <- ph[, samp_cols, drop = FALSE]
    groups <- unique(meta[samp_cols, group_col])
    gm <- sapply(groups, function(gr) rowMeans(ph[, samp_cols[meta[samp_cols, group_col] == gr], drop = FALSE]))
    if (is.null(dim(gm))) gm <- matrix(gm, ncol = length(groups), dimnames = list(rownames(ph), groups))
    top <- order(rowMeans(gm), decreasing = TRUE)[seq_len(min(8, nrow(gm)))]
    tab <- data.frame(Phylum = rownames(gm)[top], round(gm[top, , drop = FALSE], 1), check.names = FALSE)
    names(tab)[1] <- "门水平"
    names(tab)[-1] <- paste0(names(tab)[-1], " (%)")
    lines <- c(lines, "## 4. 门水平物种组成（组均值，%）", "", md_table(tab), "")
  }
}

# edgeR differential abundance
cmp_dir <- file.path(base, "compare")
if (dir.exists(cmp_dir)) {
  cmp_files <- list.files(cmp_dir, pattern = "\\.txt$", full.names = TRUE)
  if (length(cmp_files) > 0) {
    lines <- c(lines, "## 5. edgeR 组间差异特征（ASV 水平，FDR < 0.05）", "")
    cnt <- do.call(rbind, lapply(cmp_files, function(f) {
      d <- read.delim(f, check.names = FALSE)
      sig <- d[d$FDR < 0.05, , drop = FALSE]
      data.frame(Comparison = sub("\\.txt$", "", basename(f)),
                 Enriched = sum(sig$log2FC > 0, na.rm = TRUE),
                 Depleted = sum(sig$log2FC < 0, na.rm = TRUE),
                 Significant = nrow(sig), check.names = FALSE)
    }))
    names(cnt) <- c("比较", "显著富集", "显著减少", "显著总数")
    lines <- c(lines, md_table(cnt), "")
    tax_file <- file.path(base, "taxonomy.txt")
    tax <- if (file.exists(tax_file)) read.delim(tax_file, check.names = FALSE, stringsAsFactors = FALSE) else NULL
    for (f in cmp_files) {
      d <- read.delim(f, check.names = FALSE)
      sig <- d[d$FDR < 0.05, , drop = FALSE]
      sig <- sig[order(sig$FDR, -abs(sig$log2FC)), , drop = FALSE]
      if (nrow(sig) == 0) next
      sig$Genus <- if (!is.null(tax)) tax$Genus[match(sig$ID, tax$OTUID)] else NA
      sig$Genus[is.na(sig$Genus)] <- "Unassigned"
      top <- head(sig, 8)
      show <- data.frame(ASV = top$ID, GenusName = top$Genus, log2FC = round(top$log2FC, 2), FDR = signif(top$FDR, 3), Direction = top$level, check.names = FALSE)
      names(show) <- c("ASV", "属", "log2FC", "FDR", "方向")
      lines <- c(lines, paste0("**", sub("\\.txt$", "", basename(f)), "**（FDR<0.05 共 ", nrow(sig), " 个，展示前 8 个）："), "", md_table(show), "")
    }
  }
}

# Genus Wilcoxon from microeco
genus_file <- file.path(base, "microeco", "diff_genus_wilcox.csv")
if (file.exists(genus_file)) {
  dg <- read.csv(genus_file, check.names = FALSE)
  lines <- c(lines, "## 6. 属水平 Wilcoxon 差异分析（microeco）", "",
             paste0("共检验 ", length(unique(dg$Taxa)), " 个属；按比较组统计 P.adj < 0.05："), "")
  if ("P.adj" %in% names(dg)) {
    tab <- aggregate(P.adj ~ Comparison, data = dg, FUN = function(x) sum(x < 0.05, na.rm = TRUE))
    names(tab) <- c("Comparison", "显著属数(P.adj<0.05)")
    lines <- c(lines, md_table(tab), "")
  }
}

lines <- c(lines, "## 7. 图表文件", "",
           "主要图片位于本目录下的 `microeco/`、`alpha/`、`beta/`、`tax/`、`compare/` 子目录。", "",
           "- α 多样性箱线图：`microeco/alpha_boxplot_*.png` / `.pdf`",
           "- β 多样性 PCoA：`microeco/beta_bray_curtis_PCoA.png` / `.pdf`，`beta/bray_curtis.pcoa.pdf`",
           "- 门水平堆叠柱状图：`microeco/taxonomy_phylum_stackplot.png` / `.pdf`，`tax/sum_p.stackplot.*.pdf`",
           "- 差异特征火山图：`compare/*.volcano.pdf`",
           "- microeco 差异属柱状图（如有显著结果）：`microeco/diff_genus_wilcox_barplot.*`", "")

writeLines(lines, out_file, useBytes = TRUE)
cat("Summary written to:", out_file, "\n")
