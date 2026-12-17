# Install R packages needed by EasyAmplicon core workflow + microeco
# Run with:  runtime\R\bin\Rscript.exe scripts\install_R_packages.R
# Note: R on Windows cannot install into a non-ASCII absolute path, so the
# package library lives at C:/Users/25075/amplicon-lib (ASCII path).

lib <- Sys.getenv("R_LIBS_USER", unset = "C:/Users/25075/amplicon-lib")
if (!grepl("^[A-Za-z]:/", lib)) lib <- "C:/Users/25075/amplicon-lib"
dir.create(lib, showWarnings = FALSE, recursive = TRUE)
.libPaths(c(lib, .libPaths()))

options(
  repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"),
  BioC_mirror = "https://mirrors.tuna.tsinghua.edu.cn/bioconductor",
  timeout = 600,
  Ncpus = 2
)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", lib = lib)
}

cran_pkgs <- c(
  "optparse", "ggplot2", "ggrepel", "agricolae", "vegan", "dplyr",
  "reshape2", "multcomp", "multcompView", "RColorBrewer", "circlize",
  "pheatmap", "ggpubr", "cowplot", "patchwork", "scales", "stringr",
  "tidyr", "tibble", "readr", "purrr", "forcats", "psych", "randomForest",
  "igraph", "ggraph", "aplot", "ggfun", "ggnewscale", "ggprism",
  "ggsignif", "ggstar", "ggpmisc", "ggalluvial", "openxlsx", "rstatix",
  "pROC", "PRROC", "colorspace", "gridExtra", "UpSetR", "VennDiagram",
  "WGCNA", "data.table", "R6", "ape", "picante", "phangorn", "tidyverse",
  "ggthemes", "factoextra", "corrplot", "remotes", "devtools", "microeco"
)

bioc_pkgs <- c("phyloseq", "microbiome", "edgeR", "DESeq2", "ggtree", "dada2")

missing_cran <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran)) {
  message("Installing CRAN packages: ", paste(missing_cran, collapse = ", "))
  install.packages(missing_cran, lib = lib)
}

missing_bioc <- bioc_pkgs[!vapply(bioc_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_bioc)) {
  message("Installing Bioconductor packages: ", paste(missing_bioc, collapse = ", "))
  BiocManager::install(missing_bioc, lib = lib, update = FALSE, ask = FALSE)
}

local_pkgs <- c(amplicon = "workflows/amplicon", file2meco = "workflows/file2meco")
for (pkg in names(local_pkgs)) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message("Installing local package: ", pkg)
    remotes::install_local(local_pkgs[[pkg]], lib = lib, upgrade = "never", dependencies = TRUE)
  }
}

cat("\n=== R package status ===\n")
check <- c("amplicon", "microeco", "file2meco", "phyloseq", "vegan", "ggplot2", "dada2", "microbiome", "ggtree", "DESeq2", "edgeR")
for (p in check) {
  ok <- requireNamespace(p, quietly = TRUE)
  ver <- if (ok) as.character(packageVersion(p)) else "MISSING"
  cat(sprintf("%-12s %s\n", p, ver))
}
