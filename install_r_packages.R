#!/usr/bin/env Rscript

# Additional CRAN packages.
install.packages(c(
    "ModelMetrics", "ROCR", "doParallel", "foreach", "plyr", "ggpubr", "ggridges", "ggrepel",
    "PerformanceAnalytics", "pheatmap", "VennDiagram", "gridExtra"
))

# Bioconductor packages
BiocManager::install(
    c("Biostrings", "org.Hs.eg.db", "org.Mm.eg.db", "DESeq2", "SummarizedExperiment"),
    update = FALSE, ask = FALSE
)
