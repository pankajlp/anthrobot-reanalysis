# Installs the R packages used here into ./Rlib (run: Rscript install_packages.R)
dir.create("Rlib", showWarnings = FALSE); .libPaths(c("Rlib", .libPaths())); options(timeout = 3000)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", lib = "Rlib", repos = "https://cloud.r-project.org")
BiocManager::install(c("limma", "edgeR", "fgsea", "AnnotationDbi", "org.Hs.eg.db", "GO.db"), lib = "Rlib", update = FALSE, ask = FALSE)
