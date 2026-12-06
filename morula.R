# Check "13.4% of the overexpressed genes in Day0 bots vs progenitors are genes activated at the morula stage"
# Morula reference: Yan et al. 2013 NSMB single-cell RNA-seq, GEO GSE36552 (per-cell RPKM tables).
suppressPackageStartupMessages({ library(limma); library(edgeR) })

# --- Yan 2013: mean RPKM per stage ---
ss <- readLines("data/yan2013/samples.tsv")
files <- regmatches(ss, regexpr("GSM[0-9]+_Sample_[A-Z0-9]+\\.expression\\.txt\\.gz", ss))
# morula cells are GSM922178-GSM922193; 8-cell are GSM922158-GSM922177 (from the GEO sample titles)
gsmn <- as.integer(sub("GSM([0-9]+)_.*", "\\1", files))
stage <- ifelse(gsmn >= 922178, "morula", "8cell")
read1 <- function(f) { d <- read.delim(file.path("data/yan2013", f), header = FALSE, skip = 1, stringsAsFactors = FALSE)
  setNames(tapply(d[[5]], d[[1]], max), NULL) -> v; names(v) <- names(tapply(d[[5]], d[[1]], max)); v }
mats <- lapply(files, read1)
# each per-cell file lists only detected genes, so take the union and fill missing with 0
genesY <- Reduce(union, lapply(mats, names))
M <- sapply(mats, function(v) { z <- unname(v[genesY]); z[is.na(z)] <- 0; z })
rownames(M) <- genesY
mor <- rowMeans(M[, stage == "morula"]); c8 <- rowMeans(M[, stage == "8cell"])
cat("Yan cells: morula", sum(stage == "morula"), " 8-cell", sum(stage == "8cell"), " genes", length(genesY), "\n")
sets <- list(
  `morula RPKM>2` = names(mor)[mor > 2],
  `activated: morula>2 & 8cell<=2` = names(mor)[mor > 2 & c8 <= 2],
  `activated: morula>2 & >2x 8cell` = names(mor)[mor > 2 & mor > 2 * (c8 + 0.1)])
print(sapply(sets, length))

# --- Anthrobot DE (lab pipeline) ---
counts <- readRDS("data/GSE281379_tx2gene_counts.rds")
grp <- sub("_Replicate.*", "", gsub("^[A-Z][0-9]+_P[0-9]+_", "", colnames(counts)))
g <- relevel(factor(grp), "Progenitor_Cells")
hg <- read.delim("data/hgnc_complete_set.txt", quote = "", stringsAsFactors = FALSE)
sym <- setNames(hg$symbol, hg$ensembl_gene_id)
x <- DGEList(counts); x <- x[rowSums(cpm(x) > 0.29) >= 3, , keep.lib.sizes = FALSE]; x <- normLibSizes(x)
des <- model.matrix(~0 + g); colnames(des) <- levels(g)
y <- voom(x, des, span = 0.6); fit <- lmFit(y, des)
cm <- makeContrasts(D0_vs_Prog = Day_0_Bots - Progenitor_Cells, D10_vs_Prog = Day_10_Bots - Progenitor_Cells,
                    ALI_vs_Prog = ALI_Culture - Progenitor_Cells, D0_vs_ALI = Day_0_Bots - ALI_Culture, levels = des)
f2 <- eBayes(contrasts.fit(fit, cm))
s <- sym[rownames(x)]; inY <- !is.na(s) & s %in% genesY
cat("Tested anthrobot genes also measured in Yan:", sum(inY), "of", nrow(x), "\n")

rows <- list()
for (k in colnames(cm)) {
  tt <- topTable(f2, coef = k, number = Inf, sort.by = "none")
  for (rule in c("FDR<.05 lFC>1", "FDR<.05 lFC>2", "p<.005 lFC>4")) {
    up <- switch(rule, "FDR<.05 lFC>1" = tt$adj.P.Val < .05 & tt$logFC > 1,
                 "FDR<.05 lFC>2" = tt$adj.P.Val < .05 & tt$logFC > 2,
                 "p<.005 lFC>4" = tt$P.Value < .005 & tt$logFC > 4)
    for (nm in names(sets)) {
      inS <- s %in% sets[[nm]]
      a <- sum(up & inY & inS); b <- sum(up & inY); A <- sum(inY & inS); B <- sum(inY)
      ft <- fisher.test(matrix(c(a, b - a, A - a, B - A - b + a), 2))
      rows[[length(rows) + 1]] <- data.frame(contrast = k, up_rule = rule, morula_set = nm,
        up_genes = b, in_set = a, pct_up = round(100 * a / b, 1),
        pct_all_tested = round(100 * A / B, 1), odds_ratio = round(ft$estimate, 2), p = signif(ft$p.value, 2))
    }
  }
}
res <- do.call(rbind, rows)
print(res, row.names = FALSE)
write.csv(res, "out/morula_overlap.csv", row.names = FALSE)

# Same denominator the paper may have used: % of up-DEGs (all, incl. genes absent from Yan)
cat("\nUsing all up-DEGs as denominator (genes missing from Yan counted as not-morula):\n")
for (k in c("D0_vs_Prog", "ALI_vs_Prog")) {
  tt <- topTable(f2, coef = k, number = Inf, sort.by = "none")
  up <- tt$adj.P.Val < .05 & tt$logFC > 1
  for (nm in names(sets)) cat(sprintf("  %-12s %-34s %5.1f%%  (all tested genes: %4.1f%%)\n", k, nm,
      100 * mean((s %in% sets[[nm]])[up]), 100 * mean(s %in% sets[[nm]])))
}
