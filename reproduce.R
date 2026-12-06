# Reproduce the GSE281379 (Anthrobots) differential-expression analysis,
# following the lab's own pipeline published in GSE281379_gizem_rnaseq.html:
# edgeR filter + TMM, voom, limma moderated t, all pairwise group contrasts.
suppressPackageStartupMessages({ library(limma); library(edgeR) })
dir.create("out", showWarnings = FALSE)

counts <- readRDS("data/GSE281379_tx2gene_counts.rds")
grp <- sub("^[A-z][0-9]+_[A-z][0-9]+_|_Replicate.*", "", colnames(counts))
grp <- gsub("^[A-Z][0-9]+_P[0-9]+_", "", grp)
grp <- sub("_Replicate.*", "", grp)
pheno <- data.frame(Sample = colnames(counts), Group = factor(grp),
                    Passage = sub("^[A-Z][0-9]+_(P[0-9]+)_.*", "\\1", colnames(counts)))
pheno$Group <- relevel(pheno$Group, "Progenitor_Cells")
print(pheno)

# symbols from HGNC
hg <- read.delim("data/hgnc_complete_set.txt", quote = "", stringsAsFactors = FALSE)
sym <- setNames(hg$symbol, hg$ensembl_gene_id)

run <- function(cnt, ph, label) {
  x <- DGEList(cnt)
  cpmCutoff <- round(1e7 / mean(colSums(cnt)), 2)
  grpNum <- round(mean(table(droplevels(ph$Group))))
  x <- x[rowSums(cpm(x) > cpmCutoff) >= grpNum, , keep.lib.sizes = FALSE]
  x <- calcNormFactors(x)
  des <- model.matrix(~0 + Group, droplevels(ph)); colnames(des) <- sub("Group", "", colnames(des))
  y <- voom(x, des, span = 0.6)
  fit <- lmFit(y, des)
  cm <- makeContrasts(D0_vs_Prog = Day_0_Bots - Progenitor_Cells,
                      D10_vs_Prog = Day_10_Bots - Progenitor_Cells,
                      D10_vs_D0 = Day_10_Bots - Day_0_Bots, levels = des)
  fit2 <- eBayes(contrasts.fit(fit, cm))
  cat(sprintf("\n== %s: cpmCutoff=%.2f minSamples=%d genes=%d normFactors=%.2f-%.2f\n",
              label, cpmCutoff, grpNum, nrow(x), min(x$samples$norm.factors), max(x$samples$norm.factors)))
  res <- lapply(colnames(cm), function(k) {
    tt <- topTable(fit2, coef = k, number = Inf, sort.by = "none")
    tt$symbol <- sym[rownames(tt)]; tt
  }); names(res) <- colnames(cm)
  list(res = res, y = y, x = x)
}

deg_table <- function(res) {
  do.call(rbind, lapply(names(res), function(k) {
    tt <- res[[k]]
    f <- function(sel) sprintf("%d (%d up / %d down)", sum(sel), sum(sel & tt$logFC > 0), sum(sel & tt$logFC < 0))
    data.frame(contrast = k,
      `FDR<0.05 & |lFC|>1` = f(tt$adj.P.Val < 0.05 & abs(tt$logFC) > 1),
      `p<0.005 (any FC)`   = f(tt$P.Value < 0.005),
      `p<0.005 & |lFC|>4`  = f(tt$P.Value < 0.005 & abs(tt$logFC) > 4),
      `p<0.005 & lFC>4`    = sum(tt$P.Value < 0.005 & tt$logFC > 4),
      `FDR<0.05 any FC`    = f(tt$adj.P.Val < 0.05),
      `lFC>2 & FDR<0.05`   = sum(tt$adj.P.Val < 0.05 & tt$logFC > 2),
      `lFC>2 & p<0.05`     = sum(tt$P.Value < 0.05 & tt$logFC > 2),
      `lFC>2 (no test)`    = sum(tt$logFC > 2),
      check.names = FALSE)
  }))
}

genes <- c("FOXA1", "FOXA2", "FOXC1", "BMP7", "HESX1", "FOXP2", "SHH")
gene_table <- function(res, y) {
  do.call(rbind, lapply(names(res), function(k) {
    tt <- res[[k]]; tt <- tt[tt$symbol %in% genes, ]
    data.frame(contrast = k, gene = tt$symbol, AveLogCPM = round(tt$AveExpr, 2),
               logFC = round(tt$logFC, 2), P = signif(tt$P.Value, 2), FDR = signif(tt$adj.P.Val, 2))
  }))
}

main <- run(counts, pheno, "FULL (lab pipeline, all 13 samples)")
dt <- deg_table(main$res); print(dt, row.names = FALSE)
write.csv(dt, "out/deg_counts.csv", row.names = FALSE)
gt <- gene_table(main$res, main$y); print(gt, row.names = FALSE)
write.csv(gt, "out/named_genes.csv", row.names = FALSE)
missing <- setdiff(genes, main$res[[1]]$symbol)
cat("Named genes removed by expression filter:", paste(missing, collapse = ", "), "\n")
for (k in names(main$res)) write.csv(main$res[[k]], sprintf("out/limma_%s.csv", k))

# raw logCPM per sample for the named genes (incl. filtered ones)
lc <- cpm(calcNormFactors(DGEList(counts)), log = TRUE, prior.count = 1)
ids <- names(sym)[sym %in% genes]; ids <- ids[ids %in% rownames(lc)]
m <- round(lc[ids, order(pheno$Group)], 1); rownames(m) <- sym[ids]
colnames(m) <- paste0(substr(as.character(pheno$Group[order(pheno$Group)]), 1, 8), "_", pheno$Passage[order(pheno$Group)])
cat("\nlogCPM per sample (named genes):\n"); print(m)
write.csv(m, "out/named_genes_logcpm_per_sample.csv")
rc <- round(counts[ids, order(pheno$Group)]); rownames(rc) <- sym[ids]; colnames(rc) <- colnames(m)
cat("\nRaw counts per sample (named genes):\n"); print(rc)

# Sensitivity 1: drop the 104M-read day-0 sample (C6)
s1 <- pheno$Sample != "C6_P2_Day_0_Bots_Replicate_3"
r1 <- run(counts[, s1], droplevels(pheno[s1, ]), "SENS: drop C6 (104M reads)")
print(deg_table(r1$res), row.names = FALSE); print(gene_table(r1$res, r1$y), row.names = FALSE)

# Sensitivity 2: only the 5 groups' bots + progenitors (drop ALI & bridge from variance estimate)
s2 <- pheno$Group %in% c("Progenitor_Cells", "Day_0_Bots", "Day_10_Bots")
r2 <- run(counts[, s2], droplevels(pheno[s2, ]), "SENS: only Prog/D0/D10 samples")
print(deg_table(r2$res), row.names = FALSE); print(gene_table(r2$res, r2$y), row.names = FALSE)

# Correlation structure: are day-0 bots closer to their own passage progenitor?
cat("\nSample correlation (logCPM, filtered genes):\n")
print(round(cor(main$y$E), 3)[, grepl("Prog|Day_0", colnames(main$y$E))])
