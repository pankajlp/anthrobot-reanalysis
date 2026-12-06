# How much of the "bots vs progenitor" signal is ordinary airway differentiation?
# ALI culture = the standard way to differentiate the same NHBE cells into normal airway epithelium.
suppressPackageStartupMessages({ library(limma); library(edgeR) })
counts <- readRDS("data/GSE281379_tx2gene_counts.rds")
grp <- sub("_Replicate.*", "", gsub("^[A-Z][0-9]+_P[0-9]+_", "", colnames(counts)))
g <- relevel(factor(grp), "Progenitor_Cells")
hg <- read.delim("data/hgnc_complete_set.txt", quote = "", stringsAsFactors = FALSE)
sym <- setNames(hg$symbol, hg$ensembl_gene_id)

x <- DGEList(counts); x <- x[rowSums(cpm(x) > 0.29) >= 3, , keep.lib.sizes = FALSE]; x <- normLibSizes(x)
des <- model.matrix(~0 + g); colnames(des) <- levels(g)
y <- voom(x, des, span = 0.6); fit <- lmFit(y, des)
cm <- makeContrasts(D0P = Day_0_Bots - Progenitor_Cells, ALIP = ALI_Culture - Progenitor_Cells,
                    D0ALI = Day_0_Bots - ALI_Culture, D10ALI = Day_10_Bots - ALI_Culture, levels = des)
f2 <- eBayes(contrasts.fit(fit, cm))
tt <- function(k) topTable(f2, coef = k, number = Inf, sort.by = "none")
d0p <- tt("D0P"); alip <- tt("ALIP"); d0a <- tt("D0ALI"); d10a <- tt("D10ALI")
sig <- function(t, s) t$adj.P.Val < 0.05 & s * t$logFC > 1

cat("Genes up in Day-0 bots vs progenitors (FDR<.05, lFC>1):", sum(sig(d0p, 1)), "\n")
cat("  ...of which also up in ALI vs progenitors:", sum(sig(d0p, 1) & sig(alip, 1)),
    sprintf("(%.0f%%)\n", 100 * mean(sig(alip, 1)[sig(d0p, 1)])))
cat("Genes down in Day-0 bots vs progenitors:", sum(sig(d0p, -1)), " ...also down in ALI:",
    sum(sig(d0p, -1) & sig(alip, -1)), sprintf("(%.0f%%)\n", 100 * mean(sig(alip, -1)[sig(d0p, -1)])))
cat("Correlation of logFC (D0 vs Prog) with (ALI vs Prog), all genes: r =",
    round(cor(d0p$logFC, alip$logFC), 3), "\n")
cat("Day-0 bots vs ALI, DEGs (FDR<.05,|lFC|>1):", sum(sig(d0a, 1)), "up /", sum(sig(d0a, -1)), "down\n")
cat("Day-10 bots vs ALI, DEGs:", sum(sig(d10a, 1)), "up /", sum(sig(d10a, -1)), "down\n")

genes <- c("FOXA1", "FOXA2", "FOXC1", "BMP7", "HESX1", "FOXP2", "SHH")
ids <- rownames(d0p)[sym[rownames(d0p)] %in% genes]
out <- data.frame(gene = sym[ids],
  D0_vs_Prog = round(d0p[ids, "logFC"], 2), ALI_vs_Prog = round(alip[ids, "logFC"], 2),
  D0_vs_ALI = round(d0a[ids, "logFC"], 2), D0_vs_ALI_FDR = signif(d0a[ids, "adj.P.Val"], 2),
  D10_vs_ALI = round(d10a[ids, "logFC"], 2), D10_vs_ALI_FDR = signif(d10a[ids, "adj.P.Val"], 2))
print(out, row.names = FALSE); write.csv(out, "out/named_genes_vs_ALI.csv", row.names = FALSE)

# Cilia marker sanity check (bots swim with cilia; ALI should have them too)
cil <- c("FOXJ1", "DNAH5", "DNALI1", "TPPP3", "KRT5", "TP63", "MUC5AC", "SCGB1A1")
ids2 <- rownames(d0p)[sym[rownames(d0p)] %in% cil]
print(data.frame(gene = sym[ids2], D0_vs_Prog = round(d0p[ids2, "logFC"], 1),
                 ALI_vs_Prog = round(alip[ids2, "logFC"], 1), D0_vs_ALI = round(d0a[ids2, "logFC"], 1)), row.names = FALSE)
cat("\nTop 10 genes by p, Day-0 vs progenitor:\n")
o <- head(order(d0p$P.Value), 10)
print(data.frame(gene = unname(sym[rownames(d0p)[o]]), ensembl = rownames(d0p)[o], logFC = round(d0p$logFC[o], 2)), row.names = FALSE)
