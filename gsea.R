# Check the GO enrichment claims: "embryonic patterning" / "multicellular organism development"
# up in Day-0 bots vs progenitors. The lab used clusterProfiler::gseGO on signed z-scores (from limma
# p-values), BH < 0.05, gene-set size 3-800. Here: fgsea on the same signed z, GO BP from org.Hs.eg.db.
suppressPackageStartupMessages({ library(limma); library(edgeR); library(fgsea)
  library(AnnotationDbi); library(org.Hs.eg.db); library(GO.db) })
set.seed(1)
counts <- readRDS("data/GSE281379_tx2gene_counts.rds")
grp <- sub("_Replicate.*", "", gsub("^[A-Z][0-9]+_P[0-9]+_", "", colnames(counts)))
g <- relevel(factor(grp), "Progenitor_Cells")
x <- DGEList(counts); x <- x[rowSums(cpm(x) > 0.29) >= 3, , keep.lib.sizes = FALSE]; x <- normLibSizes(x)
des <- model.matrix(~0 + g); colnames(des) <- levels(g)
y <- voom(x, des, span = 0.6); fit <- lmFit(y, des)
cm <- makeContrasts(D0_vs_Prog = Day_0_Bots - Progenitor_Cells, ALI_vs_Prog = ALI_Culture - Progenitor_Cells,
                    D0_vs_ALI = Day_0_Bots - ALI_Culture, D10_vs_Prog = Day_10_Bots - Progenitor_Cells, levels = des)
f2 <- eBayes(contrasts.fit(fit, cm))

# GO BP sets (with descendants) keyed by Ensembl gene
go <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = rownames(x), keytype = "ENSEMBL",
                                             columns = c("GOALL", "ONTOLOGYALL")))
go <- unique(go[!is.na(go$GOALL) & go$ONTOLOGYALL == "BP", c("ENSEMBL", "GOALL")])
sets <- split(go$ENSEMBL, go$GOALL)
sets <- sets[lengths(sets) >= 10 & lengths(sets) <= 800]
term <- suppressMessages(AnnotationDbi::select(GO.db, keys = names(sets), columns = "TERM", keytype = "GOID"))
tname <- setNames(term$TERM, term$GOID)
cat("GO BP sets tested:", length(sets), "\n")

res <- list()
for (k in colnames(cm)) {
  tt <- topTable(f2, coef = k, number = Inf, sort.by = "none")
  z <- sign(tt$t) * qnorm(tt$P.Value / 2, lower.tail = FALSE); z[!is.finite(z)] <- sign(tt$t[!is.finite(z)]) * 38
  names(z) <- rownames(tt)
  r <- suppressWarnings(fgseaMultilevel(sets, z, eps = 0, nproc = 4))
  r$term <- tname[r$pathway]; r$rank <- rank(-r$NES)
  res[[k]] <- r
  cat(sprintf("\n== %s: %d sets BH<0.05 (%d up, %d down) of %d\n", k, sum(r$padj < .05),
              sum(r$padj < .05 & r$NES > 0), sum(r$padj < .05 & r$NES < 0), nrow(r)))
  print(head(r[order(-r$NES), c("term", "NES", "padj", "size")], 15))
}

focus <- c("multicellular organism development", "embryo development", "embryonic morphogenesis",
           "pattern specification process", "regionalization", "anterior/posterior pattern specification",
           "dorsal/ventral pattern formation", "determination of left/right symmetry",
           "embryonic organ development", "gastrulation", "cell fate commitment",
           "cilium assembly", "cilium movement", "axoneme assembly")
tab <- do.call(rbind, lapply(focus, function(t) {
  row <- data.frame(term = t)
  for (k in names(res)) { r <- res[[k]][res[[k]]$term == t, ]
    row[[paste0(k, "_NES")]] <- if (nrow(r)) round(r$NES, 2) else NA
    row[[paste0(k, "_padj")]] <- if (nrow(r)) signif(r$padj, 2) else NA
    row[[paste0(k, "_rank")]] <- if (nrow(r)) paste0(r$rank, "/", nrow(res[[k]])) else NA }
  row }))
cat("\nFocus terms (NES > 0 = up in first group):\n"); print(tab, row.names = FALSE)
write.csv(tab, "out/gsea_focus_terms.csv", row.names = FALSE)
for (k in names(res)) { r <- res[[k]][order(res[[k]]$padj), ]
  r$leadingEdge <- sapply(r$leadingEdge, paste, collapse = ";")
  write.csv(as.data.frame(r[, c("pathway", "term", "NES", "pval", "padj", "size")]), sprintf("out/gsea_GO_BP_%s.csv", k), row.names = FALSE) }

# How similar are the bot and ALI GO profiles?
m <- merge(res$D0_vs_Prog[, c("pathway", "NES")], res$ALI_vs_Prog[, c("pathway", "NES")], by = "pathway")
cat("\nCorrelation of GO NES, D0_vs_Prog vs ALI_vs_Prog: r =", round(cor(m$NES.x, m$NES.y), 3), "\n")
sigD0 <- res$D0_vs_Prog$pathway[res$D0_vs_Prog$padj < .05 & res$D0_vs_Prog$NES > 0]
sigALI <- res$ALI_vs_Prog$pathway[res$ALI_vs_Prog$padj < .05 & res$ALI_vs_Prog$NES > 0]
cat("GO terms up in D0 bots:", length(sigD0), " also up in ALI:", length(intersect(sigD0, sigALI)),
    sprintf("(%.0f%%)\n", 100 * length(intersect(sigD0, sigALI)) / length(sigD0)))
