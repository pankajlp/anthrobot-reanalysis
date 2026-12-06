# Follow-ups to gsea.R: (1) "multicellular organism development" (too big for the 10-800 size filter)
# (2) is "determination of left/right symmetry" carried by motile-cilia genes?
# (3) do the patterning terms survive after removing cilium genes?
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
                    D0_vs_ALI = Day_0_Bots - ALI_Culture, levels = des)
f2 <- eBayes(contrasts.fit(fit, cm))
go <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = rownames(x), keytype = "ENSEMBL",
                                             columns = c("GOALL", "ONTOLOGYALL")))
go <- unique(go[!is.na(go$GOALL) & go$ONTOLOGYALL == "BP", c("ENSEMBL", "GOALL")])
allsets <- split(go$ENSEMBL, go$GOALL)
id <- function(t) AnnotationDbi::select(GO.db, keys = t, columns = "GOID", keytype = "TERM")$GOID
terms <- c("multicellular organism development", "pattern specification process", "regionalization",
           "embryonic morphogenesis", "determination of left/right symmetry")
cil <- unique(c(allsets[[id("cilium organization")]], allsets[[id("cilium movement")]]))
S <- lapply(terms, function(t) allsets[[id(t)]]); names(S) <- terms
S2 <- lapply(S, setdiff, cil); names(S2) <- paste(terms, "(cilium genes removed)")
cat("Share of each set that is cilium genes:\n"); print(round(sapply(S, function(s) mean(s %in% cil)), 2))
for (k in colnames(cm)) {
  tt <- topTable(f2, coef = k, number = Inf, sort.by = "none")
  z <- sign(tt$t) * qnorm(tt$P.Value / 2, lower.tail = FALSE); z[!is.finite(z)] <- 38 * sign(tt$t[!is.finite(z)])
  names(z) <- rownames(tt)
  r <- suppressWarnings(fgseaMultilevel(c(S, S2), z, eps = 0, minSize = 5, maxSize = 1e5))
  cat("\n==", k, "\n"); print(as.data.frame(r[, c("pathway", "NES", "pval", "size")]))
}
