# Check the "shift toward evolutionarily ancient genes" claim (paper Fig 2E/F).
# Paper used Litman & Stein 2019 ages (paywalled supplement). We use the open consensus ages
# that Litman built on: Liebeskind, McWhite & Marcotte 2016 (github marcottelab/Gene-Ages, main_HUMAN.csv).
suppressPackageStartupMessages({ library(limma); library(edgeR) })
counts <- readRDS("data/GSE281379_tx2gene_counts.rds")
grp <- sub("_Replicate.*", "", gsub("^[A-Z][0-9]+_P[0-9]+_", "", colnames(counts)))
g <- relevel(factor(grp), "Progenitor_Cells")

# ages: UniProt -> Ensembl gene via HGNC
ages <- read.csv("data/ages/main_HUMAN.csv", stringsAsFactors = FALSE)
names(ages)[1] <- "uniprot"
hg <- read.delim("data/hgnc_complete_set.txt", quote = "", stringsAsFactors = FALSE)
hg <- hg[hg$locus_group == "protein-coding gene" & hg$ensembl_gene_id != "", ]
up <- strsplit(hg$uniprot_ids, "\\|")
map <- data.frame(ens = rep(hg$ensembl_gene_id, lengths(up)), uniprot = unlist(up))
map <- merge(map, ages[, c("uniprot", "modeAge")])
map <- map[!duplicated(map$ens), ]
lev <- c("Cellular_organisms", "Euk_Archaea", "Euk+Bac", "Eukaryota", "Opisthokonta",
         "Eumetazoa", "Vertebrata", "Mammalia")
age <- factor(setNames(map$modeAge, map$ens)[rownames(counts)], levels = lev)
cat("Protein-coding genes with an age:", sum(!is.na(age)), "\n")
# collapse: "All living organisms" = genes shared with prokaryotes
old <- as.character(age)
old[old %in% c("Cellular_organisms", "Euk_Archaea", "Euk+Bac")] <- "Prokaryote-shared (all life)"
old <- setNames(factor(old, levels = c("Prokaryote-shared (all life)", lev[4:8])), rownames(counts))

# --- Fig 2E analogue: genes with group-mean CPM > 1, by stratum ---
x0 <- normLibSizes(DGEList(counts)); cp <- cpm(x0)
gm <- sapply(levels(g), function(k) rowMeans(cp[, g == k, drop = FALSE]))
expr <- sapply(levels(g), function(k) table(old[gm[, k] > 1]))
cat("\nExpressed genes (group-mean CPM > 1) per stratum:\n"); print(expr)
cat("\nShare of expressed genes that are prokaryote-shared:\n")
print(round(100 * expr[1, ] / colSums(expr), 2))

# --- Fig 2F analogue: up-regulated DEGs (logFC > 2) by stratum, with enrichment test ---
x <- x0[rowSums(cpm(x0) > 0.29) >= 3, , keep.lib.sizes = FALSE]; x <- normLibSizes(x)
des <- model.matrix(~0 + g); colnames(des) <- levels(g)
y <- voom(x, des, span = 0.6); fit <- lmFit(y, des)
cm <- makeContrasts(D0_vs_Prog = Day_0_Bots - Progenitor_Cells, D10_vs_Prog = Day_10_Bots - Progenitor_Cells,
                    ALI_vs_Prog = ALI_Culture - Progenitor_Cells, D0_vs_ALI = Day_0_Bots - ALI_Culture,
                    D10_vs_ALI = Day_10_Bots - ALI_Culture, levels = des)
f2 <- eBayes(contrasts.fit(fit, cm))
bg <- old[rownames(x)]; ok <- !is.na(bg)
res <- do.call(rbind, lapply(colnames(cm), function(k) {
  tt <- topTable(f2, coef = k, number = Inf, sort.by = "none")
  do.call(rbind, lapply(c(up = 1, down = -1), function(s) {
    sel <- tt$adj.P.Val < 0.05 & s * tt$logFC > 2
    a <- sum(sel & ok & bg == levels(bg)[1]); b <- sum(sel & ok)
    A <- sum(ok & bg == levels(bg)[1]); B <- sum(ok)
    ft <- fisher.test(matrix(c(a, b - a, A - a, B - A - (b - a)), 2))
    m <- sum(sel & ok & bg == "Mammalia")
    data.frame(contrast = k, dir = ifelse(s > 0, "up", "down"), DEGs_with_age = b,
               prok_shared = a, pct_prok = round(100 * a / b, 1), pct_background = round(100 * A / B, 1),
               odds_ratio = round(ft$estimate, 2), p = signif(ft$p.value, 2),
               pct_mammal = round(100 * m / b, 1),
               pct_mammal_bg = round(100 * sum(ok & bg == "Mammalia") / B, 1))
  }))
}))
cat("\nDEGs (FDR<.05, |logFC|>2): share that are prokaryote-shared vs all tested genes\n")
print(res, row.names = FALSE)
write.csv(res, "out/phylostrata_enrichment.csv", row.names = FALSE)
write.csv(expr, "out/phylostrata_expressed_counts.csv")

# Full stratum profile of up-DEGs vs background, Day 0 vs progenitor and ALI vs progenitor
prof <- sapply(c("D0_vs_Prog", "ALI_vs_Prog", "D0_vs_ALI"), function(k) {
  tt <- topTable(f2, coef = k, number = Inf, sort.by = "none")
  sel <- tt$adj.P.Val < 0.05 & tt$logFC > 2 & ok
  round(100 * prop.table(table(bg[sel])), 1)
})
prof <- cbind(background = round(100 * prop.table(table(bg[ok])), 1), prof)
cat("\nStratum profile (%) of up-regulated genes:\n"); print(prof)
