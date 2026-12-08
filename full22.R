# Reanalysis with all 22 GSE281379 samples, re-quantified from SRA (quant/run_quant.sh).
# GEO's counts matrix has only 13 samples. The 9 missing ones include every passage-4
# progenitor and Day-0 sample, so passage and group could not be separated before.
# NOTE: SRA holds one of the two sequencing lanes per sample (about half the reads the lab used).
# Part A checks that this does not change the 13-sample results.
suppressPackageStartupMessages({ library(limma); library(edgeR) })
dir.create("out", showWarnings = FALSE)

# ---- gene-level counts: sum kallisto est_counts per gene (= tximport countsFromAbundance="no")
t2g <- read.delim("ref/tx2gene.tsv", header = FALSE, col.names = c("tx", "gene"))
dirs <- sort(list.dirs("quant/kallisto", recursive = FALSE))
stopifnot(length(dirs) == 22, all(file.exists(file.path(dirs, "abundance.tsv"))))
counts <- sapply(dirs, function(d) {
  a <- read.delim(file.path(d, "abundance.tsv"))
  tapply(a$est_counts, factor(t2g$gene[match(a$target_id, t2g$tx)]), sum)
})
colnames(counts) <- basename(dirs)
saveRDS(counts, "out/full22_gene_counts.rds")

parse <- function(s) {
  g <- sub("_Replicate.*", "", gsub("^[A-Z][0-9]+_P[0-9]+_", "", s))
  data.frame(Sample = s, Group = relevel(factor(g), "Progenitor_Cells"),
             Passage = sub("^[A-Z][0-9]+_(P[0-9]+)_.*", "\\1", s), stringsAsFactors = FALSE)
}
pheno <- parse(colnames(counts))
lab <- readRDS("data/GSE281379_tx2gene_counts.rds")
pheno$in_GEO_counts <- sub("_Replicate.*", "", pheno$Sample) %in% sub("_Replicate.*", "", colnames(lab))
pheno$Mreads <- round(colSums(counts) / 1e6, 1)
cat("== Samples\n"); print(pheno[order(pheno$Group, pheno$Passage), ], row.names = FALSE)
cat("\nGroup x passage:\n"); print(table(pheno$Group, pheno$Passage))

hg <- read.delim("data/hgnc_complete_set.txt", quote = "", stringsAsFactors = FALSE)
sym <- setNames(hg$symbol, hg$ensembl_gene_id)
genes <- c("FOXA1", "FOXA2", "FOXC1", "BMP7", "HESX1", "FOXP2", "SHH")

# ---- the lab's pipeline (same as reproduce.R), optional extra covariate
run <- function(cnt, ph, label, covar = NULL, contr = NULL) {
  ph <- droplevels(ph)
  x <- DGEList(cnt)
  cpmCutoff <- round(1e7 / mean(colSums(cnt)), 2)
  grpNum <- round(mean(table(ph$Group)))
  x <- x[rowSums(cpm(x) > cpmCutoff) >= grpNum, , keep.lib.sizes = FALSE]
  x <- calcNormFactors(x)
  f <- if (is.null(covar)) ~0 + Group else as.formula(paste("~0 + Group +", covar))
  des <- model.matrix(f, ph); colnames(des) <- sub("^Group", "", colnames(des))
  y <- voom(x, des, span = 0.6); fit <- lmFit(y, des)
  lv <- levels(ph$Group)
  all <- c(D0_vs_Prog = "Day_0_Bots - Progenitor_Cells", D10_vs_Prog = "Day_10_Bots - Progenitor_Cells",
           D10_vs_D0 = "Day_10_Bots - Day_0_Bots", ALI_vs_Prog = "ALI_Culture - Progenitor_Cells",
           D0_vs_ALI = "Day_0_Bots - ALI_Culture")
  need <- lapply(strsplit(all, " - "), function(v) all(v %in% lv))
  all <- all[unlist(need)]; if (!is.null(contr)) all <- all[intersect(contr, names(all))]
  cm <- makeContrasts(contrasts = all, levels = des); colnames(cm) <- names(all)
  fit2 <- eBayes(contrasts.fit(fit, cm))
  cat(sprintf("\n== %s: n=%d cpmCutoff=%.2f minSamples=%d genes=%d\n", label, ncol(cnt), cpmCutoff, grpNum, nrow(x)))
  res <- lapply(colnames(cm), function(k) {
    tt <- topTable(fit2, coef = k, number = Inf, sort.by = "none"); tt$symbol <- sym[rownames(tt)]; tt })
  names(res) <- colnames(cm); res
}
degs <- function(res, label) {
  d <- do.call(rbind, lapply(names(res), function(k) { tt <- res[[k]]
    s <- tt$adj.P.Val < 0.05 & abs(tt$logFC) > 1
    data.frame(analysis = label, contrast = k, DEGs = sum(s), up = sum(s & tt$logFC > 0), down = sum(s & tt$logFC < 0)) }))
  print(d, row.names = FALSE); d
}
named <- function(res, label) {
  d <- do.call(rbind, lapply(intersect(c("D0_vs_Prog", "D10_vs_D0", "D0_vs_ALI"), names(res)), function(k) {
    tt <- res[[k]]; tt <- tt[tt$symbol %in% genes, ]
    data.frame(analysis = label, contrast = k, gene = tt$symbol, logFC = round(tt$logFC, 2), FDR = signif(tt$adj.P.Val, 2)) }))
  w <- reshape(d[, -1], idvar = "gene", timevar = "contrast", direction = "wide")
  cat("Named genes (", label, "):\n"); print(w[match(intersect(genes, w$gene), w$gene), ], row.names = FALSE); d
}

# =========================== A. does our quantification match the lab's?
cat("\n\n######## A. Our re-quantification vs the lab's counts (13 shared samples)\n")
key <- sub("_Replicate.*", "", colnames(lab))
ours13 <- counts[, match(key, sub("_Replicate.*", "", colnames(counts)))]
colnames(ours13) <- colnames(lab)
cg <- intersect(rownames(lab), rownames(ours13))
lc1 <- cpm(lab[cg, ], log = TRUE, prior.count = 1); lc2 <- cpm(ours13[cg, ], log = TRUE, prior.count = 1)
ex <- rowMeans(cpm(lab[cg, ])) > 1
qc <- data.frame(sample = colnames(lab), lab_Mcounts = round(colSums(lab) / 1e6, 1),
                 ours_Mcounts = round(colSums(ours13) / 1e6, 1),
                 ratio = round(colSums(ours13) / colSums(lab), 3))
qc$r_logCPM_expressed <- round(sapply(seq_len(ncol(lab)), function(i) cor(lc1[ex, i], lc2[ex, i])), 4)
print(qc, row.names = FALSE); write.csv(qc, "out/full22_quant_vs_lab.csv", row.names = FALSE)
ph13 <- parse(colnames(lab))
ra <- run(ours13, ph13, "A: lab pipeline on OUR counts, same 13 samples", contr = c("D0_vs_Prog", "D10_vs_D0", "ALI_vs_Prog", "D0_vs_ALI"))
dA <- degs(ra, "A_ours_13"); nA <- named(ra, "A_ours_13")
rl <- run(lab, ph13, "A: lab pipeline on LAB counts, 13 samples (reference)", contr = c("D0_vs_Prog", "D10_vs_D0", "ALI_vs_Prog", "D0_vs_ALI"))
dL <- degs(rl, "A_lab_13")
k <- intersect(rownames(ra$D0_vs_Prog), rownames(rl$D0_vs_Prog))
cat(sprintf("D0_vs_Prog logFC correlation, ours vs lab counts: r = %.3f over %d genes\n",
            cor(ra$D0_vs_Prog[k, "logFC"], rl$D0_vs_Prog[k, "logFC"]), length(k)))

# =========================== B. all 22 samples, lab pipeline
cat("\n\n######## B. All 22 samples, lab pipeline (group only)\n")
rb <- run(counts, pheno, "B: all 22, ~0+Group")
dB <- degs(rb, "B_all22"); nB <- named(rb, "B_all22")

# =========================== C. separating passage from group
cat("\n\n######## C. Passage-adjusted and within-passage analyses\n")
rc <- run(counts, pheno, "C1: all 22, ~0+Group+Passage", covar = "Passage")
dC <- degs(rc, "C1_passage_adjusted"); nC <- named(rc, "C1_passage_adjusted")
core <- pheno$Group %in% c("Progenitor_Cells", "Day_0_Bots", "Day_10_Bots")
rP2 <- run(counts[, core & pheno$Passage == "P2"], pheno[core & pheno$Passage == "P2", ], "C2: passage 2 only (Prog 2, D0 3, D10 2)")
dP2 <- degs(rP2, "C2_P2_only"); nP2 <- named(rP2, "C2_P2_only")
rP4 <- run(counts[, core & pheno$Passage == "P4"], pheno[core & pheno$Passage == "P4", ], "C3: passage 4 only (Prog 2, D0 3, D10 2)")
dP4 <- degs(rP4, "C3_P4_only"); nP4 <- named(rP4, "C3_P4_only")
k <- Reduce(intersect, list(rownames(rP2$D0_vs_Prog), rownames(rP4$D0_vs_Prog)))
cat(sprintf("\nD0_vs_Prog logFC, passage-2 vs passage-4 replicate experiments: r = %.3f over %d genes\n",
            cor(rP2$D0_vs_Prog[k, "logFC"], rP4$D0_vs_Prog[k, "logFC"]), length(k)))
s2 <- rP2$D0_vs_Prog[k, ]; s4 <- rP4$D0_vs_Prog[k, ]
sig2 <- s2$adj.P.Val < 0.05 & abs(s2$logFC) > 1; sig4 <- s4$adj.P.Val < 0.05 & abs(s4$logFC) > 1
cat(sprintf("DEGs in both passages: %d; same direction: %d (P2-only DEGs %d, P4-only DEGs %d)\n",
            sum(sig2 & sig4), sum(sig2 & sig4 & sign(s2$logFC) == sign(s4$logFC)), sum(sig2 & !sig4), sum(sig4 & !sig2)))

# raw counts for the named genes, every sample
ids <- names(sym)[sym %in% genes]; ids <- ids[ids %in% rownames(counts)]
o <- order(pheno$Group, pheno$Passage)
lcpm <- round(cpm(calcNormFactors(DGEList(counts)), log = TRUE, prior.count = 1)[ids, o], 1)
rownames(lcpm) <- sym[ids]
colnames(lcpm) <- paste0(substr(as.character(pheno$Group[o]), 1, 6), "_", pheno$Passage[o], ifelse(pheno$in_GEO_counts[o], "", "*"))
cat("\nlogCPM per sample (* = sample missing from GEO counts):\n"); print(lcpm[genes[genes %in% rownames(lcpm)], ])
write.csv(lcpm, "out/full22_named_genes_logcpm.csv")

# =========================== D. overlap with normal (ALI) differentiation
cat("\n\n######## D. Overlap with ALI differentiation (all 22, passage-adjusted)\n")
ov <- function(res, label) {
  a <- res$D0_vs_Prog; b <- res$ALI_vs_Prog
  up <- a$adj.P.Val < 0.05 & a$logFC > 1; dn <- a$adj.P.Val < 0.05 & a$logFC < -1
  aup <- b$adj.P.Val < 0.05 & b$logFC > 1; adn <- b$adj.P.Val < 0.05 & b$logFC < -1
  d <- data.frame(analysis = label, up_shared_with_ALI = round(mean(aup[up]), 3), down_shared_with_ALI = round(mean(adn[dn]), 3),
                  r_logFC = round(cor(a$logFC, b$logFC), 3), D0_vs_ALI_DEGs = sum(res$D0_vs_ALI$adj.P.Val < 0.05 & abs(res$D0_vs_ALI$logFC) > 1))
  print(d, row.names = FALSE); d
}
oB <- ov(rb, "B_all22"); oC <- ov(rc, "C1_passage_adjusted")

# =========================== E. "ancient genes" enrichment (as phylostrata.R)
cat("\n\n######## E. Prokaryote-shared ('all life') genes among up-DEGs (FDR<.05, logFC>2)\n")
ages <- read.csv("data/ages/main_HUMAN.csv", stringsAsFactors = FALSE); names(ages)[1] <- "uniprot"
hp <- hg[hg$locus_group == "protein-coding gene" & hg$ensembl_gene_id != "", ]
up_ <- strsplit(hp$uniprot_ids, "\\|")
map <- merge(data.frame(ens = rep(hp$ensembl_gene_id, lengths(up_)), uniprot = unlist(up_)), ages[, c("uniprot", "modeAge")])
map <- map[!duplicated(map$ens), ]
agev <- setNames(map$modeAge, map$ens)
anc <- function(res, label) do.call(rbind, lapply(intersect(c("D0_vs_Prog", "ALI_vs_Prog", "D0_vs_ALI"), names(res)), function(k) {
  tt <- res[[k]]; a <- agev[rownames(tt)]; ok <- !is.na(a)
  old <- a %in% c("Cellular_organisms", "Euk_Archaea", "Euk+Bac")
  sel <- tt$adj.P.Val < 0.05 & tt$logFC > 2
  ft <- fisher.test(table(factor(sel[ok], c(TRUE, FALSE)), factor(old[ok], c(TRUE, FALSE))))
  data.frame(analysis = label, contrast = k, up_DEGs_with_age = sum(sel & ok), pct_all_life = round(100 * mean(old[sel & ok]), 1),
             pct_background = round(100 * mean(old[ok]), 1), odds_ratio = round(ft$estimate, 2), p = signif(ft$p.value, 2))
}))
aE <- rbind(anc(rb, "B_all22"), anc(rc, "C1_passage_adjusted"), anc(rP2, "C2_P2_only"), anc(rP4, "C3_P4_only"))
print(aE, row.names = FALSE)

# =========================== save
write.csv(rbind(dL, dA, dB, dC, dP2, dP4), "out/full22_deg_counts.csv", row.names = FALSE)
write.csv(rbind(nA, nB, nC, nP2, nP4), "out/full22_named_genes.csv", row.names = FALSE)
write.csv(rbind(oB, oC), "out/full22_ali_overlap.csv", row.names = FALSE)
write.csv(aE, "out/full22_ancient_genes.csv", row.names = FALSE)
for (k in names(rc)) write.csv(rc[[k]], sprintf("out/full22_limma_passageAdj_%s.csv", k))
