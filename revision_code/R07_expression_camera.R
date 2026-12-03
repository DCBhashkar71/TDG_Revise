# =============================================================================
# R07 - Expression analyses that account for inter-gene correlation
#
# Answers:
#   R1-M6(a)  competitive gene-set tests that allow for inter-gene correlation
#             (limma CAMERA / cameraPR, with the correlation estimated from the data)
#             plus sample-label permutation tests
#   R1-M6(b)  no pooled binomial across platforms; meta-analysis of per-cohort p-values
#   R1-M6(c)  no ancestry-split subgroups; ancestry entered as a covariate instead
#   R1-M7     direction of change for every hub gene; sex/age/medication fields
#             checked; blood cell-composition marker scores and a composition-
#             adjusted sensitivity model
#
# Run in R (>= 4.3) from any folder:
#   Rscript R07_expression_camera.R
# Set TRI_BASE if your project is not at C:/tri_disease_project.
# Packages: GEOquery, limma, Biobase, dplyr  (BiocManager::install(c("GEOquery","limma")))
# =============================================================================
suppressPackageStartupMessages({
  library(GEOquery); library(limma); library(Biobase); library(dplyr)
})
set.seed(42)

BASE <- Sys.getenv("TRI_BASE", "C:/tri_disease_project")
OUT  <- file.path(BASE, "results", "revision")
RAWD <- file.path(BASE, "data", "raw")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
N_PERM <- 1000

shared <- read.csv(file.path(BASE, "data/processed/shared_genes_protein_coding.csv"))$hgnc_symbol
hubs   <- read.csv(file.path(BASE, "results/tables/hub_genes_final.csv"))$gene_symbol

# ----------------------------------------------------------------- helpers ---
load_gse <- function(acc) {
  rds <- file.path(RAWD, paste0(acc, "_revision.rds"))
  if (file.exists(rds)) return(readRDS(rds))
  gl <- getGEO(acc, GSEMatrix = TRUE, AnnotGPL = TRUE)
  # keep the platform that actually holds expression data (largest matrix)
  sizes <- sapply(gl, function(e) nrow(exprs(e)) * ncol(exprs(e)))
  g <- gl[[which.max(sizes)]]
  cat(acc, "-> using", annotation(g), "with", nrow(g), "probes x", ncol(g), "samples\n")
  saveRDS(g, rds)
  g
}

gene_matrix <- function(eset) {
  x <- exprs(eset)
  if (max(x, na.rm = TRUE) > 50) x <- log2(pmax(x, 0) + 1)   # same rule as the submitted analysis
  fd <- fData(eset)
  sc <- intersect(c("Gene symbol", "Gene.symbol", "Symbol", "SYMBOL", "ILMN_Gene"), colnames(fd))[1]
  sym <- as.character(fd[[sc]])
  keep <- !is.na(sym) & sym != "" & !grepl("///", sym, fixed = TRUE) & rowSums(is.na(x)) == 0
  x <- x[keep, , drop = FALSE]; sym <- sym[keep]
  list(probe = x, sym = sym, gene = avereps(x, ID = sym))
}

find_char <- function(pd, pattern) {
  col <- grep(pattern, colnames(pd), ignore.case = TRUE, value = TRUE)
  col <- col[grepl(":ch1$", col)]
  if (length(col) == 0) return(NULL)
  pd[[col[1]]]
}

design_of <- function(covdf, g) {
  if (is.null(covdf) || ncol(covdf) == 0) return(model.matrix(~ g))
  model.matrix(~ ., data = cbind(covdf, g = g))      # group term is always the last column
}

markers <- list(
  T_cells = c("CD3D", "CD3E", "CD2", "CD3G"), B_cells = c("CD19", "MS4A1", "CD79A", "CD79B"),
  NK_cells = c("NKG7", "GNLY", "KLRD1", "PRF1"), Monocytes = c("CD14", "LYZ", "CSF1R", "S100A9"),
  Neutrophils = c("FCGR3B", "CSF3R", "CXCR2", "FPR1"), Platelets = c("PPBP", "PF4", "ITGA2B"),
  Erythroid = c("HBB", "HBA1", "ALAS2"))

composition_scores <- function(y) {
  sapply(markers, function(m) {
    m <- intersect(m, rownames(y))
    if (length(m) == 0) return(rep(NA_real_, ncol(y)))
    colMeans(t(scale(t(y[m, , drop = FALSE]))), na.rm = TRUE)
  })
}

perm_test <- function(y, covdf, g, idx, strata = NULL, B = N_PERM) {
  stat <- function(gg) {
    d <- design_of(covdf, gg)
    f <- eBayes(lmFit(y, d))
    t <- abs(f$t[, ncol(d)])
    mean(t[idx$shared]) - mean(t)
  }
  obs <- stat(g)
  n <- length(g); n1 <- sum(g == levels(g)[2])
  if (is.null(strata) && choose(n, n1) <= 2000) {
    cmb <- combn(n, n1)
    null <- apply(cmb, 2, function(ii) { gg <- factor(rep(levels(g)[1], n), levels = levels(g)); gg[ii] <- levels(g)[2]; stat(gg) })
    type <- sprintf("exact (all %d label assignments)", ncol(cmb))
  } else {
    null <- replicate(B, {
      gg <- g
      if (is.null(strata)) gg <- sample(g) else for (s in unique(strata)) { k <- which(strata == s); gg[k] <- g[k][sample.int(length(k))] }
      stat(gg)
    })
    type <- sprintf("random (%d permutations%s)", B, ifelse(is.null(strata), "", ", within strata"))
  }
  c(observed = obs, p = (1 + sum(null >= obs)) / (1 + length(null)), n_null = length(null), type = type)
}

run_dataset <- function(acc, eset, g, covdf, label, strata = NULL) {
  gm <- gene_matrix(eset)
  d <- design_of(covdf, g); coef <- ncol(d)
  cat(sprintf("\n=== %s | %s | design: %s ===\n", acc, label, paste(colnames(d), collapse = " + ")))

  # (1) probe-level fit collapsed to the min-p probe per gene (as in the submitted paper)
  fp <- eBayes(lmFit(gm$probe, d))
  tp <- topTable(fp, coef = coef, number = Inf, sort.by = "none"); tp$Gene.symbol <- gm$sym
  gl <- tp %>% group_by(Gene.symbol) %>% slice_min(P.Value, n = 1, with_ties = FALSE) %>% ungroup()
  sh <- gl[gl$Gene.symbol %in% shared, ]
  bin <- binom.test(sum(sh$P.Value < 0.05), nrow(sh), p = mean(gl$P.Value < 0.05), alternative = "greater")

  # (2) gene-level (probe-averaged) fit and correlation-aware set tests
  y <- gm$gene
  f <- eBayes(lmFit(y, d))
  idx <- ids2indices(list(shared = shared, hubs = hubs), rownames(y))
  igc <- sapply(idx, function(i) interGeneCorrelation(y[i, , drop = FALSE], d)$correlation)
  cam_fix <- camera(y, idx, d, contrast = coef)                        # inter.gene.cor = 0.01
  cam_est <- camera(y, idx, d, contrast = coef, inter.gene.cor = NA)   # estimated per set
  tt <- abs(f$t[, coef])
  pr_one <- function(s, cor) {
    r <- cameraPR(tt, idx[s], inter.gene.cor = cor)
    p2 <- r$PValue[1]; up <- r$Direction[1] == "Up"
    ifelse(up, p2 / 2, 1 - p2 / 2)
  }
  fr <- fry(y, idx, d, contrast = coef)
  pm <- perm_test(y, covdf, g, idx, strata)

  res <- do.call(rbind, lapply(names(idx), function(s) data.frame(
    dataset = acc, model = label, set = s, n_genes_tested = length(idx[[s]]),
    n_samples = ncol(y), estimated_inter_gene_cor = round(igc[[s]], 4),
    camera_direction = cam_est[s, "Direction"],
    camera_p_cor0.01 = cam_fix[s, "PValue"], camera_p_cor_estimated = cam_est[s, "PValue"],
    cameraPR_absT_onesided_cor0.01 = pr_one(s, 0.01),
    cameraPR_absT_onesided_cor_estimated = pr_one(s, igc[[s]]),
    fry_p_mixed_selfcontained = fr[s, "PValue.Mixed"],
    perm_stat_meanAbsT_shared_minus_all = ifelse(s == "shared", as.numeric(pm["observed"]), NA),
    perm_p = ifelse(s == "shared", as.numeric(pm["p"]), NA),
    perm_type = ifelse(s == "shared", pm["type"], NA),
    binomial_p_submitted_method = ifelse(s == "shared", bin$p.value, NA),
    shared_nominal = ifelse(s == "shared", sprintf("%d/%d vs background %.1f%%", sum(sh$P.Value < 0.05), nrow(sh), 100 * mean(gl$P.Value < 0.05)), NA))))
  print(res[, c("set", "camera_p_cor_estimated", "cameraPR_absT_onesided_cor_estimated", "perm_p")])

  hubtab <- gl[gl$Gene.symbol %in% hubs, c("Gene.symbol", "logFC", "P.Value", "adj.P.Val")]
  hubtab$direction <- ifelse(hubtab$logFC > 0, "up in disease", "down in disease")
  hubtab$dataset <- acc; hubtab$model <- label
  list(res = res, hub = hubtab, y = y)
}

save_pdata <- function(eset, acc) {
  write.csv(pData(eset), file.path(OUT, paste0("R07_sample_annotation_", acc, ".csv")))
}

all_res <- list(); all_hub <- list(); comp <- list()

# --------------------------------------------------------------- GSE27951 ---
e1 <- load_gse("GSE27951"); save_pdata(e1, "GSE27951")
t1 <- pData(e1)$title
grp1 <- ifelse(grepl("_NGT", t1), "NGT", ifelse(grepl("_DM", t1), "DM", NA))
e1 <- e1[, !is.na(grp1)]; grp1 <- factor(grp1[!is.na(grp1)], levels = c("NGT", "DM"))
r <- run_dataset("GSE27951", e1, grp1, NULL, "DM vs NGT (primary)")
all_res[[length(all_res) + 1]] <- r$res; all_hub[[length(all_hub) + 1]] <- r$hub
sex1 <- find_char(pData(e1), "gender|sex"); age1 <- suppressWarnings(as.numeric(gsub("[^0-9.]", "", find_char(pData(e1), "^age"))))
cv1 <- data.frame(row.names = colnames(e1))
if (!is.null(sex1) && length(unique(sex1)) > 1) cv1$sex <- factor(sex1)
if (!is.null(age1) && all(!is.na(age1))) cv1$age <- age1
if (ncol(cv1) > 0) {
  r <- run_dataset("GSE27951", e1, grp1, cv1, paste("adjusted for", paste(colnames(cv1), collapse = "+")))
  all_res[[length(all_res) + 1]] <- r$res; all_hub[[length(all_hub) + 1]] <- r$hub
} else cat("GSE27951: no sex/age fields found in GEO annotation\n")

# --------------------------------------------------------------- GSE24752 ---
e2 <- load_gse("GSE24752"); save_pdata(e2, "GSE24752")
t2 <- pData(e2)$title
grp2 <- ifelse(grepl("normotensive", t2, ignore.case = TRUE), "Normal",
               ifelse(grepl("hypertensive", t2, ignore.case = TRUE), "HTN", NA))
e2 <- e2[, !is.na(grp2)]; grp2 <- factor(grp2[!is.na(grp2)], levels = c("Normal", "HTN"))
r <- run_dataset("GSE24752", e2, grp2, NULL, "HTN vs normotensive (primary)")
all_res[[length(all_res) + 1]] <- r$res; all_hub[[length(all_hub) + 1]] <- r$hub
cs2 <- composition_scores(r$y)
comp[["GSE24752"]] <- data.frame(dataset = "GSE24752", cell_type = colnames(cs2),
  mean_HTN = colMeans(cs2[grp2 == "HTN", , drop = FALSE]), mean_Normal = colMeans(cs2[grp2 == "Normal", , drop = FALSE]),
  wilcox_p = apply(cs2, 2, function(s) if (all(is.na(s))) NA else wilcox.test(s ~ grp2, exact = TRUE)$p.value))

# --------------------------------------------------------------- GSE75360 ---
e3 <- load_gse("GSE75360"); save_pdata(e3, "GSE75360")
t3 <- pData(e3)$title
grp3 <- factor(ifelse(grepl("hypertensive", t3) & !grepl("normotensive", t3), "HTN", "Normal"), levels = c("Normal", "HTN"))
anc3 <- factor(ifelse(grepl("_AA_", t3), "AA", "CAU"))
cv3 <- data.frame(ancestry = anc3, row.names = colnames(e3))
print(table(group = grp3, ancestry = anc3))
r <- run_dataset("GSE75360", e3, grp3, cv3, "HTN vs normotensive, adjusted for ancestry (primary)", strata = anc3)
all_res[[length(all_res) + 1]] <- r$res; all_hub[[length(all_hub) + 1]] <- r$hub
y3 <- r$y
cs3 <- composition_scores(y3)
comp[["GSE75360"]] <- data.frame(dataset = "GSE75360", cell_type = colnames(cs3),
  mean_HTN = colMeans(cs3[grp3 == "HTN", , drop = FALSE]), mean_Normal = colMeans(cs3[grp3 == "Normal", , drop = FALSE]),
  wilcox_p = apply(cs3, 2, function(s) if (all(is.na(s))) NA else wilcox.test(s ~ grp3)$p.value))
# sensitivity: + first principal component of the cell-composition marker scores
ok <- colSums(is.na(cs3)) == 0
cv3b <- cv3; cv3b$composition_PC1 <- prcomp(cs3[, ok], scale. = TRUE)$x[, 1]
sex3 <- find_char(pData(e3), "gender|sex")
if (!is.null(sex3) && length(unique(sex3)) > 1) cv3b$sex <- factor(sex3)
r <- run_dataset("GSE75360", e3, grp3, cv3b, paste("adjusted for", paste(colnames(cv3b), collapse = "+")), strata = anc3)
all_res[[length(all_res) + 1]] <- r$res; all_hub[[length(all_hub) + 1]] <- r$hub

# ----------------------------------------------------------------- outputs ---
res <- do.call(rbind, all_res)
write.csv(res, file.path(OUT, "R07_expression_gene_set_tests.csv"), row.names = FALSE)
hub <- do.call(rbind, all_hub)
write.csv(hub, file.path(OUT, "R07_hub_direction_all_datasets.csv"), row.names = FALSE)
write.csv(do.call(rbind, comp), file.path(OUT, "R07_cell_composition_markers.csv"), row.names = FALSE)

# meta-analysis of the two hypertension cohorts (primary models, shared set,
# correlation-aware one-sided cameraPR on |t|). No pooling of raw counts.
prim <- res[res$set == "shared" & grepl("primary", res$model) & res$dataset %in% c("GSE24752", "GSE75360"), ]
p <- prim$cameraPR_absT_onesided_cor_estimated; n <- prim$n_samples
fisher_p <- pchisq(-2 * sum(log(p)), df = 2 * length(p), lower.tail = FALSE)
stouffer_p <- pnorm(sum(sqrt(n) * qnorm(1 - p)) / sqrt(sum(n)), lower.tail = FALSE)
meta <- data.frame(datasets = paste(prim$dataset, collapse = " + "), p_each = paste(signif(p, 3), collapse = "; "),
                   fisher_p = fisher_p, stouffer_weighted_sqrt_n_p = stouffer_p)
write.csv(meta, file.path(OUT, "R07_hypertension_meta.csv"), row.names = FALSE)
print(meta)
cat("\nDone. Outputs written to", OUT, "\n")
cat("Check R07_sample_annotation_*.csv for any medication / sex / age / BMI fields and report what is available.\n")
