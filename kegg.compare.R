
library(data.table)

## --- load tables ----
wgs <- fread("wgs_KO.tsv")          # first column KO id named 'function' or 'KO'
p2  <- fread("picrust2_KO.tsv")
md  <- fread("metadata.tsv")        # columns: sample, diet, age_group, ...

# standardize key column names
setnames(wgs, 1, "KO"); setnames(p2, 1, "KO")

# keep only shared samples in same order
samps <- intersect(colnames(wgs)[-1], colnames(p2)[-1])
wgs <- wgs[, c("KO", samps), with=FALSE]
p2  <- p2 [, c("KO", samps), with=FALSE]
md  <- md[sample %in% samps]

# convert to relative abundances (column-wise)
rel <- function(dt) {
  m <- as.matrix(dt[ , -1, with=FALSE]); m <- sweep(m, 2, pmax(colSums(m), 1e-12), "/")
  cbind(KO = dt$KO, as.data.table(m))
}
wgsR <- rel(wgs); p2R <- rel(p2)

# helper: signed log10 p-values per KO for a 2-level contrast
signed_logp <- function(dt_rel, md, var, lvl1, lvl2) {
  grp <- md[match(colnames(dt_rel)[-1], sample), get(var)]
  keep <- grp %in% c(lvl1, lvl2)
  grp <- droplevels(factor(grp[keep], levels=c(lvl1, lvl2)))
  X   <- as.matrix(dt_rel[, -1, with=FALSE])[, keep, drop=FALSE]
  # Wilcoxon per KO
  p   <- apply(X, 1, function(x) {
    suppressWarnings(wilcox.test(x[grp==lvl1], x[grp==lvl2])$p.value)
  })
  d   <- rowMeans(X[, grp==lvl1, drop=FALSE]) - rowMeans(X[, grp==lvl2, drop=FALSE])
  Pt  <- log10(pmax(p, 1e-300)) * sign(d)
  data.table(KO = dt_rel$KO, Pt = Pt)
}

# inference correlation + permutations (Sun et al.)
inference_test <- function(wgs_rel, p2_rel, md, var, lvl1, lvl2, nperm=100L, seed=1) {
  set.seed(seed)
  A <- signed_logp(wgs_rel, md, var, lvl1, lvl2)
  B <- signed_logp(p2_rel , md, var, lvl1, lvl2)
  M <- merge(A,B,by="KO",suffixes=c("_WGS","_P2"))
  obs_rho <- suppressWarnings(cor(M$Pt_WGS, M$Pt_P2, method="spearman"))
  # permute WGS within each KO across samples (Sun’s approach)
  keep <- md[[var]] %in% c(lvl1,lvl2)
  grp  <- droplevels(factor(md[keep, get(var)], levels=c(lvl1,lvl2)))
  Xw   <- as.matrix(wgs_rel[, -1, with=FALSE])[, keep, drop=FALSE]
  perm_r <- numeric(nperm)
  for (i in seq_len(nperm)) {
    Xperm <- apply(Xw, 1, function(x) sample(x))           # permute per KO across samples
    Xperm <- t(Xperm)
    # recompute P_t for permuted WGS
    p  <- apply(Xperm, 1, function(x) wilcox.test(x[grp==lvl1], x[grp==lvl2])$p.value)
    d  <- rowMeans(Xperm[, grp==lvl1, drop=FALSE]) - rowMeans(Xperm[, grp==lvl2, drop=FALSE])
    Pt <- log10(pmax(p, 1e-300)) * sign(d)
    Mperm <- data.table(KO=wgs_rel$KO, Pt=Pt)[B, on="KO", nomatch=0]
    perm_r[i] <- suppressWarnings(cor(Mperm$Pt, Mperm$Pt_P2, method="spearman"))
  }
  list(obs=obs_rho, perm=perm_r)
}

# presence/absence metrics (threshold in relative units; e.g. CPM cut on scaled input)
bin_metrics <- function(wgs_rel, p2_rel, thres=1e-4) {
  ko <- union(wgs_rel$KO, p2_rel$KO)
  W  <- wgs_rel[match(ko, KO)][, -1, with=FALSE]; W[is.na(W)] <- 0
  P  <- p2_rel [match(ko, KO)][, -1, with=FALSE]; P[is.na(P)] <- 0
  Wb <- W > thres; Pb <- P > thres
  # per-sample precision/recall/F1
  prf <- function(w, p){
    TP <- sum(p & w); FP <- sum(p & !w); FN <- sum(!p & w)
    prec <- ifelse(TP+FP==0, NA, TP/(TP+FP))
    rec  <- ifelse(TP+FN==0, NA, TP/(TP+FN))
    F1   <- ifelse(is.na(prec) | is.na(rec) | (prec+rec==0), NA, 2*prec*rec/(prec+rec))
    c(precision=prec, recall=rec, F1=F1)
  }
  met <- mapply(function(j) prf(Wb[[j]], Pb[[j]]), seq_len(ncol(Wb)))
  data.table(sample = colnames(Wb), t(met))
}

## ---- run examples ----
# Diet: raw vs kibble (edit your level names accordingly)
res_inf_diet <- inference_test(wgsR, p2R, md, var="diet", lvl1="raw", lvl2="kibble", nperm=100)

# Age: young vs adult
res_inf_age  <- inference_test(wgsR, p2R, md, var="age_group", lvl1="young", lvl2="adult", nperm=100)

# KO detection metrics (presence/absence)
res_bin <- bin_metrics(wgsR, p2R, thres=1e-4)   # adjust threshold to ~CPM 0.1 if using CPM
fwrite(res_bin, "KO_binary_metrics_by_sample.tsv", sep="\t")
