

# presence threshold: >0 relative abundance (as in “reported KO terms”)
presence_metrics <- function(wgs_rel, p2_rel, thres=0){
  ko <- union(wgs_rel$KO, p2_rel$KO)
  W  <- wgs_rel[match(ko, KO)][, -1, with=FALSE]; W[is.na(W)] <- 0
  P  <- p2_rel[match(ko, KO)][,  -1, with=FALSE]; P[is.na(P)] <- 0
  Wb <- W > thres
  Pb <- P > thres
  
  Wb <- data.table(Wb)
  Pb <- data.table(Pb)
  
  
  prf <- function(w, p){
    TP   <- sum(p & w)
    FP   <- sum(p & !w)
    FN   <- sum(!p & w)
    prec <- ifelse(TP+FP==0, NA, TP/(TP+FP))
    rec  <- ifelse(TP+FN==0, NA, TP/(TP+FN))
    F1   <- ifelse(is.na(prec)||is.na(rec)||prec+rec==0, NA, 2*prec*rec/(prec+rec))
    c(precision=prec, recall=rec, F1=F1, TP=TP, FP=FP, FN=FN)
  }
  #met <- mapply(function(j) prf(Wb[[j]], Pb[[j]]), seq_len(ncol(Wb)))
  #met <- data.table(sample = colnames(Wb), t(met))
  #met
  
  
  # ensure same columns in same order
  stopifnot(identical(names(Wb), names(Pb)))
  
  # add row index to keep KO rows aligned after melting
  Wb[, idx := .I]; Pb[, idx := .I]
  
  # wide -> long for paired join
  Wm <- melt.data.table(Wb, id.vars = "idx", variable.name = "sample", value.name = "w")
  Pm <- melt.data.table(Pb, id.vars = "idx", variable.name = "sample", value.name = "p")
  
  # pair w & p by (idx, sample), then run prf() per sample
  setkey(Wm, idx, sample); setkey(Pm, idx, sample)
  met <- Wm[Pm][, as.list(prf(w, p)), by = sample][order(sample)]
  met
  
}
