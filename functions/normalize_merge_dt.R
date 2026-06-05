library(data.table)

normalize_key_default <- function(x) {
  x <- as.character(x)
  x <- tolower(x)
  gsub("[[:punct:][:space:]]+", "", x, perl = TRUE)
}

normalize_merge_dt <- function(
    dt1, dt2,
    cols1, cols2 = cols1,
    normalize_key = normalize_key_default,
    remove_norm_cols = TRUE,
    norm_prefix = "..norm__",
    suffixes = c("", ""),   # set to c(".x",".y") if you prefer explicit suffixing
    ...
) {
  stopifnot(is.data.table(dt1), is.data.table(dt2))
  stopifnot(is.character(cols1), is.character(cols2))
  if (length(cols1) != length(cols2)) stop("cols1 and cols2 must have the same length.")
  
  miss1 <- setdiff(cols1, names(dt1))
  miss2 <- setdiff(cols2, names(dt2))
  if (length(miss1)) stop("dt1 is missing columns: ", paste(miss1, collapse = ", "))
  if (length(miss2)) stop("dt2 is missing columns: ", paste(miss2, collapse = ", "))
  
  # Work on copies to avoid by-reference mutation
  x <- copy(dt1)
  y <- copy(dt2)
  
  # Shared normalized key names used in BOTH tables
  norm_cols <- paste0(norm_prefix, seq_along(cols1))
  
  # Create normalized join keys in x and y
  for (i in seq_along(cols1)) {
    c1 <- cols1[i]
    c2 <- cols2[i]
    nk <- norm_cols[i]
    
    v1 <- normalize_key(x[[c1]])
    v2 <- normalize_key(y[[c2]])
    
    # sanity checks so failures are obvious
    if (length(v1) != nrow(x)) stop("normalize_key(cols1[", i, "]) returned wrong length.")
    if (length(v2) != nrow(y)) stop("normalize_key(cols2[", i, "]) returned wrong length.")
    
    x[, (nk) := v1]
    y[, (nk) := v2]
  }
  
  out <- merge(
    x, y,
    by = norm_cols,
    suffixes = suffixes,
    ...
  )
  
  if (remove_norm_cols) out[, (norm_cols) := NULL]
  out
}
