# Build the engines' data container from a data frame.
#
# Observations with the same responses in the same cluster are stored once,
# with a count.  The container has three levels:
#   patterns (U rows): distinct response patterns, with Y0 (NA replaced by 0),
#     O (1 if observed), ni (items observed) and mp (index of the pattern of
#     missingness, whose rows are in MO);
#   cells (L rows): distinct cluster-by-pattern combinations, with cu
#     (pattern), cj (cluster 1..J) and cn (number of observations);
#   clusters: nj (sizes).
ml_data <- function(data, items, cluster) {
  Y <- as.matrix(data[, items, drop = FALSE])
  if (!is.numeric(Y)) stop("The item columns must be numeric.", call. = FALSE)
  storage.mode(Y) <- "double"
  cid <- data[[cluster]]
  keep <- rowSums(!is.na(Y)) > 0 & !is.na(cid)
  Y <- Y[keep, , drop = FALSE]
  dimnames(Y) <- NULL
  f <- factor(cid[keep])
  cl <- as.integer(f)
  J <- nlevels(f)

  # distinct response patterns (missing values are part of the pattern)
  codes <- lapply(seq_len(ncol(Y)), function(j) match(Y[, j], unique(Y[, j])))
  pkey <- do.call(paste, c(codes, sep = "."))
  first <- !duplicated(pkey)
  pat <- match(pkey, pkey[first])
  U <- sum(first)
  # distinct cluster-by-pattern cells
  ckey <- (cl - 1) * U + pat
  firstc <- !duplicated(ckey)
  cell <- match(ckey, ckey[firstc])

  Yu <- Y[first, , drop = FALSE]
  O <- 1 * !is.na(Yu)
  Y0 <- Yu
  Y0[is.na(Y0)] <- 0
  # distinct patterns of missingness
  mkey <- do.call(paste0, as.data.frame(O))
  firstm <- !duplicated(mkey)
  list(
    dat = list(Y0 = Y0, O = O, ni = rowSums(O),
               mp = match(mkey, mkey[firstm]), MO = O[firstm, , drop = FALSE] > 0,
               cu = pat[firstc], cj = cl[firstc],
               cn = as.numeric(tabulate(cell, sum(firstc))),
               nj = as.numeric(tabulate(cl, J)), N = nrow(Y), J = J),
    Y = Y, cl = cl, cell = cell,
    rows = which(keep), cluster_ids = levels(f), n_dropped = sum(!keep)
  )
}

# Moment-based guesses used by the starting values: item means, pooled
# within-cluster covariance and the covariance of the cluster means, each
# reduced to a one-factor description (loadings relative to the first item,
# factor variance, residual variances).
ml_moments <- function(Y, cl) {
  p <- ncol(Y)
  mu <- colMeans(Y, na.rm = TRUE)
  J <- max(cl)
  cnt <- rowsum(1 * !is.na(Y), cl)
  Y0 <- Y
  Y0[is.na(Y0)] <- 0
  Ybar <- rowsum(Y0, cl) / pmax(cnt, 1)
  Ybar[cnt == 0] <- NA
  one_factor <- function(Cv, floor_var) {
    s2 <- diag(Cv)
    s2[!is.finite(s2) | s2 <= 0] <- floor_var
    off <- Cv
    diag(off) <- NA
    cbar <- rowMeans(off, na.rm = TRUE)
    lam <- cbar / cbar[1L]
    lam[!is.finite(lam) | lam <= 0] <- 1
    lam <- pmin(pmax(lam, 0.3), 3)
    lam[1L] <- 1
    vf <- mean(off[1L, -1L] / lam[-1L], na.rm = TRUE)
    list(s2 = s2, lam = lam, vf = vf)
  }
  Cw <- suppressWarnings(stats::cov(Y - Ybar[cl, , drop = FALSE],
                                    use = "pairwise.complete.obs"))
  Cw[!is.finite(Cw)] <- 0
  Ct <- suppressWarnings(stats::cov(Y, use = "pairwise.complete.obs"))
  Cm <- suppressWarnings(stats::cov(Ybar, use = "pairwise.complete.obs"))
  Cm[!is.finite(Cm)] <- 0
  Cb <- Cm - Cw * mean(1 / pmax(rowMeans(cnt), 1))
  tot <- one_factor(Ct, 1)
  wit <- one_factor(Cw, 1)
  bet <- one_factor(Cb, 0.05 * mean(tot$s2))
  fix_vf <- function(vf, s2ref, lo, hi) {
    if (!is.finite(vf) || vf <= 0) vf <- lo * s2ref
    min(max(vf, lo * s2ref), hi * s2ref)
  }
  tot$vf <- fix_vf(tot$vf, tot$s2[1L], 0.05, 0.95)
  wit$vf <- fix_vf(wit$vf, wit$s2[1L], 0.05, 0.95)
  bet$vf <- fix_vf(bet$vf, tot$s2[1L], 0.01, 0.5)
  # positive definite version of the pooled within covariance
  ed <- eigen((Cw + t(Cw)) / 2, symmetric = TRUE)
  ev <- pmax(ed$values, 1e-3 * mean(wit$s2))
  list(mu = mu, total = tot, within = wit, between = bet,
       Sw = ed$vectors %*% (ev * t(ed$vectors)), J = J)
}
