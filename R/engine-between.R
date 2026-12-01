# Likelihood engine for between-level constructs.
#
# Model for observation i in cluster j, with between-level class CB = m:
#
#   y_ij = nu + lamB * etaB_j + e_ij,   e_ij ~ N(0, SigmaW), SigmaW unrestricted
#   etaB_j | CB = m ~ N(beta_m, psiB),  beta_M = 0,  lamB_1 = 1
#
# The construct belongs to the cluster; the within-level part only absorbs
# the covariation of the items among the members of a cluster.  The
# between-level residual variances are zero, as in Mplus's default for
# two-level mixture models.  There are no within-level classes, so the
# integral over etaB has a closed form: with
#
#   a_j = sum_i r_i' P_i r_i,  h_j = sum_i lam' P_i r_i,  c_j = sum_i lam' P_i lam
#
# (r_i = y_i - nu and P_i the inverse of SigmaW, both for the items that
# observation i has), the log-likelihood of cluster j in class m is
#
#   -(n_j log(2 pi) + sum_i log|SigmaW_i| + a_j) / 2 - log(1 + psiB c_j) / 2
#     + ((h_j + beta_m / psiB)^2 t_j - beta_m^2 / psiB) / 2,   t_j = psiB / (1 + psiB c_j)
#
# and etaB_j given the data and the class is normal with mean
# t_j (h_j + beta_m / psiB) and variance t_j.  The gradient is the posterior
# expectation of the complete-data score (Fisher's identity), which also
# gives the score of every cluster.

bl_spec <- function(items, n_cb_mean) {
  p <- length(items)
  M <- as.integer(n_cb_mean)
  nms <- character(0)
  ix <- list()
  add <- function(key, new) {
    ix[[key]] <<- length(nms) + seq_along(new)
    nms <<- c(nms, new)
  }
  mm <- seq_len(M - 1L)
  pr <- which(lower.tri(matrix(0, p, p)), arr.ind = TRUE)
  add("nu", paste0("int.", items))
  add("lb", paste0("bload.", items[-1L]))
  add("wv", paste0("wvar.", items))
  add("wc", paste0("wcov.", items[pr[, "col"]], ".", items[pr[, "row"]]))
  add("psb", "bfvar")
  add("beta", paste0("bfmean.cbm", mm)[mm])
  add("e", paste0("cbm", mm, ".int")[mm])
  npar <- length(nms)
  lower <- rep(-Inf, npar)
  upper <- rep(Inf, npar)
  lower[ix$psb] <- log(1e-8)
  upper[ix$psb] <- log(1e6)
  lower[ix$wv] <- log(1e-4)
  upper[ix$wv] <- log(1e3)
  lower[ix$e] <- -15
  upper[ix$e] <- 15
  list(
    engine = "between", construct = "between", items = items, p = p,
    K = 1L, M1 = M, M2 = 1L, has_b = TRUE, parametric = FALSE, unstructured = FALSE,
    quad_points = NA_integer_, quad_points_factor = NA_integer_,
    ix = ix, names = nms, npar = npar, positive = c(ix$wv, ix$psb),
    pairs = rbind(cbind(seq_len(p), seq_len(p)), pr[, c("row", "col"), drop = FALSE]),
    tr = list(log = ix$psb, chol = list(list(var = ix$wv, cov = ix$wc))),
    lower = lower, upper = upper
  )
}

bl_eval <- function(par, dat, spec, posterior = FALSE) {
  ix <- spec$ix
  p <- spec$p
  M <- spec$M1
  J <- dat$J
  bad <- list(logLik = -Inf, grad = rep(NA_real_, spec$npar))
  if (any(!is.finite(par)) || any(par[spec$positive] <= 0)) return(bad)
  nu <- par[ix$nu]
  lam <- c(1, par[ix$lb])
  Sw <- sym_from_nat(par[ix$wv], par[ix$wc])
  psb <- par[ix$psb]
  beta <- c(par[ix$beta], 0)
  el <- c(par[ix$e], 0)
  lr <- el - lse(el)
  rho <- exp(lr)

  ## precision of the observed items for every pattern of missingness
  MO <- dat$MO
  G <- nrow(MO)
  ia <- spec$pairs[, 1L]
  ib <- spec$pairs[, 2L]
  Pg <- matrix(0, G, length(ia))        # embedded precision, unique elements
  Kap <- matrix(0, G, p)                # P lam, embedded
  ldg <- numeric(G)
  U <- nrow(dat$O)
  R0 <- (dat$Y0 - rep(nu, each = U)) * dat$O
  Z <- matrix(0, U, p)                  # P r, embedded
  for (gi in seq_len(G)) {
    o <- MO[gi, ]
    Rg <- tryCatch(chol(Sw[o, o, drop = FALSE]), error = function(e) NULL)
    if (is.null(Rg)) return(bad)
    Pe <- matrix(0, p, p)
    Pe[o, o] <- chol2inv(Rg)
    ldg[gi] <- 2 * sum(log(diag(Rg)))
    Pg[gi, ] <- Pe[cbind(ia, ib)]
    Kap[gi, ] <- Pe %*% lam
    rows <- which(dat$mp == gi)
    Z[rows, ] <- R0[rows, , drop = FALSE] %*% Pe
  }
  cu <- dat$cu
  cj <- dat$cj
  cn <- dat$cn
  mpc <- dat$mp[cu]
  Zc <- Z[cu, , drop = FALSE]
  Kc <- Kap[mpc, , drop = FALSE]
  sums <- rowsum(cn * cbind(rowSums(Z * R0)[cu], drop(Z %*% lam)[cu],
                            drop(Kap %*% lam)[mpc], ldg[mpc], dat$ni[cu]), cj)
  aJ <- sums[, 1L]
  hJ <- sums[, 2L]
  cJ <- sums[, 3L]

  tJ <- psb / (1 + psb * cJ)            # posterior variance of the factor
  base <- -0.5 * (sums[, 5L] * log(2 * pi) + sums[, 4L] + aJ) - 0.5 * log1p(psb * cJ)
  hb <- outer(hJ, beta / psb, `+`)      # J x M
  Sj <- base + 0.5 * (hb^2 * tJ - rep(beta^2 / psb, each = J)) + rep(lr, each = J)
  llj <- row_lse(Sj)
  ll <- sum(llj)
  if (!is.finite(ll)) return(bad)
  post <- exp(Sj - llj)                 # J x M, posterior of the class
  mu <- tJ * hb                         # posterior mean of the factor by class
  Eb <- rowSums(post * mu)
  Eb2 <- tJ + rowSums(post * mu^2)

  scores <- matrix(0, J, spec$npar, dimnames = list(NULL, spec$names))
  ZJ <- rowsum(cn * Zc, cj)
  KJ <- rowsum(cn * Kc, cj)
  scores[, ix$nu] <- ZJ - KJ * Eb
  scores[, ix$lb] <- (ZJ * Eb - KJ * Eb2)[, -1L, drop = FALSE]
  # within covariance: G_j = (-P + P E[(r - lam b)(r - lam b)'] P) / 2 summed
  # over the cluster; a covariance appears twice in the matrix
  Gj <- 0.5 * (rowsum(cn * (Zc[, ia, drop = FALSE] * Zc[, ib, drop = FALSE] -
                              Pg[mpc, , drop = FALSE]), cj) -
                 Eb * rowsum(cn * (Zc[, ia, drop = FALSE] * Kc[, ib, drop = FALSE] +
                                     Kc[, ia, drop = FALSE] * Zc[, ib, drop = FALSE]), cj) +
                 Eb2 * rowsum(cn * (Kc[, ia, drop = FALSE] * Kc[, ib, drop = FALSE]), cj))
  scores[, ix$wv] <- Gj[, seq_len(p), drop = FALSE]
  scores[, ix$wc] <- 2 * Gj[, -seq_len(p), drop = FALSE]
  dev <- mu - rep(beta, each = J)
  scores[, ix$psb] <- 0.5 * ((rowSums(post * dev^2) + tJ) / psb^2 - 1 / psb)
  for (m in seq_len(M - 1L)) {
    scores[, ix$beta[m]] <- post[, m] * dev[, m] / psb
    scores[, ix$e[m]] <- post[, m] - rho[m]
  }

  out <- list(logLik = ll, grad = colSums(scores), scores = scores)
  if (posterior) {
    out$cb_mean <- post
    out$rho1 <- rho
    out$factor_mean <- Eb
  }
  out
}

# Starting values on the working scale: an n x npar matrix.  Row 1 is a
# deterministic guess from the within- and between-cluster covariances.
bl_start_values <- function(Y, cl, spec, n) {
  p <- spec$p
  M <- spec$M1
  ix <- spec$ix
  mo <- ml_moments(Y, cl)
  be <- mo$between
  out <- matrix(0, n, spec$npar, dimnames = list(NULL, spec$names))
  lt <- lower.tri(mo$Sw)
  for (r in seq_len(n)) {
    det <- r == 1L
    par <- numeric(spec$npar)
    sc <- if (det) rep(1, p) else exp(stats::rnorm(p, 0, 0.05))
    Sw <- mo$Sw * outer(sc, sc)
    par[ix$wv] <- diag(Sw)
    par[ix$wc] <- Sw[lt]
    lamB <- if (det) be$lam else c(1, be$lam[-1L] * exp(stats::rnorm(p - 1L, 0, 0.15)))
    e <- if (det) rep(0, M - 1L) else stats::rnorm(M - 1L, 0, 0.7)
    pm <- exp(c(e, 0))
    pm <- pm / sum(pm)
    nu <- mo$mu
    if (M > 1L) {
      fb <- if (det) 0.6 else stats::runif(1L, 0.2, 0.9)
      zb <- if (det) stats::qnorm((seq_len(M) - 0.5) / M) else stats::rnorm(M)
      zb <- zb - sum(pm * zb)
      zb <- zb * sqrt(fb * be$vf / max(sum(pm * zb^2), 1e-8))
      par[ix$beta] <- (zb - zb[M])[-M]
      nu <- nu + lamB * zb[M]
      par[ix$psb] <- (1 - fb) * be$vf
    } else {
      par[ix$psb] <- be$vf * (if (det) 1 else exp(stats::rnorm(1L, 0, 0.3)))
    }
    if (!det) nu <- nu + stats::rnorm(p, 0, 0.05 * sqrt(mo$total$s2))
    par[ix$nu] <- nu
    par[ix$lb] <- lamB[-1L]
    par[ix$e] <- e
    out[r, ] <- tr_to_work(par, spec$tr)
  }
  out
}
