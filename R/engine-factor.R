# Likelihood engine for constructs with within-level latent classes:
# within-level constructs and within-and-between-level constructs.
#
# Model for observation i in cluster j, with within-level class CW = k:
#
#   y_ij = nu + lamW * etaW_ij + lamB * etaB_j + e_ij,  e_ij ~ N(0, diag(theta))
#   etaW_ij | CW = k   ~ N(alpha_k, psiW),  alpha_K = 0,  lamW_1 = 1
#   etaB_j  | CB1 = m  ~ N(beta_m, psiB),   beta_M1 = 0,  lamB_1 = 1
#
# A within-level construct has no between-level part (lamB = 0, no etaB).
# The between-level residual variances are zero, as in Mplus's default for
# two-level mixture models.
#
# The class proportions of a cluster are either those of its between-level
# class CB2 (nonparametric approach) or given by random logits
# xi_j ~ N(a, Sigma) against the last class (parametric approach).
#
# A cluster is in one of S between-level "states": the combinations of the
# classes CB1, quadrature nodes for etaB, and either the classes CB2 or
# quadrature nodes for xi.
#
# The quadrature is adaptive Gauss-Hermite.  The continuous between-level
# variables are written on a standardised scale, etaB = beta_m + sqrt(psiB) t
# and xi = a + chol(Sigma) t, where t is standard normal a priori.  `adapt`
# holds, for every cluster and combination of between-level classes, the
# posterior mean and Cholesky factor of t.  With the standard nodes x and
# weights w of the rule, a node is t = mean + chol x and its weight is
# w * exp(x'x / 2) * det(chol) * exp(-t't / 2).  The standardised nodes and
# their weights are held fixed during an optimisation run, so the nodes of
# etaB and xi move with the parameters as in ordinary Gauss-Hermite
# quadrature, the approximated log-likelihood is a smooth function of the
# parameters, and it cannot be inflated by pushing a prior distribution onto
# a node.
#
# The gradient uses Fisher's identity (the score of the observed-data
# log-likelihood is the posterior expectation of the complete-data score),
# with the within-level factor, the within-level class and the state as the
# missing data; beta, psiB, a and Sigma get their scores through the
# derivatives with respect to the node values.  The gradient is exact for
# the log-likelihood as approximated with the given nodes.  The scores are
# computed per cluster, which the robust standard errors need.
#
# Missing item responses are handled by full-information maximum likelihood:
# each observation contributes the density of the items it has.  Sums over
# observations run over the distinct cluster-by-pattern cells.

# Parameter layout and bookkeeping for one model.
fm_spec <- function(items, construct, n_cw, n_cb_mean, n_cb_prop, approach,
                    random_cov, quad_points, quad_points_factor) {
  p <- length(items)
  K <- as.integer(n_cw)
  has_b <- identical(construct, "both")
  parametric <- identical(approach, "parametric")
  unstructured <- parametric && identical(random_cov, "unstructured") && K > 2L
  M1 <- if (has_b) as.integer(n_cb_mean) else 1L
  M2 <- if (parametric) 1L else as.integer(n_cb_prop)

  nms <- character(0)
  ix <- list()
  add <- function(key, new) {
    ix[[key]] <<- length(nms) + seq_along(new)
    nms <<- c(nms, new)
  }
  kk <- seq_len(K - 1L)
  m1 <- seq_len(M1 - 1L)
  m2 <- seq_len(M2 - 1L)
  add("nu", paste0("int.", items))
  add("lw", paste0("wload.", items[-1L]))
  if (has_b) add("lb", paste0("bload.", items[-1L]))
  add("th", paste0("resvar.", items))
  add("psw", "wfvar")
  if (has_b) add("psb", "bfvar")
  add("alpha", paste0("wfmean.cw", kk)[kk])
  if (has_b) add("beta", paste0("bfmean.cbm", m1)[m1])
  add("a", paste0("cw", kk, ".int")[kk])
  if (parametric) {
    add("s2", paste0("cw", kk, ".var")[kk])
    if (unstructured) {
      pr <- which(lower.tri(matrix(0, K - 1L, K - 1L)), arr.ind = TRUE)
      add("cv", paste0("cw", pr[, "col"], ".with.cw", pr[, "row"]))
    }
  } else {
    bn <- if (K > 1L && M2 > 1L) {
      as.vector(outer(kk, m2, function(k, h) paste0("cw", k, ".on.cbp", h)))
    } else {
      character(0)
    }
    add("b", bn)
    add("d", paste0("cbp", m2, ".int")[m2])
  }
  if (has_b) add("e", paste0("cbm", m1, ".int")[m1])
  npar <- length(nms)

  logpar <- c(ix$th, ix$psw, if (has_b) ix$psb, if (parametric && !unstructured) ix$s2)
  logit <- c(ix$a, if (!parametric) c(ix$b, ix$d), if (has_b) ix$e)
  lower <- rep(-Inf, npar)
  upper <- rep(Inf, npar)
  lower[logpar] <- log(1e-8)
  upper[logpar] <- log(1e6)
  lower[logit] <- -15
  upper[logit] <- 15
  chol <- list()
  if (unstructured) {
    chol <- list(list(var = ix$s2, cov = ix$cv))
    lower[ix$s2] <- log(1e-4)
    upper[ix$s2] <- log(1e3)
  }

  spec <- list(
    engine = "factor", construct = construct, items = items, p = p, K = K,
    M1 = M1, M2 = M2, has_b = has_b, parametric = parametric,
    unstructured = unstructured, adaptive = has_b || parametric,
    quad_points = if (parametric) as.integer(quad_points) else NA_integer_,
    quad_points_factor = if (has_b) as.integer(quad_points_factor) else NA_integer_,
    ix = ix, names = nms, npar = npar,
    positive = c(ix$th, ix$psw, if (has_b) ix$psb, if (parametric) ix$s2),
    tr = list(log = logpar, chol = chol), lower = lower, upper = upper
  )
  fm_set_grid(spec, spec$quad_points, spec$quad_points_factor)
}

# Attach the quadrature rules and the table of states to a specification.
#
# A state combines a between-level class by factor mean (m), a between-level
# class by class proportions (z; nonparametric approach) and one node for
# every continuous between-level variable: the between-level factor first
# (within-and-between constructs), then the random logits (parametric
# approach).  X holds the standard coordinates of the nodes, lwx their log
# weights plus sum(x^2) / 2, and comb numbers the combinations of classes.
fm_set_grid <- function(spec, quad_points, quad_points_factor) {
  D <- if (spec$parametric) spec$K - 1L else 0L
  gb <- if (spec$has_b) gauss_hermite(quad_points_factor) else NULL
  gu <- if (spec$parametric) gh_grid(quad_points, D) else NULL
  nz <- if (spec$parametric) 1L else spec$M2
  g <- expand.grid(z = seq_len(nz),
                   iu = seq_len(if (spec$parametric) length(gu$lw) else 1L),
                   qb = seq_len(if (spec$has_b) length(gb$x) else 1L),
                   m = seq_len(spec$M1))
  X <- cbind(if (spec$has_b) gb$x[g$qb], if (spec$parametric) gu$x[g$iu, , drop = FALSE])
  lwx <- rep(0, nrow(g))
  if (spec$has_b) lwx <- lwx + gb$lw[g$qb]
  if (spec$parametric) lwx <- lwx + gu$lw[g$iu]
  if (!is.null(X)) lwx <- lwx + 0.5 * rowSums(X^2)
  spec$gridu <- gu
  spec$grid <- list(
    z = g$z, m = g$m, comb = (g$m - 1L) * nz + g$z, C = spec$M1 * nz,
    X = X, lwx = lwx, S = nrow(g), Dc = if (is.null(X)) 0L else ncol(X)
  )
  spec
}

# Cheaper version of a specification for the first stage of the search.
fm_coarse <- function(spec) {
  qu <- if (spec$parametric) min(spec$quad_points, 5L) else NA_integer_
  qb <- if (spec$has_b) min(spec$quad_points_factor, 5L) else NA_integer_
  same <- (!spec$parametric || qu == spec$quad_points) &&
    (!spec$has_b || qb == spec$quad_points_factor)
  if (same) return(NULL)
  fm_set_grid(spec, qu, qb)
}

# Covariance matrix of the random class logits.
fm_sigma <- function(par, spec) {
  ix <- spec$ix
  if (spec$unstructured) {
    sym_from_nat(par[ix$s2], par[ix$cv])
  } else {
    diag(par[ix$s2], spec$K - 1L)
  }
}

# The adaptation of the quadrature: for every cluster and every combination
# of between-level classes, the centre (`mean`, J x C x Dc) and the lower
# Cholesky factor (`chol`, J x C x Dc x Dc) that place the nodes, on the
# standardised scale of the continuous between-level variables (the scale on
# which they are independent standard normal a priori).  Centre 0 and factor
# identity give ordinary Gauss-Hermite quadrature.
fm_adapt_prior <- function(spec, J) {
  g <- spec$grid
  Dc <- g$Dc
  chol <- array(0, c(J, g$C, Dc, Dc))
  for (d in seq_len(Dc)) chol[, , d, d] <- 1
  list(mean = array(0, c(J, g$C, Dc)), chol = chol)
}

# Node values and log weights of the states for every cluster.
fm_nodes <- function(par, spec, adapt, J) {
  ix <- spec$ix
  K <- spec$K
  g <- spec$grid
  S <- g$S
  Dc <- g$Dc
  hb <- spec$has_b
  out <- list()
  LW <- matrix(0, J, S)
  Tm <- vector("list", Dc)              # standardised node values, J x S
  if (Dc > 0L) {
    for (d in seq_len(Dc)) {
      M <- matrix(adapt$mean[, g$comb, d], J, S)
      for (e in seq_len(d)) {
        M <- M + matrix(adapt$chol[, g$comb, d, e], J, S) * rep(g$X[, e], each = J)
      }
      Tm[[d]] <- M
      LW <- LW + log(matrix(adapt$chol[, g$comb, d, d], J, S)) - 0.5 * M^2
    }
    LW <- LW + rep(g$lwx, each = J)
    out$Tm <- Tm
  }
  if (spec$parametric) {
    D <- K - 1L
    Lc <- tryCatch(t(chol(fm_sigma(par, spec))), error = function(e) NULL)
    if (is.null(Lc)) return(NULL)
    a <- par[ix$a]
    TX <- Tm[hb + seq_len(D)]
    XI <- lapply(seq_len(D), function(d) {
      M <- a[d]
      for (e in seq_len(d)) M <- M + Lc[d, e] * TX[[e]]
      M
    })
    # log probabilities of the within-level classes at the nodes
    mx <- 0
    for (d in seq_len(D)) mx <- pmax(mx, XI[[d]])
    den <- exp(-mx)
    for (d in seq_len(D)) den <- den + exp(XI[[d]] - mx)
    lden <- mx + log(den)
    out$LPj <- c(lapply(XI, function(M) M - lden), list(-lden))
    out$XI <- XI
    out$TX <- TX
    out$Lc <- Lc
  } else {
    M2 <- spec$M2
    if (K == 1L) {
      E <- matrix(0, 1L, S)
    } else {
      Bm <- matrix(0, K - 1L, M2)
      if (M2 > 1L) Bm[, -M2] <- par[ix$b]
      E <- rbind((par[ix$a] + Bm)[, g$z, drop = FALSE], 0)
    }
    out$LP <- col_log_softmax(E)
    dl <- c(par[ix$d], 0)
    lr2 <- dl - lse(dl)
    out$rho2 <- exp(lr2)
    LW <- LW + rep(lr2[g$z], each = J)
  }
  if (hb) {
    el <- c(par[ix$e], 0)
    lr1 <- el - lse(el)
    out$rho1 <- exp(lr1)
    out$sdb <- sqrt(par[ix$psb])
    out$tb <- Tm[[1L]]
    out$Bj <- rep(c(par[ix$beta], 0)[g$m], each = J) + out$sdb * out$tb
    LW <- LW + rep(lr1[g$m], each = J)
  }
  out$LW <- LW
  out
}

# Log-likelihood, gradient and cluster scores at natural parameters `par`,
# for the nodes given by `adapt` (default: centred on the prior).
# Returns list(logLik, grad, scores); scores is J x npar.
#   posterior = TRUE:  the posterior class probabilities are added;
#   em = TRUE:         returns list(logLik, par, adapt) instead, with the
#                      parameters after one EM step and the adaptation
#                      implied by the posterior of this evaluation;
#   adapt_only = TRUE: returns list(logLik, adapt).
fm_eval <- function(par, dat, spec, adapt = NULL, posterior = FALSE, em = FALSE,
                    adapt_only = FALSE) {
  ix <- spec$ix
  K <- spec$K
  J <- dat$J
  hb <- spec$has_b
  g <- spec$grid
  S <- g$S
  bad <- list(logLik = -Inf, grad = rep(NA_real_, spec$npar))
  if (any(!is.finite(par)) || any(par[spec$positive] <= 0)) return(bad)
  if (spec$adaptive && is.null(adapt)) adapt <- fm_adapt_prior(spec, J)
  nd <- fm_nodes(par, spec, adapt, J)
  if (is.null(nd)) return(bad)

  nu <- par[ix$nu]
  lamW <- c(1, par[ix$lw])
  th <- par[ix$th]
  psi <- par[ix$psw]
  alpha <- c(par[ix$alpha], 0)

  ## class-conditional log densities of the observed items, by response
  ## pattern.  Given the value b of the between-level factor, the items are
  ## normal with mean nu + lamW * alpha_k + lamB * b and covariance
  ## psi * lamW lamW' + diag(th), so the log density is
  ## base[u, k] + b * Bb[u, k] - b^2 * Cb[u] / 2.
  O <- dat$O
  U <- nrow(O)
  R0 <- (dat$Y0 - rep(nu, each = U)) * O
  wW <- lamW / th
  cWW <- drop(O %*% (lamW * wW))
  bW0 <- drop(R0 %*% wW)
  q0 <- drop(R0^2 %*% (1 / th))
  v <- psi / (1 + psi * cWW)            # posterior variance of the within factor
  cst <- -0.5 * (dat$ni * log(2 * pi) + drop(O %*% log(th)) + log1p(psi * cWW))
  bW <- bW0 - outer(cWW, alpha)
  base <- cst - 0.5 * (q0 - 2 * outer(bW0, alpha) + outer(cWW, alpha^2) - bW^2 * v)
  cu <- dat$cu
  cj <- dat$cj
  cn <- dat$cn
  L <- length(cu)
  ## Mixture over the within-level classes in every state: sC[c, s] is the
  ## log density of one observation of cell c in state s, and rk(k) gives
  ## the posterior probabilities of class k (cells x states).  Three cases,
  ## from cheap to expensive:
  lse_list <- function(Ml) {
    mx <- Ml[[1L]]
    for (k in seq_len(K)[-1L]) mx <- pmax(mx, Ml[[k]])
    se <- 0
    for (k in seq_len(K)) se <- se + exp(Ml[[k]] - mx)
    mx + log(se)
  }
  if (hb) {
    # (c) the between-level factor differs between clusters and enters the
    #     density: everything is computed for every cell and state
    lamB <- c(1, par[ix$lb])
    wB <- lamB / th
    cWB <- drop(O %*% (lamW * wB))
    gv <- v * cWB
    BbC <- (drop(R0 %*% wB) - outer(cWB, alpha) - bW * gv)[cu, , drop = FALSE]
    Cb <- drop(O %*% (lamB * wB)) - gv * cWB
    Bc <- nd$Bj[cj, , drop = FALSE]
    Bc2 <- Bc^2
    shift <- -0.5 * Bc2 * Cb[cu]
    baseC <- base[cu, , drop = FALSE]
    Mk <- lapply(seq_len(K), function(k) {
      lp <- if (spec$parametric) nd$LPj[[k]][cj, , drop = FALSE] else rep(nd$LP[k, ], each = L)
      baseC[, k] + lp + Bc * BbC[, k] + shift
    })
    sC <- lse_list(Mk)
    rk <- function(k) exp(Mk[[k]] - sC)
  } else if (spec$parametric) {
    # (b) only the class probabilities differ between clusters: densities by
    #     pattern, probabilities by cluster, combined without exponentials
    bmax <- base[, 1L]
    for (k in seq_len(K)[-1L]) bmax <- pmax(bmax, base[, k])
    EB <- exp(base - bmax)[cu, , drop = FALSE]
    Fk <- lapply(seq_len(K), function(k) EB[, k] * exp(nd$LPj[[k]])[cj, , drop = FALSE])
    Fsum <- Reduce(`+`, Fk)
    sC <- bmax[cu] + log(Fsum)
    rk <- function(k) Fk[[k]] / Fsum
  } else {
    # (a) the states are the same for all clusters: computed once per
    #     distinct response pattern
    Mu <- lapply(seq_len(K), function(k) outer(base[, k], nd$LP[k, ], `+`))
    su <- lse_list(Mu)
    sC <- su[cu, , drop = FALSE]
    rk <- function(k) exp(Mu[[k]] - su)[cu, , drop = FALSE]
  }

  ## clusters: mixture over the states
  Sj <- rowsum(cn * sC, cj) + nd$LW
  llj <- row_lse(Sj)
  ll <- sum(llj)
  if (!is.finite(ll)) return(bad)
  post <- exp(Sj - llj)                 # J x S, posterior of the state

  ## adaptation implied by this posterior: posterior moments of the
  ## standardised between-level variables
  new_adapt <- NULL
  if (spec$adaptive && (em || adapt_only)) {
    new_adapt <- adapt
    Dc <- g$Dc
    # Lower bounds for the posterior variances (prior variance = 1): for the
    # between-level factor the variance it would have with known classes;
    # for a logit, n_j observations carry at most n_j / 4 units of
    # information.
    vmin <- matrix(0, J, Dc)
    if (hb) vmin[, 1L] <- 1 / (1 + par[ix$psb] * drop(rowsum(cn * Cb[cu], cj)))
    if (spec$parametric) {
      vmin[, hb + seq_len(K - 1L)] <-
        1 / (1 + dat$nj / 4 * rep(diag(fm_sigma(par, spec)), each = J))
    }
    for (cc in seq_len(g$C)) {
      sel <- g$comb == cc
      pw <- post[, sel, drop = FALSE]
      ptot <- rowSums(pw)
      ok <- ptot > 1e-10
      if (!any(ok)) next
      Tc <- lapply(nd$Tm, function(M) M[, sel, drop = FALSE])
      pmu <- matrix(vapply(Tc, function(M) rowSums(pw * M) / ptot, numeric(J)), J, Dc)
      Cv <- array(0, c(J, Dc, Dc))
      for (d in seq_len(Dc)) {
        for (e in seq_len(d)) {
          Cv[, d, e] <- Cv[, e, d] <-
            rowSums(pw * Tc[[d]] * Tc[[e]]) / ptot - pmu[, d] * pmu[, e]
        }
        Cv[, d, d] <- pmax(Cv[, d, d], vmin[, d])
      }
      # Cholesky factor of every cluster's covariance matrix; each variable
      # keeps at least 5% of its variance given the earlier ones
      Ch <- array(0, c(J, Dc, Dc))
      for (d in seq_len(Dc)) {
        acc <- Cv[, d, d]
        for (e in seq_len(d - 1L)) acc <- acc - Ch[, d, e]^2
        Ch[, d, d] <- sqrt(pmax(acc, 0.05 * Cv[, d, d]))
        for (f in seq_len(Dc)[-seq_len(d)]) {
          acc <- Cv[, f, d]
          for (e in seq_len(d - 1L)) acc <- acc - Ch[, f, e] * Ch[, d, e]
          Ch[, f, d] <- acc / Ch[, d, d]
        }
      }
      new_adapt$mean[ok, cc, ] <- pmu[ok, , drop = FALSE]
      new_adapt$chol[ok, cc, , ] <- Ch[ok, , , drop = FALSE]
    }
  }
  if (adapt_only) return(list(logLik = ll, adapt = new_adapt))

  ## posterior weight of every (class, state) for the cells, times the
  ## number of observations in the cell
  postC <- cn * post[cj, , drop = FALSE]
  Wn <- matrix(0, L, K)                 # posterior of the within-level class
  T1 <- T2 <- matrix(0, L, K)           # ... times b and b^2
  cls <- vector("list", K)              # d logLik_j / d logit[k, s]
  gb <- 0                               # d logLik_j / d b[j, s]
  Nks <- if (em && !spec$parametric) matrix(0, K, S) else NULL
  joint <- NULL
  if (posterior) {
    Ind <- 1 * outer(g$comb, seq_len(g$C), `==`)
    joint <- vector("list", K)
  }
  for (k in seq_len(K)) {
    om <- postC * rk(k)
    Wn[, k] <- rowSums(om)
    if (hb) {
      T1[, k] <- rowSums(om * Bc)
      T2[, k] <- rowSums(om * Bc2)
    }
    if (!em) {
      if (k < K) {
        pk <- if (spec$parametric) dat$nj * exp(nd$LPj[[k]]) else outer(dat$nj, exp(nd$LP[k, ]))
        cls[[k]] <- rowsum(om, cj) - post * pk
      }
      if (hb) gb <- gb + rowsum(BbC[, k] * om, cj)
    }
    if (!is.null(Nks)) Nks[k, ] <- colSums(om)
    if (posterior) joint[[k]] <- (om %*% Ind) / cn
  }

  ## posterior moments of the within factor and of b for every cell (times
  ## the cell count).  Given pattern, class and state, the within factor has
  ## posterior variance v and posterior mean aK - gv * b, aK = alpha_k + v * bW.
  kk <- seq_len(K - 1L)
  vn <- cn * v[cu]
  dK <- (v * bW)[cu, , drop = FALSE]
  aK <- rep(alpha, each = L) + dK
  if (hb) {
    gc <- gv[cu]
    Eb <- rowSums(T1)
    Eb2 <- rowSums(T2)
    Eeta <- rowSums(Wn * aK) - gc * Eb
    Eeta2 <- vn + rowSums(Wn * aK^2 - 2 * gc * aK * T1) + gc^2 * Eb2
    Eetab <- rowSums(aK * T1) - gc * Eb2
  } else {
    Eeta <- rowSums(Wn * aK)
    Eeta2 <- vn + rowSums(Wn * aK^2)
  }
  Oc <- O[cu, , drop = FALSE]

  if (em) {
    new <- par
    N <- dat$N
    wS <- colSums(post) / J
    ## measurement part: regression of every item on (1, etaW, b)
    Yc <- dat$Y0[cu, , drop = FALSE]
    X <- if (hb) cbind(cn, Eeta, Eb) else cbind(cn, Eeta)
    XX <- crossprod(Oc, if (hb) cbind(X, Eeta2, Eetab, Eb2) else cbind(X, Eeta2))
    XY <- crossprod(Yc, X)
    yy <- colSums(cn * Yc^2)
    nx <- ncol(X)
    for (j in seq_len(spec$p)) {
      A <- if (hb) {
        matrix(XX[j, c(1, 2, 3, 2, 4, 5, 3, 5, 6)], 3L)
      } else {
        matrix(XX[j, c(1, 2, 2, 3)], 2L)
      }
      r <- XY[j, ]
      if (j == 1L) {
        co <- c((r[1L] - sum(A[1L, -1L])) / A[1L, 1L], rep(1, nx - 1L))
      } else {
        co <- tryCatch(solve(A, r), error = function(e) NULL)
        if (is.null(co)) co <- c(nu[j], lamW[j], if (hb) lamB[j])
        new[ix$lw[j - 1L]] <- co[2L]
        if (hb) new[ix$lb[j - 1L]] <- co[3L]
      }
      new[ix$nu[j]] <- co[1L]
      new[ix$th[j]] <- max((yy[j] - 2 * sum(co * r) + sum(co * (A %*% co))) / A[1L, 1L], 1e-8)
    }
    ## within factor: class means (last class fixed at 0) and variance
    Nk <- colSums(Wn)
    if (hb) {
      Sk <- colSums(Wn * aK - gc * T1)
      S2k <- colSums(Wn * aK^2 + vn * (Wn / cn) - 2 * gc * aK * T1 + gc^2 * T2)
    } else {
      Sk <- colSums(Wn * aK)
      S2k <- colSums(Wn * aK^2 + vn * (Wn / cn))
    }
    al <- c((Sk / pmax(Nk, 1e-10))[kk], 0)
    new[ix$alpha] <- al[kk]
    new[ix$psw] <- max(sum(S2k - 2 * al * Sk + al^2 * Nk) / N, 1e-8)
    ## class proportions
    if (spec$parametric) {
      D <- K - 1L
      a_new <- vapply(seq_len(D), function(d) sum(post * nd$XI[[d]]), numeric(1)) / J
      Sg <- matrix(0, D, D)
      for (d in seq_len(D)) {
        for (e in seq_len(d)) {
          Sg[d, e] <- Sg[e, d] <-
            sum(post * (nd$XI[[d]] - a_new[d]) * (nd$XI[[e]] - a_new[e])) / J
        }
      }
      new[ix$a] <- pmin(pmax(a_new, -15), 15)
      new[ix$s2] <- pmax(diag(Sg), 1e-6)
      if (spec$unstructured) new[ix$cv] <- Sg[lower.tri(Sg)]
    } else if (K > 1L) {
      M2 <- spec$M2
      cnt <- vapply(seq_len(M2), function(h) rowSums(Nks[, g$z == h, drop = FALSE]),
                    numeric(K)) + 1e-10
      lg <- matrix(log(cnt) - rep(log(cnt[K, ]), each = K), K)
      lg <- pmin(pmax(lg, -15), 15)
      new[ix$a] <- lg[kk, M2]
      if (M2 > 1L) {
        new[ix$b] <- as.vector(lg[kk, -M2, drop = FALSE] - lg[kk, M2])
        r2 <- vapply(seq_len(M2), function(h) sum(wS[g$z == h]), numeric(1)) + 1e-10
        new[ix$d] <- pmin(pmax(log(r2[-M2] / r2[M2]), -15), 15)
      }
    }
    ## between factor: class means (last class fixed at 0), variance, classes
    if (hb) {
      M1 <- spec$M1
      pb <- colSums(post * nd$Bj)
      r1 <- vapply(seq_len(M1), function(m) sum(wS[g$m == m]), numeric(1)) + 1e-10
      bm <- vapply(seq_len(M1), function(m) sum(pb[g$m == m]), numeric(1)) / (J * r1)
      bm[M1] <- 0
      new[ix$beta] <- bm[-M1]
      new[ix$psb] <- max(sum(post * (nd$Bj - rep(bm[g$m], each = J))^2) / J, 1e-8)
      new[ix$e] <- pmin(pmax(log(r1[-M1] / r1[M1]), -15), 15)
    }
    return(list(logLik = ll, par = new, adapt = new_adapt))
  }

  ## Scores of the between-level parameters.  The parameters of the two
  ## prior distributions move the nodes (logit = a + Lc * t and
  ## b = beta + sdb * t, with the standardised values t held fixed), so their
  ## scores come from the derivatives with respect to the node values.
  scores <- matrix(0, J, spec$npar, dimnames = list(NULL, spec$names))
  for (k in kk) scores[, ix$a[k]] <- rowSums(cls[[k]])
  if (spec$parametric) {
    D <- K - 1L
    if (spec$unstructured) {
      # gradient with respect to the Cholesky factor, then to (co)variances
      lt <- which(lower.tri(nd$Lc), arr.ind = TRUE)
      GL <- cbind(
        vapply(kk, function(k) rowSums(cls[[k]] * nd$TX[[k]]), numeric(J)),
        vapply(seq_len(nrow(lt)), function(i) {
          rowSums(cls[[lt[i, "row"]]] * nd$TX[[lt[i, "col"]]])
        }, numeric(J))
      )
      scores[, c(ix$s2, ix$cv)] <- GL %*% t(chol_grad_to_nat(nd$Lc))
    } else {
      for (k in kk) {
        scores[, ix$s2[k]] <- rowSums(cls[[k]] * nd$TX[[k]]) / (2 * nd$Lc[k, k])
      }
    }
  } else {
    M2 <- spec$M2
    for (h in seq_len(M2 - 1L)) {
      sel <- g$z == h
      for (k in kk) {
        scores[, ix$b[(h - 1L) * (K - 1L) + k]] <- rowSums(cls[[k]][, sel, drop = FALSE])
      }
      scores[, ix$d[h]] <- rowSums(post[, sel, drop = FALSE]) - nd$rho2[h]
    }
  }
  if (hb) {
    gb <- gb - post * (drop(rowsum(cn * Cb[cu], cj)) * nd$Bj)
    scores[, ix$psb] <- rowSums(gb * nd$tb) / (2 * nd$sdb)
    for (m in seq_len(spec$M1 - 1L)) {
      sel <- g$m == m
      scores[, ix$beta[m]] <- rowSums(gb[, sel, drop = FALSE])
      scores[, ix$e[m]] <- rowSums(post[, sel, drop = FALSE]) - nd$rho1[m]
    }
  }

  ## scores of the measurement part: expected complete-data scores
  Rc <- R0[cu, , drop = FALSE]
  ith <- rep(1 / th, each = L)
  if (hb) {
    Edev2 <- vn + rowSums(Wn * dK^2 - 2 * gc * dK * T1) + gc^2 * Eb2
    sal <- (Wn * dK - gc * T1) / psi
    mu1 <- outer(Eeta, lamW) + outer(Eb, lamB)
    mu2 <- outer(Eeta2, lamW^2) + 2 * outer(Eetab, lamW * lamB) + outer(Eb2, lamB^2)
    SLW <- (Rc * Eeta - Oc * (outer(Eeta2, lamW) + outer(Eetab, lamB))) * ith
    SLB <- (Rc * Eb - Oc * (outer(Eetab, lamW) + outer(Eb2, lamB))) * ith
  } else {
    Edev2 <- vn + rowSums(Wn * dK^2)
    sal <- Wn * dK / psi
    mu1 <- outer(Eeta, lamW)
    mu2 <- outer(Eeta2, lamW^2)
    SLW <- (Rc * Eeta - Oc * outer(Eeta2, lamW)) * ith
    SLB <- NULL
  }
  SN <- (cn * Rc - Oc * mu1) * ith
  ST <- 0.5 * ((cn * Rc^2 - 2 * Rc * mu1 + Oc * mu2) * ith^2 - cn * Oc * ith)
  spsi <- 0.5 * (Edev2 / psi^2 - cn / psi)
  cols <- c(ix$nu, ix$lw, if (hb) ix$lb, ix$th, ix$psw, ix$alpha)
  scores[, cols] <- rowsum(
    cbind(SN, SLW[, -1L, drop = FALSE], if (hb) SLB[, -1L, drop = FALSE],
          ST, spsi, sal[, kk, drop = FALSE]),
    cj
  )

  out <- list(logLik = ll, grad = colSums(scores), scores = scores)
  if (posterior) {
    out$cw <- Wn / cn
    out$state <- post
    # posterior of the between-level classes of every cluster
    out$cb_mean <- vapply(seq_len(spec$M1), function(m) {
      rowSums(post[, g$m == m, drop = FALSE])
    }, numeric(J))
    if (spec$parametric) {
      # model-implied class proportions: prior-centred quadrature
      Lc <- t(chol(fm_sigma(par, spec)))
      E <- rbind(par[ix$a] + Lc %*% t(spec$gridu$x), 0)
      out$cw_model <- drop(exp(col_log_softmax(E)) %*% exp(spec$gridu$lw))
    } else {
      out$cb_prop <- vapply(seq_len(spec$M2), function(h) {
        rowSums(post[, g$z == h, drop = FALSE])
      }, numeric(J))
      out$cw_given_cbp <- exp(nd$LP[, match(seq_len(spec$M2), g$z), drop = FALSE])
      out$rho2 <- nd$rho2
    }
    out$rho1 <- nd$rho1
    if (hb) out$factor_mean <- rowSums(post * nd$Bj)
    # joint posterior of all class variables for every cell: columns run
    # over the between-level combinations within each within-level class
    out$joint <- do.call(cbind, joint)
  }
  out
}

# An engine for ml_fit(): the likelihood functions of one model and data set,
# together with the current adaptation of the quadrature nodes.
fm_engine <- function(dat, Y, cl, spec) {
  coarse <- fm_coarse(spec)
  state <- new.env(parent = emptyenv())
  state$adapt <- NULL
  state$version <- 0L
  set <- function(a) {
    state$adapt <- a
    state$version <- state$version + 1L
  }
  # replace the adaptation by the posterior moments at `par`, `n` times
  refresh <- function(par, n, sp = spec) {
    for (i in seq_len(n)) {
      r <- fm_eval(par, dat, sp, state$adapt, adapt_only = TRUE)
      if (is.null(r$adapt)) break
      set(r$adapt)
    }
  }
  em_fun <- function(sp) {
    function(par) {
      r <- fm_eval(par, dat, sp, state$adapt, em = TRUE)
      if (!is.null(r$adapt)) set(r$adapt)
      r
    }
  }
  out <- list(
    spec = spec,
    eval = function(par, posterior = FALSE) {
      fm_eval(par, dat, spec, state$adapt, posterior = posterior)
    },
    em = em_fun(spec),
    em_coarse = if (!is.null(coarse)) em_fun(coarse),
    starts = function(n) fm_start_values(Y, cl, spec, n),
    swap = if (spec$parametric && !spec$unstructured && spec$K > 2L) {
      function(par, r) fm_swap_reference(par, spec, r)
    }
  )
  if (spec$adaptive) {
    out$version <- function() state$version
    out$adapt_get <- function() state$adapt
    out$adapt_set <- set
    out$adapt_init <- function(par) {
      set(fm_adapt_prior(spec, dat$J))
      refresh(par, 3L, if (is.null(coarse)) spec else coarse)
      invisible(TRUE)
    }
    out$adapt_update <- function(par) refresh(par, 2L)
    # change of the log-likelihood at `par` with about twice as many nodes
    out$quad_error <- function(par) {
      fine <- fm_set_grid(spec, 2L * spec$quad_points - 1L, 2L * spec$quad_points_factor - 1L)
      a <- state$adapt
      for (i in 1:2) {
        r <- fm_eval(par, dat, fine, a, adapt_only = TRUE)
        if (!is.null(r$adapt)) a <- r$adapt
      }
      fm_eval(par, dat, fine, a, adapt_only = TRUE)$logLik -
        fm_eval(par, dat, spec, state$adapt, adapt_only = TRUE)$logLik
    }
  }
  out
}

# Starting values on the working scale: an n x npar matrix.  Row 1 is a
# deterministic guess from the item covariances; the others are random.
fm_start_values <- function(Y, cl, spec, n) {
  p <- spec$p
  K <- spec$K
  ix <- spec$ix
  hb <- spec$has_b
  mo <- ml_moments(Y, cl)
  wi <- if (hb) mo$within else mo$total
  th0 <- pmax(wi$s2 - wi$lam^2 * wi$vf, 0.1 * wi$s2)

  out <- matrix(0, n, spec$npar, dimnames = list(NULL, spec$names))
  for (r in seq_len(n)) {
    det <- r == 1L
    par <- numeric(spec$npar)
    a <- if (det) rep(0, K - 1L) else stats::rnorm(K - 1L, 0, 0.7)
    pk <- exp(c(a, 0))
    pk <- pk / sum(pk)
    lam <- if (det) wi$lam else c(1, wi$lam[-1L] * exp(stats::rnorm(p - 1L, 0, 0.1)))
    nu <- mo$mu
    if (K > 1L) {
      f <- if (det) 0.6 else stats::runif(1L, 0.2, 0.9)
      z <- if (det) stats::qnorm((seq_len(K) - 0.5) / K) else stats::rnorm(K)
      z <- z - sum(pk * z)
      z <- z * sqrt(f * wi$vf / max(sum(pk * z^2), 1e-8))
      par[ix$alpha] <- (z - z[K])[-K]
      nu <- nu + lam * z[K]
      par[ix$psw] <- (1 - f) * wi$vf
    } else {
      par[ix$psw] <- wi$vf
    }
    par[ix$lw] <- lam[-1L]
    par[ix$th] <- if (det) th0 else th0 * exp(stats::rnorm(p, 0, 0.2))
    par[ix$a] <- a
    if (spec$parametric) {
      par[ix$s2] <- if (det) 0.3 else exp(stats::runif(K - 1L, log(0.05), log(1.5)))
      if (spec$unstructured) {
        rho <- if (det) 0 else stats::runif(length(ix$cv), -0.3, 0.3)
        pr <- which(lower.tri(matrix(0, K - 1L, K - 1L)), arr.ind = TRUE)
        par[ix$cv] <- rho * sqrt(par[ix$s2][pr[, 1L]] * par[ix$s2][pr[, 2L]])
      }
    } else {
      M2 <- spec$M2
      if (length(ix$b)) {
        par[ix$b] <- if (det) {
          as.vector(outer(seq_len(K - 1L), seq_len(M2 - 1L),
                          function(k, h) ifelse(k %% 2L == 1L, 0.7, -0.7) * (M2 - h)))
        } else {
          stats::rnorm(length(ix$b))
        }
      }
      par[ix$d] <- if (det) 0 else stats::rnorm(M2 - 1L, 0, 0.5)
    }
    if (hb) {
      M1 <- spec$M1
      be <- mo$between
      lamB <- if (det) be$lam else c(1, be$lam[-1L] * exp(stats::rnorm(p - 1L, 0, 0.15)))
      e <- if (det) rep(0, M1 - 1L) else stats::rnorm(M1 - 1L, 0, 0.7)
      pm <- exp(c(e, 0))
      pm <- pm / sum(pm)
      if (M1 > 1L) {
        fb <- if (det) 0.6 else stats::runif(1L, 0.2, 0.9)
        zb <- if (det) stats::qnorm((seq_len(M1) - 0.5) / M1) else stats::rnorm(M1)
        zb <- zb - sum(pm * zb)
        zb <- zb * sqrt(fb * be$vf / max(sum(pm * zb^2), 1e-8))
        par[ix$beta] <- (zb - zb[M1])[-M1]
        nu <- nu + lamB * zb[M1]
        par[ix$psb] <- (1 - fb) * be$vf
      } else {
        par[ix$psb] <- be$vf * (if (det) 1 else exp(stats::rnorm(1L, 0, 0.3)))
      }
      par[ix$lb] <- lamB[-1L]
      par[ix$e] <- e
    }
    if (!det) nu <- nu + stats::rnorm(p, 0, 0.05 * sqrt(mo$total$s2))
    par[ix$nu] <- nu
    out[r, ] <- tr_to_work(par, spec$tr)
  }
  out
}

# Parametric approach with independent random logits and three or more
# classes: the logits are defined against the last class, so the model
# depends on which class is last.  This returns natural-scale starting values
# for the model in which class r and the last class have swapped places.
fm_swap_reference <- function(par, spec, r) {
  ix <- spec$ix
  K <- spec$K
  lam <- c(1, par[ix$lw])
  alpha <- c(par[ix$alpha], 0)
  a <- c(par[ix$a], 0)
  s2 <- c(par[ix$s2], 0)
  ord <- seq_len(K)
  ord[c(r, K)] <- c(K, r)
  out <- par
  out[ix$nu] <- par[ix$nu] + lam * alpha[r]
  out[ix$alpha] <- (alpha - alpha[r])[ord][-K]
  out[ix$a] <- (a - a[r])[ord][-K]
  out[ix$s2] <- pmin(pmax((s2 + s2[r])[ord][-K], 1e-4), 1e4)
  out
}
