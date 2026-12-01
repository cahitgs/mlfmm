items4 <- paste0("y", 1:4)
items5 <- paste0("y", 1:5)
sim_w <- simulate_mlfmm(n_clusters = 30, cluster_size = 10, missing = 0.2, seed = 42)
sim_b <- simulate_mlfmm(n_clusters = 30, cluster_size = 10, n_items = 5,
                        construct = "both", missing = 0.2, seed = 43)
fspec <- function(items, construct, n_cw, n_cb_mean = 1, n_cb_prop = 1,
                  approach = "nonparametric", random_cov = "diagonal",
                  quad_points = 5, quad_points_factor = 9) {
  fm_spec(items, construct, n_cw, n_cb_mean, n_cb_prop, approach, random_cov,
          quad_points, quad_points_factor)
}

test_that("Gauss-Hermite rule integrates polynomials under the normal density", {
  g <- gauss_hermite(9)
  w <- exp(g$lw)
  expect_equal(sum(w), 1)
  expect_equal(sum(w * g$x), 0)
  expect_equal(sum(w * g$x^2), 1)
  expect_equal(sum(w * g$x^4), 3)
  expect_equal(sum(w * g$x^6), 15)
  g2 <- gh_grid(5, 2)
  expect_equal(dim(g2$x), c(25L, 2L))
  expect_equal(sum(exp(g2$lw)), 1)
  expect_equal(sum(exp(g2$lw) * g2$x[, 1]^2 * g2$x[, 2]^2), 1)
})

test_that("covariance blocks are transformed consistently", {
  skip_if_not_installed("numDeriv")
  set.seed(1)
  S <- crossprod(matrix(rnorm(9), 3)) + diag(3)
  lt <- lower.tri(S)
  f <- function(v) {
    Sx <- sym_from_nat(v[1:3], v[4:6])
    sum(sin(Sx) * (1:9)) + log(det(Sx))
  }
  nat <- c(diag(S), S[lt])
  tr <- list(log = integer(0), chol = list(list(var = 1:3, cov = 4:6)))
  w <- tr_to_work(nat, tr)
  expect_equal(tr_to_nat(w, tr), nat)
  g_nat <- numDeriv::grad(f, nat)
  g_work <- numDeriv::grad(function(x) f(tr_to_nat(x, tr)), w)
  expect_equal(tr_grad(w, nat, g_nat, tr), g_work, tolerance = 1e-6)
  # gradient with respect to the Cholesky factor mapped to (co)variances
  L <- t(chol(S))
  fL <- function(l) {
    Lx <- matrix(0, 3, 3)
    diag(Lx) <- l[1:3]
    Lx[lt] <- l[4:6]
    Sx <- tcrossprod(Lx)
    f(c(diag(Sx), Sx[lt]))
  }
  g_L <- numDeriv::grad(fL, c(diag(L), L[lt]))
  expect_equal(drop(chol_grad_to_nat(L) %*% g_L), g_nat, tolerance = 1e-6)
})

test_that("analytic gradient equals the numerical gradient", {
  skip_if_not_installed("numDeriv")
  dw <- ml_data(sim_w, items4, "cluster")$dat
  db <- ml_data(sim_b, items5, "cluster")$dat
  set.seed(7)
  cases <- list(
    list(fspec(items4, "within", 1), dw, fm_eval),
    list(fspec(items4, "within", 3, n_cb_prop = 3), dw, fm_eval),
    list(fspec(items4, "within", 3, approach = "parametric"), dw, fm_eval),
    list(fspec(items4, "within", 3, approach = "parametric", random_cov = "unstructured"),
         dw, fm_eval),
    list(fspec(items5, "both", 1), db, fm_eval),
    list(fspec(items5, "both", 3, n_cb_mean = 2, n_cb_prop = 2), db, fm_eval),
    list(fspec(items5, "both", 2, n_cb_mean = 2, approach = "parametric"), db, fm_eval),
    list(fspec(items5, "both", 3, n_cb_mean = 2, approach = "parametric",
               random_cov = "unstructured", quad_points = 4, quad_points_factor = 7),
         db, fm_eval),
    list(bl_spec(items5, 1), db, bl_eval),
    list(bl_spec(items5, 3), db, bl_eval)
  )
  for (cs in cases) {
    spec <- cs[[1]]
    par <- random_par(spec)
    e <- cs[[3]](par, cs[[2]], spec)
    num <- numDeriv::grad(function(x) cs[[3]](x, cs[[2]], spec)$logLik, par)
    expect_equal(unname(e$grad), num, tolerance = 1e-6)
    expect_equal(unname(colSums(e$scores)), unname(e$grad))
    expect_equal(nrow(e$scores), cs[[2]]$J)
    # the same with the quadrature nodes adapted to the clusters
    if (isTRUE(spec$adaptive)) {
      ad <- fm_adapt_prior(spec, cs[[2]]$J)
      for (i in 1:2) ad <- fm_eval(par, cs[[2]], spec, ad, adapt_only = TRUE)$adapt
      e <- fm_eval(par, cs[[2]], spec, ad)
      num <- numDeriv::grad(function(x) fm_eval(x, cs[[2]], spec, ad)$logLik, par)
      expect_equal(unname(e$grad), num, tolerance = 1e-6)
    }
  }
})

test_that("log-likelihoods equal the long-hand multivariate normal computation", {
  # within-level construct, one class: independent observations
  prep <- ml_data(sim_w, items4, "cluster")
  spec <- fspec(items4, "within", 1)
  set.seed(3)
  par <- random_par(spec)
  lam <- c(1, par[spec$ix$lw])
  Sigma <- par[spec$ix$psw] * tcrossprod(lam) + diag(par[spec$ix$th])
  direct <- 0
  for (i in seq_len(nrow(prep$Y))) {
    o <- !is.na(prep$Y[i, ])
    r <- prep$Y[i, o] - par[spec$ix$nu][o]
    S <- Sigma[o, o, drop = FALSE]
    direct <- direct - 0.5 * (sum(o) * log(2 * pi) + log(det(S)) + drop(r %*% solve(S, r)))
  }
  expect_equal(fm_eval(par, prep$dat, spec)$logLik, direct)

  # between-level construct with two classes, missing responses
  prepb <- ml_data(sim_b, items5, "cluster")
  sb <- bl_spec(items5, 2)
  pb <- random_par(sb)
  lamb <- c(1, pb[sb$ix$lb])
  Sw <- sym_from_nat(pb[sb$ix$wv], pb[sb$ix$wc])
  rho <- exp(c(pb[sb$ix$e], 0))
  exact <- brute_two_level(prepb$Y, prepb$cl, pb[sb$ix$nu], lamb, Sw, pb[sb$ix$psb],
                           beta = c(pb[sb$ix$beta], 0), rho = rho / sum(rho))
  expect_equal(bl_eval(pb, prepb$dat, sb)$logLik, exact)

  # within-and-between construct without classes: quadrature against the
  # exact value, with many ordinary nodes and with a few adapted nodes (the
  # integrand is normal here, so adapted nodes are exact)
  s11 <- fspec(items5, "both", 1, quad_points_factor = 61)
  p11 <- random_par(s11)
  lw <- c(1, p11[s11$ix$lw])
  exact <- brute_two_level(prepb$Y, prepb$cl, p11[s11$ix$nu], c(1, p11[s11$ix$lb]),
                           p11[s11$ix$psw] * tcrossprod(lw) + diag(p11[s11$ix$th]),
                           p11[s11$ix$psb])
  expect_equal(fm_eval(p11, prepb$dat, s11)$logLik, exact, tolerance = 1e-8)
  s3 <- fspec(items5, "both", 1, quad_points_factor = 3)
  ad <- fm_adapt_prior(s3, prepb$dat$J)
  for (i in 1:4) ad <- fm_eval(p11, prepb$dat, s3, ad, adapt_only = TRUE)$adapt
  expect_equal(fm_eval(p11, prepb$dat, s3, ad)$logLik, exact, tolerance = 1e-8)
})

test_that("storing distinct response patterns does not change the result", {
  d <- sim_w
  d[items4] <- round(d[items4])             # few distinct patterns
  prep <- ml_data(d, items4, "cluster")
  expect_lt(nrow(prep$dat$Y0), nrow(prep$Y))
  expect_equal(sum(prep$dat$cn), prep$dat$N)
  brute <- prep$dat                          # one cell per observation
  brute$cu <- prep$dat$cu[prep$cell]
  brute$cj <- prep$cl
  brute$cn <- rep(1, prep$dat$N)
  set.seed(11)
  for (approach in c("nonparametric", "parametric")) {
    spec <- fspec(items4, "within", 3, n_cb_prop = if (approach == "parametric") 1 else 2,
                  approach = approach)
    par <- random_par(spec)
    a <- fm_eval(par, prep$dat, spec)
    b <- fm_eval(par, brute, spec)
    expect_equal(a$logLik, b$logLik)
    expect_equal(a$grad, b$grad)
    expect_equal(a$scores, b$scores)
  }
  shuffled <- ml_data(d[sample(nrow(d)), ], items4, "cluster")$dat
  expect_equal(fm_eval(par, shuffled, spec)$logLik, a$logLik)
})

test_that("EM steps never lower the log-likelihood", {
  dw <- ml_data(sim_w, items4, "cluster")$dat
  db <- ml_data(sim_b, items5, "cluster")$dat
  set.seed(5)
  cases <- list(
    list(fspec(items4, "within", 2, n_cb_prop = 2), dw),
    list(fspec(items4, "within", 3, approach = "parametric", random_cov = "unstructured",
               quad_points = 7), dw),
    list(fspec(items5, "both", 2, n_cb_mean = 2, n_cb_prop = 2, quad_points_factor = 21), db),
    list(fspec(items5, "both", 2, n_cb_mean = 2, approach = "parametric",
               quad_points = 7, quad_points_factor = 15), db)
  )
  for (cs in cases) {
    par <- random_par(cs[[1]])
    ad <- if (cs[[1]]$adaptive) fm_adapt_prior(cs[[1]], cs[[2]]$J)
    ll <- numeric(40)
    for (i in seq_along(ll)) {
      st <- fm_eval(par, cs[[2]], cs[[1]], ad, em = TRUE)
      ll[i] <- st$logLik
      par <- st$par
      if (!is.null(st$adapt)) ad <- st$adapt     # nodes renewed in every step
    }
    # the nodes change between steps, so allow for the quadrature error
    expect_true(all(diff(ll) > -1e-3))
    expect_gt(ll[40], ll[1])
  }
})

test_that("rows without responses are dropped", {
  d <- sim_w
  d[1:3, items4] <- NA
  prep <- ml_data(d, items4, "cluster")
  expect_equal(prep$n_dropped, sum(rowSums(!is.na(d[items4])) == 0))
  expect_equal(prep$dat$N, nrow(d) - prep$n_dropped)
  expect_false(any(1:3 %in% prep$rows))
})
