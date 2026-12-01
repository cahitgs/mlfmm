items <- paste0("y", 1:4)

test_that("within-level construct, nonparametric: simulated structure is recovered", {
  dat <- simulate_mlfmm(n_clusters = 80, cluster_size = 20, class_means = c(-2, 0),
                        cw_probs = rbind(c(0.8, 0.2), c(0.2, 0.8)), seed = 1)
  fit <- mlfmm(dat, items, "cluster", n_cw = 2, n_cb_prop = 2, starts = 12, seed = 1)
  expect_s3_class(fit, "mlfmm")
  expect_true(fit$optim$converged)
  expect_equal(fit$npar, 16L)
  expect_equal(fit$nobs, nrow(dat))
  expect_equal(fit$n_clusters, 80L)
  # classes may come out in either order
  expect_equal(abs(unname(coef(fit)["wfmean.cw1"])), 2, tolerance = 0.15)
  expect_equal(sort(unname(fit$classes$cw)), c(0.5, 0.5), tolerance = 0.15)
  expect_true(all(is.finite(fit$se)))
  expect_equal(dim(fit$posterior$cw), c(nrow(dat), 2L))
  expect_equal(dim(fit$posterior$cb_prop), c(80L, 2L))
  expect_equal(unname(rowSums(fit$posterior$cw)), rep(1, nrow(dat)))
  expect_equal(sum(fit$classes$pattern), 1)
  # most clusters are assigned to their true class (up to relabelling)
  truth <- tapply(dat$true_cb, dat$cluster, function(x) x[1])
  agree <- mean(fit$cb_prop_class == truth)
  expect_gt(max(agree, 1 - agree), 0.9)

  expect_equal(as.numeric(logLik(fit)), fit$logLik)
  expect_equal(AIC(fit), fit$ic[["AIC"]])
  expect_equal(BIC(fit), fit$ic[["BIC"]])
  expect_equal(nobs(fit), nrow(dat))
  expect_equal(dim(vcov(fit)), c(16L, 16L))
  expect_s3_class(summary(fit), "summary.mlfmm")
  expect_output(print(summary(fit)), "Estimates")

  one <- mlfmm(dat, items, "cluster", n_cw = 1, starts = 1)
  two <- mlfmm(dat, items, "cluster", n_cw = 2, starts = 8, seed = 1)
  expect_lt(one$logLik, two$logLik)
  expect_lte(two$logLik, fit$logLik + 1e-6)
  tab <- mlfmm_compare(one, two, fit)
  expect_equal(nrow(tab), 3L)
  expect_equal(tab$npar, c(12L, 14L, 16L))
  expect_equal(tab$model, c("1 CW, 1 CB", "2 CW, 1 CB", "2 CW, 2 CB"))
  expect_equal(mlfmm_compare(list(one, two))$logLik, c(one$logLik, two$logLik))

  # starting from a solution returns the same solution
  again <- mlfmm(dat, items, "cluster", n_cw = 2, n_cb_prop = 2, starts = 1,
                 start_values = fit, se = "none")
  expect_equal(again$logLik, fit$logLik, tolerance = 1e-9)
  expect_error(mlfmm(dat, items, "cluster", n_cw = 2, start_values = fit), "start_values")
})

test_that("within-level construct, parametric: logit variance is estimated", {
  dat <- simulate_mlfmm(n_clusters = 80, cluster_size = 20, class_means = c(-2, 0),
                        logit_mean = 0, logit_sd = 1.2, seed = 2)
  fit <- mlfmm(dat, items, "cluster", n_cw = 2, approach = "parametric",
               starts = 8, seed = 2)
  expect_true(fit$optim$converged)
  expect_equal(fit$npar, 15L)
  expect_gt(coef(fit)[["cw1.var"]], 0.3)
  expect_null(fit$posterior$cb_prop)
  expect_lt(abs(fit$optim$quad_error), 0.01)
  expect_output(print(fit), "parametric")
  # too few quadrature points are reported
  expect_warning(
    mlfmm(dat, items, "cluster", n_cw = 2, approach = "parametric", starts = 1,
          start_values = fit, quad_points = 2, se = "none"),
    "quadrature points"
  )
})

test_that("the result does not depend on the number of cores", {
  dat <- simulate_mlfmm(n_clusters = 40, cluster_size = 15, seed = 6)
  one <- mlfmm(dat, items, "cluster", n_cw = 2, n_cb_prop = 2, starts = 6, seed = 6,
               se = "none")
  two <- suppressMessages(
    mlfmm(dat, items, "cluster", n_cw = 2, n_cb_prop = 2, starts = 6, seed = 6,
          se = "none", cores = 2)
  )
  expect_equal(coef(two), coef(one))
  expect_equal(two$optim$final_logLik, one$optim$final_logLik)
  # worker processes need the installed package; from source the fit falls
  # back to one core
  skip_if(exists(".__DEVTOOLS__", envir = asNamespace("mlfmm"), inherits = FALSE),
          "package loaded from source")
  expect_equal(two$optim$cores, 2L)
})

test_that("between-level construct: cluster classes are recovered", {
  dat <- simulate_mlfmm(n_clusters = 100, cluster_size = 15, construct = "between",
                        between_means = c(1.5, 0), between_var = 0.1, seed = 3)
  fit <- mlfmm(dat, items, "cluster", construct = "between", n_cb_mean = 2,
               starts = 12, seed = 3)
  expect_true(fit$optim$converged)
  expect_equal(fit$npar, 4L + 3L + 10L + 1L + 1L + 1L)
  expect_equal(abs(coef(fit)[["bfmean.cbm1"]]), 1.5, tolerance = 0.15)
  expect_null(fit$posterior$cw)
  expect_equal(dim(fit$posterior$cb_mean), c(100L, 2L))
  truth <- tapply(dat$true_cb_mean, dat$cluster, function(x) x[1])
  agree <- mean(fit$cb_mean_class == truth)
  expect_gt(max(agree, 1 - agree), 0.9)
  expect_true(all(is.finite(fit$se)))
  one <- mlfmm(dat, items, "cluster", construct = "between", starts = 1)
  expect_lt(one$logLik, fit$logLik)
  expect_equal(mlfmm_compare(one, fit)$model, c("1 CB", "2 CB"))
  expect_output(print(fit), "between-level construct")
})

test_that("within-and-between construct: both kinds of classes are recovered", {
  dat <- simulate_mlfmm(n_clusters = 60, cluster_size = 15, n_items = 5,
                        construct = "both", class_means = c(-2.5, 0),
                        cw_probs = rbind(c(0.5, 0.5)), cb_probs = 1,
                        between_means = c(1.5, 0), between_var = 0.05, seed = 4)
  it <- paste0("y", 1:5)
  fit <- mlfmm(dat, it, "cluster", construct = "both", n_cw = 2, n_cb_mean = 2,
               starts = 6, final_starts = 2, seed = 4)
  expect_true(fit$optim$converged)
  expect_equal(fit$npar, 5L + 4L + 4L + 5L + 2L + 1L + 1L + 1L + 1L)
  expect_equal(abs(coef(fit)[["wfmean.cw1"]]), 2.5, tolerance = 0.15)
  expect_equal(abs(coef(fit)[["bfmean.cbm1"]]), 1.5, tolerance = 0.25)
  expect_equal(dim(fit$classes$pattern), c(1L, 2L, 2L))
  expect_equal(sum(fit$classes$pattern), 1)
  truth <- tapply(dat$true_cb_mean, dat$cluster, function(x) x[1])
  agree <- mean(fit$cb_mean_class == truth)
  expect_gt(max(agree, 1 - agree), 0.85)
  agree_cw <- mean(fit$cw_class == dat$true_cw)
  expect_gt(max(agree_cw, 1 - agree_cw), 0.85)
  expect_lt(abs(fit$optim$quad_error), 0.01)
  expect_equal(mlfmm_compare(fit)$model, "2 CW, 2 CB1, 1 CB2")
  expect_output(print(fit), "CB1")
})

test_that("missing responses are used, not dropped", {
  dat <- simulate_mlfmm(n_clusters = 40, cluster_size = 15, missing = 0.3, seed = 3)
  n_any <- sum(rowSums(!is.na(dat[items])) > 0)
  fit <- mlfmm(dat, items, "cluster", n_cw = 2, starts = 6, seed = 3, se = "none")
  expect_equal(fit$nobs, n_any)
  expect_gt(fit$nobs, sum(stats::complete.cases(dat[items])))
  expect_true(all(is.na(fit$se)))
})

test_that("seed makes the fit reproducible and leaves the session RNG alone", {
  dat <- simulate_mlfmm(n_clusters = 30, cluster_size = 10, seed = 4)
  set.seed(99)
  before <- stats::runif(1)
  set.seed(99)
  a <- mlfmm(dat, items, "cluster", n_cw = 2, starts = 5, seed = 10, se = "none")
  after <- stats::runif(1)
  b <- mlfmm(dat, items, "cluster", n_cw = 2, starts = 5, seed = 10, se = "none")
  expect_equal(before, after)
  expect_equal(coef(a), coef(b))
})

test_that("invalid input is rejected with a clear message", {
  dat <- simulate_mlfmm(n_clusters = 10, cluster_size = 5, seed = 5)
  expect_error(mlfmm(dat, c(items, "nope"), "cluster"), "not found")
  expect_error(mlfmm(dat, items, "cluster", n_cw = 1, n_cb_prop = 2), "n_cw >= 2")
  expect_error(mlfmm(dat, items, "cluster", n_cw = 2, n_cb_mean = 2), "n_cb_mean = 1")
  expect_error(mlfmm(dat, items, "cluster", n_cw = 2, approach = "parametric",
                     n_cb_prop = 2), "n_cb_prop = 1")
  expect_error(mlfmm(dat, items, "cluster", construct = "between", n_cw = 2), "n_cw = 1")
  expect_error(mlfmm(dat, items, "cluster", n_cw = 2.5), "whole")
  expect_error(mlfmm(as.matrix(dat), items, "cluster"), "data frame")
  expect_error(mlfmm_compare(1, 2), "mlfmm")
})
