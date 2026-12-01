# Within-level construct: agreement with Mplus 9.1.1 on the Korea example of
# Cao, Wang and Kim (2025): mathematics self-efficacy, 3,815 students in 168
# schools.  The Mplus inputs and outputs behind the numbers are in the
# replication folder (kore_*.inp / kore_*.out).

test_that("log-likelihoods of the nonparametric models match Mplus", {
  skip_on_cran()
  d <- read_korea()
  target <- list(
    list(cw = 1, cb = 1, npar = 12L, logLik = -14811.265, starts = 1),
    list(cw = 2, cb = 1, npar = 14L, logLik = -14774.674, starts = 20),
    list(cw = 2, cb = 2, npar = 16L, logLik = -14756.403, starts = 30),
    list(cw = 2, cb = 3, npar = 18L, logLik = -14752.748, starts = 40),
    list(cw = 3, cb = 1, npar = 16L, logLik = -14731.519, starts = 40),
    list(cw = 3, cb = 2, npar = 19L, logLik = -14711.452, starts = 40),   # kore_3cw_2cb.out
    list(cw = 3, cb = 3, npar = 22L, logLik = -14704.065, starts = 60)    # kore_3cw_3cb.out
  )
  for (m in target) {
    fit <- suppressWarnings(
      mlfmm(d, korea_items, "idsch", n_cw = m$cw, n_cb_prop = m$cb, starts = m$starts,
            seed = 1, se = "none")
    )
    expect_equal(fit$npar, m$npar)
    expect_within(fit$logLik, m$logLik, 5e-3)
  }
})

# Parameter names of the 2 CW x 2 CB model, in the order of the estimates
# copied from the Mplus outputs below.
names_2x2 <- c(paste0("int.", korea_items), paste0("wload.", korea_items[-1]),
               paste0("resvar.", korea_items), "wfvar", "wfmean.cw1", "cw1.int",
               "cw1.on.cbp1", "cbp1.int")

# The order of the classes is arbitrary, so the comparison of single
# estimates starts from the Mplus solution; this keeps the Mplus labelling.
# The last three parameters (class logits) are weakly determined by the data
# and get a wider tolerance.
expect_mplus_2x2 <- function(d, est, se, logLik, entropy) {
  fit <- mlfmm(d, korea_items, "idsch", n_cw = 2, n_cb_prop = 2, starts = 1,
               start_values = stats::setNames(est, names_2x2))
  expect_equal(names(coef(fit)), names_2x2)
  expect_within(fit$logLik, logLik, 5e-3)
  expect_within(coef(fit)[1:13], est[1:13], 2e-3)
  expect_within(fit$se[1:13], se[1:13], 1.5e-3)
  expect_within(coef(fit)[14:16], est[14:16], 0.025)
  expect_within(fit$se[14:16], se[14:16], 0.01)
  expect_within(fit$entropy[["overall"]], entropy, 2e-3)
  fit
}

test_that("estimates, standard errors and entropy of the 2 CW x 2 CB model match Mplus", {
  skip_on_cran()
  d <- read_korea()
  fit <- expect_mplus_2x2(
    d,
    est = c(2.834, 2.706, 3.065, 2.990, 0.827, 0.957, 0.914, 0.229, 0.283, 0.172,
            0.229, 0.346, -1.171, -0.397, -1.232, 0.087),
    se = c(0.029, 0.025, 0.026, 0.027, 0.013, 0.016, 0.015, 0.010, 0.012, 0.009,
           0.011, 0.013, 0.043, 0.241, 0.197, 0.924),
    logLik = -14756.403, entropy = 0.462
  )
  expect_within(fit$ic[["AIC"]], 29544.806, 0.01)
  expect_within(fit$ic[["BIC"]], 29644.753, 0.01)
  expect_within(fit$classes$cw, c(0.280, 0.720), 2e-3)
})

test_that("parametric model with two classes matches Mplus", {
  skip_on_cran()
  d <- read_korea()
  fit <- mlfmm(d, korea_items, "idsch", n_cw = 2, approach = "parametric",
               starts = 10, seed = 1)
  expect_within(fit$logLik, -14755.264, 5e-3)
  expect_equal(fit$npar, 15L)
  expect_within(coef(fit)[["cw1.var"]], 0.427, 2e-3)
  expect_within(fit$se[["cw1.var"]], 0.114, 2e-3)
  expect_within(abs(coef(fit)[["cw1.int"]]), 1.064, 6e-3)
})

test_that("missing data: results match Mplus on the Korea data with 25% deleted", {
  skip_on_cran()
  d <- read_korea("kore_eksik_veri.txt", na.strings = "-9")
  fit <- expect_mplus_2x2(                           # kore_eksik_veri_2cw_2cb.out
    d,
    est = c(2.847, 2.714, 3.089, 3.010, 0.824, 0.962, 0.922, 0.226, 0.284, 0.179,
            0.229, 0.326, -1.188, -0.383, -1.250, -0.055),
    se = c(0.029, 0.025, 0.024, 0.026, 0.016, 0.022, 0.019, 0.013, 0.014, 0.013,
           0.014, 0.016, 0.043, 0.187, 0.195, 0.656),
    logLik = -11606.389, entropy = 0.467
  )
  expect_equal(fit$nobs, 3799L)
  # random starts reach the same log-likelihood
  multi <- mlfmm(d, korea_items, "idsch", n_cw = 2, n_cb_prop = 2, starts = 20, seed = 1,
                 se = "none")
  expect_within(multi$logLik, -11606.389, 5e-3)
})

test_that("parametric model with three classes and correlated logits matches Mplus", {
  skip_on_cran()
  slow_tests()
  d <- read_korea()
  fit <- mlfmm(d, korea_items, "idsch", n_cw = 3, approach = "parametric",
               starts = 20, seed = 7)
  expect_equal(fit$npar, 19L)
  expect_within(fit$logLik, -14703.739, 5e-3)       # kore_parametrik_3cw_iliskili.out
  expect_null(fit$optim$reference)
  # every final-stage start reaches the same value: no reference class effect
  expect_equal(fit$optim$n_replicated, fit$optim$final_starts)
})

test_that("parametric model with independent logits depends on the reference class", {
  skip_on_cran()
  slow_tests()
  d <- read_korea()
  fit <- mlfmm(d, korea_items, "idsch", n_cw = 3, approach = "parametric",
               random_cov = "diagonal", starts = 30, seed = 7)
  expect_equal(fit$npar, 18L)
  expect_within(fit$logLik, -14703.740, 5e-3)       # kore_parametrik_3cw.out
  ref <- fit$optim$reference
  expect_setequal(ref$rank, 1:3)
  expect_within(ref$logLik[order(ref$rank)], c(-14711.390, -14703.740, -14711.035), 5e-3)
  expect_within(sort(coef(fit)[c("cw1.var", "cw2.var")]), c(0.304, 0.304), 2e-3)
})
