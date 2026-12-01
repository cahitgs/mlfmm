# Within-and-between-level construct: the Kuwait example of Cao, Wang and Kim
# (2025): bullying, 3,680 students in 164 schools.  Mplus inputs and outputs
# are in the replication folder (kuveyt_*.inp / kuveyt_*.out).
#
# Two things to know when comparing with Mplus:
# - Without latent classes Mplus does not use a between-level residual
#   variance of exactly zero but 0.0001, which raises its log-likelihood for
#   these data from -32041.115 to -32040.429.  The value used here is the
#   exact one; lavaan gives the same number.
# - With latent classes Mplus integrates numerically with 15 points by
#   default, so its log-likelihoods agree to about two decimals only.

test_that("two-level factor model without classes: exact log-likelihood, Mplus estimates", {
  skip_on_cran()
  d <- read_kuwait()
  fit <- mlfmm(d, kuwait_items, "idsch", construct = "both", starts = 2, seed = 1)
  expect_equal(fit$npar, 24L)
  expect_within(fit$logLik, -32041.1151, 2e-3)
  expect_lt(abs(fit$optim$quad_error), 1e-3)
  est <- c(2.118, 1.991, 1.929, 1.862, 1.977, 1.720, 0.918, 1.040, 0.957, 1.088, 0.969,
           0.968, 0.968, 0.771, 0.971, 0.867, 0.977, 0.979, 0.752, 0.831, 0.741, 0.683,
           0.473, 0.149)
  se <- c(0.038, 0.037, 0.037, 0.032, 0.037, 0.033, 0.037, 0.045, 0.051, 0.047, 0.047,
          0.089, 0.099, 0.088, 0.106, 0.080, 0.036, 0.041, 0.033, 0.034, 0.031, 0.031,
          0.034, 0.027)
  expect_within(coef(fit), est, 2e-3)       # kuveyt_1cw_1cb1.out
  expect_within(fit$se, se, 2e-3)
})

test_that("two between-level classes by factor mean match Mplus", {
  skip_on_cran()
  d <- read_kuwait()
  fit <- suppressWarnings(
    mlfmm(d, kuwait_items, "idsch", construct = "both", n_cb_mean = 2, starts = 8,
          seed = 1, se = "none")
  )
  expect_equal(fit$npar, 26L)
  expect_within(fit$logLik, -32040.235, 0.01)        # kuveyt_1cw_2cb1.out
  expect_within(abs(coef(fit)[["bfmean.cbm1"]]), 0.581, 5e-3)
  expect_within(coef(fit)[["bfvar"]], 0.090, 2e-3)
})

test_that("three within-level classes match Mplus", {
  skip_on_cran()
  slow_tests()
  d <- read_kuwait()
  fit <- mlfmm(d, kuwait_items, "idsch", construct = "both", n_cw = 3, starts = 40,
               seed = 1, se = "none")
  expect_equal(fit$npar, 28L)
  expect_within(fit$logLik, -29926.875, 0.01)        # kuveyt_3cw_okul_grubu_yok.out
})
