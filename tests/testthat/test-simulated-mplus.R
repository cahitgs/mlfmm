# Agreement with Mplus 9.1.1 on simulated data for the model types that the
# published examples do not cover with usable data.  The data files and the
# Mplus inputs and outputs are in the replication folder, subfolder
# yapay_veri (simB.dat: between-level construct; simD.dat: within-and-between
# construct with three class variables).  Mplus was run with more integration
# points than its default of 15, which is not accurate enough for these
# models: with the default the between-level model gives -21018.966, with 61
# Gauss-Hermite points -21018.605, the exact value.

test_that("between-level construct: two classes match Mplus", {
  skip_on_cran()
  d <- read_replication("yapay_veri/simB.dat", c("clus", paste0("y", 1:5), "tcb"))
  fit <- mlfmm(d, paste0("y", 1:5), "clus", construct = "between", n_cb_mean = 2,
               starts = 12, seed = 1)
  expect_equal(fit$npar, 27L)
  expect_within(fit$logLik, -21018.605, 2e-3)        # chk_between_gh61.out
  expect_within(coef(fit)[c("bload.y2", "bload.y3", "bload.y4", "bload.y5")],
                c(1.081, 0.855, 0.987, 0.751), 2e-3)
  expect_within(abs(coef(fit)[["bfmean.cbm1"]]), 1.190, 5e-3)
  expect_true(all(is.finite(fit$se)))
})

test_that("within-and-between construct with three class variables matches Mplus", {
  skip_on_cran()
  slow_tests()
  d <- read_replication("yapay_veri/simD.dat",
                        c("clus", paste0("y", 1:6), "tcb1", "tcb2", "tcw"))
  fit <- mlfmm(d, paste0("y", 1:6), "clus", construct = "both", n_cw = 2,
               n_cb_mean = 2, n_cb_prop = 2, starts = 8, final_starts = 2, seed = 1,
               se = "none")
  expect_equal(fit$npar, 30L)
  expect_within(fit$logLik, -27055.836, 5e-3)        # chk_both_222.out
})
