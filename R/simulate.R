#' Simulate data from a multilevel factor mixture model
#'
#' Generates clustered item responses from the models that [mlfmm()] fits.
#'
#' @param n_clusters Number of clusters.
#' @param cluster_size Number of observations per cluster (one number, or one
#'   per cluster).
#' @param n_items Number of items.
#' @param construct `"within"`, `"between"` or `"both"`, as in [mlfmm()].
#' @param class_means Within-level factor means of the within-level classes
#'   (ignored for a between-level construct, which has no such classes).
#' @param cw_probs Nonparametric version: matrix with one row per
#'   between-level class and one column per within-level class, giving the
#'   class proportions in each kind of cluster (rows sum to 1).
#' @param cb_probs Proportions of these between-level classes.
#' @param logit_mean,logit_sd Parametric version: mean and standard deviation
#'   of the independent random class logits (class k against the last class),
#'   one value per class except the last. If `logit_sd` is given, `cw_probs`
#'   and `cb_probs` are ignored.
#' @param between_means Between-level factor means of the between-level
#'   classes that differ in the factor mean (constructs `"between"` and
#'   `"both"`).
#' @param between_probs Proportions of these between-level classes.
#' @param between_var Variance of the between-level factor within the classes.
#' @param between_loadings Between-level loadings (recycled to `n_items`).
#' @param loadings,intercepts,residual_var Within-level loadings, item
#'   intercepts and residual variances (recycled to `n_items`). The first
#'   loading at each level should be 1 to match the fitted model.
#' @param factor_var Variance of the within-level factor within the classes.
#' @param missing Proportion of item responses set to `NA` completely at
#'   random.
#' @param seed Optional random seed; the random number generator of the
#'   session is left as it was.
#'
#' @return A data frame with the columns `cluster`, `y1`, ..., and the true
#'   classes: `true_cw` (within-level class), `true_cb` (between-level class
#'   by class proportions) and `true_cb_mean` (between-level class by factor
#'   mean), as far as the model has them.
#' @examples
#' dat <- simulate_mlfmm(n_clusters = 50, cluster_size = 20, seed = 1)
#' head(dat)
#' table(dat$true_cb, dat$true_cw)
#'
#' both <- simulate_mlfmm(n_clusters = 50, cluster_size = 20, n_items = 6,
#'                        construct = "both", seed = 1)
#' table(both$true_cb_mean[!duplicated(both$cluster)])
#' @export
simulate_mlfmm <- function(n_clusters = 100, cluster_size = 20, n_items = 4,
                           construct = c("within", "between", "both"),
                           class_means = c(-1.5, 0),
                           cw_probs = rbind(c(0.7, 0.3), c(0.2, 0.8)),
                           cb_probs = c(0.5, 0.5),
                           logit_mean = NULL, logit_sd = NULL,
                           between_means = c(1, 0), between_probs = c(0.5, 0.5),
                           between_var = 0.1, between_loadings = 1,
                           loadings = 1, intercepts = 0, residual_var = 0.5,
                           factor_var = 0.5, missing = 0, seed = NULL) {
  construct <- match.arg(construct)
  has_cw <- construct != "between"
  has_b <- construct != "within"
  if (!has_cw) class_means <- 0
  K <- length(class_means)
  sizes <- rep_len(as.integer(cluster_size), n_clusters)
  lam <- rep_len(loadings, n_items)
  lamB <- rep_len(between_loadings, n_items)
  nu <- rep_len(intercepts, n_items)
  th <- rep_len(residual_var, n_items)
  parametric <- has_cw && !is.null(logit_sd)
  if (parametric) {
    if (K < 2L) stop("The parametric version needs at least two classes.", call. = FALSE)
    if (is.null(logit_mean)) logit_mean <- rep(0, K - 1L)
    if (length(logit_mean) != K - 1L || length(logit_sd) != K - 1L) {
      stop("`logit_mean` and `logit_sd` need one value per class except the last.",
           call. = FALSE)
    }
  } else if (has_cw) {
    cw_probs <- rbind(cw_probs)
    if (ncol(cw_probs) != K) {
      stop("`cw_probs` needs one column per value in `class_means`.", call. = FALSE)
    }
    if (nrow(cw_probs) != length(cb_probs)) {
      stop("`cw_probs` needs one row per value in `cb_probs`.", call. = FALSE)
    }
  }
  if (has_b && length(between_means) != length(between_probs)) {
    stop("`between_means` and `between_probs` need the same length.", call. = FALSE)
  }
  with_local_seed(seed, {
    cl <- rep(seq_len(n_clusters), sizes)
    N <- length(cl)
    cb <- NULL
    cw <- rep(1L, N)
    if (parametric) {
      u <- matrix(stats::rnorm(n_clusters * (K - 1L)), n_clusters) *
        rep(logit_sd, each = n_clusters) + rep(logit_mean, each = n_clusters)
      P <- exp(cbind(u, 0))
      P <- (P / rowSums(P))[cl, , drop = FALSE]
    } else if (has_cw) {
      cbj <- sample.int(length(cb_probs), n_clusters, replace = TRUE, prob = cb_probs)
      cb <- cbj[cl]
      P <- cw_probs[cb, , drop = FALSE]
    }
    if (K > 1L) {
      cw <- 1L + rowSums(stats::runif(N) > t(apply(P, 1L, cumsum))[, -K, drop = FALSE])
    }
    eta <- class_means[cw] + stats::rnorm(N, 0, sqrt(factor_var))
    Y <- rep(nu, each = N) + outer(eta, lam) +
      matrix(stats::rnorm(N * n_items), N) * rep(sqrt(th), each = N)
    cbm <- NULL
    if (has_b) {
      cbmj <- sample.int(length(between_probs), n_clusters, replace = TRUE,
                         prob = between_probs)
      etab <- between_means[cbmj] + stats::rnorm(n_clusters, 0, sqrt(between_var))
      Y <- Y + outer(etab[cl], lamB)
      cbm <- cbmj[cl]
    }
    if (missing > 0) Y[stats::runif(length(Y)) < missing] <- NA
    colnames(Y) <- paste0("y", seq_len(n_items))
    out <- data.frame(cluster = cl, Y)
    if (has_cw) out$true_cw <- cw
    if (!is.null(cb)) out$true_cb <- cb
    if (!is.null(cbm)) out$true_cb_mean <- cbm
    out
  })
}
