#' Fit a multilevel factor mixture model
#'
#' @description
#' `mlfmm()` fits a factor mixture model to clustered data (for example
#' students within schools) by maximum likelihood, without external software.
#' It covers the three kinds of construct of Cao, Wang and Kim (2025):
#'
#' * `construct = "within"`: the construct belongs to the observations. They
#'   fall into unobserved groups (within-level latent classes, CW) that differ
#'   in the mean of a common factor. The clusters differ only in how their
#'   members are spread over these groups.
#' * `construct = "between"`: the construct belongs to the clusters (for
#'   example the quality of a teacher as rated by the students). The clusters
#'   fall into unobserved groups (between-level latent classes) that differ in
#'   the mean of a between-level factor. There are no within-level classes.
#' * `construct = "both"`: the construct exists at both levels, with a factor
#'   at each level. Observations fall into within-level classes that differ in
#'   the within-level factor mean, and clusters into between-level classes
#'   that differ in the between-level factor mean.
#'
#' With within-level classes, the differences between clusters in the class
#' proportions are modelled in one of two ways:
#'
#' * `approach = "nonparametric"`: the clusters belong to `n_cb_prop`
#'   between-level classes, each with its own class proportions;
#' * `approach = "parametric"`: the class logits vary across clusters as
#'   normally distributed random effects.
#'
#' @param data A data frame.
#' @param items Character vector naming the item columns (at least two;
#'   three or more are needed to identify a one-factor model). Items are
#'   treated as continuous. Missing responses must be coded `NA`.
#' @param cluster Name of the column that identifies the clusters.
#' @param construct `"within"`, `"between"` or `"both"`; see the description.
#' @param n_cw Number of within-level latent classes. Must be 1 for a
#'   between-level construct.
#' @param n_cb_mean Number of between-level latent classes that differ in the
#'   mean of the between-level factor (`CB` for between-level constructs and
#'   `CB1` for within-and-between constructs in Cao et al.). Must be 1 for a
#'   within-level construct.
#' @param n_cb_prop Number of between-level latent classes that differ in the
#'   proportions of the within-level classes (`CB` for within-level constructs
#'   and `CB2` for within-and-between constructs in Cao et al.). Nonparametric
#'   approach only.
#' @param approach `"nonparametric"` or `"parametric"`; see the description.
#' @param random_cov Covariance matrix of the random class logits in the
#'   parametric approach with three or more classes: `"unstructured"`
#'   (variances and covariances) or `"diagonal"` (variances only). See the
#'   details.
#' @param starts Number of sets of starting values. The first set is derived
#'   from the item covariances; the others are random.
#' @param final_starts Number of the best first-stage solutions that are run
#'   to convergence. The default is a quarter of `starts`.
#' @param short_iter Number of iterations given to every start in the first
#'   stage.
#' @param max_iter Maximum number of iterations in the final stage.
#' @param quad_points Number of adaptive Gauss-Hermite points per random class
#'   logit (parametric approach). There are `n_cw - 1` random logits.
#' @param quad_points_factor Number of adaptive Gauss-Hermite points for the
#'   between-level factor (`construct = "both"`).
#' @param se Standard errors: `"robust"` (sandwich estimator with the clusters
#'   as independent units), `"observed"` (inverse of the observed information)
#'   or `"none"`.
#' @param start_values Optional starting values for the first start: a model
#'   fitted with the same specification, or a named vector like its
#'   coefficients. Useful to refit a model with more quadrature points
#'   (together with `starts = 1`).
#' @param cores Number of processes over which the starts are spread. The
#'   result does not depend on it. More than one core needs the installed
#'   package and pays off when a model takes more than a few seconds.
#' @param seed Optional random seed for the starting values. The random number
#'   generator of the session is left as it was.
#' @param verbose Print progress messages?
#'
#' @details
#' **Model.** The measurement model is the same in all classes: item
#' intercepts, loadings (the first loading at each level is fixed at 1),
#' residual variances and factor variances are equal across classes. The
#' classes differ in the factor means only, and the mean of the last class is
#' fixed at 0. Between-level residual variances are zero. For a between-level
#' construct the within-level covariance matrix of the items is unrestricted.
#' This is the specification used by Cao, Wang and Kim (2025), with one
#' difference in the identification of the factor means for within-level
#' constructs: their Mplus input leaves the factor mean free in every class
#' and Mplus counts it as a parameter, whereas `mlfmm()` fixes the mean of the
#' last class at 0. The log-likelihoods are the same; the number of
#' parameters differs by one, and the information criteria by the penalty for
#' one parameter.
#'
#' **Missing data.** Missing item responses are handled by full-information
#' maximum likelihood under the missing-at-random assumption. Rows without
#' any item response are dropped.
#'
#' **Local maxima.** Mixture likelihoods have several local maxima. The
#' solution with the highest log-likelihood is reported, together with the
#' number of final-stage starts that reached it. If it was reached only once,
#' increase `starts`.
#'
#' **Random class logits.** In the parametric approach the logit of each
#' class is defined against the last class. With three or more classes and
#' `random_cov = "diagonal"` (independent random logits, which is what Mplus
#' estimates unless the covariances are requested), the model depends on
#' which class is last. `mlfmm()` then fits the model with every class as the
#' reference class, reports the best one and lists all log-likelihoods. With
#' `random_cov = "unstructured"` the model does not depend on the reference
#' class.
#'
#' **Numerical integration.** The random class logits and, for
#' `construct = "both"`, the between-level factor are integrated out by
#' adaptive Gauss-Hermite quadrature: the points of every cluster are placed
#' where that cluster's values are likely to be, given its data (the centre
#' and spread are the posterior mean and covariance, separately for every
#' combination of between-level classes). After the fit the log-likelihood is
#' recomputed with about twice as many points; the change is stored in
#' `optim$quad_error`, and a warning is given if it exceeds 0.01. Random
#' logits with a large variance need more points. A between-level construct
#' needs no numerical integration.
#'
#' @return An object of class `"mlfmm"`, a list with the elements
#' \describe{
#'   \item{coefficients}{Named vector of estimates. `int.` are the item
#'     intercepts, `wload.`/`bload.` the within- and between-level loadings,
#'     `resvar.` the residual variances, `wfvar`/`bfvar` the factor variances,
#'     `wfmean.cwk` the within-level factor mean of within-level class k and
#'     `bfmean.cbmm` the between-level factor mean of between-level class m.
#'     `cwk.int` is the logit of within-level class k against the last class,
#'     `cwk.on.cbph` its change in between-level class h, `cbph.int` and
#'     `cbmm.int` the logits of the between-level classes (by proportions and
#'     by factor mean), and `cwk.var`, `cwj.with.cwk` the variances and
#'     covariances of the random logits. For between-level constructs,
#'     `wvar.` and `wcov.` are the within-level variances and covariances.}
#'   \item{vcov, se}{Covariance matrix and standard errors of the estimates.}
#'   \item{logLik, npar, nobs, n_clusters}{Log-likelihood, number of
#'     parameters, number of observations and number of clusters.}
#'   \item{ic}{Information criteria: AIC, AIC3, BIC and sample-size adjusted
#'     BIC, the last two also with the number of clusters as the sample size
#'     (`BIC_NC`, `SABIC_NC`).}
#'   \item{classes}{Class proportions from the posterior probabilities (`cw`,
#'     `cb_mean`, `cb_prop` and their combinations in `pattern`; between-level
#'     classes as share of clusters, with `_obs` as share of observations),
#'     and model-implied proportions.}
#'   \item{posterior}{Posterior class probabilities: `cw` (one row per
#'     observation used), `cb_mean` and `cb_prop` (one row per cluster).}
#'   \item{cw_class, cb_mean_class, cb_prop_class}{Most likely classes.}
#'   \item{entropy}{Relative entropy of the classification, overall and for
#'     each class variable.}
#'   \item{optim}{Details of the estimation, including the final-stage
#'     log-likelihoods and how many starts reached the best one.}
#' }
#'
#' @references
#' Cao, C., Wang, Y., & Kim, E. (2025). Multilevel factor mixture modeling:
#' A tutorial for multilevel constructs. *Structural Equation Modeling: A
#' Multidisciplinary Journal*, 32(1), 155-171.
#' \doi{10.1080/10705511.2024.2332257}
#'
#' @examples
#' # within-level construct: 2 groups of observations, 2 groups of clusters
#' dat <- simulate_mlfmm(n_clusters = 60, cluster_size = 15, seed = 1)
#' fit <- mlfmm(dat, items = paste0("y", 1:4), cluster = "cluster",
#'              n_cw = 2, n_cb_prop = 2, starts = 20, seed = 1)
#' fit
#' summary(fit)
#'
#' # between-level construct: 2 groups of clusters
#' datb <- simulate_mlfmm(n_clusters = 60, cluster_size = 15,
#'                        construct = "between", seed = 1)
#' mlfmm(datb, paste0("y", 1:4), "cluster", construct = "between",
#'       n_cb_mean = 2, starts = 20, seed = 1)
#' @export
mlfmm <- function(data, items, cluster,
                  construct = c("within", "between", "both"),
                  n_cw = 1L, n_cb_mean = 1L, n_cb_prop = 1L,
                  approach = c("nonparametric", "parametric"),
                  random_cov = c("unstructured", "diagonal"),
                  starts = 100L, final_starts = NULL, short_iter = 20L,
                  max_iter = 2000L, quad_points = 9L, quad_points_factor = 9L,
                  se = c("robust", "observed", "none"),
                  start_values = NULL, cores = 1L, seed = NULL, verbose = FALSE) {
  call <- match.call()
  construct <- match.arg(construct)
  approach <- match.arg(approach)
  random_cov <- match.arg(random_cov)
  se <- match.arg(se)
  if (!is.data.frame(data)) stop("`data` must be a data frame.", call. = FALSE)
  if (!is.character(items) || length(items) < 2L || anyDuplicated(items)) {
    stop("`items` must name at least two different columns.", call. = FALSE)
  }
  if (!is.character(cluster) || length(cluster) != 1L) {
    stop("`cluster` must be one column name.", call. = FALSE)
  }
  miss <- setdiff(c(items, cluster), names(data))
  if (length(miss)) {
    stop("Column(s) not found in `data`: ", paste(miss, collapse = ", "), call. = FALSE)
  }
  whole <- function(x, min) {
    is.numeric(x) && length(x) == 1L && is.finite(x) && x == round(x) && x >= min
  }
  if (!whole(n_cw, 1) || !whole(n_cb_mean, 1) || !whole(n_cb_prop, 1)) {
    stop("`n_cw`, `n_cb_mean` and `n_cb_prop` must be positive whole numbers.",
         call. = FALSE)
  }
  if (!whole(starts, 1) || !whole(short_iter, 1) || !whole(max_iter, 1)) {
    stop("`starts`, `short_iter` and `max_iter` must be positive whole numbers.",
         call. = FALSE)
  }
  n_cw <- as.integer(n_cw)
  n_cb_mean <- as.integer(n_cb_mean)
  n_cb_prop <- as.integer(n_cb_prop)
  starts <- as.integer(starts)
  if (construct == "within" && n_cb_mean != 1L) {
    stop("A within-level construct has no between-level factor: use ",
         "n_cb_mean = 1, or n_cb_prop for clusters that differ in the class ",
         "proportions.", call. = FALSE)
  }
  if (construct == "between") {
    if (n_cw != 1L || n_cb_prop != 1L || approach == "parametric") {
      stop("A between-level construct has no within-level classes: use ",
           "n_cw = 1, n_cb_prop = 1 and the nonparametric approach.", call. = FALSE)
    }
  } else if (approach == "parametric") {
    if (n_cw < 2L) stop("The parametric approach needs n_cw >= 2.", call. = FALSE)
    if (n_cb_prop != 1L) {
      stop("In the parametric approach the class proportions vary continuously ",
           "across clusters: use n_cb_prop = 1.", call. = FALSE)
    }
    if (!whole(quad_points, 2)) {
      stop("`quad_points` must be a whole number of at least 2.", call. = FALSE)
    }
  } else if (n_cb_prop > 1L && n_cw < 2L) {
    stop("These between-level classes differ in the proportions of the ",
         "within-level classes, so n_cb_prop > 1 needs n_cw >= 2.", call. = FALSE)
  }
  if (construct == "both" && !whole(quad_points_factor, 2)) {
    stop("`quad_points_factor` must be a whole number of at least 2.", call. = FALSE)
  }
  if (is.null(final_starts)) final_starts <- max(1L, ceiling(starts / 4))
  if (!whole(final_starts, 1) || final_starts > starts) {
    stop("`final_starts` must be a whole number between 1 and `starts`.", call. = FALSE)
  }
  if (length(items) < 3L) {
    warning("A one-factor model with two items is not identified without ",
            "further constraints.", call. = FALSE)
  }

  t0 <- proc.time()[["elapsed"]]
  prep <- ml_data(data, items, cluster)
  dat <- prep$dat
  if (dat$J < 2L) stop("`cluster` must have at least two clusters.", call. = FALSE)
  if (prep$n_dropped > 0L && verbose) {
    message(prep$n_dropped, " row(s) without item responses or cluster were dropped.")
  }

  if (construct == "between") {
    spec <- bl_spec(items, n_cb_mean)
    engine <- list(
      spec = spec,
      eval = function(par, posterior = FALSE) bl_eval(par, dat, spec, posterior),
      starts = function(n) bl_start_values(prep$Y, prep$cl, spec, n)
    )
  } else {
    spec <- fm_spec(items, construct, n_cw, n_cb_mean, n_cb_prop, approach,
                    random_cov, quad_points, quad_points_factor)
    engine <- fm_engine(dat, prep$Y, prep$cl, spec)
  }

  first <- NULL
  if (!is.null(start_values)) {
    sv <- if (inherits(start_values, "mlfmm")) start_values$coefficients else start_values
    if (!is.numeric(sv) || !setequal(names(sv), spec$names)) {
      stop("`start_values` must be a model fitted with the same specification, or a ",
           "numeric vector with the same names as its coefficients.", call. = FALSE)
    }
    first <- tryCatch(tr_to_work(sv[spec$names], spec$tr), error = function(e) NULL)
    if (is.null(first) || any(!is.finite(first))) {
      stop("`start_values` are not valid values for this model.", call. = FALSE)
    }
  }
  if (!whole(cores, 1)) stop("`cores` must be a positive whole number.", call. = FALSE)
  opt <- with_local_seed(seed, ml_fit(engine, starts, as.integer(final_starts),
                                      as.integer(short_iter), as.integer(max_iter),
                                      first = first, cores = as.integer(cores),
                                      verbose = verbose))
  est <- tr_to_nat(opt$par, spec$tr)
  ev <- engine$eval(est, posterior = TRUE)
  converged <- !opt$flat && opt$max_grad < 1e-3
  if (opt$flat) {
    warning("The log-likelihood is flat in some direction at the solution, so ",
            "some parameters are not determined by the data.", call. = FALSE)
  } else if (!converged) {
    warning(sprintf("The gradient is not zero at the solution (largest element %.2g); ",
                    opt$max_grad), "try more starts or a larger `max_iter`.",
            call. = FALSE)
  }
  quad_error <- NA_real_
  if (!is.null(engine$quad_error)) {
    quad_error <- engine$quad_error(est)
    if (is.finite(quad_error) && abs(quad_error) > 0.01) {
      warning(sprintf("The log-likelihood changes by %.3f with twice as many ", quad_error),
              "quadrature points: increase `quad_points`",
              if (spec$has_b) " or `quad_points_factor`", ".", call. = FALSE)
    }
  }

  vc <- NULL
  se_vec <- stats::setNames(rep(NA_real_, spec$npar), spec$names)
  info <- list(condition = NA_real_, ok = NA)
  if (se != "none") {
    info <- ml_vcov(engine, est, se, opt$boundary)
    vc <- info$vcov
    se_vec[] <- sqrt(diag(vc))
    if (!info$ok) {
      warning("The information matrix could not be inverted, so standard errors ",
              "are not available. The model may not be identified.", call. = FALSE)
    }
  }

  N <- dat$N
  J <- dat$J
  K <- spec$K
  M1 <- spec$M1
  M2 <- spec$M2
  ll <- ev$logLik
  np <- spec$npar
  ic <- c(AIC = -2 * ll + 2 * np, AIC3 = -2 * ll + 3 * np,
          BIC = -2 * ll + np * log(N), SABIC = -2 * ll + np * log((N + 2) / 24),
          BIC_NC = -2 * ll + np * log(J), SABIC_NC = -2 * ll + np * log((J + 2) / 24))

  ## class proportions, posterior probabilities and entropy
  lab <- if (construct == "both") c(mean = "CB1", prop = "CB2") else c(mean = "CB", prop = "CB")
  cwn <- paste0("CW", seq_len(K))
  cmn <- paste0(lab[["mean"]], "#", seq_len(M1))
  cpn <- paste0(lab[["prop"]], "#", seq_len(M2))
  classes <- list()
  posterior <- list()
  entropy <- c(overall = NA_real_, cw = NA_real_, cb_mean = NA_real_, cb_prop = NA_real_)
  cw_class <- cb_mean_class <- cb_prop_class <- NULL
  share <- function(P) list(clusters = colMeans(P), obs = colSums(P * dat$nj) / N)
  modal <- function(P) stats::setNames(max.col(P, ties.method = "first"), prep$cluster_ids)
  if (construct != "between") {
    post_cw <- ev$cw[prep$cell, , drop = FALSE]
    colnames(post_cw) <- cwn
    posterior$cw <- post_cw
    classes$cw <- colMeans(post_cw)
    cw_class <- max.col(post_cw, ties.method = "first")
    if (K > 1L) entropy[["cw"]] <- rel_entropy(post_cw)
    if (spec$parametric) {
      classes$cw_model <- stats::setNames(ev$cw_model, cwn)
    } else {
      P <- ev$cb_prop
      dimnames(P) <- list(prep$cluster_ids, cpn)
      posterior$cb_prop <- P
      sh <- share(P)
      classes$cb_prop <- sh$clusters
      classes$cb_prop_obs <- sh$obs
      classes$cb_prop_model <- stats::setNames(ev$rho2, cpn)
      classes$cw_given_cb_prop <- ev$cw_given_cbp
      dimnames(classes$cw_given_cb_prop) <- list(cwn, cpn)
      cb_prop_class <- modal(P)
      if (M2 > 1L) entropy[["cb_prop"]] <- rel_entropy(P[prep$cl, , drop = FALSE])
    }
    joint <- ev$joint[prep$cell, , drop = FALSE]
    if (ncol(joint) > 1L) entropy[["overall"]] <- rel_entropy(joint)
    nz <- if (spec$parametric) 1L else M2
    classes$pattern <- array(colMeans(joint), c(nz, M1, K),
                             dimnames = list(if (spec$parametric) "all" else cpn, cmn, cwn))
  }
  if (spec$has_b) {
    P <- ev$cb_mean
    dimnames(P) <- list(prep$cluster_ids, cmn)
    posterior$cb_mean <- P
    sh <- share(P)
    classes$cb_mean <- sh$clusters
    classes$cb_mean_obs <- sh$obs
    classes$cb_mean_model <- stats::setNames(ev$rho1, cmn)
    cb_mean_class <- modal(P)
    if (M1 > 1L) {
      entropy[["cb_mean"]] <- rel_entropy(P[prep$cl, , drop = FALSE])
      if (construct == "between") entropy[["overall"]] <- entropy[["cb_mean"]]
    }
  }

  structure(list(
    call = call,
    model = list(construct = construct, approach = approach,
                 random_cov = if (spec$parametric) {
                   if (spec$unstructured) "unstructured" else "diagonal"
                 } else {
                   NA_character_
                 },
                 items = items, cluster = cluster, n_cw = K, n_cb_mean = M1,
                 n_cb_prop = M2, quad_points = spec$quad_points,
                 quad_points_factor = spec$quad_points_factor, labels = lab),
    coefficients = est, vcov = vc, se = se_vec, se_type = se,
    logLik = ll, npar = np, nobs = N, n_clusters = J, ic = ic,
    classes = classes, posterior = posterior,
    cw_class = cw_class, cb_mean_class = cb_mean_class, cb_prop_class = cb_prop_class,
    entropy = entropy,
    optim = list(starts = starts, final_starts = length(opt$final_logLik),
                 final_logLik = opt$final_logLik,
                 n_replicated = sum(opt$final_logLik > ll - 0.01),
                 converged = converged, max_grad = opt$max_grad, flat = opt$flat,
                 boundary = spec$names[opt$boundary],
                 reference = opt$reference, quad_error = quad_error,
                 condition = info$condition, cores = opt$cores),
    rows = prep$rows, cluster_ids = prep$cluster_ids,
    time = proc.time()[["elapsed"]] - t0
  ), class = "mlfmm")
}
