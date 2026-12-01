model_label <- function(x) {
  m <- x$model
  if (m$construct == "between") return(sprintf("%d CB", m$n_cb_mean))
  cw <- if (m$approach == "parametric") {
    sprintf("%d CW, random logits", m$n_cw)
  } else {
    sprintf("%d CW", m$n_cw)
  }
  parts <- cw
  if (m$construct == "both") parts <- c(parts, sprintf("%d CB1", m$n_cb_mean))
  if (m$approach != "parametric") {
    parts <- c(parts, sprintf("%d %s", m$n_cb_prop, m$labels[["prop"]]))
  }
  paste(parts, collapse = ", ")
}

fmt_prop <- function(p, digits = 3) {
  paste(sprintf("%s %s", names(p), formatC(p, format = "f", digits = digits)),
        collapse = "   ")
}

#' @export
print.mlfmm <- function(x, digits = 3, ...) {
  m <- x$model
  what <- c(within = "within-level construct", between = "between-level construct",
            both = "within- and between-level construct")[[m$construct]]
  cat("Multilevel factor mixture model: ", what,
      if (m$construct != "between") paste0(", ", m$approach, " approach"), "\n", sep = "")
  cat(sprintf("%d observations in %d clusters, %d items\n",
              x$nobs, x$n_clusters, length(m$items)))
  if (m$construct != "between") {
    cat(sprintf("Within-level classes (CW): %d", m$n_cw))
    if (m$approach == "parametric") {
      cat(sprintf(", class logits random across clusters (%s covariance, %d quadrature points)",
                  m$random_cov, m$quad_points))
    }
    cat("\n")
  }
  if (m$construct != "within") {
    cat(sprintf("Between-level classes by factor mean (%s): %d\n",
                m$labels[["mean"]], m$n_cb_mean))
  }
  if (m$construct != "between" && m$approach != "parametric") {
    cat(sprintf("Between-level classes by class proportions (%s): %d\n",
                m$labels[["prop"]], m$n_cb_prop))
  }

  cat(sprintf("\nLog-likelihood %.3f with %d parameters\n", x$logLik, x$npar))
  o <- x$optim
  cat(sprintf("Reached by %d of %d final-stage starts (%d starts in total)\n",
              o$n_replicated, o$final_starts, o$starts))
  if (is.null(o$reference) && o$final_starts > 1L && o$n_replicated < 2L) {
    cat("  The best log-likelihood was not replicated: rerun with more starts.\n")
  }
  if (!is.null(o$reference)) {
    ref <- o$reference[!duplicated(o$reference$rank), ]
    cat("Log-likelihood by reference class (classes ordered by factor mean):\n  ",
        paste(sprintf("class %d: %.3f", ref$rank, ref$logLik), collapse = "   "),
        "\n", sep = "")
  }
  if (length(o$boundary)) {
    cat("  At a boundary:", paste(o$boundary, collapse = ", "), "\n")
  }
  ic <- x$ic
  cat(sprintf("AIC %.3f   BIC %.3f   SABIC %.3f\n", ic[["AIC"]], ic[["BIC"]], ic[["SABIC"]]))
  e <- x$entropy
  if (!is.na(e[["overall"]])) {
    parts <- c(CW = e[["cw"]], e[["cb_mean"]], e[["cb_prop"]])
    names(parts)[2:3] <- m$labels[c("mean", "prop")]
    parts <- parts[!is.na(parts)]
    if (length(parts) > 1L) {
      cat(sprintf("Entropy %.3f (%s)\n", e[["overall"]],
                  paste(sprintf("%s %.3f", names(parts), parts), collapse = ", ")))
    } else {
      cat(sprintf("Entropy %.3f\n", e[["overall"]]))
    }
  }

  cl <- x$classes
  est <- x$coefficients
  if (m$n_cw > 1L || m$n_cb_mean > 1L || m$n_cb_prop > 1L) {
    cat("\nClass proportions from the posterior probabilities\n")
  }
  if (m$n_cw > 1L) cat("  ", fmt_prop(cl$cw, digits), "\n", sep = "")
  if (m$n_cb_mean > 1L) {
    cat("  ", fmt_prop(cl$cb_mean, digits), "   (share of clusters)\n", sep = "")
  }
  if (m$n_cb_prop > 1L) {
    cat("  ", fmt_prop(cl$cb_prop, digits), "   (share of clusters)\n", sep = "")
    cat(sprintf("\nProportion of each within-level class by %s class\n", m$labels[["prop"]]))
    print(round(cl$cw_given_cb_prop, digits))
  }
  if (m$n_cw > 1L) {
    fm <- c(est[paste0("wfmean.cw", seq_len(m$n_cw - 1L))], 0)
    names(fm) <- paste0("CW", seq_len(m$n_cw))
    cat("\nWithin-level factor means\n  ", fmt_prop(fm, digits), "\n", sep = "")
  }
  if (m$n_cb_mean > 1L) {
    fm <- c(est[paste0("bfmean.cbm", seq_len(m$n_cb_mean - 1L))], 0)
    names(fm) <- paste0(m$labels[["mean"]], "#", seq_len(m$n_cb_mean))
    cat("\nBetween-level factor means\n  ", fmt_prop(fm, digits), "\n", sep = "")
  }
  invisible(x)
}

#' Summarise a fitted multilevel factor mixture model
#'
#' @param object A fitted model from [mlfmm()].
#' @param ... Not used.
#' @return An object of class `"summary.mlfmm"`: the fitted model with a
#'   `table` of estimates, standard errors, z values and two-sided p values.
#' @export
summary.mlfmm <- function(object, ...) {
  est <- object$coefficients
  se <- object$se
  z <- est / se
  object$table <- data.frame(
    Estimate = est, SE = se, z = z, p = 2 * stats::pnorm(-abs(z)),
    row.names = names(est)
  )
  class(object) <- c("summary.mlfmm", "mlfmm")
  object
}

#' @export
print.summary.mlfmm <- function(x, digits = 3, ...) {
  print.mlfmm(x, digits = digits, ...)
  cat("\nEstimates (standard errors: ", x$se_type, ")\n", sep = "")
  tab <- x$table
  tab[] <- lapply(tab, function(col) round(col, digits))
  print(tab)
  ic <- x$ic
  cat(sprintf("\nAIC3 %.3f   BIC(clusters) %.3f   SABIC(clusters) %.3f\n",
              ic[["AIC3"]], ic[["BIC_NC"]], ic[["SABIC_NC"]]))
  if (!is.na(x$optim$condition)) {
    cat(sprintf("Condition number of the information matrix: %.3g\n", x$optim$condition))
  }
  if (!is.na(x$optim$quad_error)) {
    cat(sprintf("Change in log-likelihood with twice the quadrature points: %.4f\n",
                x$optim$quad_error))
  }
  invisible(x)
}

#' @export
coef.mlfmm <- function(object, ...) object$coefficients

#' @export
vcov.mlfmm <- function(object, ...) object$vcov

#' @export
logLik.mlfmm <- function(object, ...) {
  structure(object$logLik, df = object$npar, nobs = object$nobs, class = "logLik")
}

#' @importFrom stats nobs
#' @export
nobs.mlfmm <- function(object, ...) object$nobs

#' Compare fitted multilevel factor mixture models
#'
#' Puts the fit statistics of several models side by side, in the layout of
#' the class enumeration tables of Cao, Wang and Kim (2025).
#'
#' @param ... Fitted models from [mlfmm()], or one list of them.
#' @return A data frame with one row per model: number of parameters,
#'   log-likelihood, information criteria (see [mlfmm()]), entropy, the
#'   smallest class proportion at each level (`min_cw` for the within-level
#'   classes, `min_cb` for the between-level classes), and how many
#'   final-stage starts reached the best log-likelihood (`replicated`).
#' @examples
#' dat <- simulate_mlfmm(n_clusters = 60, cluster_size = 15, seed = 1)
#' items <- paste0("y", 1:4)
#' f1 <- mlfmm(dat, items, "cluster", n_cw = 1)
#' f2 <- mlfmm(dat, items, "cluster", n_cw = 2, starts = 20, seed = 1)
#' f3 <- mlfmm(dat, items, "cluster", n_cw = 2, n_cb_prop = 2, starts = 20, seed = 1)
#' mlfmm_compare(f1, f2, f3)
#' @export
mlfmm_compare <- function(...) {
  fits <- list(...)
  if (length(fits) == 1L && is.list(fits[[1L]]) && !inherits(fits[[1L]], "mlfmm")) {
    fits <- fits[[1L]]
  }
  if (!length(fits) || !all(vapply(fits, inherits, logical(1), what = "mlfmm"))) {
    stop("All arguments must be models fitted with mlfmm().", call. = FALSE)
  }
  # smallest proportion among class variables that have two or more classes
  smallest <- function(...) {
    v <- unlist(Filter(function(p) length(p) > 1L, list(...)))
    if (length(v)) min(v) else NA_real_
  }
  rows <- lapply(fits, function(f) {
    cl <- f$classes
    data.frame(
      model = model_label(f), npar = f$npar, logLik = f$logLik,
      AIC = f$ic[["AIC"]], AIC3 = f$ic[["AIC3"]], BIC = f$ic[["BIC"]],
      SABIC = f$ic[["SABIC"]], BIC_NC = f$ic[["BIC_NC"]], SABIC_NC = f$ic[["SABIC_NC"]],
      entropy = f$entropy[["overall"]],
      min_cw = smallest(cl$cw),
      min_cb = smallest(cl$cb_mean, cl$cb_prop),
      replicated = sprintf("%d/%d", f$optim$n_replicated, f$optim$final_starts),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}
