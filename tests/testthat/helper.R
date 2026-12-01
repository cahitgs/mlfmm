# The comparisons with Mplus use data files that are not part of the package:
# the files of Cao, Wang and Kim (2025) and simulated files with the Mplus
# outputs they were checked against.  They are looked for in the folder named
# by the environment variable MLFMM_REPLICATION_DIR, or in a folder
# `replikasyon` next to the package source.
replication_file <- function(name) {
  dirs <- c(Sys.getenv("MLFMM_REPLICATION_DIR", unset = NA),
            testthat::test_path("..", "..", "..", "replikasyon"))
  hit <- file.path(dirs[!is.na(dirs)], name)
  hit <- hit[file.exists(hit)]
  if (length(hit)) hit[1L] else NA_character_
}

read_replication <- function(name, col.names, ...) {
  path <- replication_file(name)
  testthat::skip_if(is.na(path), paste("replication data not found:", name))
  utils::read.table(path, col.names = col.names, ...)
}

korea_items <- c("m19a", "m19d", "m19f", "m19g")
read_korea <- function(name = "math_efficacy_8gr_Korea.txt", ...) {
  read_replication(name, c("idsch", "idstud", paste0("m19", letters[1:9])), ...)
}

kuwait_items <- paste0("b", 1:6)
read_kuwait <- function() {
  read_replication("bully_kwt4.txt", c("idsch", "idstud", kuwait_items))
}

slow_tests <- function() {
  testthat::skip_if(!identical(Sys.getenv("MLFMM_SLOW_TESTS"), "true"),
                    "slow test; set MLFMM_SLOW_TESTS=true to run")
}

# Largest absolute difference is below `tol` (Mplus prints three decimals).
expect_within <- function(object, expected, tol) {
  testthat::expect_lt(max(abs(unname(object) - unname(expected))), tol)
}

# Random natural-scale parameters for a model specification of any engine.
random_par <- function(spec) {
  ix <- spec$ix
  p <- spec$p
  par <- stats::setNames(numeric(spec$npar), spec$names)
  par[ix$nu] <- stats::rnorm(p, 0, 0.3)
  if (!is.null(ix$lw)) par[ix$lw] <- 1 + stats::rnorm(p - 1L, 0, 0.15)
  if (!is.null(ix$lb)) par[ix$lb] <- 1 + stats::rnorm(p - 1L, 0, 0.15)
  if (!is.null(ix$th)) par[ix$th] <- exp(stats::rnorm(p, -0.7, 0.3))
  if (!is.null(ix$psw)) par[ix$psw] <- exp(stats::rnorm(1L, -0.7, 0.3))
  if (!is.null(ix$psb)) par[ix$psb] <- exp(stats::rnorm(1L, -1.5, 0.3))
  par[ix$alpha] <- stats::rnorm(length(ix$alpha))
  par[ix$beta] <- stats::rnorm(length(ix$beta), 0, 0.5)
  for (key in c("a", "b", "d", "e")) {
    par[ix[[key]]] <- stats::rnorm(length(ix[[key]]), 0, 0.8)
  }
  if (!is.null(ix$s2)) par[ix$s2] <- exp(stats::rnorm(length(ix$s2), -1, 0.4))
  if (!is.null(ix$cv)) par[ix$cv] <- stats::runif(length(ix$cv), -0.09, 0.09)
  if (!is.null(ix$wv)) {
    A <- crossprod(matrix(stats::rnorm(p^2), p)) / p + diag(0.5, p)
    par[ix$wv] <- diag(A)
    par[ix$wc] <- A[lower.tri(A)]
  }
  par
}

# Exact log-likelihood of a two-level model without within-level classes,
# computed the long way: every cluster is one multivariate normal observation
# of all its observed responses, with covariance Sw within an observation
# and psb * lam lam' between any two responses of the cluster.  `beta` and
# `rho` give the between-level factor means and proportions of the
# between-level classes.
brute_two_level <- function(Y, cl, nu, lam, Sw, psb, beta = 0, rho = 1) {
  total <- 0
  for (j in unique(cl)) {
    Yj <- Y[cl == j, , drop = FALSE]
    obs <- which(!is.na(t(Yj)))                  # responses, observation by observation
    item <- (obs - 1L) %% ncol(Y) + 1L
    row <- (obs - 1L) %/% ncol(Y) + 1L
    V <- psb * tcrossprod(lam[item])
    same <- outer(row, row, `==`)
    V[same] <- V[same] + Sw[cbind(item[row(same)[same]], item[col(same)[same]])]
    R <- chol(V)
    y <- t(Yj)[obs]
    lm <- vapply(seq_along(beta), function(m) {
      r <- y - nu[item] - lam[item] * beta[m]
      -0.5 * (length(y) * log(2 * pi) + 2 * sum(log(diag(R))) +
                sum(backsolve(R, r, transpose = TRUE)^2))
    }, numeric(1))
    total <- total + lse(log(rho) + lm)
  }
  total
}
