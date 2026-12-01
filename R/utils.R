# Internal helpers.

# Row-wise log(sum(exp(.))) of a numeric matrix.
row_lse <- function(M) {
  m <- M[, 1L]
  if (ncol(M) > 1L) for (j in 2:ncol(M)) m <- pmax(m, M[, j])
  m + log(rowSums(exp(M - m)))
}

# log(sum(exp(x))) of a vector.
lse <- function(x) {
  m <- max(x)
  m + log(sum(exp(x - m)))
}

# Column-wise log-softmax of a matrix of logits.
col_log_softmax <- function(E) {
  m <- apply(E, 2L, max)
  Z <- E - rep(m, each = nrow(E))
  Z - rep(log(colSums(exp(Z))), each = nrow(E))
}

# Relative entropy of a matrix of posterior probabilities (rows sum to 1):
# 1 means every row is classified with certainty, 0 means no information.
rel_entropy <- function(P) {
  C <- ncol(P)
  if (C < 2L) return(NA_real_)
  pos <- P > 0
  1 + sum(P[pos] * log(P[pos])) / (nrow(P) * log(C))
}

# Evaluate `code` with a fixed random seed and restore the caller's RNG state.
with_local_seed <- function(seed, code) {
  if (is.null(seed)) return(code)
  genv <- globalenv()
  old <- if (exists(".Random.seed", envir = genv, inherits = FALSE)) {
    get(".Random.seed", envir = genv, inherits = FALSE)
  } else {
    NULL
  }
  on.exit({
    if (is.null(old)) {
      if (exists(".Random.seed", envir = genv, inherits = FALSE)) {
        rm(".Random.seed", envir = genv)
      }
    } else {
      assign(".Random.seed", old, envir = genv)
    }
  }, add = TRUE)
  set.seed(seed)
  code
}

# Gauss-Hermite rule for expectations under the standard normal distribution:
# sum(exp(lw) * f(x)) approximates E[f(Z)], Z ~ N(0, 1) (Golub-Welsch).
gauss_hermite <- function(n) {
  n <- as.integer(n)
  if (n == 1L) return(list(x = 0, lw = 0))
  i <- seq_len(n - 1L)
  Jm <- matrix(0, n, n)
  Jm[cbind(i, i + 1L)] <- sqrt(i)
  Jm[cbind(i + 1L, i)] <- sqrt(i)
  e <- eigen(Jm, symmetric = TRUE)
  o <- order(e$values)
  x <- e$values[o]
  lw <- 2 * log(abs(e$vectors[1L, o]))
  # the rule is symmetric; remove rounding asymmetry
  x <- (x - rev(x)) / 2
  lw <- (lw + rev(lw)) / 2
  list(x = x, lw = lw - log(sum(exp(lw))))
}

# Product Gauss-Hermite rule in `dim` dimensions.
# Returns nodes (S x dim) and log weights (length S), S = n^dim.
gh_grid <- function(n, dim) {
  g <- gauss_hermite(n)
  if (dim == 1L) return(list(x = matrix(g$x, ncol = 1L), lw = g$lw))
  idx <- as.matrix(expand.grid(rep(list(seq_len(n)), dim)))
  list(x = matrix(g$x[idx], ncol = dim), lw = rowSums(matrix(g$lw[idx], ncol = dim)))
}
