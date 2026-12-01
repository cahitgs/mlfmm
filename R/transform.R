# Natural scale <-> unconstrained working scale.
#
# The optimiser works on a scale without constraints.  A transformation `tr`
# is a list with
#   log:  indices of parameters that are positive and are optimised as logs;
#   chol: a list of covariance blocks, each list(var = indices of the
#         variances, cov = indices of the covariances, lower triangle by
#         columns).  A block is optimised through its Cholesky factor L,
#         S = L L': the positions `var` hold log(diag(L)) and the positions
#         `cov` hold the lower triangle of L.

# Symmetric matrix from variances and covariances (lower triangle by columns).
sym_from_nat <- function(v, cv) {
  D <- length(v)
  S <- matrix(0, D, D)
  S[lower.tri(S)] <- cv
  S <- S + t(S)
  diag(S) <- v
  S
}

chol_from_work <- function(logd, off) {
  D <- length(logd)
  L <- matrix(0, D, D)
  L[lower.tri(L)] <- off
  diag(L) <- exp(logd)
  L
}

tr_to_nat <- function(w, tr) {
  nat <- w
  nat[tr$log] <- exp(w[tr$log])
  for (b in tr$chol) {
    L <- chol_from_work(w[b$var], w[b$cov])
    S <- tcrossprod(L)
    nat[b$var] <- diag(S)
    nat[b$cov] <- S[lower.tri(S)]
  }
  nat
}

tr_to_work <- function(nat, tr) {
  w <- nat
  w[tr$log] <- log(nat[tr$log])
  for (b in tr$chol) {
    L <- t(chol(sym_from_nat(nat[b$var], nat[b$cov])))
    w[b$var] <- log(diag(L))
    w[b$cov] <- L[lower.tri(L)]
  }
  w
}

# Gradient on the working scale from the gradient on the natural scale.
# For a covariance block with gradient matrix G (df = sum(G * dS)), the
# gradient with respect to the Cholesky factor is the lower triangle of 2 G L.
tr_grad <- function(w, nat, g_nat, tr) {
  g <- g_nat
  g[tr$log] <- g_nat[tr$log] * nat[tr$log]
  for (b in tr$chol) {
    D <- length(b$var)
    L <- chol_from_work(w[b$var], w[b$cov])
    G <- matrix(0, D, D)
    G[lower.tri(G)] <- g_nat[b$cov] / 2
    G <- G + t(G)
    diag(G) <- g_nat[b$var]
    GL <- 2 * G %*% L
    g[b$var] <- diag(GL) * diag(L)
    g[b$cov] <- GL[lower.tri(GL)]
  }
  g
}

# Linear map from a gradient with respect to a lower Cholesky factor L
# (diagonal first, then the lower triangle by columns) to the gradient with
# respect to the variances and covariances of S = L L' (same order).
# With P = tril(L' G_L) and Q the symmetric matrix that has P's diagonal and
# P's lower triangle on both sides, the gradient matrix is solve(L') Q solve(L) / 2.
chol_grad_to_nat <- function(L) {
  D <- nrow(L)
  lt <- which(lower.tri(L))
  n <- D + length(lt)
  Li <- solve(L)
  Tm <- matrix(0, n, n)
  for (e in seq_len(n)) {
    GL <- matrix(0, D, D)
    if (e <= D) GL[e, e] <- 1 else GL[lt[e - D]] <- 1
    P <- crossprod(L, GL)
    P[upper.tri(P)] <- 0
    Q <- P + t(P)
    diag(Q) <- diag(P)
    G <- 0.5 * crossprod(Li, Q) %*% Li
    Tm[, e] <- c(diag(G), 2 * G[lt])
  }
  Tm
}
