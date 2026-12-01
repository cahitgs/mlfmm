# Optimisation and standard errors, shared by all engines.
#
# An engine is a list with
#   spec:   parameter names, transformation `tr`, working-scale bounds;
#   eval:   function(par, posterior = FALSE) at natural parameters, returning
#           list(logLik, grad, scores);
#   coarse: optional cheaper version of `eval` for the first stage;
#   starts: function(n) giving n starting values on the working scale;
#   swap:   optional function(par, r) giving natural-scale starting values
#           for the model with class r as the reference class.

# Hessian of the objective by central differences of its gradient.
fd_hessian <- function(w, ev, free) {
  n <- length(free)
  H <- matrix(0, n, n)
  for (i in seq_len(n)) {
    j <- free[i]
    h <- 1e-5 * max(1, abs(w[j]))
    up <- lo <- w
    up[j] <- w[j] + h
    lo[j] <- w[j] - h
    H[, i] <- (ev(up)$g[free] - ev(lo)$g[free]) / (2 * h)
  }
  (H + t(H)) / 2
}

# A few Newton steps from the quasi-Newton solution, to drive the gradient
# to zero.  Stops if the Hessian is not positive definite (flat likelihood).
newton_polish <- function(w, ev, free, lower, upper, max_iter = 8L, tol = 1e-7) {
  cur <- ev(w)
  flat <- FALSE
  for (it in seq_len(max_iter)) {
    g <- cur$g[free]
    if (!length(g) || max(abs(g)) < tol) break
    R <- tryCatch(chol(fd_hessian(w, ev, free)), error = function(e) NULL)
    if (is.null(R)) {
      flat <- TRUE
      break
    }
    step <- -drop(chol2inv(R) %*% g)
    accepted <- FALSE
    for (half in 0:12) {
      wn <- w
      wn[free] <- w[free] + step / 2^half
      wn <- pmin(pmax(wn, lower), upper)
      nx <- ev(wn)
      if (is.finite(nx$f) && nx$f <= cur$f + 1e-9 &&
          max(abs(nx$g[free])) < max(abs(g))) {
        accepted <- TRUE
        break
      }
    }
    if (!accepted) break
    w <- wn
    cur <- nx
  }
  list(par = w, f = cur$f, g = cur$g, flat = flat)
}

# Indices of the parameters that sit at a bound of the working scale.  If a
# variance of a covariance block is at its bound, the whole block counts.
at_boundary <- function(w, spec) {
  hit <- which(w <= spec$lower + 1e-6 | w >= spec$upper - 1e-6)
  for (b in spec$tr$chol) {
    if (any(b$var %in% hit)) hit <- union(hit, c(b$var, b$cov))
  }
  sort(hit)
}

# EM iterations from natural parameters `nat`.  `emf(par)` returns the
# log-likelihood at `par` and the parameters after one EM step.  Stops when
# the log-likelihood gains less than `tol`.  The log-likelihood returned
# belongs to the parameters before the last step.
em_run <- function(emf, nat, iters, tol = 0) {
  ll <- -Inf
  prev <- nat
  for (i in seq_len(iters)) {
    st <- emf(nat)
    if (!is.finite(st$logLik)) {
      nat <- prev
      break
    }
    gain <- st$logLik - ll
    ll <- st$logLik
    prev <- nat
    nat <- st$par
    if (gain < tol) break
  }
  list(par = nat, logLik = ll)
}

# The steps of the search for one engine, as functions of a starting value on
# the working scale:
#   short(w):  first stage, `short_iter` iterations (EM if the engine has it,
#              otherwise quasi-Newton);
#   long(res): final stage from a first-stage result, up to `em_iter` further
#              EM iterations followed by quasi-Newton iterations;
#   qn(w):     quasi-Newton iterations only;
#   ev(w):     objective (minus the log-likelihood) and its gradient.
#
# Engines with adaptive quadrature keep the nodes of every cluster as part of
# their state.  EM renews the nodes in every iteration.  A quasi-Newton run
# keeps them fixed, so that it maximises one smooth function; the nodes are
# renewed between runs until the log-likelihood no longer depends on them.
ml_tools <- function(engine, short_iter, max_iter, em_iter) {
  spec <- engine$spec
  npar <- spec$npar
  lower <- spec$lower
  upper <- spec$upper
  has_em <- !is.null(engine$em)
  adaptive <- !is.null(engine$adapt_init)
  version <- if (adaptive) engine$version else function() 0L

  make_ev <- function(eval_fun) {
    cache_par <- NULL
    cache_val <- NULL
    cache_ver <- -1L
    function(w) {
      if (is.null(cache_par) || cache_ver != version() || !identical(w, cache_par)) {
        nat <- tr_to_nat(w, spec$tr)
        e <- eval_fun(nat)
        if (is.finite(e$logLik)) {
          g <- -tr_grad(w, nat, e$grad, spec$tr)
          cache_val <<- list(f = -e$logLik, g = if (all(is.finite(g))) g else rep(0, npar))
        } else {
          cache_val <<- list(f = 1e15, g = rep(0, npar))
        }
        cache_par <<- w
        cache_ver <<- version()
      }
      cache_val
    }
  }
  run <- function(ev, w, iter) {
    stats::nlminb(w, function(x) ev(x)$f, function(x) ev(x)$g,
                  lower = lower, upper = upper,
                  control = list(iter.max = iter, eval.max = 2L * iter + 10L))
  }
  clamp <- function(w) pmin(pmax(w, lower), upper)
  ev <- make_ev(engine$eval)
  ev_short <- if (is.null(engine$coarse)) ev else make_ev(engine$coarse)
  em_short <- if (is.null(engine$em_coarse)) engine$em else engine$em_coarse

  qn <- function(w) {
    res <- run(ev, w, max_iter)
    if (!adaptive) return(res)
    for (round in 1:5) {
      f_old <- res$objective
      engine$adapt_update(tr_to_nat(res$par, spec$tr))
      res$objective <- ev(res$par)$f
      if (abs(res$objective - f_old) < 1e-6) break
      res <- run(ev, res$par, max_iter)
    }
    res$adapt <- engine$adapt_get()
    res
  }
  short <- function(w) {
    if (!has_em) return(run(ev_short, w, short_iter))
    nat <- tr_to_nat(w, spec$tr)
    if (adaptive) engine$adapt_init(nat)
    st <- em_run(em_short, nat, short_iter)
    list(par = clamp(tr_to_work(st$par, spec$tr)), objective = -st$logLik,
         adapt = if (adaptive) engine$adapt_get())
  }
  long <- function(res1) {
    w <- res1$par
    if (adaptive) engine$adapt_set(res1$adapt)
    if (has_em && em_iter > 0L) {
      st <- em_run(engine$em, tr_to_nat(w, spec$tr), em_iter, tol = 1e-4)
      if (is.finite(st$logLik)) w <- clamp(tr_to_work(st$par, spec$tr))
    }
    qn(w)
  }
  list(ev = ev, qn = qn, short = short, long = long, clamp = clamp, adaptive = adaptive)
}

# Parallel computation: every worker process holds its own copy of the engine
# and of the search steps in this environment.
ml_worker <- new.env(parent = emptyenv())
ml_worker_init <- function(engine, short_iter, max_iter, em_iter) {
  ml_worker$tools <- ml_tools(engine, short_iter, max_iter, em_iter)
  invisible(TRUE)
}
ml_worker_short <- function(w) {
  tryCatch(ml_worker$tools$short(w), error = function(e) NULL)
}
ml_worker_long <- function(res1) {
  tryCatch(ml_worker$tools$long(res1), error = function(e) NULL)
}

# Start `cores` worker processes that hold the engine, or return NULL (with a
# message) if that is not possible.  The workers load the installed package,
# so a package loaded from source only (for example with devtools::load_all())
# runs on one core.
ml_cluster <- function(cores, engine, short_iter, max_iter, em_iter) {
  if (cores < 2L) return(NULL)
  if (exists(".__DEVTOOLS__", envir = topenv(), inherits = FALSE)) {
    message("Parallel computation needs the installed package; using one core.")
    return(NULL)
  }
  cl <- tryCatch(parallel::makeCluster(cores), error = function(e) NULL)
  if (is.null(cl)) {
    message("Worker processes could not be started; using one core.")
    return(NULL)
  }
  ok <- tryCatch({
    parallel::clusterCall(cl, ml_worker_init, engine, short_iter, max_iter, em_iter)
    TRUE
  }, error = function(e) FALSE)
  if (!ok) {
    parallel::stopCluster(cl)
    message("Worker processes could not load the package; using one core.")
    return(NULL)
  }
  cl
}

# Multi-start maximisation in two stages (see ml_tools()).  Every start gets
# the first stage; the best `final_starts` get the final stage; the best
# solution is polished with Newton steps.  With `cores` > 1 the starts are
# spread over worker processes; the result does not depend on `cores`.
ml_fit <- function(engine, starts, final_starts, short_iter, max_iter,
                   em_iter = 200L, first = NULL, cores = 1L, verbose = FALSE) {
  spec <- engine$spec
  npar <- spec$npar
  tools <- ml_tools(engine, short_iter, max_iter, em_iter)
  cl <- ml_cluster(min(cores, starts), engine, short_iter, max_iter, em_iter)
  if (!is.null(cl)) on.exit(parallel::stopCluster(cl), add = TRUE)
  usable <- function(res) {
    !is.null(res) && is.finite(res$objective) && res$objective < 1e14
  }

  S0 <- engine$starts(starts)
  if (!is.null(first)) S0[1L, ] <- first
  S0 <- lapply(seq_len(starts), function(r) tools$clamp(S0[r, ]))
  if (is.null(cl)) {
    stage1 <- vector("list", starts)
    best <- Inf
    for (r in seq_len(starts)) {
      res <- tryCatch(tools$short(S0[[r]]), error = function(e) NULL)
      if (usable(res)) {
        stage1[[r]] <- res
        best <- min(best, res$objective)
      }
      if (verbose && (r %% 10L == 0L || r == starts)) {
        message(sprintf("  first stage: %d of %d starts, best log-likelihood %.3f",
                        r, starts, -best))
      }
    }
  } else {
    stage1 <- parallel::parLapply(cl, S0, ml_worker_short)
  }
  val1 <- vapply(stage1, function(res) if (usable(res)) res$objective else Inf, numeric(1))
  if (!any(is.finite(val1))) {
    stop("No starting value gave a finite log-likelihood.", call. = FALSE)
  }
  if (verbose && !is.null(cl)) {
    message(sprintf("  first stage: %d starts on %d cores, best log-likelihood %.3f",
                    starts, length(cl), -min(val1)))
  }

  top <- order(val1)[seq_len(min(final_starts, sum(is.finite(val1))))]
  if (is.null(cl)) {
    stage2 <- vector("list", length(top))
    for (i in seq_along(top)) {
      res <- tryCatch(tools$long(stage1[[top[i]]]), error = function(e) NULL)
      if (usable(res)) stage2[[i]] <- res
      if (verbose) {
        message(sprintf("  final stage: start %d (%d of %d), log-likelihood %.3f",
                        top[i], i, length(top), if (usable(res)) -res$objective else NA))
      }
    }
  } else {
    stage2 <- parallel::parLapply(cl, stage1[top], ml_worker_long)
  }
  val2 <- vapply(stage2, function(res) if (usable(res)) res$objective else Inf, numeric(1))
  if (!any(is.finite(val2))) {
    stop("No final-stage start gave a finite log-likelihood.", call. = FALSE)
  }
  if (verbose && !is.null(cl)) {
    message(sprintf("  final stage: %d starts, best log-likelihood %.3f",
                    length(top), -min(val2)))
  }
  res <- stage2[[which.min(val2)]]

  reference <- NULL
  if (!is.null(engine$swap)) {
    K <- spec$K
    ref_rank <- function(w) rank(c(w[spec$ix$alpha], 0))[K]
    cand <- list(res)
    nat <- tr_to_nat(res$par, spec$tr)
    for (r in seq_len(K - 1L)) {
      w0 <- tools$clamp(tr_to_work(engine$swap(nat, r), spec$tr))
      if (tools$adaptive) engine$adapt_init(tr_to_nat(w0, spec$tr))
      alt <- tryCatch(tools$qn(w0), error = function(e) NULL)
      if (usable(alt)) cand[[length(cand) + 1L]] <- alt
      if (verbose && usable(alt)) {
        message(sprintf("  reference class %d of %d tried, log-likelihood %.3f",
                        r, K - 1L, -alt$objective))
      }
    }
    obj <- vapply(cand, function(x) x$objective, numeric(1))
    reference <- data.frame(
      rank = vapply(cand, function(x) ref_rank(x$par), numeric(1)),
      logLik = -obj
    )
    reference <- reference[order(reference$rank, -reference$logLik), ]
    rownames(reference) <- NULL
    res <- cand[[which.min(obj)]]
  }

  w <- res$par
  if (tools$adaptive) engine$adapt_set(res$adapt)
  fixed <- at_boundary(w, spec)
  free <- setdiff(seq_len(npar), fixed)
  pol <- newton_polish(w, tools$ev, free, spec$lower, spec$upper)
  w <- pol$par
  names(w) <- spec$names
  list(
    par = w, logLik = -pol$f, iterations = res$iterations,
    final_logLik = sort(-val2, decreasing = TRUE), first_logLik = -val1,
    max_grad = if (length(free)) max(abs(pol$g[free])) else 0,
    flat = pol$flat, boundary = fixed, reference = reference,
    cores = if (is.null(cl)) 1L else length(cl)
  )
}

# Covariance matrix of the estimates on the natural scale.
#
# A is minus the Hessian of the log-likelihood (central differences of the
# analytic gradient).  "observed" returns solve(A).  "robust" returns the
# sandwich solve(A) B solve(A), where B is the sum over clusters of the outer
# products of the cluster scores, so that clusters are the independent units.
# Parameters in `fixed` (at a boundary) are left out and get NA.
ml_vcov <- function(engine, par, type = c("robust", "observed"),
                    fixed = integer(0)) {
  type <- match.arg(type)
  spec <- engine$spec
  npar <- spec$npar
  free <- setdiff(seq_len(npar), fixed)
  V <- matrix(NA_real_, npar, npar, dimnames = list(spec$names, spec$names))
  out <- list(vcov = V, condition = NA_real_, ok = FALSE)
  e0 <- engine$eval(par)
  H <- matrix(0, npar, npar)
  for (j in free) {
    h <- 1e-5 * max(1, abs(par[j]))
    if (j %in% spec$positive) h <- min(h, par[j] / 4)
    up <- lo <- par
    up[j] <- par[j] + h
    lo[j] <- par[j] - h
    H[, j] <- (engine$eval(up)$grad - engine$eval(lo)$grad) / (2 * h)
  }
  A <- -(H[free, free, drop = FALSE] + t(H[free, free, drop = FALSE])) / 2
  if (any(!is.finite(A))) return(out)
  ev <- eigen(A, symmetric = TRUE, only.values = TRUE)$values
  out$condition <- min(ev) / max(ev)
  Ainv <- tryCatch(solve(A), error = function(e) NULL)
  if (is.null(Ainv) || min(ev) <= 0) return(out)
  if (type == "robust") {
    B <- crossprod(e0$scores[, free, drop = FALSE])
    Vf <- Ainv %*% B %*% Ainv
  } else {
    Vf <- Ainv
  }
  V[free, free] <- (Vf + t(Vf)) / 2
  out$vcov <- V
  out$ok <- TRUE
  out
}
