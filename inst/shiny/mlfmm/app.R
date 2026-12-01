# mlfmm app: multilevel factor mixture models in five steps
# (data, model, estimation, results, report).

library(shiny)
library(bslib)
library(mlfmm)

options(shiny.maxRequestSize = 300 * 1024^2)

# ---- small helpers --------------------------------------------------------

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a

group_colors <- c("#0072B2", "#E69F00", "#009E73", "#D55E00", "#7B5EA7", "#56B4E9")
group_shapes <- c(16, 17, 15, 18, 4, 8)
group_letters <- LETTERS

fmt <- function(x, digits = 3) {
  ifelse(is.na(x), "", formatC(x, format = "f", digits = digits, big.mark = ","))
}
fmt_int <- function(x) formatC(x, format = "d", big.mark = ",")
fmt_pct <- function(x) ifelse(is.na(x), "", paste0(formatC(100 * x, format = "f", digits = 1), "%"))
singular <- function(x) sub("s$", "", x)

# Example data: simulated, so that they can be shipped with the app.
example_data <- list(
  within = list(
    label = "Students in schools: a construct of the students (simulated)",
    make = function() {
      d <- simulate_mlfmm(n_clusters = 120, cluster_size = 25, n_items = 5,
                          class_means = c(-1.7, 0),
                          cw_probs = rbind(c(0.75, 0.25), c(0.25, 0.75)),
                          cb_probs = c(0.45, 0.55), intercepts = 2.9,
                          loadings = c(1, 0.9, 1.1, 0.8, 1), residual_var = 0.35,
                          factor_var = 0.3, missing = 0.03, seed = 11)
      names(d)[1:6] <- c("school", paste0("efficacy", 1:5))
      d[1:6]
    },
    cluster = "school", items = paste0("efficacy", 1:5), construct = "within"
  ),
  between = list(
    label = "Students rate their teacher: a construct of the classrooms (simulated)",
    make = function() {
      d <- simulate_mlfmm(n_clusters = 150, cluster_size = 20, n_items = 5,
                          construct = "between", between_means = c(1.1, 0),
                          between_probs = c(0.3, 0.7), between_var = 0.12,
                          between_loadings = c(1, 0.9, 1.1, 0.8, 1), intercepts = 2.4,
                          residual_var = 0.5, factor_var = 0.4, seed = 12)
      names(d)[1:6] <- c("classroom", paste0("teaching", 1:5))
      d[1:6]
    },
    cluster = "classroom", items = paste0("teaching", 1:5), construct = "between"
  ),
  both = list(
    label = "Bullying and school climate: a construct at both levels (simulated)",
    make = function() {
      d <- simulate_mlfmm(n_clusters = 120, cluster_size = 25, n_items = 5,
                          construct = "both", class_means = c(2.2, 0),
                          cw_probs = rbind(c(0.3, 0.7)), cb_probs = 1,
                          between_means = c(1, 0), between_probs = c(0.35, 0.65),
                          between_var = 0.06, intercepts = 1.6, residual_var = 0.45,
                          factor_var = 0.25, seed = 13)
      names(d)[1:6] <- c("school", paste0("bullied", 1:5))
      d[1:6]
    },
    cluster = "school", items = paste0("bullied", 1:5), construct = "both"
  )
)

read_upload <- function(path, name, header) {
  ext <- tolower(tools::file_ext(name))
  if (ext == "csv") {
    utils::read.csv(path, header = header, check.names = TRUE)
  } else if (ext %in% c("txt", "dat", "tsv")) {
    utils::read.table(path, header = header, check.names = TRUE)
  } else if (ext %in% c("xlsx", "xls")) {
    if (!requireNamespace("readxl", quietly = TRUE)) stop("Reading Excel files needs the package readxl.")
    as.data.frame(readxl::read_excel(path, col_names = header))
  } else if (ext == "sav") {
    if (!requireNamespace("haven", quietly = TRUE)) stop("Reading SPSS files needs the package haven.")
    d <- as.data.frame(haven::zap_labels(haven::read_sav(path)))
    d[] <- lapply(d, function(x) if (is.numeric(x)) as.numeric(x) else x)
    d
  } else if (ext == "rds") {
    as.data.frame(readRDS(path))
  } else {
    stop("This file type is not supported. Use csv, txt, dat, xlsx, sav or rds.")
  }
}

# All models between one group and the chosen maximum.
model_grid <- function(construct, approach, max_cw, max_mix, max_level) {
  rows <- list()
  add <- function(cw, level, mix, how) {
    rows[[length(rows) + 1L]] <<- data.frame(n_cw = cw, n_cb_mean = level, n_cb_prop = mix,
                                             approach = how, stringsAsFactors = FALSE)
  }
  if (construct == "between") {
    for (m in seq_len(max_level)) add(1L, m, 1L, "nonparametric")
  } else {
    for (m in seq_len(if (construct == "both") max_level else 1L)) {
      for (k in seq_len(max_cw)) {
        if (approach == "parametric") {
          add(k, m, 1L, if (k >= 2L) "parametric" else "nonparametric")
        } else {
          for (h in seq_len(max_mix)) if (h == 1L || k >= 2L) add(k, m, h, "nonparametric")
        }
      }
    }
  }
  do.call(rbind, rows)
}

model_name <- function(row, construct, unit1, unit2) {
  g <- function(n, what) sprintf("%d %s of %s", n, if (n == 1L) "group" else "groups", what)
  if (construct == "between") return(g(row$n_cb_mean, unit2))
  parts <- g(row$n_cw, unit1)
  if (row$approach == "parametric") {
    parts <- c(parts, sprintf("mix varies across %s", unit2))
  } else if (row$n_cb_prop > 1L) {
    parts <- c(parts, paste(g(row$n_cb_prop, unit2), if (construct == "both") "by mix"))
  }
  if (construct == "both") parts <- c(parts, paste(g(row$n_cb_mean, unit2), "by level"))
  trimws(paste(parts, collapse = ", "))
}

# Item means implied for the groups (used by the profile plot).
profile_means <- function(fit) {
  m <- fit$model
  est <- stats::coef(fit)
  items <- m$items
  int <- est[paste0("int.", items)]
  out <- list()
  wmean <- 0
  bmean <- 0
  if (m$construct != "between") {
    wl <- c(1, est[paste0("wload.", items[-1])])
    alpha <- c(est[paste0("wfmean.cw", seq_len(m$n_cw - 1L))][seq_len(m$n_cw - 1L)], 0)
    wmean <- sum(fit$classes$cw * alpha)
  }
  if (m$construct != "within") {
    bl <- c(1, est[paste0("bload.", items[-1])])
    beta <- c(est[paste0("bfmean.cbm", seq_len(m$n_cb_mean - 1L))][seq_len(m$n_cb_mean - 1L)], 0)
    bmean <- sum(fit$classes$cb_mean * beta)
  }
  if (m$construct != "between") {
    out$cw <- outer(alpha, wl) + rep(int, each = m$n_cw) +
      (if (m$construct == "both") rep(bl * bmean, each = m$n_cw) else 0)
    dimnames(out$cw) <- list(NULL, items)
  }
  if (m$construct != "within") {
    out$cbm <- outer(beta, bl) + rep(int, each = m$n_cb_mean) +
      (if (m$construct == "both") rep(wl * wmean, each = m$n_cb_mean) else 0)
    dimnames(out$cbm) <- list(NULL, items)
  }
  out
}

draw_profiles <- function(M, shares, ylim, group_word) {
  K <- nrow(M)
  p <- ncol(M)
  op <- graphics::par(mar = c(3.2, 4.4, 2.4, 1), family = "sans", cex = 1.05, las = 1,
                      col.axis = "#46526b", col.lab = "#17223b", fg = "#c8cfdb")
  on.exit(graphics::par(op))
  graphics::plot(NA, xlim = c(0.7, p + 0.3), ylim = ylim, xaxt = "n", xlab = "", ylab = "Item mean",
                 bty = "n")
  graphics::abline(h = pretty(ylim), col = "#e3e7ee", lwd = 1)
  graphics::axis(1, at = seq_len(p), labels = colnames(M), tick = FALSE, col.axis = "#17223b")
  for (k in seq_len(K)) {
    graphics::lines(seq_len(p), M[k, ], col = group_colors[k], lwd = 3, lty = k)
    graphics::points(seq_len(p), M[k, ], col = group_colors[k], pch = group_shapes[k], cex = 1.7)
  }
  # the groups differ in colour, line type and symbol, so the plot also
  # reads in black and white
  graphics::legend("topleft", inset = c(0, -0.17), xpd = NA, horiz = TRUE, bty = "n",
                   legend = sprintf("Group %s (%s)    ", group_letters[seq_len(K)], fmt_pct(shares)),
                   col = group_colors[seq_len(K)], pch = group_shapes[seq_len(K)],
                   lty = seq_len(K), lwd = 3, text.col = "#17223b", seg.len = 2.6)
}

# Plain-language remarks about one fitted model.
fit_remarks <- function(fit, data, unit1, unit2) {
  out <- list()
  o <- fit$optim
  m <- fit$model
  say <- function(text, warn = TRUE) out[[length(out) + 1L]] <<- list(text = text, warn = warn)
  if (!isTRUE(o$converged)) {
    say("The estimation did not settle on a clear maximum. Some parameters may not be determined by the data; treat this model with caution.")
  }
  if (o$final_starts > 1L && o$n_replicated < 2L && is.null(o$reference)) {
    say("Only one of the starting points reached this solution. Estimate the model again with more random starts before relying on it.")
  }
  if (length(o$boundary)) {
    say(sprintf("A parameter ended at the edge of its range (%s). This usually means that a group is empty in part of the %s.",
                paste(o$boundary, collapse = ", "), unit2))
  }
  if (!is.na(o$quad_error) && abs(o$quad_error) > 0.01) {
    say(sprintf("The numerical integration is not yet accurate (the log-likelihood changes by %.3f with twice as many points). Increase the number of integration points.",
                o$quad_error))
  }
  est <- stats::coef(fit)
  if (m$construct != "between") {
    rv <- est[paste0("resvar.", m$items)]
    tot <- vapply(data[m$items], stats::var, numeric(1), na.rm = TRUE)
    small <- which(rv / tot < 0.03)
    if (length(small) && m$n_cw > 1L) {
      say(sprintf("The item %s has almost no residual variance left. The groups of %s may simply reproduce the answers to this one item, which happens when an item with few answer categories is treated as continuous.",
                  paste(m$items[small], collapse = ", "), unit1))
    }
    if (m$n_cw > 1L && min(fit$classes$cw) < 0.05) {
      say(sprintf("The smallest group holds %s of the %s. Very small groups are often unstable.",
                  fmt_pct(min(fit$classes$cw)), unit1))
    }
  }
  if (!length(out)) say("No warnings for this model.", warn = FALSE)
  out
}

param_meaning <- function(name, unit1, unit2) {
  s1 <- singular(unit1)
  s2 <- singular(unit2)
  rules <- list(
    c("^int\\.(.*)$", "Intercept of \\1"),
    c("^wload\\.(.*)$", paste0("Loading of \\1, ", s1, " level")),
    c("^bload\\.(.*)$", paste0("Loading of \\1, ", s2, " level")),
    c("^resvar\\.(.*)$", "Residual variance of \\1"),
    c("^wvar\\.(.*)$", paste0("Variance of \\1 within ", unit2)),
    c("^wcov\\.(.*)\\.(.*)$", paste0("Covariance of \\1 and \\2 within ", unit2)),
    c("^wfvar$", paste0("Factor variance, ", s1, " level")),
    c("^bfvar$", paste0("Factor variance, ", s2, " level")),
    c("^wfmean\\.cw(\\d+)$", paste0("Factor mean of ", s1, " group \\1 (last group = 0)")),
    c("^bfmean\\.cbm(\\d+)$", paste0("Factor mean of ", s2, " group \\1 by level (last group = 0)")),
    c("^cw(\\d+)\\.int$", paste0("Logit of ", s1, " group \\1 against the last group")),
    c("^cw(\\d+)\\.on\\.cbp(\\d+)$", paste0("Change of that logit in ", s2, " group \\2 (by mix)")),
    c("^cbp(\\d+)\\.int$", paste0("Logit of ", s2, " group \\1 (by mix) against the last")),
    c("^cbm(\\d+)\\.int$", paste0("Logit of ", s2, " group \\1 (by level) against the last")),
    c("^cw(\\d+)\\.var$", paste0("Variance across ", unit2, " of the logit of ", s1, " group \\1")),
    c("^cw(\\d+)\\.with\\.cw(\\d+)$", "Covariance of the logits of groups \\1 and \\2")
  )
  vapply(name, function(n) {
    for (r in rules) if (grepl(r[1], n)) return(sub(r[1], r[2], n))
    n
  }, character(1), USE.NAMES = FALSE)
}

# A drawing of the model: clusters as frames, individuals as dots.
model_drawing <- function(construct, approach, n_cw, n_mix, n_level, unit1, unit2) {
  has_cw <- construct != "between"
  has_level <- construct != "within"
  parametric <- has_cw && approach == "parametric" && n_cw >= 2L
  cols <- if (!has_cw) 1L else if (parametric) 4L else n_mix
  rows <- if (has_level) n_level else 1L
  fw <- 118; fh <- 84; gx <- 22; gy <- 40
  left <- if (has_level) 150 else 2
  top <- 4
  W <- max(left + cols * (fw + gx), 430)
  H <- top + rows * (fh + gy)
  tints <- c("#ffffff", "#dfe6f1", "#bccadf", "#9db0cf")
  nodes <- list()
  put <- function(x) nodes[[length(nodes) + 1L]] <<- x
  mix_for <- function(col) {
    K <- n_cw
    if (!has_cw) return(1)
    if (K == 1L) return(1)
    if (parametric) {
      w <- seq(0.82, 0.18, length.out = cols)[col]
      return(c(w, rep((1 - w) / (K - 1L), K - 1L)))
    }
    if (cols == 1L) return(rep(1 / K, K))
    main <- (col - 1L) %% K + 1L
    p <- rep(0.3 / (K - 1L), K)
    p[main] <- 0.7
    p
  }
  for (r in seq_len(rows)) {
    y0 <- top + (r - 1L) * (fh + gy)
    if (has_level) {
      put(tags$text(x = 0, y = y0 + fh / 2 - 4, class = "dl", sprintf("%s group %d", tools::toTitleCase(singular(unit2)), r)))
      put(tags$text(x = 0, y = y0 + fh / 2 + 15, class = "ds",
                    if (rows == 1L) "one level" else c("highest level", "lower level", "lower still", "lowest level")[min(r, 4L)]))
    }
    for (cc in seq_len(cols)) {
      x0 <- left + (cc - 1L) * (fw + gx)
      put(tags$rect(x = x0, y = y0, width = fw, height = fh, rx = 9,
                    fill = if (has_level) tints[min(r, 4L)] else "#ffffff", stroke = "#17223b", `stroke-width` = 1.6))
      p <- mix_for(cc)
      n_dot <- 24L
      cnt <- round(p * n_dot)
      cnt[1L] <- n_dot - sum(cnt[-1L])
      grp <- rep(seq_along(p), cnt)
      for (i in seq_len(n_dot)) {
        cx <- x0 + 17 + ((i - 1L) %% 6L) * 17
        cy <- y0 + 17 + ((i - 1L) %/% 6L) * 17
        put(tags$circle(cx = cx, cy = cy, r = 5.6,
                        fill = if (has_cw) group_colors[grp[i]] else "#8793a8"))
      }
      if (has_cw && !parametric && cols > 1L) {
        put(tags$text(x = x0 + fw / 2, y = y0 + fh + 18, class = "ds", `text-anchor` = "middle",
                      sprintf("mix %d", cc)))
      }
    }
    if (parametric) {
      put(tags$text(x = left, y = y0 + fh + 18, class = "ds", "more of group A"))
      put(tags$text(x = left + cols * (fw + gx) - gx, y = y0 + fh + 18, class = "ds", `text-anchor` = "end",
                    "less of group A"))
    }
  }
  u2 <- tools::toTitleCase(unit2)
  mix_text <- if (!has_cw) {
    sprintf("The %s are not grouped.", unit1)
  } else if (n_cw == 1L) {
    sprintf("All %s form one group.", unit1)
  } else if (parametric) {
    sprintf("The mix of %s groups changes gradually from one %s to the next.", singular(unit1), singular(unit2))
  } else if (cols == 1L) {
    sprintf("All %s have the same mix of %s groups.", unit2, singular(unit1))
  } else {
    sprintf("%s come in %d kinds, each with its own mix of %s groups.", u2, cols, singular(unit1))
  }
  level_text <- if (has_level && rows > 1L) {
    sprintf("%s also fall into %d groups by the level of the construct (shading).", u2, rows)
  }
  svg <- tags$svg(
    class = "drawing", viewBox = sprintf("0 0 %d %d", W, H), role = "img",
    style = sprintf("max-width:%dpx", round(1.45 * W)),
    `aria-label` = "Drawing of the model",
    tags$style(HTML(".dl{font:700 14px 'Atkinson Hyperlegible',sans-serif;fill:#17223b}.ds{font:13px 'Atkinson Hyperlegible',sans-serif;fill:#46526b}")),
    nodes
  )
  tagList(p(style = "max-width:62ch", paste(c(mix_text, level_text), collapse = " ")), svg)
}

sheet <- function(df, numeric_cols = integer(0), best_row = NULL, caption = NULL, html_cols = integer(0)) {
  head <- lapply(seq_along(df), function(j) {
    tags$th(class = if (j %in% numeric_cols) "num", names(df)[j])
  })
  body <- lapply(seq_len(nrow(df)), function(i) {
    tags$tr(class = if (!is.null(best_row) && i %in% best_row) "is-best",
            lapply(seq_along(df), function(j) {
              val <- df[[j]][i]
              tags$td(class = if (j %in% numeric_cols) "num",
                      if (j %in% html_cols) HTML(as.character(val)) else as.character(val))
            }))
  })
  div(class = "scroll-x",
      tags$table(class = "sheet", if (!is.null(caption)) tags$caption(caption),
                 tags$thead(tags$tr(head)), tags$tbody(body)))
}

# ---- user interface -------------------------------------------------------

step_names <- c("Data", "Model", "Estimate", "Results", "Report")

ui <- page_fluid(
  theme = bs_theme(version = 5, bg = "#ffffff", fg = "#17223b", primary = "#17223b",
                   base_font = "Atkinson Hyperlegible, Segoe UI, Arial, sans-serif"),
  title = "mlfmm: multilevel factor mixture models",
  tags$head(tags$link(rel = "stylesheet", href = "app.css")),
  class = "p-0",
  tags$header(
    class = "app-head",
    div(class = "app-wrap",
        div(class = "brand",
            span(class = "brand-name", "mlfmm"),
            span(class = "brand-what", "Find hidden groups of individuals and of clusters with a multilevel factor mixture model")),
        uiOutput("steps"))
  ),
  tags$main(
    class = "app-main",
    div(class = "app-wrap",
        navset_hidden(
          id = "step",
          # ---- 1 Data ----
          nav_panel_hidden(
            "1",
            div(class = "panes",
                div(class = "ask",
                    h2("Bring your data"),
                    p(class = "lede", "One row per individual, one column that says which cluster the individual belongs to, and the item columns."),
                    div(class = "choice",
                        radioButtons("source", "Where are the data?", selected = "example",
                                     choiceNames = list(
                                       span(tags$b("Use example data"), tags$small("Simulated data sets for trying out the three kinds of construct.")),
                                       span(tags$b("Upload a file"), tags$small("csv, txt, dat, xlsx, sav or rds."))),
                                     choiceValues = c("example", "upload"))),
                    conditionalPanel(
                      "input.source == 'example'",
                      selectInput("example", "Example", choices = stats::setNames(names(example_data), vapply(example_data, `[[`, "", "label")))
                    ),
                    conditionalPanel(
                      "input.source == 'upload'",
                      fileInput("file", "File", accept = c(".csv", ".txt", ".dat", ".tsv", ".xlsx", ".xls", ".sav", ".rds")),
                      checkboxInput("header", "The first row holds the column names", TRUE),
                      textInput("missing", "Codes that mean \"missing\"", placeholder = "for example 9, 99, -9")
                    ),
                    selectInput("cluster", "Column that identifies the clusters", choices = character(0)),
                    selectizeInput("items", "Item columns", choices = character(0), multiple = TRUE,
                                   options = list(plugins = list("remove_button"))),
                    div(class = "row-2",
                        textInput("unit1", "The individuals are called", "students"),
                        textInput("unit2", "The clusters are called", "schools"))),
                div(class = "answer",
                    h3("Your data at a glance"),
                    uiOutput("data_facts"),
                    uiOutput("data_preview"))),
            div(class = "actions", span(), actionButton("next1", "Continue to the model", class = "btn-go"))
          ),
          # ---- 2 Model ----
          nav_panel_hidden(
            "2",
            div(class = "panes",
                div(class = "ask",
                    h2("Describe the model"),
                    p(class = "lede", "Your answers decide which models are estimated. The drawing follows your choices."),
                    div(class = "choice", uiOutput("construct_ui")),
                    conditionalPanel(
                      "input.construct != 'between'",
                      uiOutput("max_cw_ui"),
                      div(class = "choice", uiOutput("approach_ui")),
                      conditionalPanel("input.approach == 'nonparametric'", uiOutput("max_mix_ui"))
                    ),
                    conditionalPanel("input.construct != 'within'", uiOutput("max_level_ui"))),
                div(class = "answer",
                    h3("What the largest model looks like"),
                    uiOutput("drawing"),
                    uiOutput("drawing_legend"),
                    h3("Models that will be estimated"),
                    uiOutput("grid_preview"))),
            div(class = "actions",
                actionButton("back2", "Back to the data", class = "btn-plain"),
                actionButton("next2", "Continue to estimation", class = "btn-go"))
          ),
          # ---- 3 Estimate ----
          nav_panel_hidden(
            "3",
            div(class = "panes",
                div(class = "ask",
                    h2("Estimate the models"),
                    p(class = "lede", "Every model is estimated from many random starting points, because mixture models have several solutions and only the best one counts."),
                    numericInput("starts", "Random starting points per model", 100, min = 1, max = 5000, step = 10),
                    numericInput("cores", "Processor cores to use", max(1, min(4, parallel::detectCores(logical = FALSE) - 1)), min = 1,
                                 max = parallel::detectCores(), step = 1),
                    numericInput("seed", "Seed (the same seed gives the same result)", 2025, min = 1, step = 1),
                    div(class = "downloads",
                        actionButton("run", "Estimate the models", class = "btn-go"),
                        actionButton("stop", "Stop after the current model", class = "btn-plain"))),
                div(class = "answer",
                    h3("Progress"),
                    uiOutput("queue"))),
            div(class = "actions",
                actionButton("back3", "Back to the model", class = "btn-plain"),
                actionButton("next3", "See the results", class = "btn-go"))
          ),
          # ---- 4 Results ----
          nav_panel_hidden(
            "4",
            div(class = "panes wide-right",
                div(class = "ask full-row",
                    h2("Compare the models, then look inside one"),
                    div(class = "answer",
                        div(style = "display:flex; gap:24px; flex-wrap:wrap; align-items:end; justify-content:space-between",
                            div(style = "max-width:60ch", p(style = "margin:0", "Lower values of an information criterion are better. The highlighted row has the lowest value of the criterion you choose.")),
                            div(style = "min-width:260px", selectInput("criterion", "Criterion", c("BIC", "Sample-size adjusted BIC" = "SABIC", "AIC", "AIC3")))),
                        uiOutput("compare"))),
                div(class = "ask",
                    selectInput("inspect", "Model to look inside", choices = character(0)),
                    uiOutput("fit_facts"),
                    uiOutput("remarks")),
                div(class = "answer",
                    navset_tab(
                      nav_panel("Groups", uiOutput("groups_ui")),
                      nav_panel("Estimates", uiOutput("estimates")),
                      nav_panel("Clusters", uiOutput("clusters"))
                    ))),
            div(class = "actions",
                actionButton("back4", "Back to estimation", class = "btn-plain"),
                actionButton("next4", "Get the report", class = "btn-go"))
          ),
          # ---- 5 Report ----
          nav_panel_hidden(
            "5",
            div(class = "panes",
                div(class = "ask",
                    h2("Take the results with you"),
                    p(class = "lede", "The R code reproduces the model you looked at without this app. The files hold the tables and the group memberships."),
                    div(class = "downloads",
                        downloadButton("dl_compare", "Model comparison (csv)", class = "btn-plain"),
                        downloadButton("dl_estimates", "Estimates (csv)", class = "btn-plain"),
                        downloadButton("dl_individuals", "Group of every individual (csv)", class = "btn-plain"),
                        downloadButton("dl_clusters", "Group of every cluster (csv)", class = "btn-plain"),
                        downloadButton("dl_fits", "All fitted models (rds)", class = "btn-plain"))),
                div(class = "answer",
                    h3("R code"),
                    uiOutput("code"))),
            div(class = "actions", actionButton("back5", "Back to the results", class = "btn-plain"), span())
          )
        ))
  )
)

# ---- server ---------------------------------------------------------------

server <- function(input, output, session) {
  rv <- reactiveValues(step = 1L, reached = 1L, queue = NULL, fits = list(), running = FALSE,
                       stop = FALSE, settings = NULL)

  go <- function(to) {
    rv$step <- to
    rv$reached <- max(rv$reached, to)
    nav_select("step", as.character(to))
  }
  output$steps <- renderUI({
    tags$ol(class = "steps", lapply(seq_along(step_names), function(i) {
      cls <- c("step-btn action-button",
               if (i == rv$step) "is-current" else if (i < rv$step || i <= rv$reached) "is-done")
      tags$li(tags$button(
        id = paste0("goto", i), type = "button", class = paste(cls, collapse = " "),
        disabled = if (i > rv$reached) NA,
        `aria-current` = if (i == rv$step) "step",
        span(class = "bubble", i), span(step_names[i])
      ))
    }))
  })
  lapply(seq_along(step_names), function(i) {
    observeEvent(input[[paste0("goto", i)]], if (i <= rv$reached) go(i))
  })

  # ---- data ----
  raw <- reactive({
    if (input$source == "example") {
      ex <- example_data[[input$example %||% "within"]]
      list(data = ex$make(), name = "example", example = input$example %||% "within")
    } else {
      req(input$file)
      d <- tryCatch(read_upload(input$file$datapath, input$file$name, isTRUE(input$header)),
                    error = function(e) e)
      validate(need(!inherits(d, "error"), if (inherits(d, "error")) conditionMessage(d) else ""))
      list(data = d, name = input$file$name, example = NULL)
    }
  })
  observeEvent(raw(), {
    d <- raw()$data
    ex <- if (!is.null(raw()$example)) example_data[[raw()$example]]
    num <- names(d)[vapply(d, is.numeric, logical(1))]
    updateSelectInput(session, "cluster", choices = names(d), selected = if (!is.null(ex)) ex$cluster else names(d)[1])
    updateSelectizeInput(session, "items", choices = num, selected = if (!is.null(ex)) ex$items else character(0))
    if (!is.null(ex)) {
      updateTextInput(session, "unit2", value = if (ex$cluster == "classroom") "classrooms" else "schools")
    }
  })
  unit1 <- reactive(trimws(input$unit1) %||% "individuals")
  unit2 <- reactive(trimws(input$unit2) %||% "clusters")

  dataset <- reactive({
    d <- raw()$data
    codes <- suppressWarnings(as.numeric(strsplit(input$missing %||% "", "[,; ]+")[[1]]))
    codes <- codes[!is.na(codes)]
    items <- intersect(input$items, names(d))
    if (length(codes)) for (v in items) d[[v]][d[[v]] %in% codes] <- NA
    d
  })
  data_ok <- reactive({
    d <- dataset()
    length(input$items) >= 2L && !is.null(input$cluster) && input$cluster %in% names(d) &&
      !(input$cluster %in% input$items) && length(unique(d[[input$cluster]])) >= 2L
  })

  output$data_facts <- renderUI({
    d <- dataset()
    if (!isTruthy(input$cluster) || !(input$cluster %in% names(d))) {
      return(p(class = "empty", "Choose the column that identifies the clusters."))
    }
    sizes <- table(d[[input$cluster]])
    items <- intersect(input$items, names(d))
    miss <- if (length(items)) mean(is.na(d[items])) else NA
    tagList(
      tags$dl(class = "facts",
              tags$dt(tools::toTitleCase(unit1())), tags$dd(fmt_int(nrow(d))),
              tags$dt(tools::toTitleCase(unit2())), tags$dd(fmt_int(length(sizes))),
              tags$dt(sprintf("%s per %s", tools::toTitleCase(unit1()), singular(unit2()))),
              tags$dd(if (min(sizes) == max(sizes)) {
                as.character(min(sizes))
              } else {
                sprintf("%d to %d (average %.1f)", min(sizes), max(sizes), mean(sizes))
              }),
              tags$dt("Items chosen"), tags$dd(length(items)),
              tags$dt("Missing answers"), tags$dd(if (is.na(miss)) "" else fmt_pct(miss))),
      if (length(items) < 2L) {
        div(class = "note", p("Choose at least two item columns. Three or more are needed for a factor model to be identified."))
      } else if (length(items) == 2L) {
        div(class = "note warn", p("With two items a factor model is not identified. Add a third item if you can."))
      },
      if (input$cluster %in% input$items) {
        div(class = "note warn", p("The cluster column cannot also be an item."))
      }
    )
  })
  output$data_preview <- renderUI({
    d <- dataset()
    cols <- intersect(c(input$cluster, input$items), names(d))
    if (!length(cols)) cols <- names(d)[seq_len(min(6L, ncol(d)))]
    show <- utils::head(d[cols], 8L)
    show[] <- lapply(show, function(x) if (is.numeric(x)) ifelse(is.na(x), "missing", format(round(x, 2), nsmall = 0)) else as.character(x))
    tagList(h3("First rows"), sheet(show, numeric_cols = which(vapply(d[cols], is.numeric, logical(1)))))
  })
  observeEvent(input$next1, {
    if (!data_ok()) {
      showNotification("Choose the cluster column and at least two item columns first.", type = "warning")
    } else {
      go(2L)
    }
  })

  # ---- model ----
  output$construct_ui <- renderUI({
    u1 <- unit1(); u2 <- unit2()
    ex <- if (!is.null(isolate(raw()$example))) example_data[[isolate(raw()$example)]]$construct else "within"
    radioButtons("construct", "Whose property do the items measure?", selected = isolate(input$construct) %||% ex,
                 choiceNames = list(
                   span(tags$b(sprintf("The %s", u1)),
                        tags$small(sprintf("For example self-efficacy. The %s fall into groups; the %s differ only in their mix of groups.", u1, u2))),
                   span(tags$b(sprintf("The %s", u2)),
                        tags$small(sprintf("For example the quality of teaching, rated by the %s. The %s fall into groups.", u1, u2))),
                   span(tags$b("Both"),
                        tags$small(sprintf("For example bullying: a %s is bullied more or less, and a %s has a climate. Groups at both levels.", singular(u1), singular(u2))))),
                 choiceValues = c("within", "between", "both"))
  })
  observeEvent(raw(), {
    ex <- raw()$example
    if (!is.null(ex)) updateRadioButtons(session, "construct", selected = example_data[[ex]]$construct)
  })
  # with a construct at both levels the clusters are grouped by level first;
  # grouping them by mix as well multiplies the number of models
  observeEvent(input$construct, {
    updateSelectInput(session, "max_mix", selected = if (input$construct == "both") 1 else 2)
  }, ignoreInit = TRUE)
  output$max_cw_ui <- renderUI({
    selectInput("max_cw", sprintf("Try up to how many groups of %s?", unit1()), choices = 1:5, selected = isolate(input$max_cw) %||% 3)
  })
  output$approach_ui <- renderUI({
    u2 <- unit2()
    radioButtons("approach", sprintf("How do the %s differ in their mix of groups?", u2),
                 selected = isolate(input$approach) %||% "nonparametric",
                 choiceNames = list(
                   span(tags$b(sprintf("The %s fall into groups too", u2)),
                        tags$small("Nonparametric approach: a few kinds of cluster, each with its own mix.")),
                   span(tags$b("The mix varies continuously"),
                        tags$small("Parametric approach: every cluster has its own mix, normally distributed on the logit scale."))),
                 choiceValues = c("nonparametric", "parametric"))
  })
  output$max_mix_ui <- renderUI({
    selectInput("max_mix", sprintf("Try up to how many groups of %s (by mix)?", unit2()), choices = 1:4, selected = isolate(input$max_mix) %||% 2)
  })
  output$max_level_ui <- renderUI({
    selectInput("max_level", sprintf("Try up to how many groups of %s (by level of the construct)?", unit2()), choices = 1:4,
                selected = isolate(input$max_level) %||% 2)
  })
  outputOptions(output, "max_cw_ui", suspendWhenHidden = FALSE)
  outputOptions(output, "approach_ui", suspendWhenHidden = FALSE)
  outputOptions(output, "max_mix_ui", suspendWhenHidden = FALSE)
  outputOptions(output, "max_level_ui", suspendWhenHidden = FALSE)
  outputOptions(output, "construct_ui", suspendWhenHidden = FALSE)

  spec <- reactive({
    list(construct = input$construct %||% "within", approach = input$approach %||% "nonparametric",
         max_cw = as.integer(input$max_cw %||% 3), max_mix = as.integer(input$max_mix %||% 2),
         max_level = as.integer(input$max_level %||% 2))
  })
  grid <- reactive({
    s <- spec()
    g <- model_grid(s$construct, s$approach, s$max_cw, s$max_mix, s$max_level)
    g$label <- vapply(seq_len(nrow(g)), function(i) model_name(g[i, ], s$construct, unit1(), unit2()), "")
    g
  })
  output$drawing <- renderUI({
    s <- spec()
    model_drawing(s$construct, s$approach, s$max_cw, s$max_mix, s$max_level, unit1(), unit2())
  })
  output$drawing_legend <- renderUI({
    s <- spec()
    parts <- list()
    if (s$construct != "between") {
      parts <- lapply(seq_len(s$max_cw), function(k) {
        span(tags$i(style = paste0("background:", group_colors[k])), sprintf("%s group %s", singular(unit1()), group_letters[k]))
      })
    } else {
      parts <- list(span(tags$i(style = "background:#8793a8"), sprintf("a %s", singular(unit1()))))
    }
    parts[[length(parts) + 1L]] <- span(tags$i(class = "frame"), sprintf("a %s; the drawing is an illustration, not a result", singular(unit2())))
    div(class = "legend", parts)
  })
  output$grid_preview <- renderUI({
    g <- grid()
    tagList(
      sheet(data.frame(Model = g$label, stringsAsFactors = FALSE)),
      p(style = "margin-top:12px; color:#46526b",
        sprintf("%d %s. Comparing them shows how many groups the data support.", nrow(g), if (nrow(g) == 1L) "model" else "models"))
    )
  })
  observeEvent(input$back2, go(1L))
  observeEvent(input$next2, go(3L))

  # ---- estimation ----
  observeEvent(input$run, {
    if (!data_ok()) {
      showNotification("The data step is not complete.", type = "warning")
      return()
    }
    g <- grid()
    s <- spec()
    rv$settings <- list(construct = s$construct, items = input$items, cluster = input$cluster,
                        starts = as.integer(input$starts %||% 100), cores = as.integer(input$cores %||% 1),
                        seed = as.integer(input$seed %||% 2025), data = dataset(), unit1 = unit1(), unit2 = unit2(),
                        source = raw()$name)
    rv$queue <- data.frame(g, status = "waiting", logLik = NA_real_, npar = NA_integer_, seconds = NA_real_,
                           message = "", stringsAsFactors = FALSE)
    rv$fits <- vector("list", nrow(g))
    rv$stop <- FALSE
    rv$running <- TRUE
  })
  observeEvent(input$stop, {
    if (isTRUE(rv$running)) rv$stop <- TRUE
  })
  # One model per cycle, so that the progress table is redrawn in between.
  observe({
    if (!isTRUE(rv$running)) return()
    invalidateLater(200)
    isolate({
      q <- rv$queue
      i <- which(q$status == "running")[1L]
      if (is.na(i)) {
        # first cycle: announce the next model, so that the table shows it
        i <- which(q$status == "waiting")[1L]
        if (is.na(i) || isTRUE(rv$stop)) {
          rv$running <- FALSE
        } else {
          rv$queue$status[i] <- "running"
        }
      } else {
      st <- rv$settings
      warned <- character(0)
      t0 <- proc.time()[["elapsed"]]
      fit <- tryCatch(
        withCallingHandlers(
          mlfmm(st$data, st$items, st$cluster, construct = st$construct, n_cw = q$n_cw[i],
                n_cb_mean = q$n_cb_mean[i], n_cb_prop = q$n_cb_prop[i], approach = q$approach[i],
                starts = if (q$n_cw[i] == 1L && q$n_cb_mean[i] == 1L && q$n_cb_prop[i] == 1L) 1L else st$starts,
                cores = st$cores, seed = st$seed),
          warning = function(w) {
            warned <<- c(warned, conditionMessage(w))
            invokeRestart("muffleWarning")
          },
          message = function(m) invokeRestart("muffleMessage")
        ),
        error = function(e) e
      )
      rv$queue$seconds[i] <- proc.time()[["elapsed"]] - t0
      if (inherits(fit, "error")) {
        rv$queue$status[i] <- "failed"
        rv$queue$message[i] <- conditionMessage(fit)
      } else {
        rv$fits[[i]] <- fit
        rv$queue$status[i] <- "done"
        rv$queue$logLik[i] <- fit$logLik
        rv$queue$npar[i] <- fit$npar
        rv$queue$message[i] <- paste(warned, collapse = " ")
      }
      }
    })
  })
  output$queue <- renderUI({
    q <- rv$queue
    if (is.null(q)) {
      g <- grid()
      return(tagList(
        p(class = "empty", sprintf("%d %s waiting. Nothing has been estimated yet.", nrow(g), if (nrow(g) == 1L) "model is" else "models are")),
        sheet(data.frame(Model = g$label, stringsAsFactors = FALSE))
      ))
    }
    word <- c(waiting = "waiting", running = "estimating", done = "done", failed = "failed")
    cls <- c(waiting = "wait", running = "run", done = "done", failed = "fail")
    df <- data.frame(
      Model = q$label,
      Status = sprintf("<span class='tag %s'>%s</span>", cls[q$status], word[q$status]),
      `Log-likelihood` = fmt(q$logLik), `Par.` = ifelse(is.na(q$npar), "", q$npar),
      Seconds = ifelse(is.na(q$seconds), "", formatC(q$seconds, format = "f", digits = 1)),
      check.names = FALSE, stringsAsFactors = FALSE
    )
    done <- sum(q$status %in% c("done", "failed"))
    tagList(
      p(sprintf("%d of %d models estimated%s", done, nrow(q),
                if (isTRUE(rv$running)) "; the app is busy until the current model is finished." else ".")),
      div(class = "queue", sheet(df, numeric_cols = 3:5, html_cols = 2L)),
      if (any(q$status == "failed")) {
        div(class = "note warn", p(paste("A model could not be estimated:", paste(unique(q$message[q$status == "failed"]), collapse = " "))))
      }
    )
  })
  observeEvent(input$back3, go(2L))
  observeEvent(input$next3, {
    if (!length(done_ids())) {
      showNotification("Estimate the models first.", type = "warning")
    } else {
      go(4L)
    }
  })

  # ---- results ----
  done_ids <- reactive({
    q <- rv$queue
    if (is.null(q)) integer(0) else which(q$status == "done")
  })
  comparison <- reactive({
    ids <- done_ids()
    req(length(ids) > 0L)
    tab <- mlfmm_compare(rv$fits[ids])
    tab$label <- rv$queue$label[ids]
    tab$id <- ids
    tab
  })
  best_id <- reactive({
    tab <- comparison()
    tab$id[which.min(tab[[input$criterion %||% "BIC"]])]
  })
  observe({
    tab <- comparison()
    updateSelectInput(session, "inspect", choices = stats::setNames(tab$id, tab$label), selected = best_id())
  })
  output$compare <- renderUI({
    tab <- comparison()
    crit <- input$criterion %||% "BIC"
    best <- which.min(tab[[crit]])
    cell <- function(col) {
      v <- fmt(tab[[col]], 1)
      if (col == crit) v[best] <- sprintf("<span class='best-val'>%s</span>", v[best])
      v
    }
    flags <- vapply(tab$id, function(i) {
      f <- rv$fits[[i]]
      o <- f$optim
      x <- c(if (!isTRUE(o$converged)) "not settled",
             if (o$final_starts > 1L && o$n_replicated < 2L && is.null(o$reference)) "reached once",
             if (length(o$boundary)) "at an edge",
             if (!is.na(o$quad_error) && abs(o$quad_error) > 0.01) "integration")
      if (length(x)) paste(x, collapse = ", ") else ""
    }, "")
    df <- data.frame(
      Model = tab$label, `Par.` = tab$npar, `Log-lik.` = fmt(tab$logLik, 1),
      AIC = cell("AIC"), AIC3 = cell("AIC3"), BIC = cell("BIC"), `Adj. BIC` = cell("SABIC"),
      Entropy = fmt(tab$entropy, 2),
      Smallest = fmt_pct(pmin(tab$min_cw, tab$min_cb, na.rm = TRUE)),
      Reached = tab$replicated, Check = flags,
      check.names = FALSE, stringsAsFactors = FALSE
    )
    div(class = "compare",
        sheet(df, numeric_cols = 2:10, best_row = best, html_cols = 4:7,
              caption = "Par.: number of parameters. Smallest: share of the smallest group. Reached: how many of the final starting points arrived at the best solution. Check: see the remarks for that model."))
  })
  current <- reactive({
    id <- as.integer(input$inspect)
    req(length(id) == 1L, !is.na(id), id <= length(rv$fits), !is.null(rv$fits[[id]]))
    rv$fits[[id]]
  })
  output$fit_facts <- renderUI({
    f <- current()
    e <- f$entropy
    tags$dl(class = "facts",
            tags$dt("Log-likelihood"), tags$dd(fmt(f$logLik, 2)),
            tags$dt("Parameters"), tags$dd(f$npar),
            tags$dt("BIC"), tags$dd(fmt(f$ic[["BIC"]], 1)),
            tags$dt("Entropy"), tags$dd(if (is.na(e[["overall"]])) "one group only" else fmt(e[["overall"]], 2)),
            tags$dt("Time"), tags$dd(sprintf("%.1f seconds", f$time)))
  })
  output$remarks <- renderUI({
    st <- rv$settings
    req(st)
    lapply(fit_remarks(current(), st$data, st$unit1, st$unit2), function(r) {
      div(class = paste("note", if (r$warn) "warn"), p(r$text))
    })
  })
  output$groups_ui <- renderUI({
    f <- current()
    st <- rv$settings
    m <- f$model
    cl <- f$classes
    blocks <- list()
    if (m$construct != "between" && m$n_cw > 1L) {
      fm <- c(stats::coef(f)[paste0("wfmean.cw", seq_len(m$n_cw - 1L))], 0)
      df <- data.frame(Group = paste(tools::toTitleCase(singular(st$unit1)), "group", group_letters[seq_len(m$n_cw)]),
                       Share = fmt_pct(cl$cw), `Factor mean` = fmt(fm, 2), check.names = FALSE)
      blocks <- c(blocks, list(h3(sprintf("Item means of the groups of %s", st$unit1)),
                               plotOutput("plot_cw", height = "320px"), sheet(df, numeric_cols = 2:3)))
    }
    if (!is.null(cl$cb_prop) && m$n_cb_prop > 1L) {
      mix <- t(cl$cw_given_cb_prop)
      df <- data.frame(Group = sprintf("%s group %d by mix", tools::toTitleCase(singular(st$unit2)), seq_len(m$n_cb_prop)),
                       Share = fmt_pct(cl$cb_prop), stringsAsFactors = FALSE, check.names = FALSE)
      for (k in seq_len(m$n_cw)) df[[paste("Group", group_letters[k])]] <- fmt_pct(mix[, k])
      blocks <- c(blocks, list(h3(sprintf("Kinds of %s and their mix of groups", st$unit2)),
                               sheet(df, numeric_cols = 2:ncol(df))))
    }
    if (m$construct != "within" && m$n_cb_mean > 1L) {
      fm <- c(stats::coef(f)[paste0("bfmean.cbm", seq_len(m$n_cb_mean - 1L))], 0)
      df <- data.frame(Group = sprintf("%s group %s by level", tools::toTitleCase(singular(st$unit2)), group_letters[seq_len(m$n_cb_mean)]),
                       Share = fmt_pct(cl$cb_mean), `Factor mean` = fmt(fm, 2), check.names = FALSE)
      blocks <- c(blocks, list(h3(sprintf("Item means of the groups of %s (by level of the construct)", st$unit2)),
                               plotOutput("plot_cbm", height = "320px"), sheet(df, numeric_cols = 2:3)))
    }
    if (!length(blocks)) {
      blocks <- list(p(class = "empty", "This model has one group at every level, so there is nothing to compare. It serves as the baseline for the other models."))
    }
    tagList(blocks)
  })
  # vertical range of the profile plots: the group means with some air,
  # inside the range of the answers
  item_range <- reactive({
    st <- rv$settings
    pm <- profile_means(current())
    r <- range(unlist(pm))
    pad <- max(0.35 * diff(r), 0.4)
    lim <- range(unlist(lapply(st$data[st$items], range, na.rm = TRUE)))
    c(max(r[1] - pad, lim[1] - 0.1), min(r[2] + pad, lim[2] + 0.1))
  })
  output$plot_cw <- renderPlot({
    f <- current()
    st <- rv$settings
    draw_profiles(profile_means(f)$cw, f$classes$cw, item_range(), tools::toTitleCase(singular(st$unit1)))
  }, res = 96)
  output$plot_cbm <- renderPlot({
    f <- current()
    st <- rv$settings
    draw_profiles(profile_means(f)$cbm, f$classes$cb_mean, item_range(), tools::toTitleCase(singular(st$unit2)))
  }, res = 96)
  estimates_table <- reactive({
    f <- current()
    st <- rv$settings
    tab <- summary(f)$table
    data.frame(Parameter = rownames(tab), Meaning = param_meaning(rownames(tab), st$unit1, st$unit2),
               Estimate = tab$Estimate, SE = tab$SE, z = tab$z, p = tab$p, stringsAsFactors = FALSE)
  })
  output$estimates <- renderUI({
    tab <- estimates_table()
    df <- data.frame(Parameter = tab$Parameter, Meaning = tab$Meaning, Estimate = fmt(tab$Estimate),
                     SE = fmt(tab$SE), z = fmt(tab$z, 2),
                     p = ifelse(is.na(tab$p), "", ifelse(tab$p < 0.001, "< .001", sub("^0", "", formatC(tab$p, format = "f", digits = 3)))),
                     check.names = FALSE, stringsAsFactors = FALSE)
    div(class = "estimates",
        sheet(df, numeric_cols = 3:6,
              caption = "SE: standard error. The standard errors are robust: the clusters are treated as the independent units."))
  })
  cluster_table <- reactive({
    f <- current()
    st <- rv$settings
    sizes <- as.vector(table(factor(st$data[[st$cluster]][f$rows], levels = f$cluster_ids)))
    out <- data.frame(cluster = f$cluster_ids, size = sizes, stringsAsFactors = FALSE)
    names(out)[1] <- st$cluster
    if (!is.null(f$posterior$cb_prop) && f$model$n_cb_prop > 1L) {
      out$group_by_mix <- f$cb_prop_class
      out$probability_mix <- apply(f$posterior$cb_prop, 1, max)
    }
    if (!is.null(f$posterior$cb_mean) && f$model$n_cb_mean > 1L) {
      out$group_by_level <- group_letters[f$cb_mean_class]
      out$probability_level <- apply(f$posterior$cb_mean, 1, max)
    }
    if (!is.null(f$posterior$cw) && f$model$n_cw > 1L) {
      share <- rowsum(f$posterior$cw, factor(st$data[[st$cluster]][f$rows], levels = f$cluster_ids)) / sizes
      for (k in seq_len(ncol(share))) out[[paste0("share_group_", group_letters[k])]] <- share[, k]
    }
    out
  })
  output$clusters <- renderUI({
    tab <- cluster_table()
    if (ncol(tab) == 2L) return(p(class = "empty", "This model does not group the clusters."))
    show <- utils::head(tab, 12L)
    num <- which(vapply(show, is.numeric, logical(1)))
    show[] <- lapply(show, function(x) if (is.double(x)) fmt(x, 2) else as.character(x))
    heads <- c(size = "Size", group_by_mix = "Group by mix", probability_mix = "Prob. (mix)",
               group_by_level = "Group by level", probability_level = "Prob. (level)")
    known <- names(show) %in% names(heads)
    names(show)[known] <- heads[names(show)[known]]
    names(show) <- sub("^share_group_", "Share of ", names(show))
    st <- rv$settings
    notes <- c(sprintf("First 12 of %d %s; the report step has the full table.", nrow(tab), st$unit2),
               if (any(grepl("^Prob", names(show)))) "Prob.: probability of the most likely group.",
               if (any(grepl("^Share of", names(show)))) {
                 sprintf("Share of A, B, ...: expected share of the %s of a %s in that group.",
                         st$unit1, singular(st$unit2))
               })
    div(class = "clusters", sheet(show, numeric_cols = num, caption = paste(notes, collapse = " ")))
  })
  observeEvent(input$back4, go(3L))
  observeEvent(input$next4, go(5L))

  # ---- report ----
  code_text <- reactive({
    f <- current()
    st <- rv$settings
    m <- f$model
    vec <- function(x) paste0("c(", paste(sprintf("\"%s\"", x), collapse = ", "), ")")
    read <- if (identical(st$source, "example")) {
      "# the example data of the app are simulated; put your own data frame here\ndat <- ..."
    } else {
      sprintf("# adapt this line to where and how your file is stored\ndat <- read.csv(\"%s\")", st$source)
    }
    args <- c(sprintf("items = %s", vec(m$items)), sprintf("cluster = \"%s\"", m$cluster),
              sprintf("construct = \"%s\"", m$construct),
              if (m$construct != "between") sprintf("n_cw = %d", m$n_cw),
              if (m$construct != "within") sprintf("n_cb_mean = %d", m$n_cb_mean),
              if (m$construct != "between" && m$approach == "nonparametric") sprintf("n_cb_prop = %d", m$n_cb_prop),
              if (m$approach == "parametric") "approach = \"parametric\"",
              sprintf("starts = %d", st$starts), sprintf("seed = %d", st$seed),
              if (st$cores > 1L) sprintf("cores = %d", st$cores))
    paste0("library(mlfmm)\n\n", read, "\n\nfit <- mlfmm(\n  dat,\n  ",
           paste(args, collapse = ",\n  "), "\n)\n\nsummary(fit)        # estimates and standard errors\nfit$classes         # group proportions\nhead(fit$posterior$",
           if (m$construct == "between") "cb_mean" else "cw", ")  # group probabilities")
  })
  output$code <- renderUI(tags$pre(class = "code", code_text()))
  output$dl_compare <- downloadHandler("mlfmm_model_comparison.csv", function(file) {
    tab <- comparison()
    utils::write.csv(tab[c("label", "npar", "logLik", "AIC", "AIC3", "BIC", "SABIC", "BIC_NC", "SABIC_NC",
                           "entropy", "min_cw", "min_cb", "replicated")], file, row.names = FALSE)
  })
  output$dl_estimates <- downloadHandler("mlfmm_estimates.csv", function(file) {
    utils::write.csv(estimates_table(), file, row.names = FALSE)
  })
  output$dl_individuals <- downloadHandler("mlfmm_individuals.csv", function(file) {
    f <- current()
    st <- rv$settings
    out <- data.frame(row = f$rows, cluster = st$data[[st$cluster]][f$rows])
    names(out)[2] <- st$cluster
    if (!is.null(f$posterior$cw)) {
      out$group <- group_letters[f$cw_class]
      P <- f$posterior$cw
      colnames(P) <- paste0("probability_", group_letters[seq_len(ncol(P))])
      out <- cbind(out, P)
    }
    utils::write.csv(out, file, row.names = FALSE)
  })
  output$dl_clusters <- downloadHandler("mlfmm_clusters.csv", function(file) {
    utils::write.csv(cluster_table(), file, row.names = FALSE)
  })
  output$dl_fits <- downloadHandler("mlfmm_fits.rds", function(file) {
    ids <- done_ids()
    saveRDS(stats::setNames(rv$fits[ids], rv$queue$label[ids]), file)
  })
  observeEvent(input$back5, go(4L))
}

shinyApp(ui, server)
