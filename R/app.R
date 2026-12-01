#' Start the mlfmm app
#'
#' Opens an application in the web browser that leads through an analysis in
#' five steps: choosing the data, describing the model, estimating a set of
#' models with different numbers of latent classes, comparing them and looking
#' inside one, and saving the results together with the R code that
#' reproduces them. The app runs on the local computer; no data leave it.
#'
#' The app needs the packages \pkg{shiny} and \pkg{bslib}. Reading Excel and
#' SPSS files additionally needs \pkg{readxl} and \pkg{haven}.
#'
#' @param ... Arguments passed to [shiny::runApp()], for example `port` or
#'   `launch.browser`.
#' @return Called for its side effect; returns the value of
#'   [shiny::runApp()] invisibly.
#' @examples
#' if (interactive()) {
#'   mlfmm_app()
#' }
#' @export
mlfmm_app <- function(...) {
  missing_pkg <- c("shiny", "bslib")
  missing_pkg <- missing_pkg[!vapply(missing_pkg, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkg)) {
    stop("The app needs the package(s) ", paste(missing_pkg, collapse = " and "),
         ". Install them with install.packages().", call. = FALSE)
  }
  app_dir <- system.file("shiny", "mlfmm", package = "mlfmm")
  if (!nzchar(app_dir)) stop("The app files were not found; reinstall mlfmm.", call. = FALSE)
  invisible(shiny::runApp(app_dir, ...))
}
