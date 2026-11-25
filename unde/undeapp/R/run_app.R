#' Run the application
#'
#' Starts the source apportionment application locally (no internet connection needed).
#' The red "Quit" button (top right, all tabs) closes the application and its browser tab.
#'
#' @param lang Interface language: \code{"en"} (English, default) or \code{"it"} (Italian).
#' @param launch.browser Open the default web browser.
#' @param port Port (default: a random free port).
#' @param project Optional path of a project file (.rds, saved from the "Export and project"
#'   tab) to open at start.
#' @param ... Further arguments passed to \code{shiny::runApp}.
#' @export
run_app <- function(lang = c("en", "it"), launch.browser = TRUE, port = NULL, project = NULL, ...) {
  lang <- match.arg(lang)
  if (!is.null(project)) project <- normalizePath(project, mustWork = TRUE)
  old <- options(undeapp.lang = lang, shiny.maxRequestSize = 200 * 1024^2, undeapp.project = project)
  on.exit(options(old), add = TRUE)
  app <- shinyApp(ui = app_ui(), server = app_server)
  res <- runApp(app, launch.browser = launch.browser, port = port %||% getOption("shiny.port"), ...)
  invisible(res)
}
