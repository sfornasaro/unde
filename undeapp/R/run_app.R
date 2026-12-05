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
#' @param launcher Desktop-shortcut mode, used by the shortcut of
#'   \code{\link{create_shortcut}}: R stops a few seconds after the last browser tab of the
#'   application is closed, and if the application is already running it is reopened in
#'   the browser instead of being started again.
#' @param window How the browser opens the application: \code{"app"} (default) in its own
#'   window (an app window without tabs or address bar with Chrome, Edge, Chromium or Brave;
#'   a new window with Firefox or Safari), or \code{"tab"} in a new tab of the default
#'   browser.
#' @param ... Further arguments passed to \code{shiny::runApp}.
#' @export
run_app <- function(lang = c("en", "it"), launch.browser = TRUE, port = NULL, project = NULL,
                    launcher = FALSE, window = c("app", "tab"), ...) {
  lang <- match.arg(lang)
  window <- match.arg(window)
  if (!is.null(project)) project <- normalizePath(project, mustWork = TRUE)
  if (isTRUE(launcher)) {
    state <- launcher_state_file()
    running <- launcher_running_port(state)
    if (!is.null(running)) {
      open_app_window(sprintf("http://127.0.0.1:%d", running), window)
      return(invisible(NULL))
    }
    port <- port %||% httpuv::randomPort()
    writeLines(as.character(port), state)
    on.exit(unlink(state), add = TRUE)
    launcher_reset()
  }
  old <- options(undeapp.lang = lang, shiny.maxRequestSize = 200 * 1024^2, undeapp.project = project,
                 undeapp.launcher = isTRUE(launcher))
  on.exit(options(old), add = TRUE)
  if (isTRUE(launch.browser)) launch.browser <- function(url) open_app_window(url, window)
  app <- shinyApp(ui = app_ui(), server = app_server)
  res <- runApp(app, launch.browser = launch.browser, port = port %||% getOption("shiny.port"), ...)
  invisible(res)
}
