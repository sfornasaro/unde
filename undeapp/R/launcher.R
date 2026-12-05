# ------------------------------------------------------------------------------
# Launcher mode (desktop shortcut): one running instance per user, and R stops when
# the last browser tab of the application has been closed for a few seconds (the delay
# lets a page reload reconnect without stopping the application).
# ------------------------------------------------------------------------------

.launcher <- new.env(parent = emptyenv())
.launcher$sessions <- 0L

launcher_reset <- function() .launcher$sessions <- 0L

launcher_state_file <- function() {
  d <- tools::R_user_dir("undeapp", "cache")
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  file.path(d, "running-port.txt")
}

# port of a running instance, or NULL (a stale state file is removed)
launcher_running_port <- function(state) {
  if (!file.exists(state)) return(NULL)
  port <- suppressWarnings(as.integer(readLines(state, n = 1L, warn = FALSE)))
  if (length(port) == 1L && !is.na(port) && port_in_use(port)) return(port)
  unlink(state)
  NULL
}

port_in_use <- function(port, host = "127.0.0.1") {
  con <- tryCatch(suppressWarnings(socketConnection(host, port, open = "r+", blocking = TRUE,
                                                    timeout = 1)),
                  error = function(e) NULL)
  if (is.null(con)) return(FALSE)
  close(con)
  TRUE
}

# called at the start of every session of the server in launcher mode
launcher_session <- function(session, delay = getOption("undeapp.close_delay", 8)) {
  .launcher$sessions <- .launcher$sessions + 1L
  session$onSessionEnded(function() {
    .launcher$sessions <- max(0L, .launcher$sessions - 1L)
    later::later(function() if (.launcher$sessions == 0L) shiny::stopApp("closed"), delay = delay)
  })
  invisible(NULL)
}

# ---- opening the application in its own browser window -----------------------
# A Chromium-based browser (Chrome, Edge, Chromium, Brave) opens it as an app window
# (own window, no tabs or address bar); otherwise Firefox opens a new window, then Safari
# (macOS); the default browser (new tab) is the last resort.

app_browser_candidates <- function(os = .sc_os()) {
  cand <- getOption("undeapp.browser_candidates")          # for the tests only
  if (!is.null(cand)) return(cand)
  chromium <- function(path) list(path = path, args = function(url)
    c(paste0("--app=", url), "--new-window", "--window-size=1400,900"))
  firefox <- function(path) list(path = path, args = function(url) c("--new-window", url))
  if (os == "macos") {
    apps <- c(file.path(c("/Applications", path.expand("~/Applications")), "Google Chrome.app/Contents/MacOS/Google Chrome"),
              file.path(c("/Applications", path.expand("~/Applications")), "Microsoft Edge.app/Contents/MacOS/Microsoft Edge"),
              "/Applications/Chromium.app/Contents/MacOS/Chromium",
              "/Applications/Brave Browser.app/Contents/MacOS/Brave Browser")
    c(lapply(apps, chromium),
      list(firefox("/Applications/Firefox.app/Contents/MacOS/firefox"),
           list(path = "/usr/bin/osascript", args = function(url)
             c("-e", shQuote(sprintf('tell application "Safari" to make new document with properties {URL:"%s"}', url)),
               "-e", shQuote('tell application "Safari" to activate')),
             requires = "/Applications/Safari.app")))
  } else if (os == "windows") {
    pf <- unique(Sys.getenv(c("ProgramFiles", "ProgramFiles(x86)", "LOCALAPPDATA"), unset = NA))
    pf <- pf[!is.na(pf) & nzchar(pf)]
    c(lapply(file.path(pf, "Google/Chrome/Application/chrome.exe"), chromium),
      lapply(file.path(pf, "Microsoft/Edge/Application/msedge.exe"), chromium),
      lapply(file.path(pf, "BraveSoftware/Brave-Browser/Application/brave.exe"), chromium),
      lapply(file.path(pf, "Mozilla Firefox/firefox.exe"), firefox))
  } else {
    w <- function(x) unname(Sys.which(x))
    c(lapply(w(c("google-chrome", "google-chrome-stable", "chromium", "chromium-browser",
                 "microsoft-edge", "brave-browser")), chromium),
      list(firefox(w("firefox"))))
  }
}

find_app_browser <- function(os = .sc_os()) {
  for (b in app_browser_candidates(os)) {
    ok <- nzchar(b$path) && file.exists(b$path) && (is.null(b$requires) || file.exists(b$requires))
    if (ok) return(b)
  }
  NULL
}

open_app_window <- function(url, window = "app") {
  b <- if (window == "app") find_app_browser() else NULL
  if (is.null(b)) return(invisible(utils::browseURL(url)))
  st <- tryCatch(system2(b$path, b$args(url), wait = FALSE, stdout = FALSE, stderr = FALSE),
                 error = function(e) 1L)
  if (!identical(as.integer(st), 0L)) utils::browseURL(url)
  invisible(b$path)
}
