# ------------------------------------------------------------------------------
# Desktop shortcut: an icon that starts the application with a double click
# (macOS: an .app in ~/Applications and on the Desktop; Linux: a .desktop entry in the
# application menu and on the Desktop; Windows: a shortcut on the Desktop and in the
# Start menu). The shortcut runs run_app(launcher = TRUE): R stops when the last
# browser tab of the application is closed, and a second double click reopens the
# running application instead of starting another one.
# ------------------------------------------------------------------------------

#' Create a desktop shortcut for the application
#'
#' Creates an icon that starts the application with a double click, with the unde logo:
#' on macOS an application \code{unde.app} in \file{~/Applications} (with a link on the
#' Desktop), on Linux an entry in the application menu (\file{~/.local/share/applications})
#' and on the Desktop, on Windows a shortcut on the Desktop and in the Start menu.
#' The shortcut uses the R installation that runs this function. The application opens in
#' the default browser; R stops a few seconds after its last browser tab is closed, and a
#' second double click while it is open brings back the running application.
#' On macOS the application can also be added to the Dock (\code{where} includes
#' \code{"dock"}); while it runs, its window belongs to the browser, so the Dock shows the
#' browser as the running application. On Windows and Linux an icon is pinned to the taskbar
#' by hand (right click on the shortcut).
#'
#' @param lang Interface language: \code{"en"} (default) or \code{"it"}.
#' @param project Optional project file (.rds) to open at every start.
#' @param where Where to place the shortcut: \code{"desktop"}, \code{"menu"} (application
#'   menu, ~/Applications or Start menu), \code{"dock"} (macOS only: the Dock) or more than
#'   one of them; default \code{c("desktop", "menu")}.
#' @param name Name of the shortcut (default \code{"unde"}).
#' @param window \code{"app"} (default): the application opens in its own browser window;
#'   \code{"tab"}: in a new tab of the default browser (see \code{\link{run_app}}).
#' @return The paths of the created files, invisibly.
#' @seealso \code{\link{remove_shortcut}}, \code{\link{run_app}}
#' @examples
#' \dontrun{
#' create_shortcut()               # English interface
#' create_shortcut(lang = "it")    # Italian interface
#' create_shortcut(where = c("desktop", "menu", "dock"))   # macOS: also in the Dock
#' }
#' @export
create_shortcut <- function(lang = c("en", "it"), project = NULL,
                            where = c("desktop", "menu"), name = "unde",
                            window = c("app", "tab")) {
  lang <- match.arg(lang)
  window <- match.arg(window)
  where <- match.arg(where, c("desktop", "menu", "dock"), several.ok = TRUE)
  if (!is.null(project)) project <- normalizePath(project, winslash = "/", mustWork = TRUE)
  stopifnot(is.character(name), length(name) == 1L, nzchar(name), !grepl("[/\\\\:]", name))
  os <- .sc_os()
  if ("dock" %in% where && os != "macos") {
    message("The Dock exists only on macOS: pin the shortcut to the taskbar by hand ",
            "(right click on it).")
    where <- setdiff(where, "dock")
    if (!length(where)) where <- "desktop"
  }
  home <- .sc_home()
  dirs <- .sc_dirs(os, home)
  data <- .sc_data_dir()
  expr <- .sc_expr(lang, project, window)
  icons <- .sc_copy_icons(data)
  files <- switch(os,
    linux   = .sc_linux(name, expr, where, dirs, data, icons),
    macos   = .sc_macos(name, expr, where, dirs, data, icons),
    windows = .sc_windows(name, expr, where, dirs, data, icons))
  .sc_manifest_add(data, files)
  message("Shortcut created:\n", paste0("  ", sub("^dock:", "Dock: ", files), collapse = "\n"))
  invisible(files)
}

#' Remove the desktop shortcuts
#'
#' Removes the shortcuts and launcher files created by \code{\link{create_shortcut}}.
#' @return The paths of the removed files, invisibly.
#' @export
remove_shortcut <- function() {
  data <- .sc_data_dir(create = FALSE)
  man <- file.path(data, "shortcuts.txt")
  if (!file.exists(man)) {
    message("No shortcuts to remove.")
    return(invisible(character()))
  }
  files <- unique(readLines(man, warn = FALSE))
  dock <- sub("^dock:", "", files[startsWith(files, "dock:")])
  for (u in dock) .sc_dock_remove(u)
  files <- files[!startsWith(files, "dock:")]
  files <- files[file.exists(files) | nzchar(Sys.readlink(files))]
  unlink(files, recursive = TRUE, force = TRUE)
  unlink(man)
  if (length(dock)) files <- c(files, paste("Dock:", dock))
  message(if (length(files)) paste0("Removed:\n", paste0("  ", files, collapse = "\n"))
          else "No shortcuts to remove.")
  invisible(files)
}

# ---- helpers (internal) ------------------------------------------------------

.sc_os <- function() {
  os <- getOption("undeapp.shortcut_os")                # for the tests only
  if (!is.null(os)) return(os)
  if (.Platform$OS.type == "windows") "windows"
  else if (Sys.info()[["sysname"]] == "Darwin") "macos" else "linux"
}

.sc_home <- function() getOption("undeapp.shortcut_home", path.expand("~"))

.sc_data_dir <- function(create = TRUE) {
  d <- getOption("undeapp.shortcut_data", tools::R_user_dir("undeapp", "data"))
  if (create) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}

.sc_rscript <- function(os = .sc_os()) {
  p <- getOption("undeapp.shortcut_rscript")            # for the tests only
  if (!is.null(p)) return(p)
  file.path(R.home("bin"), if (os == "windows") "Rscript.exe" else "Rscript")
}

# R expression run by the shortcut (single quotes only, so that it can be embedded in
# shell, VBScript and PowerShell strings)
.sc_expr <- function(lang, project = NULL, window = "app") {
  q <- function(x) paste0("'", gsub("'", "\\\\'", gsub("\\\\", "/", x)), "'")
  args <- c("launcher = TRUE", paste0("lang = ", q(lang)),
            if (!is.null(project)) paste0("project = ", q(project)),
            if (window != "app") paste0("window = ", q(window)))
  paste0("undeapp::run_app(", paste(args, collapse = ", "), ")")
}

.sc_dirs <- function(os, home) {
  if (os == "windows") {
    get <- function(f) {
      ps <- sprintf("[Environment]::GetFolderPath('%s')", f)
      out <- tryCatch(suppressWarnings(system2("powershell", c("-NoProfile", "-Command", ps),
                                               stdout = TRUE, stderr = FALSE)),
                      error = function(e) character())
      out <- trimws(out[nzchar(trimws(out))])
      if (length(out)) normalizePath(out[1], winslash = "/", mustWork = FALSE) else NA_character_
    }
    desktop <- getOption("undeapp.shortcut_desktop", get("Desktop"))
    if (is.na(desktop)) desktop <- file.path(home, "Desktop")
    menu <- getOption("undeapp.shortcut_menu", get("Programs"))
    list(desktop = desktop, menu = menu)
  } else if (os == "macos") {
    list(desktop = getOption("undeapp.shortcut_desktop", file.path(home, "Desktop")),
         menu = getOption("undeapp.shortcut_menu", file.path(home, "Applications")))
  } else {
    desktop <- getOption("undeapp.shortcut_desktop")
    if (is.null(desktop)) {
      xdg <- if (nzchar(Sys.which("xdg-user-dir")))
        tryCatch(system2("xdg-user-dir", "DESKTOP", stdout = TRUE, stderr = FALSE),
                 error = function(e) character()) else character()
      desktop <- if (length(xdg) && nzchar(xdg[1]) && xdg[1] != home) xdg[1] else file.path(home, "Desktop")
    }
    data_home <- Sys.getenv("XDG_DATA_HOME", file.path(home, ".local", "share"))
    list(desktop = desktop,
         menu = getOption("undeapp.shortcut_menu", file.path(data_home, "applications")))
  }
}

.sc_copy_icons <- function(data) {
  src <- system.file("app", "icons", package = "undeapp")
  if (!nzchar(src)) stop("icons not found in the undeapp installation")
  out <- file.path(data, c("unde.png", "unde.ico", "unde.icns"))
  file.copy(file.path(src, basename(out)), out, overwrite = TRUE)
  stats::setNames(out, c("png", "ico", "icns"))
}

.sc_manifest_add <- function(data, files) {
  man <- file.path(data, "shortcuts.txt")
  old <- if (file.exists(man)) readLines(man, warn = FALSE) else character()
  writeLines(unique(c(old, files)), man)
}

# shell script (macOS, Linux): full path of Rscript, UTF-8 locale for GUI starts
.sc_sh_text <- function(expr, rscript) {
  c("#!/bin/sh",
    "# Starts the unde application (written by undeapp::create_shortcut)",
    'if [ -z "$LANG" ]; then export LANG=en_US.UTF-8; fi',
    paste("exec", .shq(rscript), "-e", .shq(expr)))
}

.sc_desktop_text <- function(name, launcher, icon) {
  c("[Desktop Entry]",
    "Type=Application",
    paste0("Name=", name),
    "Comment=unde: receptor-model source apportionment",
    paste0('Exec="', launcher, '"'),
    paste0("Icon=", icon),
    "Terminal=false",
    "Categories=Science;Education;",
    "StartupNotify=false")
}

.sc_linux <- function(name, expr, where, dirs, data, icons) {
  launcher <- file.path(data, paste0(name, "-launcher.sh"))
  writeLines(.sc_sh_text(expr, .sc_rscript("linux")), launcher)
  Sys.chmod(launcher, "755")
  txt <- .sc_desktop_text(name, launcher, icons[["png"]])
  out <- launcher
  for (w in where) {
    d <- dirs[[w]]
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    f <- file.path(d, paste0(name, ".desktop"))
    writeLines(txt, f)
    Sys.chmod(f, "755")
    # GNOME asks to "allow launching" a desktop file unless it is marked as trusted
    if (w == "desktop" && nzchar(Sys.which("gio")))
      try(suppressWarnings(system2("gio", c("set", .shq(f), "metadata::trusted", "true"),
                                   stdout = FALSE, stderr = FALSE)), silent = TRUE)
    out <- c(out, f)
  }
  if ("menu" %in% where && nzchar(Sys.which("update-desktop-database")))
    try(system2("update-desktop-database", .shq(dirs$menu), stdout = FALSE, stderr = FALSE),
        silent = TRUE)
  out
}

.sc_applescript_text <- function() {
  c("-- Starts the unde application (written by undeapp::create_shortcut)",
    'set launcher to POSIX path of (path to resource "launcher.sh")',
    'do shell script quoted form of launcher & " > /dev/null 2>&1 &"')
}

# Recent versions of osacompile (macOS 26) give the applet its icon through an asset catalog
# (Contents/Resources/Assets.car, key CFBundleIconName in Info.plist), which takes precedence
# over applet.icns: remove both, so that Finder shows applet.icns.
.sc_mac_use_icns <- function(app) {
  res <- file.path(app, "Contents", "Resources")
  unlink(file.path(res, "Assets.car"))
  plist <- file.path(app, "Contents", "Info.plist")
  if (!file.exists(plist)) return(invisible(FALSE))
  pb <- "/usr/libexec/PlistBuddy"
  if (file.exists(pb)) {
    system2(pb, c("-c", .shq("Delete :CFBundleIconName"), .shq(plist)), stdout = FALSE, stderr = FALSE)
    if (system2(pb, c("-c", .shq("Set :CFBundleIconFile applet"), .shq(plist)), stdout = FALSE, stderr = FALSE) != 0)
      system2(pb, c("-c", .shq("Add :CFBundleIconFile string applet"), .shq(plist)), stdout = FALSE, stderr = FALSE)
    return(invisible(TRUE))
  }
  .sc_plist_icon_xml(plist)
}

# Same edit on an XML Info.plist without PlistBuddy (used where PlistBuddy is missing, and in tests)
.sc_plist_icon_xml <- function(plist) {
  x <- paste(readLines(plist, warn = FALSE), collapse = "\n")
  x <- gsub("[ \t]*<key>CFBundleIconName</key>\\s*<string>[^<]*</string>\\n?", "", x, perl = TRUE)
  if (grepl("<key>CFBundleIconFile</key>", x, fixed = TRUE)) {
    x <- sub("(<key>CFBundleIconFile</key>\\s*<string>)[^<]*(</string>)", "\\1applet\\2", x, perl = TRUE)
  } else {
    x <- sub("<dict>", "<dict>\n\t<key>CFBundleIconFile</key>\n\t<string>applet</string>", x, fixed = TRUE)
  }
  writeLines(x, plist)
  invisible(TRUE)
}

.sc_macos <- function(name, expr, where, dirs, data, icons) {
  osac <- Sys.which("osacompile")
  if (!nzchar(osac)) stop("osacompile not found: shortcuts for macOS can only be created on macOS")
  dir.create(dirs$menu, recursive = TRUE, showWarnings = FALSE)
  app <- file.path(dirs$menu, paste0(name, ".app"))
  unlink(app, recursive = TRUE)
  scpt <- tempfile(fileext = ".applescript")
  writeLines(.sc_applescript_text(), scpt)
  st <- system2(osac, c("-o", .shq(app), .shq(scpt)), stdout = FALSE, stderr = FALSE)
  if (st != 0 || !dir.exists(app)) stop("osacompile failed to create ", app)
  res <- file.path(app, "Contents", "Resources")
  launcher <- file.path(res, "launcher.sh")
  writeLines(.sc_sh_text(expr, .sc_rscript("macos")), launcher)
  Sys.chmod(launcher, "755")
  file.copy(icons[["icns"]], file.path(res, "applet.icns"), overwrite = TRUE)
  .sc_mac_use_icns(app)
  # re-sign ad hoc after adding the launcher and the icon (the bundle was signed by osacompile)
  if (nzchar(Sys.which("codesign")))
    try(system2("codesign", c("--force", "--deep", "--sign", "-", .shq(app)),
                stdout = FALSE, stderr = FALSE), silent = TRUE)
  Sys.setFileTime(app, Sys.time())                     # Finder refreshes the icon
  lsreg <- "/System/Library/Frameworks/CoreServices.framework/Frameworks/LaunchServices.framework/Support/lsregister"
  if (file.exists(lsreg)) try(system2(lsreg, c("-f", .shq(app)), stdout = FALSE, stderr = FALSE), silent = TRUE)
  out <- app
  if ("desktop" %in% where) {
    lnk <- file.path(dirs$desktop, paste0(name, ".app"))
    if (normalizePath(lnk, mustWork = FALSE) != normalizePath(app, mustWork = FALSE)) {
      unlink(lnk, recursive = TRUE)
      file.symlink(app, lnk)
      out <- c(out, lnk)
    }
  }
  if ("dock" %in% where) {
    url <- .sc_dock_url(app)
    if (.sc_dock_add(url)) out <- c(out, paste0("dock:", url))
  }
  # the .app is kept in ~/Applications even when only "desktop" is asked: the Desktop
  # holds a link to it
  out
}

# ---- macOS Dock: an entry of persistent-apps in the preferences of com.apple.dock ----

.sc_dock_url <- function(app) {
  paste0("file://", utils::URLencode(normalizePath(app, mustWork = FALSE)), "/")
}

.sc_dock_entry <- function(url) {
  paste0("<dict><key>tile-data</key><dict><key>file-data</key><dict>",
         "<key>_CFURLString</key><string>", url, "</string>",
         "<key>_CFURLStringType</key><integer>15</integer>",
         "</dict></dict><key>tile-type</key><string>file-tile</string></dict>")
}

# Adds the application to the Dock unless it is there already; TRUE if it is in the Dock
.sc_dock_add <- function(url) {
  if (!nzchar(Sys.which("defaults"))) {
    warning("'defaults' not found: drag unde.app from ~/Applications to the Dock by hand.")
    return(FALSE)
  }
  now <- suppressWarnings(system2("defaults", c("read", "com.apple.dock", "persistent-apps"),
                                  stdout = TRUE, stderr = FALSE))
  if (!any(grepl(url, now, fixed = TRUE))) {
    st <- system2("defaults", c("write", "com.apple.dock", "persistent-apps", "-array-add",
                                .shq(.sc_dock_entry(url))), stdout = FALSE, stderr = FALSE)
    if (st != 0) {
      warning("Could not add the application to the Dock: drag unde.app from ~/Applications ",
              "to the Dock by hand.")
      return(FALSE)
    }
    system2("killall", "Dock", stdout = FALSE, stderr = FALSE)   # the Dock restarts at once
  }
  TRUE
}

# Removes every Dock entry that points to url (export, delete with PlistBuddy, import)
.sc_dock_remove <- function(url) {
  pb <- "/usr/libexec/PlistBuddy"
  if (!nzchar(Sys.which("defaults")) || !file.exists(pb)) return(invisible(FALSE))
  tmp <- tempfile(fileext = ".plist")
  on.exit(unlink(tmp))
  if (system2("defaults", c("export", "com.apple.dock", .shq(tmp)), stdout = FALSE, stderr = FALSE) != 0)
    return(invisible(FALSE))
  i <- 0L; removed <- 0L
  repeat {
    key <- sprintf(":persistent-apps:%d", i)
    v <- suppressWarnings(system2(pb, c("-c", .shq(paste0("Print ", key, ":tile-data:file-data:_CFURLString")),
                                        .shq(tmp)), stdout = TRUE, stderr = FALSE))
    st <- attr(v, "status")
    if (!is.null(st) && st != 0) {
      # no entry i (end of the list) or an entry without a file URL (e.g. a spacer)
      chk <- suppressWarnings(system2(pb, c("-c", .shq(paste0("Print ", key)), .shq(tmp)),
                                      stdout = FALSE, stderr = FALSE))
      if (chk != 0) break
      i <- i + 1L
      next
    }
    if (identical(trimws(v[1]), url)) {
      system2(pb, c("-c", .shq(paste0("Delete ", key)), .shq(tmp)), stdout = FALSE, stderr = FALSE)
      removed <- removed + 1L
    } else {
      i <- i + 1L
    }
  }
  if (removed > 0L) {
    system2("defaults", c("import", "com.apple.dock", .shq(tmp)), stdout = FALSE, stderr = FALSE)
    system2("killall", "Dock", stdout = FALSE, stderr = FALSE)
  }
  invisible(removed > 0L)
}

.sc_vbs_text <- function(expr, rscript) {
  rs <- gsub("/", "\\\\", rscript)
  cmd <- paste0('"""', rs, '"" -e ""', expr, '"""')
  c("' Starts the unde application (written by undeapp::create_shortcut)",
    'Set sh = CreateObject("WScript.Shell")',
    paste0("sh.Run ", cmd, ", 0, False"))
}

.sc_ps_text <- function(lnk, vbs, icon, workdir) {
  w <- function(x) gsub("'", "''", gsub("/", "\\\\", x))
  paste0("$s = (New-Object -ComObject WScript.Shell).CreateShortcut('", w(lnk), "'); ",
         "$s.TargetPath = \"$env:SystemRoot\\System32\\wscript.exe\"; ",
         "$s.Arguments = '\"", w(vbs), "\"'; ",
         "$s.IconLocation = '", w(icon), "'; ",
         "$s.WorkingDirectory = '", w(workdir), "'; ",
         "$s.Description = 'unde: receptor-model source apportionment'; ",
         "$s.Save()")
}

# base64 of the UTF-16LE text, as PowerShell -EncodedCommand expects
.sc_ps_encode <- function(txt) {
  raw <- iconv(txt, "UTF-8", "UTF-16LE", toRaw = TRUE)[[1]]
  chars <- c(LETTERS, letters, 0:9, "+", "/")
  n <- length(raw); pad <- (3 - n %% 3) %% 3
  b <- as.integer(c(raw, as.raw(rep(0L, pad))))
  m <- matrix(b, nrow = 3)
  v <- m[1, ] * 65536L + m[2, ] * 256L + m[3, ]
  idx <- rbind(v %/% 262144L, (v %/% 4096L) %% 64L, (v %/% 64L) %% 64L, v %% 64L)
  out <- chars[as.vector(idx) + 1L]
  if (pad) out[(length(out) - pad + 1):length(out)] <- "="
  paste(out, collapse = "")
}

.sc_windows <- function(name, expr, where, dirs, data, icons) {
  vbs <- file.path(data, paste0(name, "-launcher.vbs"))
  writeLines(.sc_vbs_text(expr, .sc_rscript("windows")), vbs)
  out <- vbs
  for (w in where) {
    d <- dirs[[w]]
    if (is.null(d) || is.na(d)) next
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    lnk <- file.path(d, paste0(name, ".lnk"))
    # -EncodedCommand: no quoting problems and no execution policy for script files
    st <- system2("powershell", c("-NoProfile", "-NonInteractive", "-EncodedCommand",
                                  .sc_ps_encode(.sc_ps_text(lnk, vbs, icons[["ico"]], .sc_home()))),
                  stdout = FALSE, stderr = FALSE)
    if (st != 0 || !file.exists(lnk)) stop("PowerShell failed to create ", lnk)
    out <- c(out, lnk)
  }
  out
}

# POSIX shell quoting, also when the text is generated on Windows (shQuote() would use cmd
# quoting there): every quoted string goes to sh, osascript or a macOS/Linux command
.shq <- function(x) shQuote(x, type = "sh")
