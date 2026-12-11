# Shortcuts: the Linux files are created for real in a temporary home; for macOS and
# Windows only the generated text is checked (osacompile and PowerShell are not available
# on every test machine).

with_sc_options <- function(code, os = "linux") {
  home <- tempfile("home"); dir.create(home)
  old <- options(undeapp.shortcut_os = os, undeapp.shortcut_home = home,
                 undeapp.shortcut_data = file.path(home, "data"),
                 undeapp.shortcut_desktop = file.path(home, "Desktop"),
                 undeapp.shortcut_menu = file.path(home, "apps"))
  on.exit({ options(old); unlink(home, recursive = TRUE) }, add = TRUE)
  force(code)
}

test_that("the R expression of the shortcut parses and keeps its arguments", {
  e <- undeapp:::.sc_expr("it", "/tmp/it's a project/p.rds")
  cl <- str2lang(e)
  expect_identical(as.character(cl[[1]])[3], "run_app")
  expect_true(cl$launcher)
  expect_identical(cl$lang, "it")
  expect_identical(cl$project, "/tmp/it's a project/p.rds")
  expect_false(grepl('"', e))                          # single quotes only
  w <- str2lang(undeapp:::.sc_expr("en", "C:\\Users\\me\\p.rds"))
  expect_identical(w$project, "C:/Users/me/p.rds")
})

test_that("on Linux the shortcut creates an executable launcher and two .desktop files", {
  skip_on_os("windows")
  with_sc_options({
    files <- suppressMessages(create_shortcut(lang = "it"))
    expect_length(files, 3)
    expect_true(all(file.exists(files)))
    launcher <- files[1]
    expect_true(file.access(launcher, 1) == 0)
    expect_equal(system2("sh", c("-n", shQuote(launcher))), 0)          # valid shell syntax
    d <- readLines(files[2])
    expect_true(any(d == "[Desktop Entry]"))
    expect_true(any(d == paste0('Exec="', launcher, '"')))
    icon <- sub("^Icon=", "", grep("^Icon=", d, value = TRUE))
    expect_true(file.exists(icon))
    expect_identical(basename(dirname(files[2])), "Desktop")
    expect_identical(basename(dirname(files[3])), "apps")
    removed <- suppressMessages(remove_shortcut())
    expect_false(any(file.exists(files)))
  })
})

test_that("the launcher passes the expression to Rscript unchanged", {
  skip_on_os("windows")
  with_sc_options({
    fake <- file.path(getOption("undeapp.shortcut_home"), "fake-Rscript")
    out <- file.path(getOption("undeapp.shortcut_home"), "args.txt")
    writeLines(c("#!/bin/sh", paste0('printf "%s\\n" "$@" > ', shQuote(out))), fake)
    Sys.chmod(fake, "755")
    old <- options(undeapp.shortcut_rscript = fake); on.exit(options(old), add = TRUE)
    prj <- file.path(getOption("undeapp.shortcut_home"), "my $HOME's project.rds")
    file.create(prj)
    files <- suppressMessages(create_shortcut(project = prj, where = "menu"))
    expect_equal(system2(files[1]), 0)
    args <- readLines(out)
    expect_identical(args[1], "-e")
    expect_identical(str2lang(args[2])$project, normalizePath(prj, winslash = "/"))
  })
})

test_that("macOS and Windows launcher texts are well formed", {
  e <- undeapp:::.sc_expr("en")
  sh <- undeapp:::.sc_sh_text(e, "/Library/Frameworks/R.framework/Resources/bin/Rscript")
  # POSIX quoting on every platform (the script is generated also by tests on Windows)
  expect_identical(sh[length(sh)], paste0("exec '/Library/Frameworks/R.framework/Resources/bin/Rscript' -e ",
                                          shQuote(e, type = "sh")))
  expect_identical(undeapp:::.shq("a $b'c"), shQuote("a $b'c", type = "sh"))
  as <- undeapp:::.sc_applescript_text()
  expect_true(any(grepl('path to resource "launcher.sh"', as, fixed = TRUE)))
  v <- undeapp:::.sc_vbs_text(e, "C:/Program Files/R/R-4.5.0/bin/Rscript.exe")
  expect_identical(v[3], paste0('sh.Run """C:\\Program Files\\R\\R-4.5.0\\bin\\Rscript.exe"" -e ""',
                                e, '""", 0, False'))
  ps <- undeapp:::.sc_ps_text("C:/Users/me/Desktop/unde.lnk", "C:/Users/me/AppData/unde-launcher.vbs",
                              "C:/Users/me/AppData/unde.ico", "C:/Users/me")
  expect_match(ps, "CreateShortcut('C:\\Users\\me\\Desktop\\unde.lnk')", fixed = TRUE)
  expect_match(ps, "$s.Save()", fixed = TRUE)
  expect_identical(undeapp:::.sc_ps_encode("abc"), "YQBiAGMA")       # base64 of UTF-16LE
  expect_identical(undeapp:::.sc_ps_encode("abcd"), "YQBiAGMAZAA=")
})

test_that("the icons are installed with the package", {
  d <- system.file("app", "icons", package = "undeapp")
  expect_true(all(file.exists(file.path(d, c("unde.png", "unde.ico", "unde.icns")))))
})

test_that("a running instance is detected through its port, a stale state file is removed", {
  skip_if_not(exists("serverSocket", baseenv()))
  port <- httpuv::randomPort()
  srv <- serverSocket(port)
  expect_true(undeapp:::port_in_use(port))
  st <- tempfile(); writeLines(as.character(port), st)
  expect_identical(undeapp:::launcher_running_port(st), port)
  close(srv)
  expect_false(undeapp:::port_in_use(port))
  expect_null(undeapp:::launcher_running_port(st))
  expect_false(file.exists(st))
})

test_that("the application opens in its own window when a suitable browser is found", {
  skip_on_os("windows")
  tmp <- tempfile("br"); dir.create(tmp)
  out <- file.path(tmp, "args.txt")
  fake <- file.path(tmp, "fake-chrome")
  writeLines(c("#!/bin/sh", paste0('printf "%s\\n" "$@" > ', shQuote(out))), fake)
  Sys.chmod(fake, "755")
  opened <- character()
  old <- options(browser = function(u) opened <<- c(opened, u),
                 undeapp.browser_candidates = list(
                   list(path = file.path(tmp, "missing"), args = function(url) url),
                   list(path = fake, args = function(url) c(paste0("--app=", url), "--new-window"))))
  on.exit({ options(old); unlink(tmp, recursive = TRUE) }, add = TRUE)
  undeapp:::open_app_window("http://127.0.0.1:1234", "app")
  for (i in 1:50) if (!file.exists(out)) Sys.sleep(0.1)
  expect_identical(readLines(out), c("--app=http://127.0.0.1:1234", "--new-window"))
  expect_length(opened, 0)
  undeapp:::open_app_window("http://127.0.0.1:1234", "tab")          # default browser, new tab
  expect_identical(opened, "http://127.0.0.1:1234")
  options(undeapp.browser_candidates = list(list(path = file.path(tmp, "missing"), args = function(url) url)))
  undeapp:::open_app_window("http://127.0.0.1:5678", "app")          # nothing found: default browser
  expect_identical(opened[2], "http://127.0.0.1:5678")
})

test_that("the shortcut keeps English as default language and app window as default", {
  e <- str2lang(undeapp:::.sc_expr("en"))
  expect_identical(e$lang, "en")
  expect_null(e$window)
  expect_identical(str2lang(undeapp:::.sc_expr("en", window = "tab"))$window, "tab")
  expect_identical(formals(undeapp::create_shortcut)$lang, quote(c("en", "it")))
})

test_that("the macOS applet uses applet.icns, not the asset catalog", {
  app <- file.path(tempfile(), "unde.app")
  res <- file.path(app, "Contents", "Resources")
  dir.create(res, recursive = TRUE)
  writeLines("x", file.path(res, "Assets.car"))
  plist <- file.path(app, "Contents", "Info.plist")
  writeLines(c('<?xml version="1.0" encoding="UTF-8"?>', "<plist version=\"1.0\">", "<dict>",
               "\t<key>CFBundleIconFile</key>", "\t<string>applet</string>",
               "\t<key>CFBundleIconName</key>", "\t<string>applet</string>",
               "\t<key>CFBundleName</key>", "\t<string>unde</string>", "</dict>", "</plist>"), plist)
  undeapp:::.sc_plist_icon_xml(plist)
  x <- paste(readLines(plist), collapse = "\n")
  expect_false(grepl("CFBundleIconName", x))
  expect_match(x, "<key>CFBundleIconFile</key>\\s*<string>applet</string>")
  expect_match(x, "<key>CFBundleName</key>")
  # without CFBundleIconFile the key is added
  writeLines(c("<plist version=\"1.0\">", "<dict>", "\t<key>CFBundleIconName</key>",
               "\t<string>applet</string>", "</dict>", "</plist>"), plist)
  undeapp:::.sc_plist_icon_xml(plist)
  x <- paste(readLines(plist), collapse = "\n")
  expect_false(grepl("CFBundleIconName", x))
  expect_match(x, "<key>CFBundleIconFile</key>\\s*<string>applet</string>")
  if (!file.exists("/usr/libexec/PlistBuddy")) {
    undeapp:::.sc_mac_use_icns(app)
    expect_false(file.exists(file.path(res, "Assets.car")))
  }
})

test_that("the Dock is used on macOS only, and its entries are removed with the shortcut", {
  skip_on_os("windows")
  # Linux: "dock" is dropped with a message, the other shortcuts are created
  with_sc_options({
    m <- capture_messages(files <- create_shortcut(where = c("desktop", "dock")))
    expect_true(any(grepl("only on macOS", m)))
    expect_false(any(startsWith(files, "dock:")))
    expect_true(all(file.exists(files)))
  })
  # the Dock entry is a file tile with the URL of the application
  url <- undeapp:::.sc_dock_url("/Users/me/My Apps/unde.app")
  expect_identical(url, "file:///Users/me/My%20Apps/unde.app/")
  x <- undeapp:::.sc_dock_entry(url)
  expect_match(x, "<key>_CFURLString</key><string>file:///Users/me/My%20Apps/unde.app/</string>", fixed = TRUE)
  expect_match(x, "<string>file-tile</string>", fixed = TRUE)
  expect_false(grepl("'", x))                          # safe inside sh single quotes
  # remove_shortcut() removes a Dock entry recorded in the manifest
  with_sc_options({
    data <- undeapp:::.sc_data_dir()
    writeLines(c("dock:file:///Users/me/Applications/unde.app/"), file.path(data, "shortcuts.txt"))
    seen <- character()
    local_mocked_bindings(.sc_dock_remove = function(u) { seen <<- c(seen, u); invisible(TRUE) })
    out <- suppressMessages(remove_shortcut())
    expect_identical(seen, "file:///Users/me/Applications/unde.app/")
    expect_identical(out, "Dock: file:///Users/me/Applications/unde.app/")
    expect_false(file.exists(file.path(data, "shortcuts.txt")))
  })
})
