.onAttach <- function(libname, pkgname) {
  packageStartupMessage(pkgname, " ", utils::packageVersion(pkgname),
                        ". To cite it in publications: citation(\"", pkgname, "\").")
}
