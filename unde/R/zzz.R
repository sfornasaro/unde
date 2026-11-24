.onAttach <- function(libname, pkgname) {
  packageStartupMessage(pkgname, " ", utils::packageVersion(pkgname),
                        ". Please cite the article that describes it: citation(\"", pkgname, "\").")
}
