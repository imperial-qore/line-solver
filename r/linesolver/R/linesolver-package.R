#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom R6 R6Class
#' @importFrom stats setNames
#' @importFrom utils modifyList packageVersion
#' @useDynLib linesolver, .registration = TRUE, .fixes = "C_"
## usethis namespace: end
NULL

.onAttach <- function(libname, pkgname) {
  # Gamma() here is the LINE distribution, not stats::Gamma, which is the GLM
  # family. The name is kept for consistency with the MATLAB, Java, Python and
  # C++ editions; say so rather than let it surprise someone.
  packageStartupMessage(
    "linesolver: Gamma() masks stats::Gamma() (the GLM family). ",
    "Use stats::Gamma() for that.")
  # SAY IT ONCE, AT ATTACH, RATHER THAN AT THE FIRST FAILED SOLVE. An engine-less
  # installation is a legitimate one (the document layer is pure R), but a user
  # who does not know they have one will read the first refusal as a bug.
  if (!isTRUE(the$capi_ok)) {
    packageStartupMessage(
      "linesolver: no compiled LINE engine in this installation, so models can be ",
      "built, saved and loaded but not solved.\n  Reason: ", the$capi_why,
      "\n  See vignette('installation').")
  }
}
