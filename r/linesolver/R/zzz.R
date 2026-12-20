# Load-time probing of the compiled engine.
#
# THE PACKAGE MUST LOAD WITHOUT IT. Building a model and reading or writing
# `line-model` JSON is pure R and is useful on its own, so an installation with
# no engine is a REDUCED package and not a broken one. What it must not be is a
# silent one: every entry point that needs the engine refuses by name, and
# `capi_status()` says why.

.onLoad <- function(libname, pkgname) {
  the$capi_ok <- FALSE
  the$capi_why <- "the native library is not present in this installation"
  ok <- tryCatch({
    v <- .Call(C_line_capi_abi_check)
    # TWO NUMBERS AND NOT ONE: the version this package was COMPILED against and
    # the version the library it LOADED reports. With a static link they cannot
    # differ, which is exactly why the check is worth its one comparison: it is
    # the only thing between a mismatched shared object and a segfault that
    # names nothing.
    if (identical(as.integer(v[2L]), 0L)) {
      # ZERO IS THE STUB, NOT A MISMATCH. configure compiles src/shim.c with
      # -DLINE_CAPI_ABSENT when it found no engine, and that build reports 0
      # precisely because 0 can never equal a real ABI version. Saying
      # "mismatch" here would send a user looking for a version problem when
      # what they have is no engine at all.
      the$capi_why <- "this installation was built without the LINE engine (configure found none)"
      FALSE
    } else if (v[1L] != v[2L]) {
      the$capi_why <- sprintf(
        "ABI mismatch: this package was built against version %d and the loaded engine reports %d; reinstall the package against the engine it will run with",
        v[1L], v[2L])
      FALSE
    } else TRUE
  }, error = function(e) {
    the$capi_why <- paste0("the native library did not load: ", conditionMessage(e))
    FALSE
  })
  the$capi_ok <- isTRUE(ok)
  invisible(NULL)
}
