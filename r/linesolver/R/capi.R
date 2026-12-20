# The boundary between R and the C ABI.
#
# EVERY native call in this package goes through `capi_run()`. That is
# deliberate: the ABI returns one document shape for every question, so there is
# exactly one place that knows how to read it, one place that turns a failure
# into an R condition, and one place that has to change when the ABI version
# moves. A second call site would be a second copy of all three.

#' Whether the compiled C ABI is present in this installation
#'
#' The package is useful without it: building a model and reading or writing
#' \code{line-model} JSON is pure R. Solving is not. Every entry point that
#' needs the engine calls this first and refuses by name rather than failing
#' inside \code{.Call} with no explanation.
#'
#' @return \code{TRUE} when the native library loaded and its ABI version
#'   matches the one this package was compiled against.
#' @export
capi_available <- function() {
  isTRUE(the$capi_ok)
}

# Package-private mutable state. An environment and not a global, because R
# locks a package namespace at load time and a plain variable could not be set.
the <- new.env(parent = emptyenv())
the$capi_ok <- FALSE
the$capi_why <- "not yet probed"

#' Why the C ABI is unavailable
#'
#' @return A one-line explanation, or \code{"available"}.
#' @export
capi_status <- function() {
  if (isTRUE(the$capi_ok)) "available" else the$capi_why
}

# Refuse, in one place, with a message that says what to do about it. Every
# engine-backed entry point opens with this.
require_capi <- function(what) {
  if (isTRUE(the$capi_ok)) return(invisible(TRUE))
  stop(sprintf(
    "%s needs the compiled LINE engine, which this installation does not have (%s).\n  Reinstall with the engine reachable: set LINE_CAPI_LIB to a libline_capi, or\n  LINE_CAPI_HOME to a tree containing one, then install again. See vignette('installation').",
    what, the$capi_why), call. = FALSE)
}

#' Run one \code{line-cli} argument vector in the embedded engine
#'
#' The whole CLI vocabulary is reachable this way, because the vocabulary is the
#' argument vector. This is the only native entry point in the package.
#'
#' @param argv Character vector of arguments, without a program name.
#' @param model Optional model document as a single string, delivered to the
#'   engine as if piped to the binary's standard input. \code{NULL} means no
#'   standard input at all, which is not the same as \code{""}.
#' @param collect_json Whether to gather the emitted JSON documents. Turn it off
#'   for a readable-output call such as \code{--help-all}, where the documents
#'   would be empty anyway.
#' @param error Whether a non-zero status raises. \code{FALSE} returns the
#'   result so the caller can inspect the failure, which is what
#'   \code{find_solver()} wants.
#' @return A list with \code{status}, \code{documents} (a list of parsed JSON
#'   values), \code{text}, \code{diagnostics} and \code{error}. A Ctrl-C that
#'   arrives after the engine has emitted every document it was asked for does
#'   not discard them: the result comes back with a warning of class
#'   \code{line_interrupt_after_completion} and \code{interrupted = TRUE}.
#' @export
capi_run <- function(argv, model = NULL, collect_json = TRUE, error = TRUE) {
  require_capi("Solving")
  stopifnot(is.character(argv))
  if (!is.null(model)) {
    stopifnot(is.character(model), length(model) == 1L)
  }
  raw <- .Call(C_line_capi_run, as.character(argv), model, isTRUE(collect_json))
  res <- capi_parse_envelope(raw)
  if (isTRUE(collect_json) && interrupted_after_completion(argv, res)) {
    res <- keep_completed_result(res)
  }
  if (error && res$status != 0L) capi_stop(res)
  res
}

# A CTRL-C THAT ARRIVES AFTER THE WORK IS DONE DOES NOT DISCARD THE WORK.
#
# The engine polls the interrupt only where it sits between two units of work:
# right after it emits a document, and between the analyses of a comma list
# (poll_interrupt in line_cli.cpp). Every document already collected is
# therefore complete, and each analysis emits exactly one. So an interrupt
# envelope holding one document per requested analysis is a run whose last
# poll came after its last document: nothing was left to do, and raising
# line:interrupt would only throw a finished solve away (an SSA M/M/1 with 1e7
# samples, interrupted 3 s into a 37 s solve, used to return at 40 s with an
# error and no result). Fewer documents than analyses means the interrupt
# really did stop the run, and that still raises line:interrupt.
interrupted_after_completion <- function(argv, res) {
  if (!identical(res$error$id, "line:interrupt")) return(FALSE)
  length(res$documents) > 0L &&
    length(res$documents) >= requested_units(argv)
}

# How many documents a complete run of `argv` emits: one per analysis of the
# `-a` list (the parser keeps the last `-a`, as here), with `all` standing for
# the two analyses `avg` and `sys` it expands to in analysis_list(). A command
# with no `-a` (`--find-solver`, `--list-api`, `--generate`) emits one.
requested_units <- function(argv) {
  at <- which(argv %in% c("-a", "--analysis"))
  at <- at[at < length(argv)]
  if (length(at) == 0L) return(1L)
  toks <- trimws(strsplit(argv[[max(at) + 1L]], ",", fixed = TRUE)[[1L]])
  toks <- toks[nzchar(toks)]
  if (length(toks) == 0L) return(1L)
  as.integer(sum(ifelse(tolower(toks) == "all", 2L, 1L)))
}

# Clear the interrupt from a run that completed, and say so. The interrupt
# itself has been consumed by the engine's poll, so returning here does not
# leave a pending Ctrl-C for R to deliver later.
keep_completed_result <- function(res) {
  warning(structure(
    class = c("line_interrupt_after_completion", "warning", "condition"),
    list(message = paste0(
      "the run was interrupted after the engine had finished; ",
      "returning the completed result"), call = NULL)))
  res$status <- 0L
  res$error <- NULL
  res$interrupted <- TRUE
  res
}

# Parse the ABI's result document.
#
# simplifyVector = FALSE throughout, and not as caution: jsonlite's
# simplification is DATA-DEPENDENT. An all-integer column comes back an integer
# vector, the same column with one null comes back a list, and a one-element
# column comes back a scalar. Column types would then depend on the numbers in
# them, which is the one thing a result reader must not do.
capi_parse_envelope <- function(raw) {
  env <- jsonlite::fromJSON(raw, simplifyVector = FALSE)
  docs <- env$documents
  if (is.null(docs)) docs <- list()
  parsed <- lapply(docs, function(d) jsonlite::fromJSON(d, simplifyVector = FALSE))
  list(
    status      = as.integer(env$status %||% 0L),
    documents   = parsed,
    raw         = docs,
    text        = env$text %||% "",
    diagnostics = env$diagnostics %||% "",
    error       = env$error
  )
}

# Turn a failed run into an R condition.
#
# THE CLASS CARRIES THE ENGINE'S OWN IDENTIFIER, so a caller can write
# tryCatch(..., `line:unsupported` = ...) and select on the KIND of refusal
# rather than on the wording of a message. line/io/marshal.h publishes exactly
# these four ids for that purpose and tells hosts to key on them; this is a host
# doing what it was told.
capi_stop <- function(res) {
  id  <- res$error$id %||% "line:error"
  msg <- res$error$message %||% "the engine failed without a message"
  diag <- trimws(res$diagnostics)
  if (nzchar(diag) && !grepl(diag, msg, fixed = TRUE)) {
    msg <- paste0(msg, "\n", diag)
  }
  cond <- structure(
    class = c(id, "line_error", "error", "condition"),
    list(message = msg, call = NULL, id = id, status = res$status,
         documents = res$documents)
  )
  stop(cond)
}

# The envelope of one analysis: metadata at the top level beside a single key
# named after the analysis. Verified against the shipped binary: `-a avg` emits
# {"arith":..,"avg":{..},"iter":..,"method":..}, so the payload is the one key
# that is not metadata.
# `timedOut` rides at the top level only when the options.timeout budget
# tripped, and must not be mistaken for the payload: it sorts ahead of `tran`.
ENVELOPE_META <- c("arith", "method", "iter", "converged", "lognormconst", "warning",
                   "timedOut")

payload_of <- function(doc, want = NULL) {
  if (!is.null(want) && !is.null(doc[[want]])) return(doc[[want]])
  keys <- setdiff(names(doc), ENVELOPE_META)
  if (length(keys) == 0L) {
    stop("the engine returned an envelope with no payload; keys were: ",
         paste(names(doc), collapse = ", "), call. = FALSE)
  }
  doc[[keys[1L]]]
}

`%||%` <- function(a, b) if (is.null(a)) b else a
