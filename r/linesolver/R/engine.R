# Engine queries that are not a solve: what the build can do, what a model is
# made of, which solvers could run it, and whether the reader accepts it.

#' The version and capabilities of the embedded engine
#'
#' Reports the build's optional features, so a user can be told what this
#' installation will refuse BEFORE they run something it refuses. A build
#' without HiGHS answers some bounding problems with a capped dense tableau
#' instead of the sparse LP; a build without LAPACK refuses the eigenvalue and
#' Schur routines by name.
#'
#' @return A list of class \code{line_version} with \code{package} and
#'   \code{available}; with an engine also \code{cli}, \code{abi},
#'   \code{features} and \code{blas}, without one \code{why}. Its print
#'   method shows them one per line.
#' @export
line_version <- function() {
  v <- list(package = as.character(utils::packageVersion("linesolver")))
  if (!capi_available()) {
    v$engine <- NULL
    v$available <- FALSE
    v$why <- capi_status()
    return(structure(v, class = "line_version"))
  }
  raw <- .Call(C_line_capi_version)
  eng <- jsonlite::fromJSON(raw, simplifyVector = TRUE)
  v$available <- TRUE
  v$abi <- eng$abi
  v$cli <- eng$cli
  v$features <- eng$features
  v$blas <- eng$blas
  structure(v, class = "line_version")
}

#' @export
print.line_version <- function(x, ...) {
  cat("linesolver ", x$package, "\n", sep = "")
  if (!isTRUE(x$available)) {
    cat("engine:    absent (", x$why, ")\n", sep = "")
    return(invisible(x))
  }
  cat("engine:    ", x$cli %||% "?", " (ABI ", x$abi %||% "?", ")\n", sep = "")
  if (!is.null(x$blas)) cat("blas:      ", paste(unlist(x$blas), collapse = " "), "\n", sep = "")
  f <- unlist(x$features)
  if (length(f)) {
    nm <- names(f)
    cat("features:  ", paste(if (is.null(nm)) f else paste0(nm, "=", f), collapse = ", "),
        "\n", sep = "")
  }
  invisible(x)
}

#' What a model is made of, as the engine sees it
#'
#' Returns the node and class names, the node types, the station list and the
#' two index maps between nodes and stations.
#'
#' WHY THIS IS NOT COMPUTED IN R. "Which node is a station" is a LINE semantic:
#' it depends on the node type, and on the model kind, and it has changed. R
#' deriving it would make a fifth place for that rule to live and a fifth place
#' for it to drift. Asking the engine costs one call and cannot disagree with
#' the engine.
#'
#' @param model A \code{Network}, or a model document as a string.
#' @return A list with \code{nodes}, \code{nodeTypes}, \code{classes},
#'   \code{classTypes}, \code{stations}, \code{nodeToStation},
#'   \code{stationToNode} and \code{refstat}. Indices are 1-based, converted
#'   from the document's own 0-based form at this boundary and nowhere else.
#' @export
model_index <- function(model) {
  require_capi("Reading a model's index")
  txt <- as_model_text(model)
  raw <- .Call(C_line_capi_model_index, txt)
  res <- capi_parse_envelope(raw)
  if (res$status != 0L) capi_stop(res)
  idx <- res$documents[[1L]]
  list(
    nodes         = chr_column(idx$nodes),
    nodeTypes     = chr_column(idx$nodeTypes),
    classes       = chr_column(idx$classes),
    classTypes    = chr_column(idx$classTypes),
    stations      = chr_column(idx$stations),
    # 0-BASED ON THE WIRE, 1-BASED IN R, converted here and only here. A -1 in
    # the document means "this node is not a station" and must stay a sentinel
    # rather than becoming 0, which R would read as a valid empty index.
    nodeToStation = wire_index(idx$nodeToStation),
    stationToNode = wire_index(idx$stationToNode),
    refstat       = wire_index(idx$refstat)
  )
}

wire_index <- function(v) {
  if (is.null(v)) return(integer(0))
  x <- vapply(v, function(e) if (is.null(e)) NA_integer_ else as.integer(e),
              integer(1), USE.NAMES = FALSE)
  ifelse(is.na(x) | x < 0L, NA_integer_, x + 1L)
}

#' Which solvers can analyze a model, and why the others cannot
#'
#' @param model A \code{Network}, or a model document as a string.
#' @param metric Optional metric to require, e.g. \code{"QLen"}.
#' @param all When \code{TRUE}, include the combinations that cannot run, with
#'   the reason each was refused. That is usually the interesting half.
#' @return A data.frame with \code{solver}, \code{method}, \code{runnable},
#'   \code{method_class}, \code{metrics} and \code{reason}.
#' @export
find_solver <- function(model, metric = NULL, all = TRUE) {
  require_capi("Asking which solvers apply")
  # The metric is a POSITIONAL of the flag, not a flag of its own: the CLI
  # spells it `--find-solver QLen` and `--find-solver-all QLen`.
  argv <- c(if (isTRUE(all)) "--find-solver-all" else "--find-solver")
  if (!is.null(metric)) argv <- c(argv, metric)
  argv <- c(argv, "-o", "json")
  res <- capi_run(argv, model = as_model_text(model))
  rows <- payload_of(res$documents[[1L]], "findSolver")$candidates
  if (is.null(rows) || length(rows) == 0L) {
    return(data.frame(solver = character(0), method = character(0),
                      runnable = logical(0), method_class = character(0),
                      metrics = character(0), reason = character(0),
                      stringsAsFactors = FALSE))
  }
  pull <- function(k, type) {
    vapply(rows, function(r) {
      v <- r[[k]]
      if (is.null(v)) return(if (type == "chr") NA_character_ else NA)
      if (type == "chr") paste(unlist(v), collapse = ",") else as.logical(v)
    }, if (type == "chr") character(1) else logical(1), USE.NAMES = FALSE)
  }
  data.frame(
    solver       = pull("solver", "chr"),
    method       = pull("method", "chr"),
    runnable     = pull("runnable", "lgl"),
    method_class = pull("methodClass", "chr"),
    metrics      = pull("metrics", "chr"),
    reason       = pull("reason", "chr"),
    stringsAsFactors = FALSE
  )
}

#' Check a model against the engine's reader without solving it
#'
#' The reader refuses by name: an unknown scheduling strategy, a distribution
#' whose parameters do not fit, a routing matrix whose rows do not sum. This is
#' that refusal with no solve behind it, so it is cheap enough to call in a
#' documentation example.
#'
#' @param model A \code{Network}, or a model document as a string.
#' @return Invisibly \code{TRUE}. Raises with the reader's own message
#'   otherwise.
#' @export
validate_model <- function(model) {
  require_capi("Validating a model")
  raw <- .Call(C_line_capi_validate, as_model_text(model))
  res <- capi_parse_envelope(raw)
  if (res$status != 0L) capi_stop(res)
  invisible(TRUE)
}

#' The registry of API functions the engine carries
#'
#' Every function ported to the C++ engine, with how it is reached. Those with
#' \code{access == "api"} are callable through \code{\link{api_invoke}};
#' \code{"library"} ones take an argument no JSON document can carry (a
#' callable, a random generator) and \code{reason} says which; \code{"model"}
#' ones operate on a whole model and are reached through a solver's analyses
#' instead. \code{"unwired"} names a wiring gap and is expected to be empty.
#'
#' @param access Which rows to keep: any of \code{"api"}, \code{"library"},
#'   \code{"model"}, \code{"unwired"}, or \code{NULL} for all of them.
#' @return A data.frame with columns \code{function}, \code{domain},
#'   \code{arithmetic} (comma-separated modes), \code{access}, \code{reason}
#'   and \code{reference}, one row per function.
#' @export
api_list <- function(access = "api") {
  require_capi("Listing the API registry")
  res <- capi_run(c("--list-api", "-o", "json"))
  rows <- res$documents[[1L]]$listApi
  chr <- function(k) vapply(rows, function(r) {
    v <- r[[k]]
    if (is.null(v)) NA_character_ else paste(unlist(v), collapse = ",")
  }, "")
  df <- data.frame(`function` = chr("function"), domain = chr("domain"),
                   arithmetic = chr("arithmetic"), access = chr("access"),
                   reason = chr("reason"), reference = chr("reference"),
                   check.names = FALSE, stringsAsFactors = FALSE)
  if (!is.null(access)) {
    bad <- setdiff(access, c("api", "library", "model", "unwired"))
    if (length(bad))
      stop("unknown access '", bad[[1L]], "'; expected api, library, model or unwired",
           call. = FALSE)
    df <- df[df$access %in% access, , drop = FALSE]
  }
  rownames(df) <- NULL
  df
}

#' Call one engine API function directly
#'
#' @param name The function, e.g. \code{"pfqn_ca"}.
#' @param args A named list of arguments. A \code{matrix} is sent row by
#'   row, so \code{Q[i, j]} reaches the engine as row i, column j.
#' @param arith One of \code{"double"}, \code{"long double"},
#'   \code{"float128"}, \code{"rational"}.
#' @return The function's result; a matrix comes back as a list of rows.
#' @export
api_invoke <- function(name, args = list(), arith = "double") {
  require_capi("Calling the API registry")
  raw <- .Call(C_line_capi_api_invoke, name, arith,
               to_wire_json(args))
  res <- capi_parse_envelope(raw)
  if (res$status != 0L) capi_stop(res)
  res$documents[[1L]]
}

# THE API WIRE IS ROW-MAJOR AND R IS COLUMN-MAJOR, and emit() (wire.R) is what
# reconciles them: it writes an R matrix row by row. An argument therefore goes
# out AS IS. A t() here on top of emit() transposed every matrix twice, which is
# silent for a symmetric argument and wrong for every other one; the test that
# caught it solves a NON-symmetric generator, where (3/4, 1/4) and (1/4, 3/4)
# are the right and the transposed answers.
# Accept either a built model or a document, everywhere a model is taken.
as_model_text <- function(model) {
  if (inherits(model, "Network")) return(to_wire_json(network_to_wire(model)))
  if (is.character(model) && length(model) == 1L) {
    if (file.exists(model)) return(paste(readLines(model, warn = FALSE), collapse = "\n"))
    return(model)
  }
  stop("expected a Network, a model document, or a path to one; got ",
       paste(class(model), collapse = "/"), call. = FALSE)
}
