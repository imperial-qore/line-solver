# Result tables, and the four traps between the engine's JSON and an R
# data.frame. Each of the four is a wrong ANSWER rather than an error, which is
# why each has a named function here instead of being inlined at a call site.

# 1. COLUMN TYPES MUST NOT DEPEND ON THE DATA. A JSON array of numbers becomes
#    an R list of length-1 values under simplifyVector = FALSE, and this is what
#    turns it back into a vector of a type chosen by the COLUMN, not by its
#    contents. A JSON null becomes NA and stays NA; see num_column below for why
#    it must not become 0.
chr_column <- function(x) {
  if (is.null(x)) return(character(0))
  vapply(x, function(v) if (is.null(v)) NA_character_ else as.character(v),
         character(1), USE.NAMES = FALSE)
}

# 2. A null IN A TABLE IS NA AND NEVER ZERO. `-s env` and `-s lqns` legitimately
#    report NaN for columns they do not compute, and an unknown residence time
#    shown as 0 is not a gap in the display, it is a wrong number that looks
#    like a right one. The matrix accessors below DO fill with zero, and the
#    asymmetry is deliberate: there a missing row means the engine dropped an
#    all-zero row, so the zero is the value. Here it means "not computed".
num_column <- function(x) {
  if (is.null(x)) return(numeric(0))
  vapply(x, from_wire_num, numeric(1), USE.NAMES = FALSE)
}

# 3. INDEX BASE IS ABSENT FROM SOME PAYLOADS AND THAT IS NOT AN ERROR.
#    Verified against the shipped binary: `-a avg` carries no `indexBase` at all
#    because it is keyed by names and has no index to base, while `-a sys`,
#    `-a node` and `-a chain` carry one. In R this is a trap with no error
#    attached, because `NULL - 1L` is `integer(0)` and an index arithmetic on it
#    yields an empty result rather than a failure, so a table would silently
#    come back with no rows. One function decides, and it refuses rather than
#    guessing a base the payload did not state.
index_base <- function(payload) {
  b <- payload[["indexBase"]]
  if (is.null(b)) return(NA_integer_)
  as.integer(b)
}

to_r_index <- function(v, payload) {
  b <- index_base(payload)
  if (is.na(b)) {
    stop("this payload carries no indexBase, so its values are not indices and ",
         "must not be converted", call. = FALSE)
  }
  as.integer(v) - b + 1L
}

# 4. `-n` AND `-c` ARE 1-BASED IN THE C++ CLI, WHICH IS R'S OWN CONVENTION.
#    This is the one place the C++ CLI deliberately differs from the JAR and
#    both Python CLIs (CLI.md), and it happens to land on R's base. A bare
#    pass-through would look like an oversight and invite someone to "fix" it by
#    subtracting one, so the identity is written down, named, and tested.
cli_node_index <- function(i) {
  stopifnot(is.numeric(i), all(i >= 1))
  as.integer(i)
}
cli_class_index <- cli_node_index

#' An average table returned by a solver
#'
#' A \code{data.frame} carrying the solve's provenance as attributes: the
#' resolved \code{method}, the \code{arith}, the iteration count, and any
#' warning the engine raised.
#'
#' @name AvgTable
NULL

new_avg_table <- function(cols, meta, payload_type = NA_character_) {
  df <- as.data.frame(cols, stringsAsFactors = FALSE, check.names = FALSE)
  attr(df, "line_meta") <- meta
  attr(df, "line_type") <- payload_type
  class(df) <- c("line_avg_table", "data.frame")
  df
}

#' The provenance of a result table
#'
#' The resolved method, the arithmetic, the iteration count and any warning the
#' engine raised, carried as an attribute rather than as a column because they
#' describe the solve and not a row.
#'
#' @param x A table returned by a solver.
#' @return A list with \code{method}, \code{arith}, \code{iter},
#'   \code{converged}, \code{warning} and \code{timed_out}.
#' @export
solver_meta <- function(x) attr(x, "line_meta")

# Assemble one analysis payload into a data.frame.
#
# The column ORDER is the engine's own reading order and not alphabetical: the
# JSON object sorts its keys, so reconstructing Station, JobClass, QLen, Util,
# RespT, ResidT, ArvR, Tput has to be done explicitly or the table arrives in an
# order no other codebase prints.
AVG_COL_ORDER <- c("Station", "Node", "Chain", "JobClass", "JobClasses",
                   "QLen", "Util", "RespT", "ResidT", "ArvR", "Tput",
                   "SysRespT", "SysTput", "ListCost",
                   "Qlower", "Qupper", "Tlower", "Tupper")

# NOT EVERY LIST IN A PAYLOAD IS A COLUMN, and guessing cost three defects at
# once. `-s ldes` carries a `CI` that is a NAMED object -- QNCI, RNCI, TNCI,
# UNCI, WNCI, ANCI -- each holding a per-station nest. Read as a column it has
# six elements against the table's two, and the old reader first crashed inside
# vapply ("values must be length 1"), then, once that was patched, RECYCLED the
# real columns from two rows to six. A silently tripled table is far worse than
# a crash.
#
# Two rules settle it, and both come from the data rather than from a guess:
#
#   1. A COLUMN IS AN UNNAMED LIST. JSON objects arrive named and JSON arrays do
#      not, so a named list is a nested structure, never a column.
#   2. THE ROW COUNT COMES FROM THE KEY COLUMNS, never from whichever list
#      happens to be longest, and a list of any other length is not a column of
#      this table. Nothing is recycled.
#
# What is not a column is recorded by name in the `line_skipped` attribute and
# stays reachable through `analysis(raw = TRUE)`. Dropping it silently would
# lose the simulator's own error bars with nothing to point at.
KEY_COLUMNS <- c("Station", "Node", "Chain", "JobClass", "JobClasses", "SysClass")

table_from_payload <- function(payload, meta) {
  if (!is.null(payload$truncation)) {
    meta$truncation <- payload$truncation
    meta$truncation$cutoff <- do.call(rbind, lapply(meta$truncation$cutoff, unlist))
  }
  keys <- setdiff(names(payload), c("type", "indexBase", "truncation"))
  ordered <- c(intersect(AVG_COL_ORDER, keys), setdiff(keys, AVG_COL_ORDER))

  # The table is as long as its key columns say. A payload with none (a scalar
  # report) has no rows to disagree about, so the first plain column sets it.
  nrows <- NA_integer_
  for (k in intersect(KEY_COLUMNS, keys)) {
    v <- payload[[k]]
    if (is.list(v) && is.null(names(v))) { nrows <- length(v); break }
  }

  cols <- list()
  skipped <- character(0)
  for (k in ordered) {
    v <- payload[[k]]
    if (!is.list(v)) next                 # a scalar annotation, not a column
    if (!is.null(names(v))) {             # rule 1: named means nested
      skipped <- c(skipped, k)
      next
    }
    if (is.na(nrows)) nrows <- length(v)
    if (length(v) != nrows) {             # rule 2: wrong length, not a column
      skipped <- c(skipped, k)
      next
    }
    if (!all(vapply(v, function(e) length(e) <= 1L, logical(1)))) {
      skipped <- c(skipped, k)
      next
    }
    cols[[k]] <- if (all(vapply(v, function(e) is.null(e) || is.character(e), logical(1)))) {
      chr_column(v)
    } else {
      num_column(v)
    }
  }
  out <- new_avg_table(cols, meta, payload[["type"]] %||% NA_character_)
  if (length(skipped)) attr(out, "line_skipped") <- skipped
  out
}

# A LAYERED SOLVE IS ROW-ORIENTED, and the column reader above cannot read it.
# `-s ln`, `-s lqns` and `-s ldes` on an .lqnx document emit
# {"arith", "iterations", ..., "rows": [{"node", "type", "QLen", ...}, ...]}:
# one record per processor, task, entry and activity, with no analysis-named
# payload. payload_of() took `iterations` for the payload, and every layered
# avg_table() died on `payload[["type"]]`. A metric the layered solver does not
# define for an element (a processor's RespT) arrives as null and stays NA.
LAYERED_METRICS <- c("QLen", "Util", "RespT", "ResidT", "Tput")

is_layered_doc <- function(doc) {
  r <- doc$rows
  is.list(r) && is.null(names(r)) && length(r) > 0L &&
    is.list(r[[1L]]) && !is.null(r[[1L]]$node)
}

layered_table_from_doc <- function(doc, meta) {
  rows <- doc$rows
  pick <- function(k) lapply(rows, function(r) r[[k]])
  cols <- list(Node = chr_column(pick("node")), NodeType = chr_column(pick("type")))
  for (k in LAYERED_METRICS) cols[[k]] <- num_column(pick(k))
  new_avg_table(cols, meta, "LayeredAvgTable")
}

meta_from_doc <- function(doc) {
  list(
    method    = doc$method %||% NA_character_,
    arith     = doc$arith %||% NA_character_,
    # The layered documents spell the count `iterations`.
    iter      = if (!is.null(doc$iter)) as.integer(doc$iter) else
                if (!is.null(doc$iterations)) as.integer(doc$iterations) else NA_integer_,
    converged = doc$converged,
    warning   = doc$warning,
    # options.timeout: TRUE only when the wall-clock budget cut the solve short
    # and the table is the interim solution. The engine emits the key only then.
    timed_out = isTRUE(doc$timedOut)
  )
}

# A NON-CONVERGED SOLVE MUST WARN. The same model under Python warns and under R
# would otherwise be silent, and a caller comparing the two would conclude the R
# answer was the better one. The engine reports convergence only when it has an
# opinion, so a NULL is "not an iterative method" and not "did not converge".
warn_if_unconverged <- function(meta) {
  if (identical(meta$converged, FALSE)) {
    # AN ITERATION COUNT IS NOT ALWAYS WHAT FAILED TO CONVERGE. An iterative
    # analytical solver reports how many iterates it spent; a SIMULATOR reports
    # `converged: FALSE` to mean it did not reach its confidence target, and
    # carries no `iter` at all. Printing "after NA iterations" for the second
    # case describes the wrong quantity and reads as a bug in the reader.
    warning(if (is.na(meta$iter))
              "the solve reported that it did not converge; the table below is what it reached, not a converged solution. For a simulator, widen the run (samples) or read the CI columns."
            else
              sprintf("the solve did not converge after %s iterations; the table below is the last iterate, not a solution",
                      format(meta$iter)),
            call. = FALSE)
  }
  if (!is.null(meta$warning) && nzchar(meta$warning)) {
    warning(meta$warning, call. = FALSE)
  }
  # The engine's own timeout warning goes to its captured stderr, which a
  # successful run does not surface, so the R side says it from the flag.
  if (isTRUE(meta$timed_out)) {
    warning("the solve stopped early on the wall-clock time budget (options.timeout); ",
            "the returned metrics are the interim solution", call. = FALSE)
  }
  invisible(NULL)
}

# FIVE SIGNIFICANT DIGITS, PER CELL, AND NOT FIVE DECIMALS.
#
# This reproduces _matlab_format_float in python/line_solver/indexed_table.py so
# an R table and a Python table of the same solve read identically. It is
# deliberately NOT print(df, digits = 5): format.data.frame computes ONE format
# for a whole column, so a single 8-digit value there widens every cell beside
# it and the column stops matching the other codebases. Formatting each cell on
# its own is the only way to get the reference's output.
format_cell <- function(x) {
  if (is.na(x)) return("NaN")
  if (is.infinite(x)) return(if (x > 0) "Inf" else "-Inf")
  a <- abs(x)
  if (a == 0 || (a >= 1e-4 && a < 1e5)) sprintf("%.5g", x) else sprintf("%.4e", x)
}

#' @export
print.line_avg_table <- function(x, ...) {
  if (nrow(x) == 0L) {
    cat("<empty table>\n")
  } else {
    ch <- as.data.frame(lapply(x, function(col) {
      if (is.numeric(col)) vapply(col, format_cell, character(1)) else as.character(col)
    }), stringsAsFactors = FALSE, check.names = FALSE)
    rownames(ch) <- rownames(x)
    print.data.frame(ch, ...)
  }
  m <- attr(x, "line_meta")
  if (!is.null(m)) {
    bits <- c()
    if (!is.na(m$method)) bits <- c(bits, paste0("method=", m$method))
    if (!is.na(m$arith))  bits <- c(bits, paste0("arith=", m$arith))
    if (!is.na(m$iter))   bits <- c(bits, paste0("iter=", m$iter))
    if (identical(m$converged, FALSE)) bits <- c(bits, "NOT CONVERGED")
    if (length(bits)) cat("# ", paste(bits, collapse = "  "), "\n", sep = "")
  }
  invisible(x)
}

#' One cell of a result table, by station and class name
#'
#' The engine drops a (station, class) row whose metrics are all exactly zero,
#' so a name pair that is absent is a zero rather than a gap. This returns 0 for
#' such a pair and \code{NA} only for a column the solver did not compute.
#'
#' @param tbl A table returned by a solver.
#' @param column Column name, e.g. \code{"QLen"}.
#' @param station Station name.
#' @param jobclass Class name.
#' @export
tget <- function(tbl, column, station, jobclass = NULL) {
  stopifnot(inherits(tbl, "line_avg_table"))
  if (!column %in% names(tbl)) {
    stop(sprintf("no column '%s'; this table has: %s", column,
                 paste(names(tbl), collapse = ", ")), call. = FALSE)
  }
  key <- if ("Station" %in% names(tbl)) tbl$Station else tbl$Node
  sel <- key == station
  if (!is.null(jobclass) && "JobClass" %in% names(tbl)) sel <- sel & tbl$JobClass == jobclass
  if (!any(sel)) return(0)
  tbl[[column]][which(sel)[1L]]
}

# THE TABLE IS NOT A COMPLETE GRID, so a matrix cannot be built by reshaping it.
# emit_avg_table_named drops any (station, class) row whose six metrics are all
# exactly zero, which means the table's dimensions do not imply the model's.
# Allocate the full grid from the MODEL and scatter by NAME, which is what
# avg_matrices_from_results does on the Python side.
#
# Note the engine drops on EXACT zero while Python drops on "no metric > 0 and
# not NaN". R talks to the C++ engine, so it mirrors the C++ rule.
avg_matrix <- function(tbl, column, stations, classes) {
  M <- matrix(0, nrow = length(stations), ncol = length(classes),
              dimnames = list(stations, classes))
  if (nrow(tbl) == 0L) return(M)
  key <- if ("Station" %in% names(tbl)) tbl$Station else tbl$Node
  for (i in seq_len(nrow(tbl))) {
    r <- match(key[i], stations)
    k <- match(tbl$JobClass[i], classes)
    if (!is.na(r) && !is.na(k)) M[r, k] <- tbl[[column]][i]
  }
  M
}
