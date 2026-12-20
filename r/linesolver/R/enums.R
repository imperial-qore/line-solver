# Generated from doc/line-model.schema.json. Do not hand-edit the value lists;
# test-enums.R checks them against the schema and fails when they drift.
#
# ENUMERATIONS CROSS THE WIRE AS NAMES, NEVER AS ORDINALS, because the numeric
# values differ across the MATLAB, Java, Python and C++ codebases (MATLAB's
# ProcessType starts at EXP=0, Python's at EXP=1). So the R value IS the wire
# string: there is no ordinal anywhere in this package and no lookup table that
# can drift.

#' Enumeration namespaces
#'
#' Named lists whose members are the wire strings themselves, e.g.
#' \code{SchedStrategy$FCFS} is \code{"FCFS"}. Unknown member names are
#' refused rather than returning NULL.
#'
#' @name enums
NULL

line_enum <- function(nm, values) {
  structure(as.list(stats::setNames(values, values)),
            class = "line_enum", enum = nm)
}

#' @export
`$.line_enum` <- function(x, name) {
  v <- unclass(x)[[name]]
  if (is.null(v)) {
    stop(sprintf("%s has no member '%s'; valid names are: %s",
                 attr(x, "enum"), name,
                 paste(names(unclass(x)), collapse = ", ")), call. = FALSE)
  }
  v
}

#' @export
`[[.line_enum` <- function(x, i, ...) {
  if (is.character(i)) return(`$.line_enum`(x, i))
  unclass(x)[[i]]
}

#' @export
print.line_enum <- function(x, ...) {
  cat(sprintf("<%s> %d members\n", attr(x, "enum"), length(unclass(x))))
  cat(strwrap(paste(names(unclass(x)), collapse = " "), width = 76,
              prefix = "  "), sep = "\n")
  invisible(x)
}

#' Scheduling disciplines. A Queue with INF is a Delay station in every codebase.
#' @rdname enums
#' @export
# Not in the schema enum (FSP, JOIN, LAS, OI, RAND): defined in python/line_solver/constants.py; the schema enum has not caught up.
SchedStrategy <- line_enum("SchedStrategy", c(
    "INF", "FCFS", "FCFSPR", "FCFSPI", "LCFS", "LCFSPR", "LCFSPI", "SIRO",
    "SJF", "LJF", "PS", "DPS", "GPS", "SEPT", "LEPT", "SRPT", "SRPTPRIO",
    "HOL", "FCFSPRIO", "FORK", "EXT", "REF", "POLLING", "PSPRIO", "DPSPRIO",
    "GPSPRIO", "LCFSPRIO", "LCFSPRPRIO", "LCFSPIPRIO", "FCFSPRPRIO",
    "FCFSPIPRIO", "EDD", "EDF", "LPS", "PSJF", "FB", "LRPT", "SETF", "PAS",
    "FSP", "JOIN", "LAS", "OI", "RAND"))

#' Routing strategies. KCHOICES is spelled SQ on the wire, parameterised by SQParams$d.
#' @rdname enums
#' @export
# Not in the schema enum (SDR): defined in python/line_solver/constants.py; the schema enum has not caught up.
RoutingStrategy <- line_enum("RoutingStrategy", c(
    "RAND", "PROB", "RROBIN", "WRROBIN", "JSQ", "FIRING", "SQ", "DISABLED",
    "SDR"))

#' What a full finite-capacity station does with an arrival.
#' @rdname enums
#' @export
DropRule <- line_enum("DropRule", c(
    "drop", "waitingQueue", "blockingAfterService", "retrial",
    "retrialWithLimit"))

#' Cache replacement policies.
#' @rdname enums
#' @export
ReplacementStrategy <- line_enum("ReplacementStrategy", c(
    "RR", "FIFO", "SFIFO", "LRU", "HLRU", "CLIMB", "QLRU"))

#' Impatience kinds. Note these cross in lower case, unlike the other enums.
#' @rdname enums
#' @export
ImpatienceType <- line_enum("ImpatienceType", c(
    "reneging", "balking", "retrial"))

#' Timing of a Petri-net transition mode: after a firing delay, or at once.
#' @rdname enums
#' @export
# Inline in the schema (TransitionMode.timingStrategy), not a $defs entry.
TimingStrategy <- line_enum("TimingStrategy", c("TIMED", "IMMEDIATE"))

#' Order in which a Petri-net place releases its tokens. The schema also admits
#' the reader alias NORMAL, which this package reads and never writes.
#' @rdname enums
#' @export
# Inline in the schema (Node.departureDiscipline), not a $defs entry.
DepartureDiscipline <- line_enum("DepartureDiscipline", c("Normal", "FIFO"))
