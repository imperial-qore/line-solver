# Wire primitives: turning an assembled document into JSON text.
#
# WHY THIS DOES NOT USE jsonlite::toJSON TO EMIT NUMBERS.
#
# The wire convention, stated in the schema and implemented by every other
# writer, is that a number crosses as its SHORTEST ROUND-TRIPPING DECIMAL
# LITERAL -- what Python's repr() gives and what nlohmann's Grisu gives. R has
# no such formatter and jsonlite cannot be made to produce one:
#
#   digits = 4  (the DEFAULT)  3.000000000003 -> 3            model changed
#   digits = NA ("maximum")    1/3 -> 0.333333333333333       15 digits, LOSSY
#                              0.1+0.2 -> 0.3                 not the same double
#   digits = 17                0.1 -> 0.10000000000000001     exact but not shortest
#
# digits = NA is the trap, because it is documented as maximum precision and is
# exact for most values -- so it passes every test written with round numbers
# and silently rounds the one model that has a computed rate in it. Measured on
# this tree: round-tripping example.json through digits = NA changes two values
# by one ulp.
#
# So numbers are formatted here, by trying increasing precision until the text
# reads back as the same double. jsonlite is still used for PARSING, where none
# of this applies.
#
# THE OTHER THREE TRAPS, all verified against jsonlite on this tree:
#  - auto_unbox collapses ANY length-1 vector, so a single-phase HyperExp's p[]
#    would become a scalar. Scalars here are marked explicitly with sc().
#  - list() emits [] and a NULL member emits {}. Neither is ever legal, so
#    empties are dropped: an absent key means not configured.
#  - a matrix is emitted row-major, which is what the wire wants.

# Java's Integer.MAX_VALUE, which is how an infinite multiplicity crosses.
# Deliberately NOT GlobalConstants.MaxInt, as linemodel_io.py insists.
INF_MULTIPLICITY <- .Machine$integer.max

#' Mark a value as a JSON scalar rather than a one-element array
#' @param x A length-1 value.
#' @export
sc <- function(x) structure(x, class = "line_scalar")

is_sc <- function(x) inherits(x, "line_scalar")

#' @keywords internal
num_str <- function(x) {
  # JSON HAS NO INFINITY LITERAL. The canonical spelling every writer uses is
  # the STRING "Infinity"/"-Infinity", and null for NaN.
  #
  # This matters more than it looks: the C++ reader (network_reader.h
  # num_from_json) ALSO accepts "Inf"/"inf"/"NaN"/"nan", which is exactly R's
  # own native spelling. So a writer that emitted R's spelling would be
  # accepted by the C++ engine and REJECTED by the JAR and MATLAB. A near-miss
  # like that is worse than an error, because it passes the test you happen to
  # run.
  if (is.na(x) && !is.nan(x)) return("null")
  if (is.nan(x)) return("null")
  if (is.infinite(x)) return(if (x > 0) '"Infinity"' else '"-Infinity"')
  # A whole number prints without a decimal point. Guarded by magnitude and
  # NOT by as.integer(), which overflows above 2^31 and would return NA.
  if (abs(x) < 1e15 && x == round(x)) return(sprintf("%.0f", x))
  for (d in 1:17) {
    s <- sprintf("%.*g", d, x)
    if (!is.na(suppressWarnings(as.numeric(s))) && as.numeric(s) == x) return(s)
  }
  sprintf("%.17g", x)
}

esc <- function(s) {
  s <- enc2utf8(as.character(s))
  s <- gsub("\\", "\\\\", s, fixed = TRUE)
  s <- gsub('"', '\\"', s, fixed = TRUE)
  s <- gsub("\n", "\\n", s, fixed = TRUE)
  s <- gsub("\r", "\\r", s, fixed = TRUE)
  s <- gsub("\t", "\\t", s, fixed = TRUE)
  paste0('"', s, '"')
}

atom <- function(x) {
  if (is.null(x)) return("null")
  if (is.logical(x)) return(if (is.na(x)) "null" else if (x) "true" else "false")
  if (is.numeric(x)) return(num_str(as.numeric(x)))
  esc(x)
}

emit <- function(x, ind, lvl) {
  pad  <- if (ind) strrep(" ", 2 * lvl) else ""
  pad1 <- if (ind) strrep(" ", 2 * (lvl + 1)) else ""
  nl   <- if (ind) "\n" else ""
  sep  <- if (ind) ", " else ","

  if (is_sc(x)) return(atom(unclass(x)))
  if (is.null(x)) return("null")

  if (is.matrix(x)) {   # row-major, as the wire wants
    rows <- vapply(seq_len(nrow(x)), function(i)
      paste0("[", paste(vapply(x[i, ], atom, character(1)), collapse = ","), "]"),
      character(1))
    return(paste0("[", paste(rows, collapse = ","), "]"))
  }

  if (is.list(x)) {
    if (!length(x)) return(if (is.null(names(x))) "[]" else "{}")
    if (is.null(names(x))) {
      parts <- vapply(x, emit, character(1), ind = ind, lvl = lvl + 1L)
      if (!ind) return(paste0("[", paste(parts, collapse = ","), "]"))
      return(paste0("[", nl, pad1, paste(parts, collapse = paste0(",", nl, pad1)),
                    nl, pad, "]"))
    }
    parts <- vapply(seq_along(x), function(i)
      paste0(esc(names(x)[i]), if (ind) ": " else ":",
             emit(x[[i]], ind, lvl + 1L)), character(1))
    if (!ind) return(paste0("{", paste(parts, collapse = ","), "}"))
    return(paste0("{", nl, pad1, paste(parts, collapse = paste0(",", nl, pad1)),
                  nl, pad, "}"))
  }

  # A bare vector is an ARRAY, never a scalar. sc() is the only way to a scalar.
  paste0("[", paste(vapply(x, atom, character(1)), collapse = ","), "]")
}

#' @keywords internal
drop_empty <- function(x) {
  if (is_sc(x) || !is.list(x) || is.matrix(x)) return(x)
  nm <- names(x)
  x <- lapply(x, drop_empty)
  # An ARRAY is positional: an empty element is a value ([]), and dropping it
  # would shift every element after it. Only an object's members are pruned.
  if (is.null(nm)) return(x[!vapply(x, is.null, logical(1))])
  keep <- !vapply(x, function(v)
    is.null(v) || (is.list(v) && !is.matrix(v) && length(v) == 0L), logical(1))
  x[keep]
}

#' @keywords internal
to_wire_json <- function(doc, pretty = FALSE) {
  emit(drop_empty(doc), ind = isTRUE(pretty), lvl = 0L)
}

# A value in ORDINARY R form to wire form, for the keys this package carries
# without a typed representation of its own: a distribution becomes its wire
# object, a length-1 atomic becomes a scalar, a longer vector or a matrix stays an
# array, and a list recurses with its names kept. `I(x)` marks a length-1 vector
# that must stay an ARRAY, which is the one case the rule cannot infer.
#
# A document read back by load_model() arrives parsed with simplifyVector =
# FALSE, where every JSON array is an R list and every atomic is a scalar, so a
# key passed through this function re-emits exactly what was read.
auto_wire <- function(x) {
  if (is.null(x) || is_sc(x)) return(x)
  if (inherits(x, "line_dist")) return(dist_to_wire(x))
  if (inherits(x, "AsIs")) { x <- unclass(x); return(if (is.list(x)) lapply(x, auto_wire) else x) }
  if (is.matrix(x)) return(x)
  if (is.list(x)) {
    out <- lapply(x, auto_wire)
    names(out) <- names(x)
    return(out)
  }
  if (length(x) == 1L) return(sc(x))
  x
}
