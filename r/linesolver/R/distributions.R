# Distribution constructors.
#
# A distribution is INERT: it has no identity, is never mutated, and is already
# the wire shape, so it is a plain S3 object and not R6. `Exp(1)` records
# {"type":"Exp","params":{"lambda":1}} and NOTHING ELSE. No mean, no SCV, no
# phase-type representation is derived here: fitting is the engine's job, and a
# second place that computes moments is a second place they can disagree.
#
# SCALAR VERSUS ARRAY IS DECLARED, NOT INFERRED. jsonlite's auto_unbox collapses
# any length-1 vector, so a single-phase HyperExp's p[] would silently become a
# scalar. This package therefore serialises with auto_unbox = FALSE and unboxes
# exactly the fields named below. The parameter names and shapes come from the
# `Distribution.params` description in doc/line-model.schema.json, which is the
# authoritative list.

# Parameters that are VECTORS or MATRICES; everything else is a scalar and is
# unboxed on the way out. Keyed by distribution type.
.dist_array_params <- list(
  HyperExp        = c("p", "lambda"),
  Coxian          = c("mu", "phi"),
  DiscreteSampler = c("p", "x"),
  EmpiricalCDF    = c("x", "F"),
  NHPP            = c("breakpoints", "rates"),
  ME              = c("alpha", "A"),
  RAP             = c("H0", "H1"),
  DMAP            = c("D0", "D1"),
  BMAP            = c("D"),
  MarkedMMPP      = c("D"),
  # The SCHEDULE families. Every parameter is an array: `breakpoints` is the
  # boundary vector, and `D0`/`D1`/`S`/`alpha`/`D1k`/`exit`/`D1kb` are nested
  # arrays over segments (and, for the marked and batch ones, over marks and
  # batch sizes as well). Only `cyclic` is a scalar.
  MAPt            = c("breakpoints", "D0", "D1"),
  PHt             = c("breakpoints", "alpha", "S"),
  MPH             = c("alpha", "S", "exit"),
  MMAPt           = c("breakpoints", "D0", "D1k"),
  MPHt            = c("breakpoints", "alpha", "S", "exit"),
  BMMAPt          = c("breakpoints", "D0", "D1kb")
)

# A nested list of matrices, in the shape jsonlite emits for the schedule
# families: segments (then marks, then batch sizes) as JSON ARRAYS OF ARRAYS,
# never a flattened numeric vector. `lapply(as.matrix)` is what keeps a
# one-phase segment a 1x1 matrix rather than a bare number.
.segs <- function(x, what, fn) {
  if (!is.list(x))
    stop(sprintf("%s: %s must be a list, one entry per segment", fn, what), call. = FALSE)
  lapply(x, as.matrix)
}

.rows <- function(x, what, fn) {
  if (!is.list(x))
    stop(sprintf("%s: %s must be a list, one entry per segment", fn, what), call. = FALSE)
  lapply(x, as.numeric)
}

.dist <- function(type, params = list()) {
  params <- params[!vapply(params, is.null, logical(1))]
  structure(list(type = type, params = params),
            class = c(paste0("line_dist_", tolower(type)), "line_dist"))
}

# A DISTRIBUTION IS A FUNCTION AND EVERY OTHER CONSTRUCTOR HERE IS AN R6 CLASS,
# so `Exp$new(1)` is the mistake this API invites: `Source$new(model, "Source")`,
# `Queue$new(...)` and `OpenClass$new(...)` all take `$new`, and the reader has no
# reason to expect the distributions not to. Unguarded, R answers that with
# `object of type 'closure' is not subsettable`, which names neither `Exp` nor the
# spelling that works, and which a newcomer reads as a bug in the package.
#
# The same reasoning as `SchedStrategy$TYPO`: a wrong name should say what the
# right one is. `$` DISPATCHES ON A CLASSED CLOSURE, so marking the constructors
# costs nothing at call time -- they stay ordinary functions, `is.function()` is
# still TRUE and `sapply(x, Exp)` still works -- and only `$` and `[[` change.
#' @export
`$.line_dist_ctor` <- function(x, name) {
  stop(sprintf(
    "%s is a function, not an R6 generator: write %s(...) rather than %s$%s(...).\n  The nodes and classes take $new(); the distributions do not.",
    .ctor_name(x), .ctor_name(x), .ctor_name(x), name), call. = FALSE)
}

#' @export
`[[.line_dist_ctor` <- `$.line_dist_ctor`

# The constructor does not know its own name, so carry it: the error above is
# worth much less if it has to say "this function".
.ctor_name <- function(x) attr(x, "line_ctor_name") %||% "the distribution"

.ctor <- function(nm, fn) {
  attr(fn, "line_ctor_name") <- nm
  class(fn) <- c("line_dist_ctor", "function")
  fn
}

#' @export
print.line_dist_ctor <- function(x, ...) {
  y <- x
  attr(y, "line_ctor_name") <- NULL
  class(y) <- NULL
  print(y, ...)
  invisible(x)
}

#' @export
print.line_dist <- function(x, ...) {
  # A block-form distribution (MAP, PH, APH, MMAP) carries `value`, not `params`.
  fields <- if (is.null(x$block)) x$params else x$value
  p <- vapply(names(fields), function(k) {
    v <- fields[[k]]
    sprintf("%s=%s", k,
            if (length(v) == 1L && !is.matrix(v)) format(v)
            else sprintf("<%s>", paste(dim(v) %||% length(v), collapse = "x")))
  }, character(1))
  cat(sprintf("%s(%s)\n", x$type, paste(p, collapse = ", ")))
  invisible(x)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

.chk_pos <- function(v, what, fn) {
  if (!is.numeric(v) || anyNA(v) || any(v <= 0))
    stop(sprintf("%s: %s must be positive and finite", fn, what), call. = FALSE)
  invisible(TRUE)
}

# --- continuous -------------------------------------------------------------

#' Distributions
#'
#' Constructors for the service, arrival and think-time distributions the LINE
#' engine accepts. Each returns an inert object carrying the wire
#' representation; nothing is fitted or derived in R.
#'
#' These are plain FUNCTIONS, so the idiom is `Exp(1)` and not `Exp$new(1)`:
#' the nodes and job classes are R6 generators and take `$new()`, the
#' distributions do not. Writing `$new` on one is refused by name rather than
#' left to R's `object of type 'closure' is not subsettable`.
#'
#' `Gamma()` MASKS \code{stats::Gamma()}, the GLM family, and the package says so
#' when it is attached. Both are reachable: write `stats::Gamma()` for the
#' family and `Gamma(shape, scale)` for the distribution.
#'
#' @param lambda,k,p,mu,phi,alpha,beta,sigma,a,b,scale,n,s,value,min,max,x,F Distribution parameters, as named by the `line-model` schema.
#' @param fileName Path to a trace file, for `Replayer`.
#' @param mean Optional mean, for `Replayer`.
#' @param breakpoints,rates,cyclic Piecewise-constant intensity schedule, for `NHPP`.
#' @param lambda0,lambda1,sigma0,sigma1 Two-state modulated parameters, for `MMPP2`.
#' @param D0,D1,H0,H1,A Matrix parameters of the correlated point processes.
#' @param S,exit,D1k,D1kb Per-segment sub-generators, marked exit vectors, marked
#'   arrival blocks and marked BATCH blocks of the schedule families. Each is a
#'   list nested outermost-first: `D1k[[mark]][[segment]]`, and
#'   `D1kb[[mark]][[batch]][[segment]]`.
#' @name Distributions
NULL

#' @rdname Distributions
#' @export
Exp <- function(lambda) { .chk_pos(lambda, "lambda", "Exp"); .dist("Exp", list(lambda = lambda)) }

#' @rdname Distributions
#' @export
Erlang <- function(lambda, k) {
  .chk_pos(lambda, "lambda", "Erlang")
  if (length(k) != 1L || k < 1 || k != round(k))
    stop("Erlang: k must be a positive whole number", call. = FALSE)
  .dist("Erlang", list(lambda = lambda, k = as.integer(k)))
}

#' @rdname Distributions
#' @export
HyperExp <- function(p, lambda) {
  if (length(p) != length(lambda))
    stop("HyperExp: p and lambda must have the same length", call. = FALSE)
  .chk_pos(lambda, "lambda", "HyperExp")
  .dist("HyperExp", list(p = as.numeric(p), lambda = as.numeric(lambda)))
}

#' @rdname Distributions
#' @export
Coxian <- function(mu, phi) {
  .chk_pos(mu, "mu", "Coxian")
  .dist("Coxian", list(mu = as.numeric(mu), phi = as.numeric(phi)))
}

#' @rdname Distributions
#' @export
Det <- function(value) .dist("Det", list(value = value))

#' @rdname Distributions
#' @export
Uniform <- function(a, b) {
  if (b < a) stop("Uniform: b must not be less than a", call. = FALSE)
  .dist("Uniform", list(a = a, b = b))
}

#' @rdname Distributions
#' @export
Gamma <- function(alpha, beta) .dist("Gamma", list(alpha = alpha, beta = beta))

#' @rdname Distributions
#' @export
Pareto <- function(alpha, scale) .dist("Pareto", list(alpha = alpha, scale = scale))

#' @rdname Distributions
#' @export
Weibull <- function(alpha, beta) .dist("Weibull", list(alpha = alpha, beta = beta))

#' @rdname Distributions
#' @export
Lognormal <- function(mu, sigma) .dist("Lognormal", list(mu = mu, sigma = sigma))

#' @rdname Distributions
#' @export
Normal <- function(mu, sigma) .dist("Normal", list(mu = mu, sigma = sigma))

#' @rdname Distributions
#' @export
Immediate <- function() .dist("Immediate")

#' @rdname Distributions
#' @export
Disabled <- function() .dist("Disabled")

#' @rdname Distributions
#' @export
Replayer <- function(fileName, mean = NULL)
  .dist("Replayer", list(fileName = fileName, mean = mean))

# --- discrete ---------------------------------------------------------------

#' @rdname Distributions
#' @export
Geometric <- function(p) .dist("Geometric", list(p = p))

#' @rdname Distributions
#' @export
Bernoulli <- function(p) .dist("Bernoulli", list(p = p))

#' @rdname Distributions
#' @export
Binomial <- function(n, p) .dist("Binomial", list(n = as.integer(n), p = p))

#' @rdname Distributions
#' @export
Poisson <- function(lambda) .dist("Poisson", list(lambda = lambda))

#' @rdname Distributions
#' @export
DiscreteUniform <- function(min, max)
  .dist("DiscreteUniform", list(min = as.integer(min), max = as.integer(max)))

#' @rdname Distributions
#' @export
Zipf <- function(s, n) .dist("Zipf", list(s = s, n = as.integer(n)))

#' @rdname Distributions
#' @export
DiscreteSampler <- function(p, x = NULL)
  .dist("DiscreteSampler", list(p = as.numeric(p),
                                x = if (!is.null(x)) as.numeric(x)))

#' @rdname Distributions
#' @export
EmpiricalCDF <- function(x, F)
  .dist("EmpiricalCDF", list(x = as.numeric(x), F = as.numeric(F)))

# --- correlated / point processes -------------------------------------------

#' @rdname Distributions
#' @export
NHPP <- function(breakpoints, rates, cyclic = TRUE) {
  if (length(breakpoints) != length(rates) + 1L)
    stop("NHPP: breakpoints must be one longer than rates", call. = FALSE)
  .dist("NHPP", list(breakpoints = as.numeric(breakpoints),
                     rates = as.numeric(rates), cyclic = cyclic))
}

#' @rdname Distributions
#' @export
MMPP2 <- function(lambda0, lambda1, sigma0, sigma1)
  .dist("MMPP2", list(lambda0 = lambda0, lambda1 = lambda1,
                      sigma0 = sigma0, sigma1 = sigma1))

#' @rdname Distributions
#' @export
ME <- function(alpha, A) .dist("ME", list(alpha = as.numeric(alpha), A = as.matrix(A)))

#' @rdname Distributions
#' @export
RAP <- function(H0, H1) .dist("RAP", list(H0 = as.matrix(H0), H1 = as.matrix(H1)))

#' @rdname Distributions
#' @export
DMAP <- function(D0, D1) .dist("DMAP", list(D0 = as.matrix(D0), D1 = as.matrix(D1)))

# --- time-inhomogeneous and marked families ---------------------------------
#
# These carry a PIECEWISE-CONSTANT SCHEDULE: segment j is in force on
# [breakpoints[j], breakpoints[j+1]) and `breakpoints` is therefore one entry
# longer than the segment lists. `cyclic = TRUE` repeats the schedule with the
# horizon as period; FALSE freezes the process past it, which is a transient
# construct that stops emitting.
#
# Nothing is derived here, as everywhere else in this package: a marked family
# carries only its per-mark blocks and a batch family only its per-(mark, batch)
# blocks. The engine sums them into the aggregates, so the document cannot carry
# a level that disagrees with the blocks adding up to it.

#' @rdname Distributions
#' @export
MAPt <- function(breakpoints, D0, D1, cyclic = TRUE) {
  if (length(breakpoints) != length(D0) + 1L)
    stop("MAPt: breakpoints must be one longer than the number of segments", call. = FALSE)
  .dist("MAPt", list(breakpoints = as.numeric(breakpoints),
                     D0 = .segs(D0, "D0", "MAPt"), D1 = .segs(D1, "D1", "MAPt"),
                     cyclic = cyclic))
}

#' @rdname Distributions
#' @export
PHt <- function(breakpoints, alpha, S, cyclic = TRUE) {
  if (length(breakpoints) != length(S) + 1L)
    stop("PHt: breakpoints must be one longer than the number of segments", call. = FALSE)
  .dist("PHt", list(breakpoints = as.numeric(breakpoints),
                    alpha = .rows(alpha, "alpha", "PHt"), S = .segs(S, "S", "PHt"),
                    cyclic = cyclic))
}

#' @rdname Distributions
#' @export
MPH <- function(alpha, S, exit) {
  if (!is.list(exit))
    stop("MPH: exit must be a list of one vector per mark", call. = FALSE)
  .dist("MPH", list(alpha = as.numeric(alpha), S = as.matrix(S),
                    exit = lapply(exit, as.numeric)))
}

#' @rdname Distributions
#' @export
MMAPt <- function(breakpoints, D0, D1k, cyclic = TRUE) {
  if (length(breakpoints) != length(D0) + 1L)
    stop("MMAPt: breakpoints must be one longer than the number of segments", call. = FALSE)
  if (!is.list(D1k) || !length(D1k))
    stop("MMAPt: D1k must be a non-empty list, one entry per mark", call. = FALSE)
  .dist("MMAPt", list(breakpoints = as.numeric(breakpoints),
                      D0 = .segs(D0, "D0", "MMAPt"),
                      D1k = lapply(D1k, .segs, "a mark block", "MMAPt"),
                      cyclic = cyclic))
}

#' @rdname Distributions
#' @export
MPHt <- function(breakpoints, alpha, S, exit, cyclic = TRUE) {
  if (length(breakpoints) != length(S) + 1L)
    stop("MPHt: breakpoints must be one longer than the number of segments", call. = FALSE)
  if (!is.list(exit) || !length(exit))
    stop("MPHt: exit must be a non-empty list, one entry per mark", call. = FALSE)
  .dist("MPHt", list(breakpoints = as.numeric(breakpoints),
                     alpha = .rows(alpha, "alpha", "MPHt"), S = .segs(S, "S", "MPHt"),
                     exit = lapply(exit, .rows, "an exit vector", "MPHt"),
                     cyclic = cyclic))
}

#' @rdname Distributions
#' @export
BMMAPt <- function(breakpoints, D0, D1kb, cyclic = TRUE) {
  if (length(breakpoints) != length(D0) + 1L)
    stop("BMMAPt: breakpoints must be one longer than the number of segments", call. = FALSE)
  if (!is.list(D1kb) || !length(D1kb))
    stop("BMMAPt: D1kb must be a non-empty list, one entry per mark", call. = FALSE)
  nb <- length(D1kb[[1L]])
  for (blk in D1kb) {
    if (!is.list(blk) || length(blk) != nb)
      stop("BMMAPt: the batch axis is dense; every mark must declare the same batch ",
           "sizes (use a zero block for an unused size)", call. = FALSE)
  }
  .dist("BMMAPt", list(breakpoints = as.numeric(breakpoints),
                       D0 = .segs(D0, "D0", "BMMAPt"),
                       D1kb = lapply(D1kb, function(blk)
                         lapply(blk, .segs, "a batch block", "BMMAPt")),
                       cyclic = cyclic))
}

# MAP, MMAP, PH and APH carry a dedicated block (`map`, `mmap`, `ph`) rather
# than `params`, per the schema. The phase-type block names its sub-generator
# `T` (PHSpec), which is what every reader looks for: the C++ engine refuses a
# `ph` block without it, so the R argument name `A` does not cross the wire. The block name is recorded on the object and
# the serialiser emits it in place of `params`.
.dist_block <- function(type, block, value) {
  d <- .dist(type)
  d$params <- NULL
  d$block <- block
  d$value <- value
  d
}

#' @rdname Distributions
#' @export
MAP <- function(D0, D1)
  .dist_block("MAP", "map", list(D0 = as.matrix(D0), D1 = as.matrix(D1)))

#' @rdname Distributions
#' @export
PH <- function(alpha, A)
  .dist_block("PH", "ph", list(alpha = as.numeric(alpha), T = as.matrix(A)))

#' @rdname Distributions
#' @export
APH <- function(alpha, A)
  .dist_block("APH", "ph", list(alpha = as.numeric(alpha), T = as.matrix(A)))


#' @rdname Distributions
#' @export
MMAP <- function(D0, D1k) {
  if (!is.list(D1k) || !length(D1k))
    stop("MMAP: D1k must be a non-empty list, one arrival matrix per mark", call. = FALSE)
  .dist_block("MMAP", "mmap", list(D0 = as.matrix(D0), D1k = lapply(D1k, as.matrix)))
}

#' @rdname Distributions
#' @param D For `BMAP`, the block list `D0, D1, ..., Dk` where `Dj` releases a
#'   batch of `j` jobs; for `MarkedMMPP`, `D0` followed by one block per mark.
#' @export
BMAP <- function(D) {
  if (!is.list(D) || length(D) < 2L)
    stop("BMAP: D must be a list D0, D1, ..., Dk of at least two matrices", call. = FALSE)
  .dist("BMAP", list(D = lapply(D, as.matrix)))
}

#' @rdname Distributions
#' @param K Number of marks, for `MarkedMMPP`.
#' @export
MarkedMMPP <- function(D, K = length(D) - 1L) {
  if (!is.list(D) || length(D) < 2L)
    stop("MarkedMMPP: D must be a list D0, D1, ..., DK of at least two matrices",
         call. = FALSE)
  .dist("MarkedMMPP", list(D = lapply(D, as.matrix), K = as.integer(K)))
}

#' @rdname Distributions
#' @param mu1,mu2,phi1 Phase rates and the completion probability after phase 1,
#'   for `Cox2`.
#' @export
Cox2 <- function(mu1, mu2, phi1) {
  .chk_pos(c(mu1, mu2), "the phase rates", "Cox2")
  .dist("Cox2", list(mu1 = mu1, mu2 = mu2, phi1 = phi1))
}

#' @rdname Distributions
#' @param distributions,probabilities The alternatives of a discrete `Prior` and
#'   their weights.
#' @export
Prior <- function(distributions, probabilities) {
  if (!is.list(distributions) || !length(distributions) ||
      !all(vapply(distributions, inherits, logical(1), "line_dist")))
    stop("Prior: distributions must be a non-empty list of distributions", call. = FALSE)
  if (length(probabilities) != length(distributions))
    stop("Prior: one probability per alternative", call. = FALSE)
  d <- .dist("Prior")
  d$params <- NULL
  d$prior <- list(distributions = distributions,
                  probabilities = as.numeric(probabilities))
  d
}

#' @rdname Distributions
#' @param param_dist The density of the uncertain parameter, for `PriorContinuous`.
#' @param template A distribution built with `params`, whose parameter(s) named
#'   in `slots` the engine replaces by each sampled value of the parameter.
#' @param slots Names of the parameters of `template` the parameter fills.
#' @export
PriorContinuous <- function(param_dist, template, slots) {
  if (!inherits(param_dist, "line_dist") || !inherits(template, "line_dist"))
    stop("PriorContinuous: param_dist and template must be distributions", call. = FALSE)
  slots <- as.character(slots)
  if (!length(slots) || !all(slots %in% names(template$params)))
    stop(sprintf("PriorContinuous: every slot must name a parameter of the %s template (have: %s)",
                 template$type, paste(names(template$params), collapse = ", ")), call. = FALSE)
  d <- .dist("Prior")
  d$params <- NULL
  d$prior <- list(kind = "continuous", paramDist = param_dist,
                  template = template, slots = slots)
  d
}

# A distribution READ from a document that this package has no constructor for
# (a fitted `fit` block, an expolynomial, a workflow, a family added to the
# schema after this package). It is kept as the parsed wire object and re-emitted
# verbatim, so load_model() and save_model() lose nothing the engine would read.
.dist_raw <- function(j) {
  d <- .dist(j$type)
  d$params <- NULL
  d$raw <- j
  d
}

# MARKED IN ONE PLACE rather than at each of the 42 definitions, which keeps the
# definitions readable and the rule visible as a rule. A constructor added here
# without being added below simply keeps R's default `$` error, so
# test-distributions.R re-derives this list from the namespace and fails if the
# two have drifted apart.
.DIST_CTORS <- c(
  "Exp", "Erlang", "HyperExp", "Coxian", "Det", "Uniform", "Gamma", "Pareto",
  "Weibull", "Lognormal", "Normal", "Immediate", "Disabled", "Replayer",
  "Geometric", "Bernoulli", "Binomial", "Poisson", "DiscreteUniform", "Zipf",
  "DiscreteSampler", "EmpiricalCDF", "NHPP", "MMPP2", "ME", "RAP", "DMAP",
  "MAPt", "PHt", "MPH", "MMAPt", "MPHt", "BMMAPt", "MAP", "PH", "APH",
  "MMAP", "BMAP", "MarkedMMPP", "Cox2", "Prior", "PriorContinuous")

for (.nm in .DIST_CTORS) assign(.nm, .ctor(.nm, get(.nm)))
rm(.nm)
