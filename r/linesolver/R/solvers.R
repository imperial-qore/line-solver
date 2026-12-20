# The solvers.
#
# ONE CLASS, FIFTEEN NAMES. Every solver here differs from the others in
# exactly one thing, the `-s` name it passes, and LINE's own dispatch decides
# the rest. Writing fifteen bodies would be writing fourteen copies of a bug, so
# the base class carries the whole surface and each subclass carries its tag.
# That is the same arrangement the C++ facade uses (LINE_DECLARE_SOLVER in
# line/solvers/solver.h) and for the same reason.
#
# THE SOLVE IS LAZY AND CACHED, as it is in every other codebase: constructing a
# solver runs nothing, the first request for a result runs the engine, and every
# later request for the SAME analysis reads the cache. `reset()` discards it.

#' @importFrom R6 R6Class
NULL

#' The shared surface of every solver
#'
#' Not constructed directly. \code{MVA$new(model)} and its siblings are the
#' entry points.
#'
#' @section Methods:
#' \describe{
#'   \item{\code{avg_table()}}{The per-station, per-class average table.}
#'   \item{\code{avg_sys_table()}}{The per-chain system table.}
#'   \item{\code{avg_node_table()}}{The per-node table, which includes the
#'     non-station nodes a station table omits.}
#'   \item{\code{avg_chain_table()}}{The per-chain station table.}
#'   \item{\code{analysis(name, ...)}}{Any other \code{-a} analysis the CLI
#'     serves, by name. This is what makes the whole vocabulary reachable.}
#'   \item{\code{get_avg()}}{The six metrics as (station x class) matrices.}
#'   \item{\code{method_used()}}{The method the solve actually resolved to,
#'     which is not always the one asked for.}
#'   \item{\code{list_valid_methods()}}{The methods this solver advertises on
#'     this model.}
#' }
#'
#' @section Typed getters:
#' One method per analysis the engine serves, each a named spelling of
#' \code{analysis(name, ...)} returning the engine's own payload (a parsed JSON
#' list) unless \code{raw = FALSE} asks for a table. They take the same knobs as
#' the solver (\code{tspan}, \code{node}, \code{class}, \code{state},
#' \code{events}, \code{busyperiod}, ...). The table is
#' \code{SOLVER_GETTERS}; a solver that does not serve an analysis refuses it by
#' name, which is the engine's decision and not a second copy of it here.
#' \describe{
#'   \item{\code{get_avg_node_chain_table()}}{\code{-a nodechain}}
#'   \item{\code{get_cdf_resp_t()}}{\code{-a cdf}}
#'   \item{\code{get_cdf_pass_t()}}{\code{-a cdf-passt}}
#'   \item{\code{get_perct_resp_t()}}{\code{-a perct-respt}}
#'   \item{\code{get_tran_avg()}}{\code{-a tran}}
#'   \item{\code{get_tran_cdf_resp_t()}}{\code{-a tran-cdf-respt}}
#'   \item{\code{get_tran_cdf_pass_t()}}{\code{-a tran-cdf-passt}}
#'   \item{\code{get_tran_prob()}}{\code{-a tranprob}}
#'   \item{\code{get_tran_reward()}}{\code{-a tranreward}}
#'   \item{\code{get_tran_var()}}{\code{-a tranvar}}
#'   \item{\code{get_prob()}}{\code{-a prob} (station, aggregate and system)}
#'   \item{\code{get_prob_marg()}}{\code{-a marg}}
#'   \item{\code{get_norm_const()}}{\code{-a normconst}}
#'   \item{\code{get_generator()}}{\code{-a gen}}
#'   \item{\code{get_state_space()}}{\code{-a states}}
#'   \item{\code{get_state_vec()}}{\code{-a statevec}}
#'   \item{\code{sample()}}{\code{-a sample} (all four samplers)}
#'   \item{\code{get_reward()}}{\code{-a reward}}
#'   \item{\code{get_reward_value()}}{\code{-a reward-value}}
#'   \item{\code{get_sens()}}{\code{-a sens}}
#'   \item{\code{get_first_pass_t()}}{\code{-a first-passt}}
#'   \item{\code{get_var()}}{\code{-a var}}
#'   \item{\code{get_avg_busy_period()}}{\code{-a busyperiod}}
#'   \item{\code{get_odes()}}{\code{-a odes}}
#'   \item{\code{get_jacobian()}}{\code{-a jacobian}}
#'   \item{\code{get_aoi()}}{\code{-a aoi}}
#'   \item{\code{get_internals()}}{\code{-a internals}}
#'   \item{\code{get_bounds()}}{\code{-a bounds}}
#'   \item{\code{get_posterior()}}{\code{-a posterior}}
#'   \item{\code{get_interval()}}{\code{-a interval}}
#'   \item{\code{get_cache_avg_table()}}{\code{-a cache}}
#'   \item{\code{get_item_avg_table()}}{\code{-a item}}
#'   \item{\code{get_avg_fj_table()}}{\code{-a fj}}
#'   \item{\code{get_stage_table()}}{\code{-a stage}}
#'   \item{\code{get_avg_loss_table()}}{\code{-a loss}}
#'   \item{\code{get_avg_region_loss_table()}}{\code{-a region-loss}}
#'   \item{\code{get_avg_orbit_table()}}{\code{-a orbit}}
#'   \item{\code{get_avg_tard_table()}}{\code{-a deadline}}
#' }
#' @export
NetworkSolver <- R6::R6Class("NetworkSolver",
  cloneable = FALSE,
  public = list(
    #' @field model The model this solver was built on.
    model = NULL,
    #' @field name The solver's own name, e.g. \code{"MVA"}.
    name = NULL,
    #' @field options The knobs this solver was built with.
    options = NULL,

    #' @description Construct a solver over a model.
    #' @param model A \code{Network}.
    #' @param method Optional method name within the solver.
    #' @param ... Further CLI knobs, e.g. \code{samples = 1e5},
    #'   \code{seed = 23000}, \code{tol = 1e-8}, \code{arith = "rational"}.
    #'   A name is spelled as the flag without its dashes and with underscores
    #'   for dashes, so \code{iter_max} is \code{--iter_max} and
    #'   \code{max_states} is \code{--max-states}.
    initialize = function(model, method = NULL, ...) {
      # A LayeredNetwork travels as its .lqnx document (-i lqnx); every other
      # model as line-model JSON. Which solver accepts which kind is the
      # engine's decision, stated by its own refusal, not a second copy here.
      if (!inherits(model, "Network") && !inherits(model, "LayeredNetwork")) {
        stop("a solver takes a Network or a LayeredNetwork; got ",
             paste(class(model), collapse = "/"), call. = FALSE)
      }
      self$model <- model
      self$name <- private$tag
      self$options <- list(...)
      if (!is.null(method)) self$options$method <- method
      private$cache <- list()
      invisible(self)
    },

    #' @description Discard every cached solve.
    reset = function() {
      private$cache <- list()
      invisible(self)
    },

    #' @description Whether any analysis has been solved yet.
    is_solved = function() length(private$cache) > 0L,

    #' @description The per-station average table.
    avg_table = function() self$analysis("avg"),
    #' @description The per-chain system table.
    avg_sys_table = function() self$analysis("sys"),
    #' @description The per-node table.
    avg_node_table = function() self$analysis("node"),
    #' @description The per-chain station table.
    avg_chain_table = function() self$analysis("chain"),
    #' @description Force the solve and return the average table.
    run_analyzer = function() self$avg_table(),

    #' @description Any analysis the CLI serves, by its \code{-a} name.
    #' @param name The analysis, e.g. \code{"cdf-respt"}, \code{"tranprob"}.
    #' @param ... Knobs for this analysis only, merged over the solver's.
    #' @param raw When \code{TRUE}, return the parsed JSON payload untouched
    #'   rather than a table. Analyses that are not tabular (a generator, a
    #'   state space, a set of CDF curves) have no data.frame shape, and
    #'   pretending otherwise would flatten a structure the caller needs.
    analysis = function(name, ..., raw = FALSE) {
      extra <- list(...)
      key <- paste0(name, "|", digest_opts(extra), "|", if (raw) "raw" else "tbl")
      if (!is.null(private$cache[[key]])) return(private$cache[[key]])
      res <- private$invoke(name, extra)
      doc <- res$documents[[1L]]
      if (is.null(doc)) {
        stop(sprintf("the engine returned no document for -a %s.%s", name,
                     if (nzchar(trimws(res$diagnostics)))
                       paste0("\n", trimws(res$diagnostics)) else ""),
             call. = FALSE)
      }
      meta <- meta_from_doc(doc)
      warn_if_unconverged(meta)
      out <- if (is_layered_doc(doc)) {
        if (raw) doc else layered_table_from_doc(doc, meta)
      } else {
        payload <- payload_of(doc, name)
        if (raw) payload else table_from_payload(payload, meta)
      }
      private$cache[[key]] <- out
      out
    },

    #' @description The six metrics as (station x class) matrices.
    #'
    #' Built from the model's own station and class lists and scattered by
    #' name, because the table is not a complete grid: the engine drops any row
    #' whose metrics are all exactly zero, so its dimensions do not imply the
    #' model's.
    get_avg = function() {
      tbl <- self$avg_table()
      # THE STATION LIST COMES FROM THE ENGINE AND NOT FROM R. Which nodes are
      # stations is a LINE semantic, and deriving it here would be a fifth
      # implementation of a rule that already exists four times.
      if (inherits(self$model, "LayeredNetwork")) {
        stop("get_avg() scatters by the stations of a Network; a LayeredNetwork ",
             "has no station list in R. Read avg_table() instead.", call. = FALSE)
      }
      idx <- model_index(self$model)
      stations <- idx$stations
      classes  <- idx$classes
      cols <- intersect(c("QLen", "Util", "RespT", "ResidT", "ArvR", "Tput"),
                        names(tbl))
      out <- lapply(cols, function(c) avg_matrix(tbl, c, stations, classes))
      names(out) <- cols
      out
    },

    #' @description The method the solve actually resolved to.
    method_used = function() {
      m <- attr(self$avg_table(), "line_meta")
      m$method
    },

    #' @description The methods this solver advertises on this model.
    list_valid_methods = function() {
      fs <- find_solver(self$model)
      rows <- fs[fs$solver == tolower(private$tag) & fs$runnable, , drop = FALSE]
      unique(rows$method)
    },

    #' @description Print a one-line description.
    #' @param ... Ignored.
    print = function(...) {
      nm <- if (inherits(self$model, "LayeredNetwork")) self$model$name() else self$model$name
      cat(sprintf("<Solver%s> on '%s'%s\n", private$tag, nm,
                  if (self$is_solved()) " (solved)" else ""))
      invisible(self)
    }
  ),
  private = list(
    tag = "MVA",
    cache = NULL,

    # Build the argument vector and run it. The model travels as text on the
    # engine's standard input rather than as a staged file: a parameter sweep
    # that writes and unlinks a file per solve is measurably slower and leaves
    # litter behind when a solve throws.
    invoke = function(analysis, extra) {
      opts <- utils::modifyList(self$options, extra)
      argv <- c("-s", solver_flag(private$tag), "-a", analysis, "-o", "json")
      argv <- c(argv, opts_to_argv(opts))
      if (inherits(self$model, "LayeredNetwork")) {
        # Neither layered reader has a stdin form, so the document goes through
        # a file: handed over as `model`, every layered solve was refused with
        # "a layered model is read from a file".
        f <- tempfile(fileext = ".lqnx")
        on.exit(unlink(f), add = TRUE)
        self$model$save(f)
        capi_run(c("-i", "lqnx", "-f", f, argv))
      } else {
        capi_run(argv, model = to_wire_json(network_to_wire(self$model)))
      }
    }
  )
)

# The `-s` name each class passes. Mostly the lowercased class name; the four
# exceptions are the CLI's own spellings and are not negotiable here.
# A LIST AND NOT A NAMED CHARACTER VECTOR. `[[` on a character vector with an
# absent name THROWS ("subscript out of bounds") where the same thing on a list
# returns NULL, so the vector form turns every solver that is not an exception
# into an error rather than into the default.
SOLVER_FLAGS <- list(FLD = "fluid", LDES = "ldes", AUTO = "auto", BA = "ba")
solver_flag <- function(tag) {
  f <- SOLVER_FLAGS[[tag]]
  if (is.null(f)) tolower(tag) else f
}

# Turn named R options into CLI flags.
#
# A SINGLE-LETTER NAME IS A SHORT FLAG and everything else is a long one, and an
# underscore becomes a dash EXCEPT in the three flags the CLI itself spells with
# an underscore (--iter_tol, --iter_max, --tol has none). Getting that wrong
# produces "unknown option", which is loud, so the mapping is allowed to be a
# lookup with a default rather than a table of every flag.
CLI_UNDERSCORE_FLAGS <- c("iter_tol", "iter_max")

opts_to_argv <- function(opts) {
  if (length(opts) == 0L) return(character(0))
  out <- character(0)
  for (nm in names(opts)) {
    v <- opts[[nm]]
    if (is.null(v)) next
    # timeout = Inf is the documented default, "no wall-clock budget": it sends
    # no flag at all rather than a spelling of infinity the CLI must parse.
    if (identical(nm, "timeout") && is.numeric(v) && length(v) == 1L &&
        !is.na(v) && is.infinite(v) && v > 0) next
    flag <- if (nchar(nm) == 1L) paste0("-", nm)
            else if (nm %in% CLI_UNDERSCORE_FLAGS) paste0("--", nm)
            else paste0("--", gsub("_", "-", nm, fixed = TRUE))
    if (isTRUE(v)) { out <- c(out, flag); next }        # a bare switch
    if (identical(v, FALSE)) next
    out <- c(out, flag, opt_value(v))
  }
  out
}

# A NUMERIC KNOB MUST NOT REACH THE CLI IN R's DEFAULT FORMAT. as.character(1e5)
# is "1e+05" and as.character(100000) is "1e+05" too, which the CLI's integer
# parsers read as far as the "e" and then refuse. Whole numbers print as
# integers; everything else keeps full precision.
opt_value <- function(v) {
  if (is.character(v)) return(paste(v, collapse = ","))
  if (is.logical(v))   return(if (v) "true" else "false")
  vapply(v, function(x) {
    if (is.na(x)) return("NaN")
    if (is.finite(x) && x == round(x) && abs(x) < 1e15) sprintf("%.0f", x)
    else format(x, digits = 17, scientific = FALSE)
  }, character(1)) -> parts
  paste(parts, collapse = ",")
}

digest_opts <- function(opts) {
  if (length(opts) == 0L) return("")
  paste(names(opts), vapply(opts, function(v) paste(as.character(v), collapse = ","),
                            character(1)), sep = "=", collapse = ";")
}

# The typed getters: R method name -> `-a` analysis, and whether the payload
# is a table. Every name in the CLI's analysis vocabulary appears here exactly
# once (avg, node, sys and chain are the four table methods above), which
# tests/testthat/test-getters.R checks against `line-cli --help-all`.
#
# THE ANALYSIS NAME IS SPLICED INTO THE BODY AS A LITERAL. R6 re-parents every
# method onto the object's own environment, so a closure that captured the name
# from a loop variable would lose it and every getter would ask for the last
# analysis in the list.
SOLVER_GETTERS <- list(
  get_avg_node_chain_table = c("nodechain", "table"),
  get_cdf_resp_t           = c("cdf", "raw"),
  get_cdf_pass_t           = c("cdf-passt", "raw"),
  get_perct_resp_t         = c("perct-respt", "raw"),
  get_tran_avg             = c("tran", "raw"),
  get_tran_cdf_resp_t      = c("tran-cdf-respt", "raw"),
  get_tran_cdf_pass_t      = c("tran-cdf-passt", "raw"),
  get_tran_prob            = c("tranprob", "raw"),
  get_tran_reward          = c("tranreward", "raw"),
  get_tran_var             = c("tranvar", "raw"),
  get_prob                 = c("prob", "raw"),
  get_prob_marg            = c("marg", "raw"),
  get_norm_const           = c("normconst", "raw"),
  get_generator            = c("gen", "raw"),
  get_state_space          = c("states", "raw"),
  get_state_vec            = c("statevec", "raw"),
  sample                   = c("sample", "raw"),
  get_reward               = c("reward", "raw"),
  get_reward_value         = c("reward-value", "raw"),
  get_sens                 = c("sens", "raw"),
  get_first_pass_t         = c("first-passt", "raw"),
  get_var                  = c("var", "raw"),
  get_avg_busy_period      = c("busyperiod", "raw"),
  get_odes                 = c("odes", "raw"),
  get_jacobian             = c("jacobian", "raw"),
  get_aoi                  = c("aoi", "raw"),
  get_internals            = c("internals", "raw"),
  get_bounds               = c("bounds", "raw"),
  get_posterior            = c("posterior", "raw"),
  get_interval             = c("interval", "raw"),
  get_cache_avg_table      = c("cache", "table"),
  get_item_avg_table       = c("item", "table"),
  get_avg_fj_table         = c("fj", "table"),
  get_stage_table          = c("stage", "table"),
  get_avg_loss_table       = c("loss", "table"),
  get_avg_region_loss_table = c("region-loss", "table"),
  get_avg_orbit_table      = c("orbit", "table"),
  get_avg_tard_table       = c("deadline", "table")
)

for (.g in names(SOLVER_GETTERS)) {
  .a <- SOLVER_GETTERS[[.g]][[1L]]
  .raw <- identical(SOLVER_GETTERS[[.g]][[2L]], "raw")
  NetworkSolver$set("public", .g,
    eval(bquote(function(..., raw = .(.raw)) self$analysis(.(.a), ..., raw = raw))))
}
rm(.g, .a, .raw)

# The fifteen names. Each is the base class with its own tag, which is exactly
# what the C++ facade's LINE_DECLARE_SOLVER macro produces.
declare_solver <- function(tag) {
  R6::R6Class(paste0("Solver", tag), inherit = NetworkSolver,
              cloneable = FALSE, private = list(tag = tag))
}

#' Solvers
#'
#' Each is constructed as \code{MVA$new(model)} or
#' \code{MVA$new(model, "method")}, mirroring the Python and C++ spelling.
#'
#' @name Solvers
NULL

#' @rdname Solvers
#' @export
MVA <- declare_solver("MVA")
#' @rdname Solvers
#' @export
NC <- declare_solver("NC")
#' @rdname Solvers
#' @export
CTMC <- declare_solver("CTMC")
#' @rdname Solvers
#' @export
FLD <- declare_solver("FLD")
#' @rdname Solvers
#' @export
MAM <- declare_solver("MAM")
#' @rdname Solvers
#' @export
SSA <- declare_solver("SSA")
#' @rdname Solvers
#' @export
BA <- declare_solver("BA")
#' @rdname Solvers
#' @export
AUTO <- declare_solver("AUTO")
#' @rdname Solvers
#' @export
LDES <- declare_solver("LDES")
#' @rdname Solvers
#' @export
JMT <- declare_solver("JMT")
#' @rdname Solvers
#' @export
LN <- declare_solver("LN")
#' @rdname Solvers
#' @export
ENV <- declare_solver("ENV")
#' @rdname Solvers
#' @export
AG <- declare_solver("AG")
#' @rdname Solvers
#' @export
LQNS <- declare_solver("LQNS")
#' @rdname Solvers
#' @export
UQ <- declare_solver("UQ")

# The long spellings, as Python and C++ both carry them.
#' @rdname Solvers
#' @export
SolverMVA <- MVA
#' @rdname Solvers
#' @export
SolverNC <- NC
#' @rdname Solvers
#' @export
SolverCTMC <- CTMC
#' @rdname Solvers
#' @export
SolverFluid <- FLD
#' @rdname Solvers
#' @export
SolverMAM <- MAM
#' @rdname Solvers
#' @export
SolverSSA <- SSA
#' @rdname Solvers
#' @export
SolverAUTO <- AUTO
#' @rdname Solvers
#' @export
SolverLDES <- LDES
#' @rdname Solvers
#' @export
SolverJMT <- JMT
#' @rdname Solvers
#' @export
SolverLN <- LN
#' @rdname Solvers
#' @export
SolverENV <- ENV
#' @rdname Solvers
#' @export
SolverBA <- BA
#' @rdname Solvers
#' @export
SolverAG <- AG
#' @rdname Solvers
#' @export
SolverLQNS <- LQNS
#' @rdname Solvers
#' @export
SolverUQ <- UQ
#' @rdname Solvers
#' @export
SolverFLD <- FLD
