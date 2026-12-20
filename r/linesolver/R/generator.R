# Random model generation, as a binding over the engine's `--generate`.
#
# NOTHING IS DRAWN IN R. The generators are `line::gen::NetworkGenerator` and
# `line::gen::LayeredNetworkGenerator` in the C++ engine, which draw from a
# bit-exact `java.util.Random`; R builds the JSON specification, hands it to
# `capi_run()` and reads back the document. A second implementation here would
# be a second sequence of draws, so a seed would name two different models
# depending on which side of the boundary you asked.

#' A random queueing network generator
#'
#' Draws a connected, routing-ergodic `Network` to a specification: how many
#' queues and delays, how many open and closed classes, which scheduling and
#' routing strategies, and which service distributions. Rejection-sampled, so
#' every model it returns has each closed chain visiting its own reference
#' station.
#'
#' SEED IT TO REPRODUCE. An unseeded generator starts from the engine's default
#' stream and draws a different model each call; `$set_seed(n)` (or the
#' `seed` argument) makes the whole sequence a function of `n`.
#'
#' @examples
#' \dontrun{
#' g <- NetworkGenerator$new(seed = 23000)
#' g$set_varying_service_rates(TRUE)
#' m <- g$generate(queues = 3, open_classes = 1, closed_classes = 1)
#' print(m)
#' }
#' @export
NetworkGenerator <- R6::R6Class("NetworkGenerator",
  public = list(
    #' @description Create a generator.
    #' @param seed Optional seed. Omit for a generator that is not reproducible.
    initialize = function(seed = NULL) {
      private$spec_ <- list()
      if (!is.null(seed)) self$set_seed(seed)
      invisible(self)
    },

    #' @description Seed the stream every draw comes from.
    #' @param seed A whole number.
    set_seed = function(seed) {
      private$put("seed", gen_whole(seed, "seed"))
    },

    #' @description Name the generated model.
    #' @param name A single string.
    set_model_name = function(name) private$put("name", gen_string(name, "name")),

    #' @description Scheduling discipline for the queues.
    #' @param strat One of \code{"randomize"}, \code{"fcfs"}, \code{"lcfs"},
    #'   \code{"sjf"}, \code{"ljf"}, \code{"siro"}, \code{"ps"}, \code{"dps"},
    #'   \code{"gps"} or \code{"hol"}.
    set_sched_strat = function(strat) private$put("schedStrat", gen_string(strat, "schedStrat")),

    #' @description Routing strategy for the classes.
    #' @param strat One of \code{"randomize"}, \code{"prob"} or \code{"rand"}.
    set_routing_strat = function(strat) private$put("routingStrat", gen_string(strat, "routingStrat")),

    #' @description Service distribution family.
    #' @param d One of \code{"randomize"}, \code{"exp"}, \code{"erlang"} or
    #'   \code{"hyperexp"}.
    set_distribution = function(d) private$put("distribution", gen_string(d, "distribution")),

    #' @description Closed-class population band.
    #' @param load One of \code{"randomize"}, \code{"high"}, \code{"medium"} or
    #'   \code{"low"}.
    set_cclass_job_load = function(load) private$put("cclassJobLoad", gen_string(load, "cclassJobLoad")),

    #' @description Whether service rates vary across stations and classes.
    #' @param v \code{TRUE} or \code{FALSE}.
    set_varying_service_rates = function(v) private$put("varyingServiceRates", gen_flag(v, "varyingServiceRates")),

    #' @description Whether queues may have more than one server.
    #' @param v \code{TRUE} or \code{FALSE}.
    set_multi_server_queues = function(v) private$put("multiServerQueues", gen_flag(v, "multiServerQueues")),

    #' @description Whether class-switch nodes are inserted on random arcs.
    #' @param v \code{TRUE} or \code{FALSE}.
    set_random_cs_nodes = function(v) private$put("randomCSNodes", gen_flag(v, "randomCSNodes")),

    #' @description Whether a class switch may cross chains.
    #' @param v \code{TRUE} or \code{FALSE}.
    set_multi_chain_cs = function(v) private$put("multiChainCS", gen_flag(v, "multiChainCS")),

    #' @description Connection topology.
    #' @param kind \code{"rand"} (a random strongly connected graph) or
    #'   \code{"cyclic"} (a single cycle).
    set_topology = function(kind) {
      kind <- gen_string(kind, "topology")
      if (!kind %in% c("rand", "cyclic"))
        stop("NetworkGenerator$set_topology: expected 'rand' or 'cyclic', got '", kind, "'",
             call. = FALSE)
      private$put("topology", kind)
    },

    #' @description The specification as it will be sent to the engine.
    #' @return A named list; keys left at their default are absent.
    spec = function() c(list(kind = "network"), private$spec_),

    #' @description Draw a model.
    #' @param queues Number of queueing stations.
    #' @param delays Number of infinite servers. \code{-1}, the default, lets
    #'   the generator split the stations itself.
    #' @param open_classes Number of open classes.
    #' @param closed_classes Number of closed classes.
    #' @return A \code{Network}.
    generate = function(queues = 1, delays = -1, open_classes = 0, closed_classes = 1) {
      require_capi("Generating a network")
      spec <- c(self$spec(), list(
        queues        = gen_whole(queues, "queues"),
        delays        = gen_whole(delays, "delays"),
        openClasses   = gen_whole(open_classes, "openClasses"),
        closedClasses = gen_whole(closed_classes, "closedClasses")))
      res <- capi_run(c("--generate", gen_spec_json(spec)))
      if (!length(res$raw))
        stop("NetworkGenerator$generate: the engine returned no model document", call. = FALSE)
      load_model(res$raw[[1L]])
    },

    #' @description Print the specification.
    #' @param ... Unused.
    print = function(...) {
      cat("<NetworkGenerator>\n")
      gen_print_spec(private$spec_)
      invisible(self)
    }
  ),
  private = list(
    spec_ = NULL,
    # Setters RETURN THE GENERATOR INVISIBLY so they chain, which is how the
    # MATLAB and Java editions are used.
    put = function(key, value) {
      private$spec_[[key]] <- value
      invisible(self)
    }
  )
)

#' A random layered queueing network generator
#'
#' Draws an LQN of client reference tasks calling down through layers of server
#' tasks hosted on processors. Each range is a two-element \code{c(lo, hi)}
#' pair; an integer range rounds its bounds inwards, a real one is sampled
#' uniformly between them. The defaults are all \code{c(1, 1)} with both
#' infinity probabilities zero, which draws the deterministic skeleton.
#'
#' Every draw goes through one seeded stream, so a seeded generator here
#' reproduces the JAR's \code{jline.gen.LayeredNetworkGenerator} model for
#' model at the same seed and settings.
#'
#' @examples
#' \dontrun{
#' g <- LayeredNetworkGenerator$new(seed = 23000)
#' g$set_host_demand_range(c(0.1, 2))
#' lqn <- g$generate(clients = 2, levels = 2, tasks = 5, processors = 2)
#' lqn$save("model.lqnx")
#' }
#' @export
LayeredNetworkGenerator <- R6::R6Class("LayeredNetworkGenerator",
  public = list(
    #' @description Create a generator.
    #' @param seed Optional seed. Omit for a generator that is not reproducible.
    initialize = function(seed = NULL) {
      private$spec_ <- list()
      if (!is.null(seed)) self$set_seed(seed)
      invisible(self)
    },

    #' @description Seed the stream every draw comes from.
    #' @param seed A whole number.
    set_seed = function(seed) private$put("seed", gen_whole(seed, "seed")),

    #' @description Name the generated model.
    #' @param name A single string.
    set_model_name = function(name) private$put("name", gen_string(name, "name")),

    #' @description Reference-task populations. Strictly positive.
    #' @param r \code{c(lo, hi)}.
    set_population_range = function(r) private$put("populationRange", gen_range(r, "populationRange")),

    #' @description Client think times. Zero means an immediate think.
    #' @param r \code{c(lo, hi)}.
    set_think_time_range = function(r) private$put("thinkTimeRange", gen_range(r, "thinkTimeRange")),

    #' @description Multiplicities of the finite-server tasks.
    #' @param r \code{c(lo, hi)}.
    set_task_multi_range = function(r) private$put("taskMultiRange", gen_range(r, "taskMultiRange")),

    #' @description Multiplicities of the finite-server processors.
    #' @param r \code{c(lo, hi)}.
    set_proc_multi_range = function(r) private$put("procMultiRange", gen_range(r, "procMultiRange")),

    #' @description Activity host demands. Zero means an immediate activity.
    #' @param r \code{c(lo, hi)}.
    set_host_demand_range = function(r) private$put("hostDemandRange", gen_range(r, "hostDemandRange")),

    #' @description Mean number of synchronous calls on a call arc.
    #' @param r \code{c(lo, hi)}.
    set_synch_call_range = function(r) private$put("synchCallRange", gen_range(r, "synchCallRange")),

    #' @description Probability that a task is infinite-server rather than FCFS.
    #' @param p A probability.
    set_task_inf_probability = function(p) private$put("taskInfProbability", gen_prob(p, "taskInfProbability")),

    #' @description Probability that a processor is infinite-server rather than PS.
    #' @param p A probability.
    set_proc_inf_probability = function(p) private$put("procInfProbability", gen_prob(p, "procInfProbability")),

    #' @description The specification as it will be sent to the engine.
    #' @return A named list; keys left at their default are absent.
    spec = function() c(list(kind = "layered"), private$spec_),

    #' @description Draw a model.
    #' @param clients Number of client (reference) tasks.
    #' @param levels Number of task layers. At most \code{tasks}.
    #' @param tasks Number of server tasks, spread over the layers.
    #' @param processors Number of processors. At most \code{tasks}.
    #' @return A \code{LayeredNetwork}.
    generate = function(clients = 1, levels = 1, tasks = 1, processors = 1) {
      require_capi("Generating a layered network")
      spec <- c(self$spec(), list(
        clients    = gen_whole(clients, "clients"),
        levels     = gen_whole(levels, "levels"),
        tasks      = gen_whole(tasks, "tasks"),
        processors = gen_whole(processors, "processors")))
      # THE LQNX RIDES IN `text` AND NOT IN `documents`, because an XML string
      # is not a JSON document and the collector holds only those. That is the
      # engine's own split, not a workaround: `--generate` prints the layered
      # model to standard output exactly as the binary does.
      res <- capi_run(c("--generate", gen_spec_json(spec)), collect_json = FALSE)
      LayeredNetwork$new(res$text)
    },

    #' @description Print the specification.
    #' @param ... Unused.
    print = function(...) {
      cat("<LayeredNetworkGenerator>\n")
      gen_print_spec(private$spec_)
      invisible(self)
    }
  ),
  private = list(
    spec_ = NULL,
    put = function(key, value) {
      private$spec_[[key]] <- value
      invisible(self)
    }
  )
)

#' A layered queueing network, as its `.lqnx` document
#'
#' THIS IS A DOCUMENT AND NOT A MODEL BUILDER. The package builds flat
#' \code{Network} models in R and reads \code{line-model} JSON back into them;
#' it has no R-side LQN object graph, and inventing a half one that could only
#' carry what the generator happens to produce would be worse than carrying the
#' interchange the engine, MATLAB, the JAR and Python all already read. Write
#' it out with \code{$save()} and hand the path to any of them.
#'
#' @export
LayeredNetwork <- R6::R6Class("LayeredNetwork",
  public = list(
    #' @description Wrap an `.lqnx` document.
    #' @param lqnx The XML, as a single string.
    initialize = function(lqnx) {
      if (!is.character(lqnx) || length(lqnx) != 1L)
        stop("LayeredNetwork: expected the .lqnx document as a single string", call. = FALSE)
      if (!grepl("<lqn-model", lqnx, fixed = TRUE))
        stop("LayeredNetwork: that text is not an .lqnx document (no <lqn-model> element)",
             call. = FALSE)
      private$lqnx_ <- lqnx
      invisible(self)
    },

    #' @description The `.lqnx` document.
    #' @return A single string.
    lqnx = function() private$lqnx_,

    #' @description The model name the document carries.
    #' @return A single string, or \code{NA} when the document names none.
    name = function() {
      m <- regmatches(private$lqnx_,
                      regexpr('<lqn-model[^>]*\\sname="[^"]*"', private$lqnx_))
      if (!length(m)) return(NA_character_)
      sub('.*name="([^"]*)".*', "\\1", m)
    },

    #' @description Write the document to a file.
    #' @param path Destination path.
    #' @return The path, invisibly.
    save = function(path) {
      if (!is.character(path) || length(path) != 1L || !nzchar(path))
        stop("LayeredNetwork$save: path must be a single non-empty string", call. = FALSE)
      con <- file(path, open = "wb")
      on.exit(close(con))
      writeLines(private$lqnx_, con = con, useBytes = TRUE)
      invisible(path)
    },

    #' @description Print a summary.
    #' @param ... Unused.
    print = function(...) {
      cat("<LayeredNetwork> '", self$name(), "'\n", sep = "")
      cat("  processors: ", private$count("<processor"), "\n", sep = "")
      cat("  tasks:      ", private$count("<task"), "\n", sep = "")
      cat("  entries:    ", private$count("<entry "), "\n", sep = "")
      cat("  calls:      ", private$count("<synch-call"), "\n", sep = "")
      invisible(self)
    }
  ),
  private = list(
    lqnx_ = NULL,
    count = function(tag) lengths(regmatches(private$lqnx_, gregexpr(tag, private$lqnx_, fixed = TRUE)))
  )
)

# Specification validation. Each refuses in R rather than letting the engine
# refuse, because the engine's message names a JSON key and the caller typed an
# R argument.

gen_whole <- function(x, what) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x != floor(x))
    stop(sprintf("%s must be a single whole number", what), call. = FALSE)
  as.integer(x)
}

gen_string <- function(x, what) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x))
    stop(sprintf("%s must be a single non-empty string", what), call. = FALSE)
  x
}

gen_flag <- function(x, what) {
  if (!is.logical(x) || length(x) != 1L || is.na(x))
    stop(sprintf("%s must be TRUE or FALSE", what), call. = FALSE)
  x
}

gen_prob <- function(x, what) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 0 || x > 1)
    stop(sprintf("%s must be a probability in [0, 1]", what), call. = FALSE)
  as.numeric(x)
}

gen_range <- function(x, what) {
  if (!is.numeric(x) || length(x) != 2L || anyNA(x) || x[1L] > x[2L])
    stop(sprintf("%s must be c(lo, hi) with lo <= hi", what), call. = FALSE)
  as.numeric(x)
}

# The spec goes over as ONE argument, so it has to be compact JSON on one line.
# auto_unbox because the engine reads scalars: jsonlite would otherwise write
# `"seed": [23000]`, which the spec reader refuses as not a number.
gen_spec_json <- function(spec) {
  as.character(jsonlite::toJSON(spec, auto_unbox = TRUE, digits = NA))
}

gen_print_spec <- function(spec) {
  if (!length(spec)) {
    cat("  (defaults)\n")
    return(invisible(NULL))
  }
  for (k in names(spec))
    cat("  ", k, ": ", paste(format(spec[[k]]), collapse = ", "), "\n", sep = "")
  invisible(NULL)
}
