# Node classes.
#
# Every node takes the model as its first constructor argument and registers
# itself with it. A node records ONLY what was set on it, keyed exactly as
# doc/line-model.schema.json keys it, because R's `x[["k"]] <- NULL` deletes the
# element and the schema's rule is that an absent key means not configured.

#' Base class for every node
#'
#' Not constructed directly. Holds the model back-pointer, the name, the schema
#' node type, and the `spec` list of schema keys the user has set.
#' @export
LineNode <- R6::R6Class("LineNode",
  public = list(
    #' @field model The model this node belongs to.
    model = NULL,
    #' @field name Node name, unique within the model.
    name = NULL,
    #' @field type Schema node type.
    type = NULL,
    #' @field spec Schema keys set on this node.
    spec = NULL,

    #' @description Not called directly; use a concrete node type.
    #' @param model Owning model.
    #' @param name Node name.
    #' @param type Schema node type.
    initialize = function(model, name, type) {
      if (!inherits(model, "Network"))
        stop(sprintf("%s: the first argument must be a Network", type), call. = FALSE)
      if (!is.character(name) || length(name) != 1L || !nzchar(name))
        stop(sprintf("%s: name must be a single non-empty string", type), call. = FALSE)
      self$model <- model
      self$name <- enc2utf8(name)
      self$type <- type
      self$spec <- list()
      model$.register_node(self)
      invisible(self)
    },

    #' @description Record a schema key. NULL deletes it.
    #' @param key Schema key.
    #' @param value Value, or NULL to unset.
    .set = function(key, value) { self$spec[[key]] <- value; invisible(self) },

    #' @description Record a per-class schema key.
    #' @param key Schema key holding a class-keyed map.
    #' @param cls Job class object or name.
    #' @param value Value.
    .set_per_class = function(key, cls, value) {
      nm <- private$class_name(cls)
      m <- self$spec[[key]]; if (is.null(m)) m <- list()
      m[[nm]] <- value
      self$spec[[key]] <- m
      invisible(self)
    },

    #' @description Per-class routing strategy. NOTE the wire puts this at MODEL
    #'   level, keyed by node name and then by class name; it is
    #'   set here because that is where a user reaches for it, and the
    #'   serialiser hoists it. Only strategies other than PROB and RAND are
    #'   emitted, since the routing matrix already captures those.
    #' @param cls Job class.
    #' @param strategy A RoutingStrategy member.
    set_routing_strategy = function(cls, strategy)
      self$.set_per_class(".routingStrategy", cls, strategy),

    #' @description Routing weight of `cls` towards node `dest` under WRROBIN.
    #' @param cls Job class or its name.
    #' @param dest Destination node or its name.
    #' @param weight Positive weight.
    set_routing_weight = function(cls, dest, weight) {
      nm <- private$class_name(cls)
      dn <- private$node_name(dest)
      m <- self$spec$.routingWeights; if (is.null(m)) m <- list()
      row <- m[[nm]]; if (is.null(row)) row <- list()
      row[[dn]] <- as.numeric(weight)
      m[[nm]] <- row
      self$spec$.routingWeights <- m
      invisible(self)
    },

    #' @description Number of sampled destinations `d` of SQ(d) routing for `cls`.
    #' @param cls Job class or its name.
    #' @param d Positive integer.
    set_routing_sq_choices = function(cls, d)
      self$.set_per_class(".routingParams", cls, list(d = as.integer(d))),

    #' @description Explicit state space of this node and a prior over its rows.
    #' @param space Matrix, one state per row.
    #' @param prior Probability of each row; defaults to all mass on the first.
    set_state_prior = function(space, prior = NULL) {
      space <- as.matrix(space)
      if (is.null(prior)) prior <- c(1, rep(0, nrow(space) - 1L))
      if (length(prior) != nrow(space))
        stop(sprintf("%s '%s': one prior probability per state-space row",
                     self$type, self$name), call. = FALSE)
      self$.set("stateSpace", space)
      self$.set("statePrior", I(as.numeric(prior)))
    },

    #' @description Set any `line-model` node key directly, in the form the schema
    #'   gives it, for a key this class has no typed setter for. A distribution
    #'   inside the value is converted; a length-1 vector is written as a scalar
    #'   unless wrapped in `I()`. NULL removes the key.
    #' @param key Schema key of `Node`.
    #' @param value Value.
    set_wire_key = function(key, value) {
      if (!is.character(key) || length(key) != 1L || !nzchar(key) ||
          startsWith(key, ".") || key %in% c("name", "type"))
        stop(sprintf("%s '%s': '%s' is not a settable node key", self$type, self$name,
                     paste(key, collapse = ",")), call. = FALSE)
      self$.set(key, value)
    },

    #' @description Print the node.
    #' @param ... Ignored.
    print = function(...) {
      cat(sprintf("<%s> %s", self$type, self$name))
      if (length(self$spec)) cat(sprintf("  {%s}", paste(names(self$spec), collapse = ", ")))
      cat("\n"); invisible(self)
    }
  ),
  private = list(
    node_name = function(node) {
      nm <- if (inherits(node, "LineNode")) node$name else as.character(node)
      known <- vapply(self$model$nodes(), function(n) n$name, character(1))
      if (length(nm) != 1L || !nm %in% known)
        stop(sprintf("%s '%s': node '%s' is not in model '%s'",
                     self$type, self$name, paste(nm, collapse = ","), self$model$name),
             call. = FALSE)
      nm
    },
    class_name = function(cls) {
      nm <- if (inherits(cls, "JobClass")) cls$name else as.character(cls)
      # Refuse a reference to a class that is not in THIS model. That is a
      # programming error R can attribute; everything else is the engine's to
      # refuse by name.
      known <- vapply(self$model$classes(), function(c) c$name, character(1))
      if (!nm %in% known)
        stop(sprintf("%s '%s': job class '%s' is not in model '%s' (have: %s)",
                     self$type, self$name, nm, self$model$name,
                     paste(known, collapse = ", ")), call. = FALSE)
      nm
    }
  )
)

#' Base class for nodes that serve jobs
#'
#' Not constructed directly; `Queue` and `Delay` inherit the service-setting
#' surface from it.
#' @keywords internal
ServiceNode <- R6::R6Class("ServiceNode", inherit = LineNode,
  public = list(
    #' @description Set the service process for one job class.
    #' @param cls Job class.
    #' @param dist A distribution.
    set_service = function(cls, dist) {
      if (!inherits(dist, "line_dist"))
        stop(sprintf("%s$set_service: expected a distribution, e.g. Exp(1)", self$type),
             call. = FALSE)
      self$.set_per_class("service", cls, dist)
    },
    #' @description Number of servers.
    #' @param n Server count.
    set_number_of_servers = function(n) self$.set("servers", as.integer(n)),
    #' @description Total buffer capacity. Omit for infinite. The schema key is
    #'   `buffer`; there is no infinite sentinel.
    #' @param n Capacity.
    set_capacity = function(n) self$.set("buffer", as.integer(n)),
    #' @description Per-class capacity.
    #' @param cls Job class.
    #' @param n Capacity.
    set_class_capacity = function(cls, n) self$.set_per_class("classCap", cls, as.integer(n)),
    #' @description What a full station does with an arrival.
    #' @param cls Job class.
    #' @param rule A DropRule member.
    set_drop_rule = function(cls, rule) self$.set_per_class("dropRule", cls, rule),
    #' @description Load-dependent service-rate scaling.
    #' @param alpha Scaling vector.
    set_load_dependence = function(alpha)
      self$.set("loadDependence", list(type = "loadDependent", scaling = as.numeric(alpha))),
    #' @description Keep a self-looping job on the server it just used instead
    #'   of sending it to the back of the queue. Effective only where the
    #'   routing actually has a self-loop into this station; the engines that
    #'   read it are SolverCTMC, SolverSSA and SolverLDES.
    #' @param cls Job class.
    #' @param on Whether to enable it; TRUE by default.
    set_immediate_feedback = function(cls, on = TRUE)
      self$.set_per_class("immediateFeedback", cls, isTRUE(on)),

    #' @description Scheduling parameter of `cls`: the DPS/GPS weight, or the
    #'   per-class value the discipline reads.
    #' @param cls Job class or its name.
    #' @param value Number.
    set_sched_param = function(cls, value)
      self$.set_per_class("schedParams", cls, as.numeric(value)),

    #' @description Patience of `cls` at this station; a job that waits longer abandons.
    #' @param cls Job class or its name.
    #' @param dist Patience distribution, or NULL to remove.
    #' @param impatience_type `"reneging"` (default), `"balking"` or `"retrial"`.
    set_patience = function(cls, dist, impatience_type = "reneging") {
      if (is.null(dist)) return(self$.set_per_class("patience", cls, NULL))
      private$need_dist(dist, "set_patience")
      self$.set_per_class("patience", cls,
                          list(distribution = dist, impatienceType = tolower(impatience_type)))
    },

    #' @description Patience of a job of `cls` while it waits in the retrial orbit.
    #' @param cls Job class or its name.
    #' @param dist Distribution, or NULL to remove.
    set_orbit_impatience = function(cls, dist) {
      if (!is.null(dist)) private$need_dist(dist, "set_orbit_impatience")
      self$.set_per_class("orbitImpatience", cls, dist)
    },

    #' @description Retrial of a blocked job of `cls`: it joins an orbit and
    #'   returns after `delay`.
    #' @param cls Job class or its name.
    #' @param delay Retrial delay distribution, or NULL to remove.
    #' @param max_attempts Maximum attempts, -1 for unlimited.
    #' @param policy `"linear"` (each orbiting job retries) or `"constant"` (the
    #'   orbit retries as a whole).
    #' @param max_orbit Orbit capacity, -1 for unbounded.
    #' @param join_prob Probability that a fresh arrival finding all servers
    #'   busy joins the orbit (else it is lost); 1 by default.
    #' @param persist_prob Probability that a failed retrial returns to the
    #'   orbit (else the job abandons); 1 by default.
    #' @param search_prob Orbital search probability: on a departure the freed
    #'   server takes a job of `cls` from the orbit; 0 by default.
    set_retrial = function(cls, delay, max_attempts = -1L, policy = NULL, max_orbit = NULL,
                           join_prob = NULL, persist_prob = NULL, search_prob = NULL) {
      if (is.null(delay)) return(self$.set_per_class("retrial", cls, NULL))
      private$need_dist(delay, "set_retrial")
      r <- list(delay = delay, maxAttempts = as.integer(max_attempts))
      if (!is.null(policy) && !identical(policy, "linear")) r$policy <- policy
      if (!is.null(max_orbit) && is.finite(max_orbit) && max_orbit >= 0)
        r$maxOrbit <- as.integer(max_orbit)
      chk01 <- function(v, nm) {
        if (!is.numeric(v) || length(v) != 1L || v < 0 || v > 1)
          stop(sprintf("set_retrial: %s must be a probability in [0, 1]", nm))
        as.numeric(v)
      }
      if (!is.null(join_prob) && chk01(join_prob, "join_prob") < 1) r$joinProb <- as.numeric(join_prob)
      if (!is.null(persist_prob) && chk01(persist_prob, "persist_prob") < 1) r$persistProb <- as.numeric(persist_prob)
      if (!is.null(search_prob) && chk01(search_prob, "search_prob") > 0) r$searchProb <- as.numeric(search_prob)
      self$.set_per_class("retrial", cls, r)
    },

    #' @description Balking of `cls`: an arriving job joins with a probability
    #'   that depends on the jobs present.
    #' @param cls Job class or its name.
    #' @param strategy `"QUEUE_LENGTH"`, `"EXPECTED_WAIT"` or `"COMBINED"`.
    #' @param thresholds A data frame (or list of rows) with `minJobs`,
    #'   `maxJobs` (-1 for unbounded) and `probability`.
    set_balking = function(cls, strategy, thresholds) {
      if (is.null(strategy)) return(self$.set_per_class("balking", cls, NULL))
      if (is.data.frame(thresholds))
        thresholds <- lapply(seq_len(nrow(thresholds)), function(i) as.list(thresholds[i, ]))
      th <- lapply(thresholds, function(t)
        list(minJobs = as.integer(t$minJobs), maxJobs = as.integer(t$maxJobs),
             probability = as.numeric(t$probability)))
      self$.set_per_class("balking", cls, list(strategy = toupper(strategy), thresholds = th))
    },

    #' @description Server setup time and delay-off time for `cls`: an idle
    #'   server stays on for the delay-off time, and a server switched off needs
    #'   the setup time before it serves again.
    #' @param cls Job class or its name.
    #' @param setup_time Setup distribution.
    #' @param delay_off_time Delay-off distribution.
    set_delay_off = function(cls, setup_time, delay_off_time) {
      private$need_dist(setup_time, "set_delay_off")
      private$need_dist(delay_off_time, "set_delay_off")
      self$.set_per_class("setupTime", cls, setup_time)
      self$.set_per_class("delayOffTime", cls, delay_off_time)
    },

    #' @description Switchover time from `from`, either per class (`to` NULL) or
    #'   between a pair of classes.
    #' @param from Job class or its name.
    #' @param to Destination class or NULL.
    #' @param dist Switchover distribution.
    set_switchover = function(from, to = NULL, dist) {
      private$need_dist(dist, "set_switchover")
      f <- private$class_name(from)
      t <- if (is.null(to)) NULL else private$class_name(to)
      cur <- self$spec$switchoverTimes; if (is.null(cur)) cur <- list()
      hit <- vapply(cur, function(e) identical(e$from, f) && identical(e$to, t), logical(1))
      e <- list(from = f, to = t, distribution = dist)
      if (any(hit)) cur[[which(hit)[1L]]] <- e else cur[[length(cur) + 1L]] <- e
      self$.set("switchoverTimes", cur)
    },

    #' @description Polling discipline of a POLLING station.
    #' @param type `"GATED"`, `"EXHAUSTIVE"`, `"KLIMITED"`, `"GLIMITED"` or `"DECREMENTING"`.
    #' @param k The limit, for `"KLIMITED"` and `"GLIMITED"`.
    set_polling_type = function(type, k = NULL) {
      self$.set("pollingType", toupper(type))
      self$.set("pollingPar", if (is.null(k)) NULL else as.integer(k))
    },

    #' @description Add a type of heterogeneous server.
    #' @param name Type name, unique within the station.
    #' @param count Number of servers of this type.
    #' @param classes Classes this type can serve (default all).
    #' @param service Named list `class name -> distribution`.
    add_server_type = function(name, count, classes = NULL, service = list()) {
      st <- self$spec$serverTypes; if (is.null(st)) st <- list()
      if (name %in% vapply(st, function(e) e$name, character(1)))
        stop(sprintf("%s '%s': a server type named '%s' already exists",
                     self$type, self$name, name), call. = FALSE)
      e <- list(name = name, count = as.integer(count))
      if (!is.null(classes))
        e$compatibleClasses <- I(vapply(classes, private$class_name, character(1)))
      if (length(service)) {
        sv <- list()
        for (cn in names(service)) {
          private$need_dist(service[[cn]], "add_server_type")
          sv[[private$class_name(cn)]] <- service[[cn]]
        }
        e$service <- sv
      }
      st[[length(st) + 1L]] <- e
      self$.set("serverTypes", st)
    },

    #' @description Policy assigning jobs to heterogeneous server types.
    #' @param policy `"ORDER"`, `"ALIS"`, `"ALFS"`, `"FAIRNESS"`, `"FSF"` or `"RAIS"`.
    set_hetero_sched_policy = function(policy) self$.set("heteroSchedPolicy", toupper(policy)),

    #' @description Class-dependent rate scaling beta(n) in the per-class
    #'   population vector n at this station.
    #' @param beta A function of the integer count vector returning one number,
    #'   or one per class.
    #' @param cutoffs Per-class lattice bounds; beyond them beta saturates.
    #' @param peak Optional declared peak scaling per class.
    set_class_dependence = function(beta, cutoffs, peak = NULL)
      private$set_dependence("classDependence", "classDependent", beta, cutoffs, peak),

    #' @description Joint-dependent (non-product-form) rate scaling eta(n).
    #' @param eta As for `set_class_dependence`.
    #' @param cutoffs Per-class lattice bounds.
    #' @param peak Optional declared peak scaling per class.
    set_joint_dependence = function(eta, cutoffs, peak = NULL)
      private$set_dependence("jointDependence", "jointDependent", eta, cutoffs, peak),

    #' @description Order-independent service rates, tabulated per class.
    #' @param rates Named list `class name -> named list state -> rate`.
    #' @param cutoffs Per-class cutoffs of the table.
    set_order_independent = function(rates, cutoffs) {
      self$.set("oiServiceRate", rates)
      self$.set("oiCutoffs", I(as.integer(cutoffs)))
    },

    #' @description Pass-and-swap graph of a PAS station.
    #' @param G Square 0/1 matrix over the classes.
    set_swap_graph = function(G) self$.set("swapGraph", as.matrix(G))
  ),
  private = list(
    need_dist = function(d, fn) {
      if (!inherits(d, "line_dist"))
        stop(sprintf("%s$%s: expected a distribution, e.g. Exp(1)", self$type, fn),
             call. = FALSE)
    },
    # The handle cannot cross the wire, so it is tabulated over the box lattice
    # 0 <= n[r] <= cutoffs[r], keyed "n1,...,nR" (0-based counts), each value a
    # length-R vector, a scalar result being broadcast -- the schema's encoding.
    set_dependence = function(key, type, f, cutoffs, peak) {
      if (is.null(f)) return(self$.set(key, NULL))
      R <- length(self$model$classes())
      cutoffs <- as.integer(cutoffs)
      if (length(cutoffs) != R)
        stop(sprintf("%s '%s': one cutoff per class (%d)", self$type, self$name, R),
             call. = FALSE)
      if (is.list(f) && !is.function(f)) {
        tab <- f
      } else {
        tab <- list()
        shp <- cutoffs + 1L
        for (li in seq_len(prod(shp)) - 1L) {
          n <- integer(R); rem <- li
          for (r in seq_len(R)) { n[r] <- rem %% shp[r]; rem <- rem %/% shp[r] }
          v <- as.numeric(f(n))
          if (length(v) == 1L) v <- rep(v, R)
          if (length(v) != R)
            stop(sprintf("%s '%s': the scaling must return one number or one per class",
                         self$type, self$name), call. = FALSE)
          tab[[paste(n, collapse = ",")]] <- I(v)
        }
      }
      out <- list(type = type, cutoffs = I(cutoffs), scaling = tab)
      if (!is.null(peak)) {
        peak <- as.numeric(peak); if (length(peak) == 1L) peak <- rep(peak, R)
        out$peak <- I(peak)
      }
      self$.set(key, out)
    }
  )
)

#' Fork node
#'
#' Splits each arriving job into one task per outgoing link (times
#' `set_tasks_per_link`), to be recombined at the paired `Join`.
#' @export
Fork <- R6::R6Class("Fork", inherit = LineNode,
  public = list(
    #' @description Create a fork.
    #' @param model Owning `Network`.
    #' @param name Node name.
    initialize = function(model, name) super$initialize(model, name, "Fork"),
    #' @description Tasks generated per outgoing link.
    #' @param n Positive integer.
    set_tasks_per_link = function(n) self$.set("tasksPerLink", as.integer(n))
  )
)

#' Join node
#'
#' Recombines the tasks of a job forked at `fork`.
#' @export
Join <- R6::R6Class("Join", inherit = LineNode,
  public = list(
    #' @description Create a join.
    #' @param model Owning `Network`.
    #' @param name Node name.
    #' @param fork The paired `Fork`, or its name.
    initialize = function(model, name, fork = NULL) {
      super$initialize(model, name, "Join")
      if (!is.null(fork)) self$.set("forkNode", private$node_name(fork))
      invisible(self)
    },
    #' @description Join strategy.
    #' @param strategy `"STD"` (wait for every task) or `"PARTIAL"` (quorum).
    set_strategy = function(strategy) self$.set("joinStrategy", toupper(strategy)),
    #' @description Quorum of a partial join; sets the strategy to `"PARTIAL"`.
    #' @param k Tasks needed to release the job.
    set_quorum = function(k) {
      self$.set("joinStrategy", "PARTIAL")
      self$.set("joinQuorum", as.integer(k))
    }
  )
)

#' Cache node
#'
#' A cache of `n_items` items held in lists of capacities `item_level_cap`.
#' A request of an input class is served as a hit or a miss and leaves as the
#' class `set_hit_class` / `set_miss_class` names.
#' @export
Cache <- R6::R6Class("Cache", inherit = LineNode,
  public = list(
    #' @description Create a cache.
    #' @param model Owning `Network`.
    #' @param name Node name.
    #' @param n_items Number of cacheable items.
    #' @param item_level_cap Capacity of each list (a vector for several lists).
    #' @param replacement_strategy `ReplacementStrategy` value, e.g. `"LRU"`.
    initialize = function(model, name, n_items, item_level_cap,
                          replacement_strategy = "RR") {
      super$initialize(model, name, "Cache")
      self$.set("numItems", as.integer(n_items))
      cap <- as.integer(item_level_cap)
      # Always the array form, as every other writer emits it.
      self$.set("itemLevelCap", I(cap))
      self$.set("replacementStrategy", toupper(replacement_strategy))
      invisible(self)
    },
    #' @description Class a hit of `cls` leaves as.
    #' @param cls Input class.
    #' @param out Output class.
    set_hit_class = function(cls, out)
      self$.set_per_class("hitClass", cls, private$class_name(out)),
    #' @description Class a miss of `cls` leaves as.
    #' @param cls Input class.
    #' @param out Output class.
    set_miss_class = function(cls, out)
      self$.set_per_class("missClass", cls, private$class_name(out)),
    #' @description Item popularity of the requests of `cls`.
    #' @param cls Job class or its name.
    #' @param dist A discrete distribution over the items, e.g. `Zipf(1.4, n)`.
    set_read = function(cls, dist) {
      if (!inherits(dist, "line_dist"))
        stop("Cache$set_read: expected a distribution, e.g. Zipf(1.4, 100)", call. = FALSE)
      self$.set_per_class("popularity", cls, dist)
    },
    #' @description Per-class item access costs between lists: for each class
    #'   in model order, a list with one (h+1) x (h+1) matrix per item.
    #' @param p List over classes of lists over items of matrices.
    set_access_prob = function(p)
      self$.set("accessProb", lapply(p, function(per_class) lapply(per_class, as.matrix))),
    #' @description Item access graph between lists, shared by every class: one
    #'   (h+1) x (h+1) matrix per item, or a single matrix used for every item.
    #' @param G Matrix or list of matrices.
    set_access_graph = function(G) {
      if (is.matrix(G)) G <- rep(list(G), self$spec$numItems)
      self$.set("accessGraph", lapply(G, as.matrix))
    },
    #' @description Probability of admitting a missed item.
    #' @param p Probability.
    set_admission_prob = function(p) self$.set("admissionProb", as.numeric(p)),
    #' @description Storage cost of each item.
    #' @param sizes Positive integers, one per item.
    set_item_sizes = function(sizes) self$.set("itemSizes", I(as.integer(sizes))),
    #' @description Cap on the total cost held by each list (one value: cache-wide).
    #' @param caps Positive integers.
    set_cost_caps = function(caps) {
      caps <- as.integer(caps)
      self$.set("costCaps", if (length(caps) == 1L) caps else I(caps))
    },
    #' @description Delayed-hit retrieval: misses of `cls` are fetched through
    #'   the named queues before they are served.
    #' @param cls Job class or its name.
    #' @param queues Nodes (or names) the retrieval visits.
    #' @param items Optional named list mapping a 0-based item id (as a string)
    #'   to the name of the class that retrieves that item, e.g.
    #'   `list("0" = "Retr0", "1" = "Retr1")`. Those classes are NOT created
    #'   here: declare them first, as the cache tutorial does.
    #' @param capacity Optional capacity of the retrieval system.
    set_retrieval = function(cls, queues, items = NULL, capacity = NULL) {
      rs <- self$spec$retrievalSystem; if (is.null(rs)) rs <- list()
      if (!is.null(capacity)) rs$capacity <- as.integer(capacity)
      bc <- rs$byClass; if (is.null(bc)) bc <- list()
      if (inherits(queues, "LineNode")) queues <- list(queues)
      e <- list(queues = I(vapply(queues, private$node_name, character(1))))
      if (!is.null(items)) e$items <- items
      bc[[private$class_name(cls)]] <- e
      rs$byClass <- bc
      self$.set("retrievalSystem", rs)
    }
  )
)

#' Logger node
#'
#' Passes jobs through unchanged and records their passage times.
#' @export
Logger <- R6::R6Class("Logger", inherit = LineNode,
  public = list(
    #' @description Create a logger.
    #' @param model Owning `Network`.
    #' @param name Node name.
    #' @param file_name Optional trace file name.
    initialize = function(model, name, file_name = NULL) {
      super$initialize(model, name, "Logger")
      if (!is.null(file_name)) self$.set("fileName", file_name)
      invisible(self)
    }
  )
)

#' Queueing station
#'
#' A Queue with `SchedStrategy$INF` IS a delay station in every codebase: the
#' server count becomes infinite and the struct reports it as a Delay. Use
#' `Delay` when that is what you mean.
#' @export
Queue <- R6::R6Class("Queue", inherit = ServiceNode,
  public = list(
    #' @description Create a queue.
    #' @param model Owning model.
    #' @param name Node name.
    #' @param sched_strategy A SchedStrategy member; defaults to FCFS.
    initialize = function(model, name, sched_strategy = SchedStrategy$FCFS) {
      super$initialize(model, name, "Queue")
      self$.set("scheduling", sched_strategy)
    }
  )
)

#' Delay (infinite-server) station
#' @export
Delay <- R6::R6Class("Delay", inherit = ServiceNode,
  public = list(
    #' @description Create a delay station.
    #' @param model Owning model.
    #' @param name Node name.
    initialize = function(model, name) {
      super$initialize(model, name, "Delay")
      # Every other writer names a delay's discipline, so this one does too.
      self$.set("scheduling", SchedStrategy$INF)
    }
  )
)

#' Arrival source
#' @export
Source <- R6::R6Class("Source", inherit = LineNode,
  public = list(
    #' @description Create a source.
    #' @param model Owning model.
    #' @param name Node name.
    initialize = function(model, name) super$initialize(model, name, "Source"),
    #' @description Set the arrival process for one open class.
    #' @param cls Job class.
    #' @param dist A distribution.
    set_arrival = function(cls, dist) {
      if (!inherits(dist, "line_dist"))
        stop("Source$set_arrival: expected a distribution, e.g. Exp(1)", call. = FALSE)
      # The wire carries a Source's arrivals under `service`, as every other
      # writer does; the node type is what distinguishes them.
      self$.set_per_class("service", cls, dist)
    },
    #' @description Bind a MARKED arrival process to one class per mark.
    #'
    #'   A mark is a label the process attaches to each event, and at a Source it
    #'   selects the CLASS of the arriving job: mark k emits jobs of `classes[[k]]`,
    #'   with all marks driven by ONE shared modulating chain. That sharing is the
    #'   point, and it is why this is not the same as calling `set_arrival` per
    #'   class with copies of the process: K copies are K independent streams.
    #'
    #'   Takes any marked family the engine declares: `MPH` (stationary), `MMAPt`
    #'   and `MPHt` (schedule-bearing), or `BMMAPt`, whose epochs also release a
    #'   BATCH of jobs that all carry the mark's class.
    #' @param dist A marked distribution.
    #' @param classes A list of K distinct open classes, ordered by mark.
    set_marked_arrival = function(dist, classes) {
      if (!inherits(dist, "line_dist"))
        stop("Source$set_marked_arrival: expected a distribution", call. = FALSE)
      if (!is.list(classes) || !length(classes))
        stop("Source$set_marked_arrival: classes must be a non-empty list, one per mark",
             call. = FALSE)
      nms <- vapply(classes, function(c) private$class_name(c), character(1))
      if (anyDuplicated(nms))
        stop("Source$set_marked_arrival: the marks must name distinct classes",
             call. = FALSE)
      # Every bound class carries the SAME process on the wire; `markedClasses`
      # is what tells the engine they are one stream and not K.
      for (nm in nms) self$.set_per_class("service", nm, dist)
      self$.set("markedClasses", as.list(nms))
    },
    #' @description Release a BATCH of jobs at each arrival epoch of one class.
    #'
    #'   The interarrival law set by `set_arrival` keeps spacing the epochs; this
    #'   says how many jobs each one releases. Mutually exclusive with a process
    #'   that carries its own batch sizes (`BMAP`, `BMMAPt`), which the engine
    #'   refuses by name.
    #' @param cls Job class.
    #' @param dist A discrete distribution supported on \{1,2,...\}.
    set_arrival_batch = function(cls, dist) {
      if (!inherits(dist, "line_dist"))
        stop("Source$set_arrival_batch: expected a distribution, e.g. Geometric(0.5)",
             call. = FALSE)
      self$.set_per_class("arrivalBatch", cls, dist)
    },
    #' @description Refused: a Source has arrivals, not service.
    #' @param ... Ignored.
    set_service = function(...)
      stop("Source$set_service: a Source has arrivals, not service; use set_arrival()",
           call. = FALSE)
  )
)

#' Sink
#' @export
Sink <- R6::R6Class("Sink", inherit = LineNode,
  public = list(
    #' @description Create a sink.
    #' @param model Owning model.
    #' @param name Node name.
    initialize = function(model, name) super$initialize(model, name, "Sink")
  )
)

#' Router (a node that only routes)
#' @export
Router <- R6::R6Class("Router", inherit = LineNode,
  public = list(
    #' @description Create a router.
    #' @param model Owning model.
    #' @param name Node name.
    initialize = function(model, name) super$initialize(model, name, "Router")
  )
)

#' Class switch node
#' @export
ClassSwitch <- R6::R6Class("ClassSwitch", inherit = LineNode,
  public = list(
    #' @description Create a class-switch node.
    #' @param model Owning model.
    #' @param name Node name.
    #' @param C Optional class-switch matrix.
    initialize = function(model, name, C = NULL) {
      super$initialize(model, name, "ClassSwitch")
      if (!is.null(C)) self$set_class_switch_matrix(C)
      invisible(self)
    },
    #' @description Set the class-switch matrix.
    #'
    #' Accepts either a square numeric matrix over the model's classes in
    #' declaration order, or a list keyed by source class then target class.
    #' Stored and emitted name-keyed, which is the schema's primary form and
    #' carries no index base.
    #' @param C A square matrix or a name-keyed list.
    set_class_switch_matrix = function(C) {
      nms <- vapply(self$model$classes(), function(c) c$name, character(1))
      if (is.list(C) && !is.matrix(C)) {
        self$.set("classSwitchMatrix", C)
        return(invisible(self))
      }
      C <- as.matrix(C); k <- length(nms)
      if (nrow(C) != k || ncol(C) != k)
        stop(sprintf("ClassSwitch '%s': matrix must be %dx%d for this model's %d class(es)",
                     self$name, k, k, k), call. = FALSE)
      m <- list()
      for (i in seq_len(k)) {
        row <- list()
        for (j in seq_len(k)) if (C[i, j] != 0) row[[nms[j]]] <- C[i, j]
        if (length(row)) m[[nms[i]]] <- row
      }
      self$.set("classSwitchMatrix", m)
    }
  )
)

#' Petri-net place
#'
#' A place of a stochastic Petri net. It holds tokens of each job class, or,
#' when declared FLUID with `set_fluid()`, one real-valued level instead: the
#' fluid place of a fluid stochastic Petri net (FSPN). A fluid place is moved
#' only by the fluid arcs of a `Transition` mode (`set_fluid_rate()`,
#' `set_fluid_impulse()`) and read by its guards and rate dependences.
#'
#' A place given a scheduling strategy is a QUEUEING place, and takes service
#' and servers as a `Queue` does.
#' @export
Place <- R6::R6Class("Place", inherit = ServiceNode,
  public = list(
    #' @description Create a place.
    #' @param model Owning model.
    #' @param name Node name.
    #' @param sched_strategy Optional SchedStrategy member, for a queueing place.
    initialize = function(model, name, sched_strategy = NULL) {
      super$initialize(model, name, "Place")
      if (!is.null(sched_strategy)) self$.set("scheduling", sched_strategy)
      invisible(self)
    },
    #' @description Initial marking: the token count of each job class, in the
    #'   model's class order. Emitted as the node's `initialState`.
    #' @param x Numeric vector of token counts.
    set_initial_state = function(x) self$.set("initialState", as.numeric(x)),
    #' @description Order in which the place releases tokens of one class.
    #' @param cls Job class.
    #' @param discipline A DepartureDiscipline member.
    set_departure_discipline = function(cls, discipline)
      self$.set_per_class("departureDiscipline", cls, discipline),
    #' @description Declare the place FLUID: it holds one real level in
    #'   [0, fluid capacity] instead of a token count per class. Token arcs into
    #'   or out of a fluid place are refused by the engine.
    #' @param on Whether the place is fluid; TRUE by default. FALSE also drops
    #'   the fluid capacity and level, which mean nothing on a token place.
    set_fluid = function(on = TRUE) {
      if (isTRUE(on)) return(self$.set("fluid", TRUE))
      self$.set("fluid", NULL)
      self$.set("fluidCapacity", NULL)
      self$.set("fluidLevel", NULL)
    },
    #' @description Upper bound B of a fluid place's level. Inflow that would
    #'   push the level past B is lost. `Inf` or NULL makes the place unbounded,
    #'   which is what an omitted `fluidCapacity` means on the wire.
    #' @param capacity A positive number, `Inf`, or NULL.
    set_fluid_capacity = function(capacity) {
      if (is.null(capacity) || (length(capacity) == 1L && is.infinite(capacity) &&
                                capacity > 0))
        return(self$.set("fluidCapacity", NULL))
      self$.set("fluidCapacity", as.numeric(capacity))
    },
    #' @description Initial level of a fluid place. Omitted means 0.
    #' @param level A non-negative number.
    set_fluid_level = function(level) self$.set("fluidLevel", as.numeric(level))
  )
)

#' Petri-net transition
#'
#' A transition of a stochastic Petri net, made of one or more firing MODES. A
#' mode is created with `add_mode()`, which returns its name, and every other
#' setter takes that name (or the mode's 1-based index) as its first argument.
#'
#' Besides the token arcs (`set_enabling_conditions()`,
#' `set_inhibiting_conditions()`, `set_firing_outcome()`), a mode may carry the
#' FLUID arcs of a fluid stochastic Petri net, each naming a fluid `Place`:
#' a flow while the mode runs (`set_fluid_rate()`), a level guard
#' (`set_fluid_guard()`), a jump at each firing (`set_fluid_impulse()`), a
#' level-dependent multiplier of its firing rate (`set_fluid_rate_dependence()`),
#' and a marking-dependent multiplier of a flow (`set_fluid_flow_dependence()`).
#' A timed exponential mode may also scale its own firing rate by a function of
#' the marking (`set_firing_rate_dependence()`).
#' @export
Transition <- R6::R6Class("Transition", inherit = LineNode,
  public = list(
    #' @description Create a transition with no modes.
    #' @param model Owning model.
    #' @param name Node name.
    initialize = function(model, name) {
      super$initialize(model, name, "Transition")
      self$spec$modes <- list()
      invisible(self)
    },
    #' @description Add a firing mode.
    #' @param name Mode name, unique within this transition.
    #' @param timing Optional TimingStrategy member; shorthand for a following
    #'   `set_timing_strategy(mode, timing)`.
    #' @param dist Optional firing distribution, allowed only with
    #'   `TimingStrategy$TIMED`; shorthand for a following
    #'   `set_distribution(mode, dist)`.
    #' @return The mode name, which the other setters take.
    add_mode = function(name, timing = NULL, dist = NULL) {
      if (!is.null(dist) && !identical(as.character(timing), "TIMED"))
        stop(sprintf("Transition '%s': %s", self$name,
                     "a firing distribution can only be given in add_mode for a TIMED mode; an IMMEDIATE mode fires in zero time"),
             call. = FALSE)
      if (!is.character(name) || length(name) != 1L || !nzchar(name))
        stop(sprintf("Transition '%s': a mode name must be a single non-empty string",
                     self$name), call. = FALSE)
      name <- enc2utf8(name)
      if (name %in% names(self$spec$modes))
        stop(sprintf("Transition '%s': a mode named '%s' already exists",
                     self$name, name), call. = FALSE)
      self$spec$modes[[name]] <- list()
      if (!is.null(timing)) self$set_timing_strategy(name, timing)
      if (!is.null(dist)) self$set_distribution(name, dist)
      name
    },
    #' @description Names of the modes, in the order they were added.
    get_modes = function() names(self$spec$modes),
    #' @description Firing-time distribution of a mode.
    #' @param mode Mode name or index.
    #' @param dist A distribution.
    set_distribution = function(mode, dist) {
      if (!inherits(dist, "line_dist"))
        stop("Transition$set_distribution: expected a distribution, e.g. Exp(1)",
             call. = FALSE)
      private$set_mode_key(mode, "distribution", dist)
    },
    #' @description Whether a mode fires after a delay or at once.
    #' @param mode Mode name or index.
    #' @param strategy A TimingStrategy member.
    set_timing_strategy = function(mode, strategy)
      private$set_mode_key(mode, "timingStrategy", strategy),
    #' @description Number of firing servers of a mode; `Inf` for an
    #'   infinite-server mode.
    #' @param mode Mode name or index.
    #' @param n Server count, or `Inf`.
    set_number_of_servers = function(mode, n)
      private$set_mode_key(mode, "numServers", as.numeric(n)),
    #' @description Priority among simultaneously enabled modes; higher fires
    #'   first.
    #' @param mode Mode name or index.
    #' @param priority Integer priority.
    set_firing_priorities = function(mode, priority)
      private$set_mode_key(mode, "firingPriority", as.integer(priority)),
    #' @description Weight randomising the choice among enabled modes of equal
    #'   highest priority.
    #' @param mode Mode name or index.
    #' @param weight Non-negative weight.
    set_firing_weights = function(mode, weight)
      private$set_mode_key(mode, "firingWeight", as.numeric(weight)),
    #' @description Multiply the firing rate of an exponential TIMED mode by a
    #'   function g(M) of the marking: an enabled binding fires at
    #'   rate * g(M). Exact only for memoryless firing, so an IMMEDIATE mode or
    #'   a non-exponential mode is refused.
    #'
    #'   `g` receives the marking matrix M, one row per node of the model in
    #'   the order the nodes were created and one column per class, named by
    #'   node and class. M holds the (place, class) slots of the mode's
    #'   enabling conditions and is 0 on every other entry.
    #'
    #'   The document cannot carry a function, so `save_model()` tabulates g
    #'   over the box lattice of the enabling slots (node-major, class-minor,
    #'   slot 0 fastest), each cut off at the place capacity, or at 10 tokens
    #'   on an unbounded place; a marking outside the table is read as 1. The
    #'   lattice is built when the document is written, so it sees the
    #'   enabling conditions and capacities set by then.
    #' @param mode Mode name or index.
    #' @param g A function of the marking matrix returning a positive number;
    #'   or a table with `slots`, `cutoffs` and `scaling` as the document
    #'   writes it; or NULL to restore the unit multiplier.
    set_firing_rate_dependence = function(mode, g) {
      md <- private$mode_name(mode)
      if (is.null(g)) return(private$set_mode_key(md, "firingRateDependence", NULL))
      cur <- self$spec$modes[[md]]
      if (identical(as.character(cur$timingStrategy), "IMMEDIATE"))
        stop(sprintf("Transition '%s': a firing-rate dependence is not supported for ",
                     self$name), "IMMEDIATE modes; use set_firing_weights()", call. = FALSE)
      if (!is.null(cur$distribution) && !identical(cur$distribution$type, "Exp"))
        stop(sprintf("Transition '%s': a firing-rate dependence is supported only for ",
                     self$name), "exponentially distributed (memoryless) firing", call. = FALSE)
      if (is.function(g))
        return(private$set_mode_key(md, "firingRateDependence", list(fun = g)))
      if (is.list(g) && !is.null(g$slots) && !is.null(g$scaling))
        return(private$set_mode_key(md, "firingRateDependence",
                                    list(slots = g$slots, cutoffs = as.numeric(g$cutoffs),
                                         scaling = g$scaling)))
      stop(sprintf("Transition '%s': a firing-rate dependence is a function of the ",
                   self$name),
           "marking, a table with `slots` and `scaling`, or NULL", call. = FALSE)
    },
    #' @description Tokens of one class a place must hold for the mode to be
    #'   enabled. Setting a pair again replaces it; 0 removes it.
    #' @param mode Mode name or index.
    #' @param cls Job class.
    #' @param place Input Place.
    #' @param count Token multiplicity.
    set_enabling_conditions = function(mode, cls, place, count)
      private$set_arc(mode, "enablingConditions", cls, place, count),
    #' @description Tokens of one class on a place above which the mode is
    #'   inhibited. Setting a pair again replaces it; `Inf` removes it.
    #' @param mode Mode name or index.
    #' @param cls Job class.
    #' @param place Input Place.
    #' @param count Token multiplicity.
    set_inhibiting_conditions = function(mode, cls, place, count)
      private$set_arc(mode, "inhibitingConditions", cls, place, count,
                      unset = is.infinite(count)),
    #' @description Tokens of one class deposited on a place when the mode
    #'   fires. Setting a pair again replaces it; 0 removes it.
    #' @param mode Mode name or index.
    #' @param cls Job class.
    #' @param place Output node: a Place, or e.g. the Sink of an open net.
    #' @param count Token multiplicity.
    set_firing_outcome = function(mode, cls, place, count)
      private$set_arc(mode, "firingOutcomes", cls, place, count),
    #' @description Fluid flow of a TIMED mode into (`rate > 0`) or out of
    #'   (`rate < 0`) a fluid place, per running server: while k servers of the
    #'   mode run, the level moves at k*rate. A flow stops at the place's
    #'   bounds. 0 removes the flow.
    #' @param mode Mode name or index.
    #' @param place A fluid Place.
    #' @param rate Level change per unit time per running server.
    set_fluid_rate = function(mode, place, rate)
      private$set_fluid_arc(mode, "fluidRates", place,
                            if (rate == 0) NULL else list(rate = as.numeric(rate))),
    #' @description Enable the mode only while the level of a fluid place
    #'   satisfies `level op threshold`, inclusive at the threshold. One guard
    #'   per place and mode; all of them must hold. `op = NULL` removes it.
    #' @param mode Mode name or index.
    #' @param place A fluid Place.
    #' @param op `">="` or `"<="`, or NULL to remove the guard.
    #' @param threshold Level threshold.
    set_fluid_guard = function(mode, place, op, threshold = NULL) {
      if (is.null(op)) return(private$set_fluid_arc(mode, "fluidGuards", place, NULL))
      if (!(is.character(op) && length(op) == 1L && op %in% c(">=", "<=")))
        stop(sprintf("Transition '%s': a fluid guard operator must be \">=\" or \"<=\"",
                     self$name), call. = FALSE)
      private$set_fluid_arc(mode, "fluidGuards", place,
                            list(op = op, threshold = as.numeric(threshold)))
    },
    #' @description Move the level of a fluid place by `delta` at every firing
    #'   of the mode, clipped at the place's bounds. 0 removes the impulse.
    #' @param mode Mode name or index.
    #' @param place A fluid Place.
    #' @param delta Level jump at each firing.
    set_fluid_impulse = function(mode, place, delta)
      private$set_fluid_arc(mode, "fluidImpulses", place,
                            if (delta == 0) NULL else list(delta = as.numeric(delta))),
    #' @description Multiply the firing rate of an exponential TIMED mode by
    #'   h(level) of a fluid place. Several places multiply.
    #'
    #'   The document cannot carry a function, so it carries a TABLE: the
    #'   multiplier is the piecewise-linear interpolant of (levels, values),
    #'   held constant beyond the last level. Supply the table directly, or an
    #'   R function, which `save_model()` samples on 201 equally spaced levels
    #'   over [0, L]: L is the place's fluid capacity when finite, otherwise
    #'   max(10, 10 * max(1, initial level, |guard thresholds on the place|)),
    #'   the rule every other edition applies. A function is sampled when the
    #'   document is written, so it sees the capacity and guards set by then.
    #' @param mode Mode name or index.
    #' @param place A fluid Place.
    #' @param h A function of the level returning a non-negative number; or a
    #'   list or data frame with numeric `levels` (strictly increasing, from 0)
    #'   and `values`; or NULL to remove the dependence.
    set_fluid_rate_dependence = function(mode, place, h) {
      if (is.null(h)) return(private$set_fluid_arc(mode, "fluidRateDependence", place, NULL))
      if (is.function(h))
        return(private$set_fluid_arc(mode, "fluidRateDependence", place, list(fun = h)))
      if (is.list(h) && !is.null(h$levels) && !is.null(h$values)) {
        lv <- as.numeric(h$levels); vv <- as.numeric(h$values)
        if (length(lv) != length(vv) || !length(lv))
          stop(sprintf("Transition '%s': a fluid rate dependence table needs as many ",
                       self$name), "values as levels, and at least one", call. = FALSE)
        return(private$set_fluid_arc(mode, "fluidRateDependence", place,
                                     list(levels = lv, values = vv)))
      }
      stop(sprintf("Transition '%s': a fluid rate dependence is a function of the ",
                   self$name),
           "level, a table with `levels` and `values`, or NULL", call. = FALSE)
    },
    #' @description Scale the flow of a mode into or out of a fluid place by a
    #'   function of the MARKING: while k servers run, the level moves at
    #'   k * rate * phi(M), `rate` being the one set by `set_fluid_rate()`.
    #'
    #'   `phi` receives the marking matrix M, one row per node of the model in
    #'   the order the nodes were created and one column per class, named by
    #'   node and class, so `M["On", "Source"]` reads the tokens of class Source
    #'   on place On. M holds the token places `read` and is 0 on every other
    #'   row. Without `read`, M holds the input places of the mode, resolved
    #'   when the document is written.
    #'
    #'   The document cannot carry a function, so `save_model()` tabulates phi
    #'   over the box lattice of the (read place, class) counts, each cut off
    #'   at the place capacity, at the population of a closed class, and at 10
    #'   tokens for an open class; a marking outside the table is read as 1.
    #' @param mode Mode name or index.
    #' @param place A fluid Place the mode has a flow on.
    #' @param phi A function of the marking matrix returning a non-negative
    #'   number; or a table with `slots`, `cutoffs` and `scaling` as the
    #'   document writes it; or NULL to remove the dependence.
    #' @param read The token Places phi reads (nodes or names), or NULL for the
    #'   input places of the mode.
    set_fluid_flow_dependence = function(mode, place, phi, read = NULL) {
      if (is.null(phi)) return(private$set_fluid_arc(mode, "fluidFlowDependence", place, NULL))
      rd <- NULL
      if (!is.null(read)) {
        if (inherits(read, "LineNode")) read <- list(read)
        rd <- vapply(read, function(p) private$place_name(p, fluid = FALSE), character(1))
        known <- vapply(self$model$nodes(), function(n) n$name, character(1))
        for (nm in rd)
          if (!identical(self$model$nodes()[[match(nm, known)]]$type, "Place"))
            stop(sprintf("Transition '%s': the places a fluid flow dependence reads must be ",
                         self$name), "Place nodes", call. = FALSE)
        rd <- unique(rd); rd <- rd[order(match(rd, known))]
        if (!length(rd)) rd <- NULL
      }
      if (is.function(phi))
        return(private$set_fluid_arc(mode, "fluidFlowDependence", place,
                                     list(fun = phi, read = rd)))
      if (is.list(phi) && !is.null(phi$slots) && !is.null(phi$scaling))
        return(private$set_fluid_arc(mode, "fluidFlowDependence", place,
                                     list(read = rd, slots = phi$slots,
                                          cutoffs = as.numeric(phi$cutoffs),
                                          scaling = phi$scaling)))
      stop(sprintf("Transition '%s': a fluid flow dependence is a function of the ",
                   self$name),
           "marking, a table with `slots` and `scaling`, or NULL", call. = FALSE)
    }
  ),
  private = list(
    mode_name = function(mode) {
      nms <- names(self$spec$modes)
      if (is.numeric(mode)) {
        if (length(mode) != 1L || mode < 1 || mode > length(nms))
          stop(sprintf("Transition '%s': mode index %s is out of range (1..%d)",
                       self$name, paste(mode, collapse = ","), length(nms)), call. = FALSE)
        return(nms[[mode]])
      }
      mode <- as.character(mode)
      if (length(mode) != 1L || !mode %in% nms)
        stop(sprintf("Transition '%s': no mode named '%s' (have: %s); call add_mode() first",
                     self$name, paste(mode, collapse = ","),
                     paste(nms, collapse = ", ")), call. = FALSE)
      mode
    },
    set_mode_key = function(mode, key, value) {
      nm <- private$mode_name(mode)
      self$spec$modes[[nm]][[key]] <- value
      invisible(self)
    },
    # The name of a node in THIS model, which a FLUID arc also requires to be a
    # Place. A token arc may name another node: an open net fires into a Sink.
    # Anything else is a programming error R can attribute, so it is refused.
    place_name = function(place, fluid = TRUE) {
      nm <- if (inherits(place, "LineNode")) place$name else as.character(place)
      known <- vapply(self$model$nodes(), function(n) n$name, character(1))
      i <- match(nm, known)
      if (is.na(i))
        stop(sprintf("Transition '%s': node '%s' is not in model '%s'",
                     self$name, nm, self$model$name), call. = FALSE)
      if (fluid && !identical(self$model$nodes()[[i]]$type, "Place"))
        stop(sprintf("Transition '%s': a fluid arc must name a Place, and '%s' is a %s",
                     self$name, nm, self$model$nodes()[[i]]$type), call. = FALSE)
      nm
    },
    # Token arcs are an ordered list of {node, class, count}; one per pair.
    set_arc = function(mode, key, cls, place, count, unset = (count == 0)) {
      md <- private$mode_name(mode)
      pn <- private$place_name(place, fluid = FALSE)
      cn <- private$class_name(cls)
      arcs <- self$spec$modes[[md]][[key]]; if (is.null(arcs)) arcs <- list()
      hit <- vapply(arcs, function(a) identical(a$node, pn) && identical(a$class, cn),
                    logical(1))
      if (isTRUE(unset)) arcs <- arcs[!hit]
      else {
        arc <- list(node = pn, class = cn, count = as.numeric(count))
        if (any(hit)) arcs[[which(hit)[1L]]] <- arc
        else arcs[[length(arcs) + 1L]] <- arc
      }
      self$spec$modes[[md]][[key]] <- if (length(arcs)) arcs else NULL
      invisible(self)
    },
    # Fluid arcs are keyed by place name, one per place and mode, in the order
    # first set. NULL removes the place's entry.
    set_fluid_arc = function(mode, key, place, value) {
      md <- private$mode_name(mode)
      pn <- private$place_name(place)
      m <- self$spec$modes[[md]][[key]]; if (is.null(m)) m <- list()
      m[[pn]] <- value
      self$spec$modes[[md]][[key]] <- if (length(m)) m else NULL
      invisible(self)
    }
  )
)
