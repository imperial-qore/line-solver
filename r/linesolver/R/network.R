#' A queueing network model
#'
#' The model container. Nodes and job classes REGISTER THEMSELVES with the
#' model when constructed, so `Source$new(model, "Source")` mutates `model` and
#' the caller sees it without any reassignment. That is the idiom the MATLAB,
#' Java, Python and C++ editions all use, and R6's reference semantics are what
#' make it work here. `print(model)` shows what has accumulated.
#'
#' The model is a DOCUMENT BUILDER. It records what you set and derives
#' nothing: no visit ratios, no chains, no station partition, no moment fitting.
#' All of that belongs to the engine, and a second place that computed it would
#' be a second place it could disagree.
#'
#' @export
Network <- R6::R6Class("Network",
  public = list(
    #' @field name Model name. Node and class names must be unique within it.
    name = NULL,
    #' @field extras Model-level `line-model` keys besides nodes, classes and
    #'   routing: finite capacity regions, rewards, global dependence, and any
    #'   key a loaded document carried.
    extras = NULL,

    #' @description Create an empty model.
    #' @param name Model name.
    initialize = function(name) {
      if (!is.character(name) || length(name) != 1L || !nzchar(name))
        stop("Network: name must be a single non-empty string", call. = FALSE)
      self$name <- enc2utf8(name)
      private$nodes_ <- list()
      private$classes_ <- list()
      private$routing_ <- NULL
      self$extras <- list()
      invisible(self)
    },

    #' @description Nodes, in the order that fixes their indices.
    nodes = function() private$nodes_,

    #' @description Job classes, in the order that fixes their indices.
    classes = function() private$classes_,

    #' @description Look up a node by name or by 1-based index.
    #' @param x Name or index.
    get_node = function(x) private$lookup(private$nodes_, x, "node"),

    #' @description Look up a job class by name or by 1-based index.
    #' @param x Name or index.
    get_class = function(x) private$lookup(private$classes_, x, "class"),

    #' @description The 1-based index of a node, as R counts.
    #' @param node A node object or its name.
    index_of = function(node) {
      nm <- if (inherits(node, "LineNode")) node$name else as.character(node)
      i <- match(nm, vapply(private$nodes_, function(n) n$name, character(1)))
      if (is.na(i)) stop(sprintf("Network: no node named '%s'", nm), call. = FALSE)
      i
    },

    #' @description Set the routing.
    #' @param P A RoutingMatrix, or the result of `serial_routing()`.
    link = function(P) {
      if (!inherits(P, "RoutingMatrix"))
        stop("Network$link: expected a RoutingMatrix; build one with ",
             "model$init_routing_matrix() or serial_routing(...)", call. = FALSE)
      if (!identical(P$.model_name(), self$name))
        stop("Network$link: that RoutingMatrix was built for model '",
             P$.model_name(), "', not '", self$name, "'", call. = FALSE)
      private$routing_ <- P
      invisible(self)
    },

    #' @description Add a finite capacity region over a group of stations.
    #' @param name Region name, unique within the model.
    #' @param stations Nodes (or names) the region spans.
    #' @param global_max_jobs Cap on the total jobs in the region (-1: none).
    #' @param class_max_jobs Named vector `class -> cap`.
    #' @param drop_rule Named vector `class -> DropRule` (e.g. "drop", "waitingQueue").
    #' @param class_weight Named vector `class -> weight` (memory per job).
    #' @param global_max_memory Cap on the total memory (-1: none).
    #' @param class_max_memory Named vector `class -> memory cap`.
    add_region = function(name, stations, global_max_jobs = -1L, class_max_jobs = NULL,
                          drop_rule = NULL, class_weight = NULL,
                          global_max_memory = -1L, class_max_memory = NULL) {
      if (inherits(stations, "LineNode")) stations <- list(stations)
      regs <- self$extras$finiteCapacityRegions; if (is.null(regs)) regs <- list()
      if (name %in% vapply(regs, function(r) r$name, character(1)))
        stop(sprintf("Network$add_region: a region named '%s' already exists", name),
             call. = FALSE)
      cls_map <- function(v, f) {
        if (is.null(v)) return(NULL)
        nm <- vapply(names(v), function(n) self$get_class(n)$name, character(1))
        stats::setNames(lapply(unname(v), function(x) f(x)), nm)
      }
      st <- lapply(stations, function(n) {
        e <- list(node = self$get_node(if (inherits(n, "LineNode")) n$name else n)$name)
        if (!is.null(class_weight)) e$classWeight <- cls_map(class_weight, as.numeric)
        e
      })
      r <- list(name = name, stations = st)
      if (global_max_jobs >= 0) r$globalMaxJobs <- as.integer(global_max_jobs)
      if (global_max_memory >= 0) r$globalMaxMemory <- as.integer(global_max_memory)
      if (!is.null(class_max_jobs)) r$classMaxJobs <- cls_map(class_max_jobs, as.integer)
      if (!is.null(class_max_memory)) r$classMaxMemory <- cls_map(class_max_memory, as.integer)
      if (!is.null(drop_rule)) r$dropRule <- cls_map(drop_rule, as.character)
      regs[[length(regs) + 1L]] <- r
      self$extras$finiteCapacityRegions <- regs
      invisible(self)
    },

    #' @description Declare a reward evaluated by the CTMC solver on the state
    #'   space (`analysis = "reward"`).
    #' @param name Reward name.
    #' @param type `"QLen"`, `"Util"` or `"Blocking"`.
    #' @param node Node whose state the reward reads.
    #' @param cls Optional class; NULL aggregates over the classes.
    set_reward = function(name, type, node, cls = NULL) {
      if (!type %in% c("QLen", "Util", "Blocking"))
        stop("Network$set_reward: type must be QLen, Util or Blocking", call. = FALSE)
      rw <- self$extras$rewards; if (is.null(rw)) rw <- list()
      rw <- Filter(function(e) !identical(e$name, name), rw)
      e <- list(name = name, type = type,
                node = self$get_node(if (inherits(node, "LineNode")) node$name else node)$name)
      if (!is.null(cls))
        e$class <- self$get_class(if (inherits(cls, "JobClass")) cls$name else cls)$name
      rw[[length(rw) + 1L]] <- e
      self$extras$rewards <- rw
      invisible(self)
    },

    #' @description Global (Whittle) rate scaling phi(n) over the whole network
    #'   state, in the schema's `GlobalDependence` form (stations, classes,
    #'   slots, cutoffs and the tabulated values).
    #' @param spec Named list in schema form, or NULL to remove.
    set_global_dependence = function(spec) {
      self$extras$globalDependence <- spec
      invisible(self)
    },

    #' @description A fresh routing matrix over this model's nodes and classes.
    init_routing_matrix = function() RoutingMatrix$new(self),

    #' @description The routing currently set, or NULL.
    routing = function() private$routing_,

    #' @description Register a node. Called by node constructors; not user API.
    #' @param node The node registering itself.
    .register_node = function(node) {
      private$assert_unique(private$nodes_, node$name, "node")
      private$nodes_[[length(private$nodes_) + 1L]] <- node
      invisible(length(private$nodes_))
    },

    #' @description Register a job class. Called by class constructors.
    #' @param cls The class registering itself.
    .register_class = function(cls) {
      private$assert_unique(private$classes_, cls$name, "class")
      private$classes_[[length(private$classes_) + 1L]] <- cls
      invisible(length(private$classes_))
    },

    #' @description Refuse to copy in place. See `cloneable = FALSE` below for
    #'   why `$clone()` does not exist either.
    copy = function() {
      stop("Network: copying a model in place is refused. R6 cloning is ",
           "SHALLOW, so the copy would share this model's node and class ",
           "objects, whose `model` back-pointers still address the original -- ",
           "mutating one would silently change the other. Round-trip through ",
           "save_model()/load_model() for an independent copy.", call. = FALSE)
    },

    #' @description Print a summary.
    #' @param ... Ignored.
    print = function(...) {
      cat(sprintf("<Network> %s\n", self$name))
      cat(sprintf("  %d node(s):  %s\n", length(private$nodes_),
                  paste(vapply(private$nodes_, function(n)
                    sprintf("%s[%s]", n$name, n$type), character(1)),
                    collapse = ", ")))
      cat(sprintf("  %d class(es): %s\n", length(private$classes_),
                  paste(vapply(private$classes_, function(c)
                    sprintf("%s[%s]", c$name, c$type), character(1)),
                    collapse = ", ")))
      cat(sprintf("  routing: %s\n",
                  if (is.null(private$routing_)) "not set" else "set"))
      invisible(self)
    }
  ),

  # NOT CLONEABLE, deliberately. R6's generated $clone() is shallow: it would
  # copy the Network while leaving every node and class shared, each still
  # pointing its `model` field at the ORIGINAL. Mutating the copy would then
  # change the original, silently. save_model()/load_model() is the supported
  # way to get an independent model.
  cloneable = FALSE,

  private = list(
    nodes_ = NULL, classes_ = NULL, routing_ = NULL,

    assert_unique = function(lst, nm, what) {
      if (nm %in% vapply(lst, function(e) e$name, character(1)))
        stop(sprintf("Network: a %s named '%s' already exists in model '%s'; ",
                     what, nm, self$name),
             "names must be unique within a model", call. = FALSE)
    },

    lookup = function(lst, x, what) {
      if (is.numeric(x)) {
        if (x < 1 || x > length(lst))
          stop(sprintf("Network: %s index %s is out of range (1..%d)",
                       what, x, length(lst)), call. = FALSE)
        return(lst[[x]])
      }
      i <- match(as.character(x), vapply(lst, function(e) e$name, character(1)))
      if (is.na(i))
        stop(sprintf("Network: no %s named '%s'", what, x), call. = FALSE)
      lst[[i]]
    }
  )
)
