# Job classes. Like nodes, they register themselves with the model on
# construction and record only what was set.

#' Base class for every job class
#'
#' Not constructed directly; use `OpenClass`, `ClosedClass` or
#' `SelfLoopingClass`.
#' @export
JobClass <- R6::R6Class("JobClass",
  public = list(
    #' @field model The model this class belongs to.
    model = NULL,
    #' @field name Class name, unique within the model.
    name = NULL,
    #' @field type Schema class type: "Open", "Closed" or "SelfLooping".
    type = NULL,
    #' @field spec Schema keys set on this class.
    spec = NULL,

    #' @description Not called directly; use a concrete class type.
    #' @param model Owning model.
    #' @param name Class name.
    #' @param type Schema class type.
    #' @param prio Priority; 0 is the default and the highest.
    initialize = function(model, name, type, prio = 0) {
      if (!inherits(model, "Network"))
        stop(sprintf("%sClass: the first argument must be a Network", type), call. = FALSE)
      if (!is.character(name) || length(name) != 1L || !nzchar(name))
        stop(sprintf("%sClass: name must be a single non-empty string", type), call. = FALSE)
      self$model <- model
      self$name <- enc2utf8(name)
      self$type <- type
      self$spec <- list()
      if (!identical(prio, 0)) self$spec$priority <- as.integer(prio)
      model$.register_class(self)
      invisible(self)
    },

    #' @description Keep a self-looping job of this class on the server it
    #'   just used, at EVERY station. `sn.immfeed` is the OR of this class-wide
    #'   spelling and the per-station `Queue$set_immediate_feedback`.
    #' @param on Whether to enable it; TRUE by default.
    set_immediate_feedback = function(on = TRUE) {
      if (isTRUE(on)) self$spec$immediateFeedback <- TRUE
      else self$spec$immediateFeedback <- NULL
      invisible(self)
    },

    #' @description Due date of a job of this class, for EDD/EDF scheduling.
    #' @param deadline Relative deadline; Inf for none.
    set_deadline = function(deadline) {
      self$spec$deadline <- if (is.finite(deadline)) as.numeric(deadline) else NULL
      invisible(self)
    },

    #' @description Class-wide patience; a node-scoped patience overrides it.
    #' @param dist Distribution, or NULL to remove.
    #' @param impatience_type `"reneging"` (default) or `"balking"`.
    set_patience = function(dist, impatience_type = "reneging") {
      if (!is.null(dist) && !inherits(dist, "line_dist"))
        stop("JobClass$set_patience: expected a distribution, e.g. Exp(1)", call. = FALSE)
      self$spec$patience <- dist
      self$spec$impatienceType <- if (is.null(dist)) NULL else tolower(impatience_type)
      invisible(self)
    },

    #' @description Make this the reference class of its chain.
    #' @param on Whether it is.
    set_reference_class = function(on = TRUE) {
      self$spec$isReferenceClass <- if (isTRUE(on)) TRUE else NULL
      invisible(self)
    },

    #' @description Class that carries the reply of a reply signal.
    #' @param cls Job class or its name.
    set_reply_signal_class = function(cls) {
      self$spec$replySignalClass <- if (inherits(cls, "JobClass")) cls$name else as.character(cls)
      invisible(self)
    },

    #' @description Set any `line-model` class key directly, in the schema's form.
    #' @param key Schema key of `JobClass`.
    #' @param value Value; NULL removes the key.
    set_wire_key = function(key, value) {
      if (!is.character(key) || length(key) != 1L || !nzchar(key) ||
          startsWith(key, ".") || key %in% c("name", "type"))
        stop(sprintf("JobClass '%s': '%s' is not a settable class key", self$name,
                     paste(key, collapse = ",")), call. = FALSE)
      self$spec[[key]] <- value
      invisible(self)
    },

    #' @description Print the class.
    #' @param ... Ignored.
    print = function(...) {
      cat(sprintf("<%sClass> %s", self$type, self$name))
      if (!is.null(self$spec$population))
        cat(sprintf("  N=%s at %s", self$spec$population, self$spec$refNode))
      cat("\n"); invisible(self)
    }
  )
)

#' An open job class
#' @export
OpenClass <- R6::R6Class("OpenClass", inherit = JobClass,
  public = list(
    #' @description Create an open class.
    #' @param model Owning model.
    #' @param name Class name.
    #' @param prio Priority; 0 is the default.
    initialize = function(model, name, prio = 0)
      super$initialize(model, name, "Open", prio)
  )
)

#' A closed job class
#' @export
ClosedClass <- R6::R6Class("ClosedClass", inherit = JobClass,
  public = list(
    #' @description Create a closed class.
    #' @param model Owning model.
    #' @param name Class name.
    #' @param njobs Population.
    #' @param refstat Reference station: a node object or its name.
    #' @param prio Priority; 0 is the default.
    initialize = function(model, name, njobs, refstat, prio = 0) {
      super$initialize(model, name, "Closed", prio)
      if (length(njobs) != 1L || is.na(njobs) || njobs < 0 || njobs != round(njobs))
        stop("ClosedClass: njobs must be a non-negative whole number", call. = FALSE)
      nm <- if (inherits(refstat, "LineNode")) refstat$name else as.character(refstat)
      known <- vapply(model$nodes(), function(n) n$name, character(1))
      if (!nm %in% known)
        stop(sprintf("ClosedClass '%s': reference station '%s' is not in model '%s' (have: %s)",
                     name, nm, model$name, paste(known, collapse = ", ")), call. = FALSE)
      self$spec$population <- as.integer(njobs)
      self$spec$refNode <- nm
      invisible(self)
    }
  )
)

#' A self-looping job class
#' @export
SelfLoopingClass <- R6::R6Class("SelfLoopingClass", inherit = JobClass,
  public = list(
    #' @description Create a self-looping class.
    #' @param model Owning model.
    #' @param name Class name.
    #' @param njobs Population.
    #' @param refstat Reference station.
    #' @param prio Priority.
    initialize = function(model, name, njobs, refstat, prio = 0) {
      super$initialize(model, name, "SelfLooping", prio)
      nm <- if (inherits(refstat, "LineNode")) refstat$name else as.character(refstat)
      self$spec$population <- as.integer(njobs)
      self$spec$refNode <- nm
      invisible(self)
    }
  )
)

#' A signal class (G-network)
#'
#' A signal arriving at a station removes jobs (negative), empties it
#' (catastrophe) or answers a request (reply) instead of joining it.
#' @export
SignalClass <- R6::R6Class("SignalClass", inherit = JobClass,
  public = list(
    #' @description Create a signal class.
    #' @param model Owning model.
    #' @param name Class name.
    #' @param signal_type `"negative"`, `"reply"` or `"catastrophe"`.
    #' @param target_class Class whose jobs the signal acts on (or NULL).
    #' @param removal_distribution Distribution of the number of jobs one
    #'   negative signal removes (default one).
    #' @param removal_policy `"random"`, `"fcfs"` or `"lcfs"`.
    #' @param refstat For a CLOSED signal, its reference station; NULL for open.
    #' @param prio Priority.
    initialize = function(model, name, signal_type = "negative", target_class = NULL,
                          removal_distribution = NULL, removal_policy = "random",
                          refstat = NULL, prio = 0) {
      super$initialize(model, name, "Signal", prio)
      signal_type <- tolower(signal_type)
      if (!signal_type %in% c("negative", "reply", "catastrophe"))
        stop("SignalClass: signal_type must be negative, reply or catastrophe", call. = FALSE)
      self$spec$signalType <- signal_type
      if (is.null(refstat)) {
        self$spec$openOrClosed <- "Open"
      } else {
        self$spec$openOrClosed <- "Closed"
        self$spec$refNode <- if (inherits(refstat, "LineNode")) refstat$name else as.character(refstat)
      }
      if (!is.null(target_class))
        self$spec$targetClass <- if (inherits(target_class, "JobClass")) target_class$name
                                 else as.character(target_class)
      if (!is.null(removal_distribution)) self$spec$removalDistribution <- removal_distribution
      if (!identical(tolower(removal_policy), "random"))
        self$spec$removalPolicy <- tolower(removal_policy)
      invisible(self)
    }
  )
)
