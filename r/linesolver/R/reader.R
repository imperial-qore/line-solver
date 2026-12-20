# Reading a `line-model` document back into an R model.
#
# The inverse of serialize.R, and the reason the round-trip suite can assert
# save_model(load_model(f)) == f over the shared corpus without an engine.
#
# Parsed with simplifyVector = FALSE throughout: jsonlite's simplification
# turns an all-integer column into an integer vector and a column holding one
# null into a list, so types would otherwise depend on the data.

from_wire_num <- function(v) {
  # The inverse of wire_nonfinite: "Infinity"/"-Infinity" are strings on the
  # wire and null is NaN. The C++ reader also accepts "Inf"/"NaN", so accept
  # those too rather than fail on a document another writer produced.
  if (is.null(v)) return(NaN)
  if (is.character(v)) {
    return(switch(v,
      "Infinity" = , "Inf" = , "inf" = Inf,
      "-Infinity" = , "-Inf" = , "-inf" = -Inf,
      "NaN" = , "nan" = NaN,
      suppressWarnings(as.numeric(v))))
  }
  as.numeric(v)
}

num_vec <- function(x) vapply(x, from_wire_num, numeric(1))

num_mat <- function(x) {
  rows <- lapply(x, num_vec)
  matrix(unlist(rows), nrow = length(rows), byrow = TRUE)
}

# A SEGMENT may arrive collapsed. jsonlite and the other writers drop the
# nesting of a one-row or one-column matrix -- MATLAB's jsonencode turns a 1x1
# double into a bare number and the JAR's matrixToJsonArray flattens any vector
# -- so a one-phase schedule segment reaches here as `-4` or as `[-4]` rather
# than as `[[-4]]`. The C++ reader's `read_seg` is lenient for exactly this
# reason and so is this.
num_seg <- function(x) {
  if (!is.list(x)) return(matrix(from_wire_num(x), 1L, 1L))
  if (!length(x)) return(matrix(numeric(0), 0L, 0L))
  if (is.list(x[[1]])) return(num_mat(x))
  matrix(num_vec(x), nrow = 1L)
}

# The schedule parameters nest: `D0` is segments, `D1k` marks over segments,
# `D1kb` marks over batch sizes over segments. `depth` says how many list
# levels sit above the matrix, so one walker serves all three.
num_nest <- function(x, depth) {
  if (depth <= 1L) return(lapply(x, num_seg))
  lapply(x, num_nest, depth = depth - 1L)
}

# `alpha` and `exit` are per-segment ROW VECTORS, not matrices.
num_rows <- function(x) lapply(x, num_vec)

wire_to_dist <- function(j) {
  type <- j$type
  # A Prior is a mixture of whole distributions, read recursively; the
  # continuous form (a parameter law and a factory) is kept verbatim.
  if (identical(type, "Prior")) {
    if (identical(j$kind, "continuous")) return(.dist_raw(j))
    return(Prior(lapply(j$distributions, wire_to_dist), num_vec(j$probabilities)))
  }
  # `T` is the schema's name for the sub-generator; `A` is an older spelling.
  if (!is.null(j$ph) && type %in% c("PH", "APH"))
    return(do.call(if (type == "APH") APH else PH,
                   list(num_vec(j$ph$alpha), num_mat(j$ph$T %||% j$ph$A))))
  if (!is.null(j$map) && type == "MAP") return(MAP(num_mat(j$map$D0), num_mat(j$map$D1)))
  if (!is.null(j$mmap) && type == "MMAP")
    return(MMAP(num_mat(j$mmap$D0), lapply(j$mmap$D1k, num_mat)))
  p <- j$params
  if (type %in% c("BMAP", "MarkedMMPP") && !is.null(p$D)) {
    D <- lapply(p$D, num_mat)
    return(if (type == "BMAP") BMAP(D)
           else MarkedMMPP(D, if (is.null(p$K)) length(D) - 1L else as.integer(p$K[[1]])))
  }
  # The SCHEDULE families are read by hand: their parameters nest two or three
  # list levels above the matrix, which the flat `num_mat` path below cannot
  # see, and `breakpoints` is an ordinary numeric vector beside them.
  if (type %in% c("MAPt", "PHt", "MPH", "MMAPt", "MPHt", "BMMAPt")) {
    cyc <- if (is.null(p$cyclic)) TRUE else as.logical(p$cyclic[[1]])
    return(switch(type,
      MAPt   = MAPt(num_vec(p$breakpoints), num_nest(p$D0, 1L), num_nest(p$D1, 1L), cyc),
      PHt    = PHt(num_vec(p$breakpoints), num_rows(p$alpha), num_nest(p$S, 1L), cyc),
      MPH    = MPH(num_vec(p$alpha), num_seg(p$S), num_rows(p$exit)),
      MMAPt  = MMAPt(num_vec(p$breakpoints), num_nest(p$D0, 1L),
                     num_nest(p$D1k, 2L), cyc),
      MPHt   = MPHt(num_vec(p$breakpoints), num_rows(p$alpha), num_nest(p$S, 1L),
                    lapply(p$exit, num_rows), cyc),
      # Only the BLOCKS are on the wire; the engine derives D1k and D1 from them.
      BMMAPt = BMMAPt(num_vec(p$breakpoints), num_nest(p$D0, 1L),
                      num_nest(p$D1kb, 3L), cyc)))
  }
  arrays <- .dist_array_params[[type]]
  args <- stats::setNames(lapply(names(p), function(k) {
    v <- p[[k]]
    if (is.character(v) && length(v) == 1L && !k %in% c("fileName"))
      return(from_wire_num(v))
    if (!is.null(arrays) && k %in% arrays) {
      if (length(v) && is.list(v[[1]])) return(num_mat(v))
      return(num_vec(v))
    }
    if (is.logical(v)) return(v[[1]])
    if (is.character(v)) return(v[[1]])
    from_wire_num(v[[1]])
  }), names(p))
  # `rate` is a read-side alias for Exp's lambda.
  if (type == "Exp" && is.null(args$lambda) && !is.null(args$rate))
    args <- list(lambda = args$rate)
  ctor <- switch(type,
    Exp = Exp, Erlang = Erlang, HyperExp = HyperExp, Coxian = Coxian,
    Det = Det, Uniform = Uniform, Gamma = Gamma, Pareto = Pareto,
    Weibull = Weibull, Lognormal = Lognormal, Normal = Normal,
    Immediate = Immediate, Disabled = Disabled, Replayer = Replayer,
    Geometric = Geometric, Bernoulli = Bernoulli, Binomial = Binomial,
    Poisson = Poisson, DiscreteUniform = DiscreteUniform, Zipf = Zipf,
    DiscreteSampler = DiscreteSampler, EmpiricalCDF = EmpiricalCDF,
    NHPP = NHPP, MMPP2 = MMPP2, ME = ME, RAP = RAP, DMAP = DMAP, Cox2 = Cox2,
    NULL)
  # A family this package has no constructor for (or a spelling its constructor
  # does not take: a fitted block, a PH-form Erlang) is kept as the document
  # gave it and re-emitted verbatim; the engine is what reads it.
  if (is.null(ctor) || !is.null(j$fit) || !is.null(j$ph) || !is.null(j$map) ||
      !is.null(j$mmap) || !is.null(j$expolynomial))
    return(.dist_raw(j))
  do.call(ctor, args)
}

# One Transition mode, through the public setters so a document is held exactly
# as a model built in R would hold it. The fluid rate and flow dependences arrive
# as TABLES and are kept as such: re-emitting one re-emits the same grid. So does
# the marking-dependent firing-rate multiplier, as its lattice.
read_mode <- function(t, mj) {
  md <- t$add_mode(mj$name)
  if (!is.null(mj$distribution))   t$set_distribution(md, wire_to_dist(mj$distribution))
  if (!is.null(mj$timingStrategy)) t$set_timing_strategy(md, mj$timingStrategy)
  if (!is.null(mj$numServers))     t$set_number_of_servers(md, from_wire_num(mj$numServers))
  if (!is.null(mj$firingPriority)) t$set_firing_priorities(md, mj$firingPriority)
  if (!is.null(mj$firingWeight))   t$set_firing_weights(md, from_wire_num(mj$firingWeight))
  for (a in mj$enablingConditions)
    t$set_enabling_conditions(md, a$class, a$node, from_wire_num(a$count))
  for (a in mj$inhibitingConditions)
    t$set_inhibiting_conditions(md, a$class, a$node, from_wire_num(a$count))
  for (a in mj$firingOutcomes)
    t$set_firing_outcome(md, a$class, a$node, from_wire_num(a$count))
  for (a in mj$fluidRates)
    t$set_fluid_rate(md, a$node, from_wire_num(a$rate))
  for (a in mj$fluidGuards)
    t$set_fluid_guard(md, a$node, a$op, from_wire_num(a$threshold))
  for (a in mj$fluidImpulses)
    t$set_fluid_impulse(md, a$node, from_wire_num(a$delta))
  for (a in mj$fluidRateDependence)
    t$set_fluid_rate_dependence(md, a$node,
                                list(levels = num_vec(a$levels), values = num_vec(a$values)))
  # The firing-rate multiplier arrives as its lattice and is kept as one.
  if (!is.null(mj$firingRateDependence))
    t$set_firing_rate_dependence(md, list(slots = mj$firingRateDependence$slots,
                                          cutoffs = num_vec(mj$firingRateDependence$cutoffs),
                                          scaling = mj$firingRateDependence$scaling))
  # The flow multiplier arrives as its lattice and is kept as one, read set and all.
  for (a in mj$fluidFlowDependence)
    t$set_fluid_flow_dependence(md, a$node,
                                list(slots = a$slots, cutoffs = num_vec(a$cutoffs),
                                     scaling = a$scaling),
                                read = if (length(a$read)) unlist(a$read) else NULL)
  invisible(t)
}

#' Read a `line-model` document
#'
#' @param filename Path to a `line-model` JSON document, or the JSON itself.
#' @return A `Network`.
#' @export
load_model <- function(filename) {
  txt <- if (length(filename) == 1L && file.exists(filename))
    paste(readLines(filename, warn = FALSE), collapse = "\n") else filename
  doc <- jsonlite::fromJSON(txt, simplifyVector = FALSE)
  if (!identical(doc$format, "line-model"))
    stop("load_model: not a line-model document (format = '",
         doc$format %||% "missing", "')", call. = FALSE)
  md <- doc$model
  if (!identical(md$type, "Network"))
    stop("load_model: model type '", md$type,
         "' is not read by this package yet; only Network is.", call. = FALSE)

  model <- Network$new(md$name)

  # Nodes first: a ClosedClass names its reference station, so the node must
  # exist before the class that points at it.
  for (nj in md$nodes) {
    n <- switch(nj$type,
      Source = Source$new(model, nj$name),
      Sink   = Sink$new(model, nj$name),
      Delay  = Delay$new(model, nj$name),
      Router = Router$new(model, nj$name),
      Queue  = Queue$new(model, nj$name,
                         if (!is.null(nj$scheduling)) nj$scheduling else SchedStrategy$FCFS),
      ClassSwitch = ClassSwitch$new(model, nj$name),
      Place  = Place$new(model, nj$name, nj$scheduling),
      Transition = Transition$new(model, nj$name),
      Fork   = Fork$new(model, nj$name),
      Join   = Join$new(model, nj$name),
      Cache  = Cache$new(model, nj$name, as.integer(nj$numItems %||% nj$cache$numItems),
                         unlist(nj$itemLevelCap %||% nj$cache$capacity),
                         nj$replacementStrategy %||% nj$cache$replacementStrategy %||% "RR"),
      Logger = Logger$new(model, nj$name),
      LogTunnel = LineNode$new(model, nj$name, "LogTunnel"),
      stop(sprintf("load_model: node type '%s' is not read by this package yet",
                   nj$type), call. = FALSE))
    if (!is.null(nj$servers)) n$.set("servers", as.integer(nj$servers))
    if (!is.null(nj$buffer))  n$.set("buffer",  as.integer(nj$buffer))
    if (!is.null(nj$loadDependence))
      n$.set("loadDependence",
             list(type = "loadDependent", scaling = num_vec(nj$loadDependence$scaling)))
    # A scalar initialState from another writer stays a scalar on the way out.
    if (!is.null(nj$initialState))
      n$.set("initialState", if (is.list(nj$initialState)) num_vec(nj$initialState)
                             else sc(from_wire_num(nj$initialState)))
    # Fluid place (FSPN). The keys mean nothing without `fluid`, which is how
    # every other reader treats them too.
    if (isTRUE(nj$fluid)) {
      n$.set("fluid", TRUE)
      if (!is.null(nj$fluidCapacity)) n$.set("fluidCapacity", from_wire_num(nj$fluidCapacity))
      if (!is.null(nj$fluidLevel))    n$.set("fluidLevel", from_wire_num(nj$fluidLevel))
    }
  }

  for (cj in md$classes) {
    prio <- if (!is.null(cj$priority)) as.integer(cj$priority) else 0
    cls <- switch(cj$type,
      Open   = OpenClass$new(model, cj$name, prio),
      Closed = ClosedClass$new(model, cj$name, as.integer(cj$population),
                               cj$refNode, prio),
      SelfLooping = SelfLoopingClass$new(model, cj$name, as.integer(cj$population),
                                         cj$refNode, prio),
      Signal = JobClass$new(model, cj$name, "Signal", prio),
      stop(sprintf("load_model: job class type '%s' is not read by this package yet",
                   cj$type), call. = FALSE))
    # The CLASS-WIDE spelling of immediate feedback, read alongside the
    # per-station node key above; sn.immfeed is the OR of the two.
    if (isTRUE(cj$immediateFeedback)) cls$set_immediate_feedback(TRUE)
    if (identical(cj$type, "Signal")) cls$spec$refNode <- cj$refNode
    for (k in setdiff(names(cj), c("name", "type", "population", "refNode",
                                    "priority", "immediateFeedback")))
      cls$spec[[k]] <- read_passthrough(cj[[k]])
  }

  # Per-class fields need the classes to exist, so they come after both loops.
  for (nj in md$nodes) {
    n <- model$get_node(nj$name)
    for (cn in names(nj$service))
      n$.set_per_class("service", cn, wire_to_dist(nj$service[[cn]]))
    for (cn in names(nj$classCap))
      n$.set_per_class("classCap", cn, as.integer(nj$classCap[[cn]]))
    for (cn in names(nj$dropRule))
      n$.set_per_class("dropRule", cn, nj$dropRule[[cn]])
    for (cn in names(nj$departureDiscipline))
      n$.set_per_class("departureDiscipline", cn, nj$departureDiscipline[[cn]])
    for (cn in names(nj$arrivalBatch))
      n$.set_per_class("arrivalBatch", cn, wire_to_dist(nj$arrivalBatch[[cn]]))
    if (!is.null(nj$markedClasses))
      n$.set("markedClasses", vapply(nj$markedClasses, as.character, character(1)))
    # Every other key is kept as the document gave it, with its distributions
    # read, and re-emitted under its own name. The schema's per-class keys and
    # node-level shapes are many, and holding them verbatim is what keeps a
    # read-then-write exact for each of them.
    for (k in setdiff(names(nj), c("name", "type", NODE_READ_EXPLICIT))) {
      if (!is.null(n$spec[[k]])) next
      n$.set(k, read_passthrough(nj[[k]]))
    }
    # A writer that spells a cache BOTH ways (top-level keys and the `cache`
    # block) is read from the top level; the block is then kept as it came.
    if (identical(nj$type, "Cache") && !is.null(nj$numItems) && !is.null(nj$cache))
      n$.set("cache", read_passthrough(nj$cache))
    # Transition modes name both places and classes, so they wait for both.
    for (mj in nj$modes) read_mode(n, mj)
    for (cn in names(nj$immediateFeedback))
      n$.set_per_class("immediateFeedback", cn, isTRUE(nj$immediateFeedback[[cn]]))
    # Both class-switch spellings are read. classSwitchMatrix is name-keyed and
    # primary; csMatrix is the legacy 2-D array indexed by class ORDER, which
    # is why this runs after the classes exist.
    if (!is.null(nj$classSwitchMatrix))
      n$.set("classSwitchMatrix",
             lapply(nj$classSwitchMatrix, function(row)
               stats::setNames(lapply(row, from_wire_num), names(row))))
    else if (!is.null(nj$csMatrix))
      n$set_class_switch_matrix(num_mat(nj$csMatrix))
  }

  # A routing map may name a node that is not in `nodes`: the MATLAB and
  # Python writers key the class-switch nodes link() inserts on its own
  # (CS_<from>_to_<to>), which a reader rebuilds rather than reads. Such an
  # entry is kept verbatim under `.orphans` and written back as it came.
  node_names <- vapply(model$nodes(), function(n) n$name, "")
  orphan <- function(key, nn, v) {
    model$extras$.orphans[[key]][[nn]] <- v
    invisible(NULL)
  }
  rs <- md$routingStrategies %||% md$routing$routingStrategies
  for (nn in names(rs)) {
    if (!nn %in% node_names) { orphan("routingStrategies", nn, read_passthrough(rs[[nn]])); next }
    for (cn in names(rs[[nn]]))
      model$get_node(nn)$set_routing_strategy(cn, rs[[nn]][[cn]])
  }

  P <- RoutingMatrix$new(model)
  for (key in names(md$routing$matrix)) {
    cc <- strsplit(key, ",", fixed = TRUE)[[1]]
    blk <- md$routing$matrix[[key]]
    for (i in names(blk))
      for (j in names(blk[[i]]))
        P$set(cc[1], cc[2], i, j, from_wire_num(blk[[i]][[j]]))
  }
  model$link(P)
  # Hoisted per-node routing extras go back onto their nodes.
  for (key in c("routingWeights", "routingParams"))
    for (nn in names(md[[key]])) {
      v <- read_passthrough(md[[key]][[nn]])
      if (!nn %in% node_names) orphan(key, nn, v)
      else { nd <- model$get_node(nn); nd$spec[[paste0(".", key)]] <- v }
    }
  for (k in setdiff(names(md), c("type", "name", "nodes", "classes", "routing",
                                  "routingStrategies", "routingWeights", "routingParams")))
    model$extras[[k]] <- read_passthrough(md[[k]])
  model
}

# Node keys the loops above read into typed form; every other key is kept raw.
NODE_READ_EXPLICIT <- c("scheduling", "servers", "buffer", "loadDependence",
                        "initialState", "fluid", "fluidCapacity", "fluidLevel",
                        "service", "classCap", "dropRule", "departureDiscipline",
                        "modes", "immediateFeedback", "classSwitchMatrix", "csMatrix",
                        "arrivalBatch", "markedClasses", "numItems", "itemLevelCap",
                        "replacementStrategy", "cache")

# A parsed JSON value held for re-emission. An object carrying a distribution
# `type` is read as one, so its typed form is what the model holds; everything
# else stays as parsed (arrays as lists, which auto_wire writes back as arrays).
read_passthrough <- function(v) {
  if (is.list(v) && !is.null(names(v)) && is.character(v$type) &&
      (!is.null(v$params) || !is.null(v$ph) || !is.null(v$map) || !is.null(v$mmap) ||
       !is.null(v$fit) || !is.null(v$distributions) || !is.null(v$paramDist) ||
       v$type %in% c("Immediate", "Disabled")))
    return(wire_to_dist(v))
  # An array of plain numbers, strings or booleans comes back as a vector, kept
  # an array by I() even at length 1, so it is written in the same form.
  if (is.list(v) && is.null(names(v)) && length(v) &&
      all(vapply(v, function(e) is.atomic(e) && length(e) == 1L && !is.character(e) ||
                   is.character(e) && length(e) == 1L, logical(1)))) {
    kinds <- unique(vapply(v, function(e) class(e)[1], character(1)))
    if (length(kinds) == 1L || all(kinds %in% c("integer", "numeric")))
      return(I(unlist(v)))
  }
  if (is.list(v)) {
    out <- lapply(v, read_passthrough)
    names(out) <- names(v)
    return(out)
  }
  v
}
