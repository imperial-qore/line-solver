# The document assembler.
#
# Turns the R6 object graph into a `line-model` document. It is a PURE FUNCTION
# of what the user set: nothing is derived, fitted, partitioned or counted here.
# Validation belongs to the engine, which refuses by name; the only refusals in
# R are references to objects that are not in this model, because those are
# programming errors R can attribute and C++ cannot.

# Distribution params that are vectors or matrices live in .dist_array_params
# (distributions.R). Everything else is a scalar and is unboxed.
dist_to_wire <- function(d) {
  if (!inherits(d, "line_dist"))
    stop("expected a distribution object", call. = FALSE)
  if (!is.null(d$raw)) return(auto_wire(d$raw))
  out <- list(type = sc(d$type))
  if (!is.null(d$prior)) {
    pr <- d$prior
    if (identical(pr$kind, "continuous"))
      return(c(out, list(kind = sc("continuous"), paramDist = dist_to_wire(pr$paramDist),
                         factory = list(template = dist_to_wire(pr$template),
                                        slots = lapply(pr$slots, sc)))))
    # "discrete" is spelled out, as python's linemodel_io writes it, so a
    # reader keying on `kind` never has to infer the default.
    return(c(out, list(kind = sc("discrete"),
                       distributions = unname(lapply(pr$distributions, dist_to_wire)),
                       probabilities = as.numeric(pr$probabilities))))
  }
  if (!is.null(d$block)) {
    # MAP, PH, APH and MMAP carry a dedicated block rather than `params`.
    out[[d$block]] <- lapply(d$value, function(v) if (is.matrix(v)) v else v)
    return(out)
  }
  if (length(d$params)) {
    arrays <- .dist_array_params[[d$type]]
    out$params <- stats::setNames(lapply(names(d$params), function(k) {
      v <- d$params[[k]]
      if (!is.null(arrays) && k %in% arrays) return(v)   # stays an array
      if (is.matrix(v) || length(v) != 1L) return(v)
      sc(v)
    }), names(d$params))
  }
  out
}

per_class_map <- function(m, f) {
  if (is.null(m) || !length(m)) return(NULL)
  stats::setNames(lapply(m, f), names(m))
}

node_to_wire <- function(n) {
  s <- n$spec
  out <- list(name = sc(n$name), type = sc(n$type))
  if (!is.null(s$scheduling)) out$scheduling <- sc(s$scheduling)
  if (!is.null(s$servers))    out$servers    <- sc(as.integer(s$servers))
  if (!is.null(s$buffer))     out$buffer     <- sc(as.integer(s$buffer))
  if (!is.null(s$service))    out$service    <- per_class_map(s$service, dist_to_wire)
  # A Source's two batch/mark refinements. `markedClasses` is an ARRAY ordered by
  # mark, not a class-keyed map: the order IS the binding.
  if (!is.null(s$arrivalBatch))
    out$arrivalBatch <- per_class_map(s$arrivalBatch, dist_to_wire)
  if (!is.null(s$markedClasses))
    out$markedClasses <- lapply(s$markedClasses, sc)
  if (!is.null(s$classCap))   out$classCap   <- per_class_map(s$classCap, function(v) sc(as.integer(v)))
  # Immediate feedback, per class. Only the TRUE entries are emitted, which is
  # what every other writer does: the key is a set of classes, not a full row.
  if (!is.null(s$immediateFeedback)) {
    imf <- s$immediateFeedback[vapply(s$immediateFeedback, isTRUE, logical(1))]
    if (length(imf)) out$immediateFeedback <- per_class_map(imf, function(v) sc(TRUE))
  }
  if (!is.null(s$dropRule))   out$dropRule   <- per_class_map(s$dropRule, sc)
  if (!is.null(s$classSwitchMatrix))
    # The NAME-KEYED form is primary; `csMatrix` is the legacy 2-D array
    # indexed by class order. Name-keyed is also index-base-free, which is the
    # principle this whole package is built on, so it is what we emit.
    out$classSwitchMatrix <- lapply(s$classSwitchMatrix, function(row)
      stats::setNames(lapply(row, sc), names(row)))
  if (!is.null(s$loadDependence))
    out$loadDependence <- list(type = sc("loadDependent"),
                               scaling = as.numeric(s$loadDependence$scaling))
  # Petri-net places. initialState is an ARRAY in class order; a scalar read
  # from another writer keeps its scalar form, so the round trip is exact.
  if (!is.null(s$initialState))
    out$initialState <- if (is_sc(s$initialState)) s$initialState else as.numeric(s$initialState)
  if (!is.null(s$departureDiscipline))
    out$departureDiscipline <- per_class_map(s$departureDiscipline, sc)
  if (isTRUE(s$fluid)) {
    out$fluid <- sc(TRUE)
    if (!is.null(s$fluidCapacity)) out$fluidCapacity <- sc(as.numeric(s$fluidCapacity))
    if (!is.null(s$fluidLevel))    out$fluidLevel    <- sc(as.numeric(s$fluidLevel))
  }
  if (identical(n$type, "Transition") && length(s$modes))
    out$modes <- unname(lapply(names(s$modes), function(nm)
      mode_to_wire(nm, s$modes[[nm]], n$model)))
  # Every other key a setter stored, or that load_model kept from a document,
  # goes out under its own schema name. A key starting with "." is the R side's
  # own bookkeeping (routing strategies, weights and params are hoisted to model
  # level by network_to_wire).
  for (k in setdiff(names(s), c(NODE_WIRE_EXPLICIT, names(out)))) {
    if (startsWith(k, ".") || is.null(s[[k]])) next
    out[[k]] <- auto_wire(s[[k]])
  }
  out
}

# Node keys node_to_wire writes by hand; the rest go through auto_wire.
NODE_WIRE_EXPLICIT <- c("scheduling", "servers", "buffer", "service", "arrivalBatch",
                        "markedClasses", "classCap", "immediateFeedback", "dropRule",
                        "classSwitchMatrix", "loadDependence", "initialState",
                        "departureDiscipline", "fluid", "fluidCapacity", "fluidLevel",
                        "modes")

# The 201-point grid a function-valued fluid rate dependence is sampled on.
FLUID_DEP_POINTS <- 201L

# The level range [0, L] a fluid rate dependence on `place` is tabulated over:
# the capacity of a bounded place, otherwise ten times the largest level the
# model names on it (its initial level or a guard threshold), at least 10. The
# same rule as MATLAB's TransitionCodec.fluidTableRange, so the editions write
# the same grid for the same model.
fluid_table_range <- function(model, place) {
  ps <- model$get_node(place)$spec
  if (!is.null(ps$fluidCapacity) && is.finite(ps$fluidCapacity))
    return(as.numeric(ps$fluidCapacity))
  L <- max(1, if (is.null(ps$fluidLevel)) 0 else as.numeric(ps$fluidLevel))
  for (t in model$nodes()) {
    if (!identical(t$type, "Transition")) next
    for (md in t$spec$modes) {
      g <- md$fluidGuards[[place]]
      if (!is.null(g)) L <- max(L, abs(g$threshold))
    }
  }
  max(10, 10 * L)
}

fluid_dep_table <- function(fun, L, place) {
  n <- FLUID_DEP_POINTS
  lv <- (0:(n - 1L)) * (L / (n - 1L)); lv[n] <- L
  vv <- vapply(lv, function(x) {
    v <- fun(x)
    if (!is.numeric(v) || length(v) != 1L || is.na(v))
      stop(sprintf("save_model: the fluid rate dependence on place '%s' ", place),
           "must return one number per level", call. = FALSE)
    as.numeric(v)
  }, numeric(1))
  list(levels = lv, values = vv)
}

# The marking-dependent flow multiplier of `place` as the document carries it:
# the box lattice of every class of every read place (place-major, class-minor,
# slot 0 fastest), each slot cut off at the place capacity, at the population of
# a closed class, or at 10 tokens for an open class, as MATLAB's
# TransitionCodec.markingSlots and firingdep_scaling_table write it. Without an
# explicit read set it reads the mode's input places, written out explicitly.
fluid_flow_dep_wire <- function(model, md, place, d) {
  nodes <- model$nodes(); classes <- model$classes()
  nn <- vapply(nodes, function(n) n$name, character(1))
  cn <- vapply(classes, function(c) c$name, character(1))
  read <- d$read
  if (is.null(read)) {
    en <- md$enablingConditions
    read <- unique(unlist(lapply(en, function(a) if (a$count > 0) a$node else NULL)))
    if (length(read)) read <- read[order(match(read, nn))] else read <- character(0)
  }
  if (is.null(d$fun))
    return(list(node = sc(place), read = as.character(read),
                slots = unname(lapply(d$slots, function(sm)
                  list(node = sc(sm$node), class = sc(sm$class)))),
                cutoffs = as.numeric(d$cutoffs),
                scaling = lapply(d$scaling, function(v) sc(from_wire_num(v)))))
  slots <- list(); si <- matrix(0L, 0, 2); caps <- numeric(0)
  for (p in read) {
    pcap <- nodes[[match(p, nn)]]$spec$buffer
    pcap <- if (is.null(pcap)) Inf else as.numeric(pcap)
    for (k in seq_along(classes)) {
      slots[[length(slots) + 1L]] <- list(node = sc(p), class = sc(cn[k]))
      si <- rbind(si, c(match(p, nn), k))
      pop <- classes[[k]]$spec$population
      cc <- if (is.null(pop) || !is.finite(pop)) 10 else as.numeric(pop)
      caps <- c(caps, round(min(pcap, cc)))
    }
  }
  shp <- caps + 1; total <- prod(shp)
  scaling <- list()
  for (li in seq_len(total) - 1) {
    cnt <- numeric(length(caps)); rem <- li
    for (s in seq_along(caps)) { cnt[s] <- rem %% shp[s]; rem <- rem %/% shp[s] }
    M <- matrix(0, length(nn), length(cn), dimnames = list(nn, cn))
    for (s in seq_along(caps)) M[si[s, 1], si[s, 2]] <- cnt[s]
    v <- d$fun(M)
    if (!is.numeric(v) || length(v) < 1L)
      stop(sprintf("save_model: the fluid flow dependence on place '%s' ", place),
           "must return one number per marking", call. = FALSE)
    v <- as.numeric(v[1]); if (!is.finite(v)) v <- 0
    scaling[[paste(sprintf("%d", as.integer(cnt)), collapse = ",")]] <- sc(v)
  }
  list(node = sc(place), read = as.character(read), slots = slots,
       cutoffs = as.numeric(caps), scaling = scaling)
}

# The marking-dependent firing-rate multiplier of a timed mode as the document
# carries it: the box lattice of its enabling (place, class) slots, node-major and
# class-minor, slot 0 fastest, each cut off at the place capacity or at 10 tokens
# on an unbounded place, as MATLAB's TransitionCodec and firingdep_scaling_table.
firing_rate_dep_wire <- function(model, md, d) {
  if (is.null(d$fun))
    return(list(slots = unname(lapply(d$slots, function(sm)
                  list(node = sc(sm$node), class = sc(sm$class)))),
                cutoffs = as.numeric(d$cutoffs),
                scaling = lapply(d$scaling, function(v) sc(from_wire_num(v)))))
  nodes <- model$nodes(); classes <- model$classes()
  nn <- vapply(nodes, function(n) n$name, character(1))
  cn <- vapply(classes, function(c) c$name, character(1))
  en <- Filter(function(a) a$count > 0, md$enablingConditions)
  if (!length(en)) return(NULL)
  si <- unique(t(vapply(en, function(a) c(match(a$node, nn), match(a$class, cn)), integer(2))))
  si <- si[order(si[, 1], si[, 2]), , drop = FALSE]
  caps <- vapply(seq_len(nrow(si)), function(s) {
    pcap <- nodes[[si[s, 1]]]$spec$buffer
    if (is.null(pcap) || !is.finite(pcap)) 10 else round(as.numeric(pcap))
  }, numeric(1))
  shp <- caps + 1; scaling <- list()
  for (li in seq_len(prod(shp)) - 1) {
    cnt <- numeric(length(caps)); rem <- li
    for (s in seq_along(caps)) { cnt[s] <- rem %% shp[s]; rem <- rem %/% shp[s] }
    M <- matrix(0, length(nn), length(cn), dimnames = list(nn, cn))
    for (s in seq_along(caps)) M[si[s, 1], si[s, 2]] <- cnt[s]
    v <- d$fun(M)
    if (!is.numeric(v) || length(v) < 1L)
      stop("save_model: a firing-rate dependence must return one number per marking", call. = FALSE)
    v <- as.numeric(v[1]); if (!is.finite(v)) v <- 0
    scaling[[paste(sprintf("%d", as.integer(cnt)), collapse = ",")]] <- sc(v)
  }
  list(slots = unname(lapply(seq_len(nrow(si)), function(s)
         list(node = sc(nn[si[s, 1]]), class = sc(cn[si[s, 2]])))),
       cutoffs = as.numeric(caps), scaling = scaling)
}

mode_to_wire <- function(name, md, model) {
  arcs <- function(lst) lapply(lst, function(a)
    list(node = sc(a$node), class = sc(a$class), count = sc(a$count)))
  out <- list(name = sc(name))
  if (!is.null(md$distribution))   out$distribution   <- dist_to_wire(md$distribution)
  if (!is.null(md$timingStrategy)) out$timingStrategy <- sc(md$timingStrategy)
  # num_str spells Inf as the string "Infinity", the schema's infinite server.
  if (!is.null(md$numServers))     out$numServers     <- sc(md$numServers)
  if (!is.null(md$firingPriority)) out$firingPriority <- sc(as.integer(md$firingPriority))
  if (!is.null(md$firingWeight))   out$firingWeight   <- sc(md$firingWeight)
  # Timed modes only, as MATLAB writes it; an empty enabling set has no lattice.
  if (!is.null(md$firingRateDependence) && !identical(as.character(md$timingStrategy), "IMMEDIATE")) {
    frm <- firing_rate_dep_wire(model, md, md$firingRateDependence)
    if (!is.null(frm)) out$firingRateDependence <- frm
  }
  if (!is.null(md$enablingConditions))   out$enablingConditions   <- arcs(md$enablingConditions)
  if (!is.null(md$inhibitingConditions)) out$inhibitingConditions <- arcs(md$inhibitingConditions)
  if (!is.null(md$firingOutcomes))       out$firingOutcomes       <- arcs(md$firingOutcomes)
  # Fluid arcs (FSPN) are held keyed by place and cross as arrays naming it.
  if (!is.null(md$fluidRates))
    out$fluidRates <- unname(lapply(names(md$fluidRates), function(p)
      list(node = sc(p), rate = sc(md$fluidRates[[p]]$rate))))
  if (!is.null(md$fluidGuards))
    out$fluidGuards <- unname(lapply(names(md$fluidGuards), function(p)
      list(node = sc(p), op = sc(md$fluidGuards[[p]]$op),
           threshold = sc(md$fluidGuards[[p]]$threshold))))
  if (!is.null(md$fluidImpulses))
    out$fluidImpulses <- unname(lapply(names(md$fluidImpulses), function(p)
      list(node = sc(p), delta = sc(md$fluidImpulses[[p]]$delta))))
  if (!is.null(md$fluidRateDependence))
    out$fluidRateDependence <- unname(lapply(names(md$fluidRateDependence), function(p) {
      d <- md$fluidRateDependence[[p]]
      if (!is.null(d$fun)) d <- fluid_dep_table(d$fun, fluid_table_range(model, p), p)
      # Bare vectors, so a one-point table stays an array.
      list(node = sc(p), levels = as.numeric(d$levels), values = as.numeric(d$values))
    }))
  if (!is.null(md$fluidFlowDependence))
    out$fluidFlowDependence <- unname(lapply(names(md$fluidFlowDependence), function(p)
      fluid_flow_dep_wire(model, md, p, md$fluidFlowDependence[[p]])))
  out
}

class_to_wire <- function(c) {
  s <- c$spec
  out <- list(name = sc(c$name), type = sc(c$type))
  if (!is.null(s$population)) out$population <- sc(as.integer(s$population))
  if (!is.null(s$refNode))    out$refNode    <- sc(s$refNode)
  if (!is.null(s$priority))   out$priority   <- sc(as.integer(s$priority))
  # The CLASS-WIDE spelling of immediate feedback; sn.immfeed is the OR of this
  # and the per-station node key.
  if (isTRUE(s$immediateFeedback)) out$immediateFeedback <- sc(TRUE)
  for (k in setdiff(names(s), c("population", "refNode", "priority",
                                 "immediateFeedback", names(out)))) {
    if (startsWith(k, ".") || is.null(s[[k]])) next
    out[[k]] <- auto_wire(s[[k]])
  }
  out
}

routing_to_wire <- function(P) {
  e <- P$.entries()
  list(type = sc("matrix"),
       matrix = stats::setNames(lapply(e, function(blk)
         stats::setNames(lapply(blk, function(row)
           stats::setNames(lapply(row, sc), names(row))), names(blk))), names(e)))
}

# Per-node routing strategies are set on the node because that is where a user
# reaches for them, but the wire puts them at MODEL level. Hoist them here.
#
# EMIT EXACTLY WHAT WAS SET, and do not filter. The schema says "only
# strategies other than PROB and RAND are emitted, since the routing matrix
# already captures those", but example.json in this repo carries RAND for every
# node and class, so the writers do not in fact filter. Dropping them would be
# semantically lossless and TEXTUALLY lossy, which fails the round-trip suite
# for no gain. A model built fresh in R sets none and emits none.
routing_strategies_to_wire <- function(nodes, key = ".routingStrategy") {
  out <- list()
  for (n in nodes) {
    rs <- n$spec[[key]]
    if (!identical(key, ".routingStrategy")) {
      if (length(rs)) out[[n$name]] <- auto_wire(rs)
      next
    }
    if (is.null(rs) || !length(rs)) next
    out[[n$name]] <- stats::setNames(lapply(rs, sc), names(rs))
  }
  out
}

#' @keywords internal
network_to_wire <- function(model) {
  nodes <- model$nodes(); classes <- model$classes()
  if (!length(nodes))   stop("save_model: the model has no nodes", call. = FALSE)
  if (!length(classes)) stop("save_model: the model has no job classes", call. = FALSE)
  P <- model$routing()
  if (is.null(P))
    stop("save_model: the model has no routing; call model$link(...) first",
         call. = FALSE)
  m <- list(
    type    = sc("Network"),
    name    = sc(model$name),
    nodes   = unname(lapply(nodes, node_to_wire)),
    classes = unname(lapply(classes, class_to_wire)),
    routing = routing_to_wire(P))
  orphans <- model$extras$.orphans
  for (key in c("routingStrategies", "routingWeights", "routingParams")) {
    v <- routing_strategies_to_wire(nodes, if (key == "routingStrategies")
      ".routingStrategy" else paste0(".", key))
    for (nn in names(orphans[[key]])) v[[nn]] <- auto_wire(orphans[[key]][[nn]])
    if (length(v)) m[[key]] <- v
  }
  # Model-level extras: finite capacity regions, rewards, global dependence and
  # any key load_model kept from a document.
  for (k in names(model$extras)) {
    if (is.null(model$extras[[k]]) || k %in% names(m) || startsWith(k, ".")) next
    m[[k]] <- auto_wire(model$extras[[k]])
  }
  list(format = sc("line-model"), version = sc("1.0"), model = m)
}

#' Write a model as a `line-model` document
#'
#' The portable JSON interchange shared with the MATLAB, Java, Python and C++
#' editions, specified by `doc/line-model.schema.json`.
#'
#' @param model A `Network`.
#' @param filename Path to write; when NULL the JSON is returned as a string.
#' @param pretty Indent the output.
#' @return Invisibly the JSON string.
#' @export
save_model <- function(model, filename = NULL, pretty = TRUE) {
  if (!inherits(model, "Network"))
    stop("save_model: expected a Network", call. = FALSE)
  txt <- as.character(to_wire_json(network_to_wire(model), pretty = pretty))
  if (!is.null(filename)) {
    con <- file(filename, open = "w", encoding = "UTF-8")
    on.exit(close(con))
    writeLines(txt, con)
    return(invisible(txt))
  }
  invisible(txt)
}
