# The routing matrix P{r,s}(i,j).
#
# The wire shape is {"type":"matrix","matrix":{"fromClass,toClass":
# {fromNode:{toNode:p}}}}, and only non-zero probabilities need be given. This
# class accumulates exactly that, keyed by NAME throughout, so no index base
# is involved and none can be got wrong.

#' Routing matrix
#'
#' Build with `model$init_routing_matrix()`, then `$set(...)`. Entries are
#' addressed by object or by name; probabilities that are never set are zero.
#' @export
RoutingMatrix <- R6::R6Class("RoutingMatrix",
  public = list(
    #' @description Create an empty routing matrix for a model.
    #' @param model The model whose nodes and classes it addresses.
    initialize = function(model) {
      if (!inherits(model, "Network"))
        stop("RoutingMatrix: expected a Network", call. = FALSE)
      private$model_ <- model
      private$entries_ <- list()
      invisible(self)
    },

    #' @description Set one routing probability.
    #'
    #' Two arities, matching the other codebases:
    #' `$set(fromClass, toClass, fromNode, toNode, p)` sets one class-pair entry,
    #' and `$set(class, fromNode, toNode, p)` sets it within a single class.
    #' @param ... See above.
    set = function(...) {
      a <- list(...)
      if (length(a) == 5L) {
        cr <- private$cname(a[[1]]); cs <- private$cname(a[[2]])
        i <- private$nname(a[[3]]); j <- private$nname(a[[4]]); p <- a[[5]]
      } else if (length(a) == 4L) {
        cr <- cs <- private$cname(a[[1]])
        i <- private$nname(a[[2]]); j <- private$nname(a[[3]]); p <- a[[4]]
      } else {
        stop("RoutingMatrix$set: expected (class, from, to, p) or ",
             "(fromClass, toClass, from, to, p)", call. = FALSE)
      }
      if (!is.numeric(p) || length(p) != 1L || is.na(p) || p < 0 || p > 1)
        stop(sprintf("RoutingMatrix$set: probability must be a single number in [0,1], got %s",
                     paste(format(p), collapse = " ")), call. = FALSE)
      key <- paste0(cr, ",", cs)
      blk <- private$entries_[[key]]; if (is.null(blk)) blk <- list()
      row <- blk[[i]]; if (is.null(row)) row <- list()
      row[[j]] <- p
      blk[[i]] <- row
      private$entries_[[key]] <- blk
      invisible(self)
    },

    #' @description The probability at one entry, or 0 when unset.
    #' @param fromClass,toClass Job classes.
    #' @param fromNode,toNode Nodes.
    get = function(fromClass, toClass, fromNode, toNode) {
      v <- private$entries_[[paste0(private$cname(fromClass), ",",
                                    private$cname(toClass))]][[private$nname(fromNode)]][[private$nname(toNode)]]
      if (is.null(v)) 0 else v
    },

    #' @description The accumulated entries, as the wire nests them.
    .entries = function() private$entries_,

    #' @description The owning model's name, used to refuse a cross-model link.
    .model_name = function() private$model_$name,

    #' @description Print a summary.
    #' @param ... Ignored.
    print = function(...) {
      n <- sum(vapply(private$entries_, function(b)
        sum(vapply(b, length, integer(1))), integer(1)))
      cat(sprintf("<RoutingMatrix> %s: %d class-pair block(s), %d non-zero entr%s\n",
                  private$model_$name, length(private$entries_), n,
                  if (n == 1L) "y" else "ies"))
      invisible(self)
    }
  ),
  private = list(
    model_ = NULL, entries_ = NULL,
    cname = function(x) {
      nm <- if (inherits(x, "JobClass")) x$name else as.character(x)
      known <- vapply(private$model_$classes(), function(c) c$name, character(1))
      if (!nm %in% known)
        stop(sprintf("RoutingMatrix: job class '%s' is not in model '%s' (have: %s)",
                     nm, private$model_$name, paste(known, collapse = ", ")), call. = FALSE)
      nm
    },
    nname = function(x) {
      nm <- if (inherits(x, "LineNode")) x$name else as.character(x)
      known <- vapply(private$model_$nodes(), function(n) n$name, character(1))
      if (!nm %in% known)
        stop(sprintf("RoutingMatrix: node '%s' is not in model '%s' (have: %s)",
                     nm, private$model_$name, paste(known, collapse = ", ")), call. = FALSE)
      nm
    }
  )
)

#' Route jobs through a sequence of nodes
#'
#' A topology CONSTRUCTOR, mirroring `Network.serial_routing` in the other
#' codebases: it chains the nodes in order, and if the last node is not a Sink
#' it closes the cycle back to the first. This is deliberately the one piece of
#' LINE topology semantics that lives in R, because it shapes a document rather
#' than deriving a quantity.
#'
#' Applies to every class in the model. For per-class chains, build a
#' `RoutingMatrix` and call `$set()`.
#'
#' @param ... Nodes, in visiting order.
#' @return A `RoutingMatrix`.
#' @export
serial_routing <- function(...) {
  nodes <- list(...)
  if (length(nodes) == 1L && is.list(nodes[[1]]) && !inherits(nodes[[1]], "LineNode"))
    nodes <- nodes[[1]]
  if (length(nodes) < 2L)
    stop("serial_routing: needs at least two nodes", call. = FALSE)
  if (!all(vapply(nodes, inherits, logical(1), "LineNode")))
    stop("serial_routing: every argument must be a node", call. = FALSE)
  model <- nodes[[1]]$model
  if (!all(vapply(nodes, function(n) identical(n$model, model), logical(1))))
    stop("serial_routing: all nodes must belong to the same model", call. = FALSE)
  classes <- model$classes()
  if (!length(classes))
    stop("serial_routing: the model has no job classes yet; ",
         "declare them before linking", call. = FALSE)

  P <- RoutingMatrix$new(model)
  n <- length(nodes)
  # Chain, then close the cycle unless the chain already ends at a Sink.
  hops <- lapply(seq_len(n - 1L), function(i) c(i, i + 1L))
  if (nodes[[n]]$type != "Sink") hops <- c(hops, list(c(n, 1L)))
  for (cls in classes)
    for (h in hops)
      P$set(cls, cls, nodes[[h[1]]], nodes[[h[2]]], 1)
  P
}
