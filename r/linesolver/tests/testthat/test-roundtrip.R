# save_model(load_model(f)) must reproduce f. This is the suite that would
# actually catch an assembler bug, and it needs NO ENGINE: it runs on any
# machine with R and a LINE checkout.

corpus <- function() {
  r <- line_dev_root()
  if (is.null(r)) skip("the LINE checkout is not reachable; set LINE_DEV")
  Filter(file.exists, file.path(r, c("example.json")))
}

test_that("a line-model document round-trips through R unchanged", {
  files <- corpus()
  expect_gt(length(files), 0)
  for (f in files) {
    orig <- parse_doc(f)
    back <- parse_doc(save_model(load_model(f), pretty = FALSE))
    expect_same_document(orig, back)
  }
})

test_that("a model built in R round-trips through its own document", {
  m <- mm1()
  once <- save_model(m, pretty = FALSE)
  twice <- save_model(load_model(once), pretty = FALSE)
  expect_same_document(parse_doc(once), parse_doc(twice))
})

test_that("a model kind this package does not read is refused by name", {
  r <- line_dev_root()
  if (is.null(r)) skip("the LINE checkout is not reachable; set LINE_DEV")
  lqn <- file.path(r, "example_lqn.json")
  if (!file.exists(lqn)) skip("example_lqn.json is not in this checkout")
  # LayeredNetwork is out of scope for now. It must REFUSE, naming the type,
  # rather than half-read the document.
  expect_error(load_model(lqn), "LayeredNetwork")
})

test_that("a document that is not line-model is refused", {
  expect_error(load_model('{"format":"something-else","version":"1.0","model":{}}'),
               "not a line-model document")
})

# IMMEDIATE FEEDBACK HAS TWO SPELLINGS and `sn.immfeed` is their OR, so a
# writer that carries only one silently demotes a model that used the other.
# The class-wide key was the one every codebase but C++ and Python dropped.
test_that("both immediate-feedback spellings survive the round trip", {
  m <- Network$new("imf")
  src <- Source$new(m, "Source")
  q <- Queue$new(m, "Queue", SchedStrategy$FCFS)
  snk <- Sink$new(m, "Sink")
  c1 <- OpenClass$new(m, "C")
  src$set_arrival(c1, Exp(0.4))
  q$set_service(c1, Exp(2))
  q$set_immediate_feedback(c1)
  c1$set_immediate_feedback(TRUE)
  P <- RoutingMatrix$new(m)
  P$set(c1, c1, src, q, 1)
  P$set(c1, c1, q, q, 0.5)
  P$set(c1, c1, q, snk, 0.5)
  m$link(P)

  doc <- parse_doc(save_model(m, pretty = FALSE))
  expect_true(isTRUE(doc$model$nodes[[2]]$immediateFeedback$C))
  expect_true(isTRUE(doc$model$classes[[1]]$immediateFeedback))

  back <- load_model(save_model(m, pretty = FALSE))
  expect_true(isTRUE(back$get_node("Queue")$spec$immediateFeedback$C))
  expect_true(isTRUE(back$get_class("C")$spec$immediateFeedback))
  expect_same_document(parse_doc(save_model(m, pretty = FALSE)),
                       parse_doc(save_model(back, pretty = FALSE)))
})

# The node key is a SET OF CLASSES: a class the user did not name must not
# appear at all, or the reader marks it too and the OR spreads the feature
# across the model.
test_that("immediate feedback emits only the classes it was set on", {
  m <- Network$new("imf2")
  src <- Source$new(m, "Source")
  q <- Queue$new(m, "Queue", SchedStrategy$FCFS)
  snk <- Sink$new(m, "Sink")
  c1 <- OpenClass$new(m, "C1")
  c2 <- OpenClass$new(m, "C2")
  src$set_arrival(c1, Exp(0.4)); src$set_arrival(c2, Exp(0.2))
  q$set_service(c1, Exp(2)); q$set_service(c2, Exp(2))
  q$set_immediate_feedback(c1)
  q$set_immediate_feedback(c2, FALSE)
  P <- RoutingMatrix$new(m)
  P$set(c1, c1, src, q, 1); P$set(c1, c1, q, snk, 1)
  P$set(c2, c2, src, q, 1); P$set(c2, c2, q, snk, 1)
  m$link(P)

  imf <- parse_doc(save_model(m, pretty = FALSE))$model$nodes[[2]]$immediateFeedback
  expect_equal(names(imf), "C1")
  expect_null(parse_doc(save_model(m, pretty = FALSE))$model$classes[[1]]$immediateFeedback)
})
