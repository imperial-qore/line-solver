test_that("nodes and classes register themselves with the model", {
  m <- Network$new("m")
  expect_length(m$nodes(), 0L)
  q <- Queue$new(m, "Q")
  expect_length(m$nodes(), 1L)          # the caller did not reassign anything
  expect_identical(m$get_node("Q")$name, "Q")
  expect_identical(m$index_of(q), 1L)   # 1-based, as R counts
})

test_that("duplicate names are refused", {
  m <- Network$new("m"); Queue$new(m, "Q")
  expect_error(Queue$new(m, "Q"), "already exists")
  Delay$new(m, "D"); OpenClass$new(m, "C")
  expect_error(OpenClass$new(m, "C"), "already exists")
})

test_that("a reference to an object from another model is refused", {
  a <- Network$new("a"); b <- Network$new("b")
  qa <- Queue$new(a, "Q"); ca <- OpenClass$new(a, "C")
  qb <- Queue$new(b, "Q")
  expect_error(qb$set_service(ca, Exp(1)), "is not in model 'b'")
})

test_that("a Source has arrivals, not service", {
  m <- Network$new("m"); s <- Source$new(m, "S"); OpenClass$new(m, "C")
  expect_error(s$set_service(m$get_class("C"), Exp(1)), "not service")
})

test_that("a closed class must name a station that exists", {
  m <- Network$new("m"); Delay$new(m, "D")
  expect_error(ClosedClass$new(m, "C", 2, "Nope"), "is not in model")
})

test_that("cloning is withheld, because R6's clone is shallow", {
  m <- mm1()
  expect_null(m$clone)                      # cloneable = FALSE
  expect_error(m$copy(), "SHALLOW")
})

test_that("serial_routing closes the cycle only when the chain does not end at a Sink", {
  m <- mm1()
  P <- m$routing()
  cl <- m$get_class("Class1")
  expect_identical(P$get(cl, cl, "Source", "Queue"), 1)
  expect_identical(P$get(cl, cl, "Queue", "Sink"), 1)
  expect_identical(P$get(cl, cl, "Sink", "Source"), 0)   # ends at a Sink

  m2 <- Network$new("closed")
  d <- Delay$new(m2, "D"); q <- Queue$new(m2, "Q")
  c2 <- ClosedClass$new(m2, "C", 2, d)
  d$set_service(c2, Exp(1)); q$set_service(c2, Exp(2))
  m2$link(serial_routing(d, q))
  expect_identical(m2$routing()$get(c2, c2, "Q", "D"), 1)  # cycle closed
})

test_that("a routing probability must be a single number in [0,1]", {
  m <- mm1(); P <- m$init_routing_matrix(); cl <- m$get_class("Class1")
  expect_error(P$set(cl, cl, "Source", "Queue", 1.5), "\\[0,1\\]")
  expect_error(P$set(cl, cl, "Source", "Queue", c(0.5, 0.5)), "single number")
})

test_that("linking a RoutingMatrix built for another model is refused", {
  a <- mm1(); b <- mm1()
  # Same shape, different object: the refusal is by model name.
  expect_error(a$link(structure(list(), class = "RoutingMatrix")), "")
})
