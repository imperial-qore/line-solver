# The node, class and network features beyond the basic queueing set. Each one
# must reach the document under its schema name, in the schema's shape, and
# survive load_model() unchanged. No engine needed.

roundtrip_same <- function(m) {
  once <- save_model(m, pretty = FALSE)
  twice <- save_model(load_model(once), pretty = FALSE)
  expect_same_document(parse_doc(once), parse_doc(twice))
  parse_doc(once)$model
}

node_of <- function(doc, name)
  Filter(function(n) identical(n$name, name), doc$nodes)[[1]]

fork_join_model <- function() {
  m <- Network$new("fj")
  src <- Source$new(m, "Src"); fk <- Fork$new(m, "F")
  q1 <- Queue$new(m, "Q1", SchedStrategy$PS); q2 <- Queue$new(m, "Q2", SchedStrategy$FCFS)
  jn <- Join$new(m, "J", fk); snk <- Sink$new(m, "Snk")
  a <- OpenClass$new(m, "A")
  src$set_arrival(a, Exp(1)); q1$set_service(a, Exp(3))
  q2$set_service(a, PH(c(1, 0), matrix(c(-4, 0, 2, -4), 2)))
  P <- m$init_routing_matrix()
  P$set(a, a, src, fk, 1); P$set(a, a, fk, q1, 1); P$set(a, a, fk, q2, 1)
  P$set(a, a, q1, jn, 1); P$set(a, a, q2, jn, 1); P$set(a, a, jn, snk, 1)
  m$link(P)
  m
}

test_that("fork and join carry their pairing and quorum", {
  m <- fork_join_model()
  m$get_node("F")$set_tasks_per_link(2)
  m$get_node("J")$set_quorum(1)
  d <- roundtrip_same(m)
  expect_equal(node_of(d, "F")$tasksPerLink, 2)
  expect_equal(node_of(d, "J")$forkNode, "F")
  expect_equal(node_of(d, "J")$joinStrategy, "PARTIAL")
  expect_equal(node_of(d, "J")$joinQuorum, 1)
})

test_that("PH writes its sub-generator as ph.T, row-major", {
  d <- roundtrip_same(fork_join_model())
  ph <- node_of(d, "Q2")$service$A$ph
  expect_null(ph$A)
  expect_equal(unlist(ph$T[[1]]), c(-4, 2))
  expect_equal(unlist(ph$T[[2]]), c(0, -4))
})

test_that("station features reach the document in the schema's shapes", {
  m <- fork_join_model()
  a <- m$get_class("A"); q2 <- m$get_node("Q2"); q1 <- m$get_node("Q1")
  q2$set_number_of_servers(2)
  q2$set_patience(a, Exp(0.5))
  q2$set_sched_param(a, 2)
  q2$set_retrial(a, Exp(1), max_attempts = 3)
  q2$set_balking(a, "QUEUE_LENGTH",
                 list(list(minJobs = 0, maxJobs = 4, probability = 1),
                      list(minJobs = 5, maxJobs = -1, probability = 0.5)))
  q2$set_delay_off(a, Exp(2), Exp(4))
  q2$add_server_type("fast", 1, list(a), list(A = Exp(5)))
  q2$set_hetero_sched_policy("ALIS")
  q1$set_class_dependence(function(n) 1 + n[1], cutoffs = 3)
  q1$set_state_prior(matrix(c(0, 1), ncol = 1), c(0.25, 0.75))
  d <- roundtrip_same(m)
  n2 <- node_of(d, "Q2")
  expect_equal(n2$patience$A$impatienceType, "reneging")
  expect_equal(n2$patience$A$distribution$type, "Exp")
  expect_equal(n2$schedParams$A, 2)
  expect_equal(n2$retrial$A$maxAttempts, 3)
  expect_equal(n2$balking$A$strategy, "QUEUE_LENGTH")
  expect_length(n2$balking$A$thresholds, 2)
  expect_equal(n2$setupTime$A$params$lambda, 2)
  expect_equal(n2$delayOffTime$A$params$lambda, 4)
  expect_equal(n2$serverTypes[[1]]$compatibleClasses, list("A"))
  expect_equal(n2$heteroSchedPolicy, "ALIS")
  n1 <- node_of(d, "Q1")
  expect_equal(n1$classDependence$type, "classDependent")
  expect_equal(n1$classDependence$cutoffs, list(3))
  expect_equal(unlist(n1$classDependence$scaling[["3"]]), 4)
  expect_equal(unlist(n1$statePrior), c(0.25, 0.75))
})

test_that("cache nodes carry items, lists, hit/miss classes and popularity", {
  m <- Network$new("cache")
  src <- Source$new(m, "Src")
  ch <- Cache$new(m, "C", 10, 2, ReplacementStrategy$LRU)
  snk <- Sink$new(m, "Snk")
  req <- OpenClass$new(m, "Req"); hit <- OpenClass$new(m, "Hit"); miss <- OpenClass$new(m, "Miss")
  src$set_arrival(req, Exp(1))
  ch$set_read(req, Zipf(1.4, 10))
  ch$set_hit_class(req, hit); ch$set_miss_class(req, miss)
  P <- m$init_routing_matrix()
  P$set(req, req, src, ch, 1)
  P$set(hit, hit, ch, snk, 1); P$set(miss, miss, ch, snk, 1)
  m$link(P)
  d <- roundtrip_same(m)
  c1 <- node_of(d, "C")
  expect_equal(c1$numItems, 10)
  expect_equal(c1$itemLevelCap, list(2))
  expect_equal(c1$replacementStrategy, "LRU")
  expect_equal(c1$hitClass$Req, "Hit")
  expect_equal(c1$missClass$Req, "Miss")
  expect_equal(c1$popularity$Req$type, "Zipf")
})

test_that("signal classes, regions, rewards and routing extras survive", {
  m <- fork_join_model()
  a <- m$get_class("A")
  s <- SignalClass$new(m, "Neg", "negative", target_class = a)
  a$set_deadline(5)
  m$add_region("R1", list(m$get_node("Q1"), "Q2"), global_max_jobs = 5,
               drop_rule = c(A = "drop"))
  m$set_reward("q1len", "QLen", "Q1", a)
  m$get_node("F")$set_routing_strategy(a, RoutingStrategy$WRROBIN)
  m$get_node("F")$set_routing_weight(a, "Q1", 2)
  m$get_node("F")$set_routing_weight(a, "Q2", 1)
  d <- roundtrip_same(m)
  neg <- d$classes[[2]]
  expect_equal(neg$type, "Signal")
  expect_equal(neg$signalType, "negative")
  expect_equal(neg$openOrClosed, "Open")
  expect_equal(neg$targetClass, "A")
  expect_equal(d$classes[[1]]$deadline, 5)
  expect_equal(d$finiteCapacityRegions[[1]]$globalMaxJobs, 5)
  expect_equal(d$finiteCapacityRegions[[1]]$dropRule$A, "drop")
  expect_equal(d$rewards[[1]]$type, "QLen")
  expect_equal(d$routingWeights$F$A$Q1, 2)
})

test_that("the new distributions write the schema's blocks", {
  D0 <- matrix(c(-2, 0, 1, -3), 2); D1 <- matrix(c(0.5, 1, 0.5, 2), 2)
  w <- function(d) parse_doc(to_wire_json(dist_to_wire(d)))
  mm <- w(MMAP(D0, list(D1 / 2, D1 / 2)))
  expect_equal(mm$type, "MMAP"); expect_length(mm$mmap$D1k, 2)
  expect_equal(w(BMAP(list(D0, D1 / 2, D1 / 2)))$type, "BMAP")
  expect_equal(w(Cox2(1, 2, 0.5))$params$phi1, 0.5)
  pr <- w(Prior(list(Exp(1), Exp(2)), c(0.3, 0.7)))
  expect_equal(pr$type, "Prior"); expect_equal(unlist(pr$probabilities), c(0.3, 0.7))
  pc <- w(PriorContinuous(Uniform(1, 2), Exp(1), "lambda"))
  expect_equal(pc$kind, "continuous"); expect_equal(pc$factory$slots, list("lambda"))
})

test_that("a key with no typed setter is settable and kept by load_model", {
  m <- fork_join_model()
  m$get_node("Q1")$set_wire_key("swapGraph", matrix(c(0, 1, 1, 0), 2))
  d <- roundtrip_same(m)
  expect_equal(unlist(node_of(d, "Q1")$swapGraph[[1]]), c(0, 1))
  expect_error(m$get_node("Q1")$set_wire_key("type", "Delay"), "not a settable")
})

test_that("the engine solves a fork-join", {
  skip_if_not(capi_available(), "the engine is not built into this installation")
  m <- fork_join_model()
  m$get_node("Q2")$set_service(m$get_class("A"), Exp(8 / 3))
  a <- SolverMVA$new(m)$avg_table()
  # Every forked branch sees the whole arrival stream: lambda = 1 at each.
  for (q in c("Q1", "Q2"))
    expect_equal(a$Tput[a$Station == q], 1, tolerance = 1e-6)
  expect_equal(a$Util[a$Station == "Q1"], 1 / 3, tolerance = 1e-6)
  expect_equal(a$Util[a$Station == "Q2"], 3 / 8, tolerance = 1e-6)
})

test_that("the engine solves an M/PH/1 from an R-built PH", {
  skip_if_not(capi_available(), "the engine is not built into this installation")
  m <- Network$new("mph1")
  src <- Source$new(m, "Src"); q <- Queue$new(m, "Q", SchedStrategy$FCFS); snk <- Sink$new(m, "Snk")
  a <- OpenClass$new(m, "A")
  src$set_arrival(a, Exp(1))
  # Mean 1/4 + (1/2)(1/4) = 3/8, so rho = 3/8; a wrongly transposed T gives 1/2.
  q$set_service(a, PH(c(1, 0), matrix(c(-4, 0, 2, -4), 2)))
  m$link(serial_routing(src, q, snk))
  t <- SolverMAM$new(m)$avg_table()
  expect_equal(t$Util[t$Station == "Q"], 3 / 8, tolerance = 1e-6)
  expect_equal(t$Tput[t$Station == "Q"], 1, tolerance = 1e-6)
})

test_that("the engine solves a cache and splits requests into hits and misses", {
  skip_if_not(capi_available(), "the engine is not built into this installation")
  m <- Network$new("cache")
  src <- Source$new(m, "Src"); ch <- Cache$new(m, "C", 5, 2, ReplacementStrategy$RR)
  d <- Delay$new(m, "D"); snk <- Sink$new(m, "Snk")
  req <- OpenClass$new(m, "Req"); hit <- OpenClass$new(m, "Hit"); miss <- OpenClass$new(m, "Miss")
  src$set_arrival(req, Exp(2))
  ch$set_read(req, DiscreteSampler(rep(0.2, 5)))
  ch$set_hit_class(req, hit); ch$set_miss_class(req, miss)
  d$set_service(hit, Exp(10)); d$set_service(miss, Exp(1))
  P <- m$init_routing_matrix()
  P$set(req, req, src, ch, 1)
  P$set(hit, hit, ch, d, 1); P$set(miss, miss, ch, d, 1)
  P$set(hit, hit, d, snk, 1); P$set(miss, miss, d, snk, 1)
  m$link(P)
  a <- SolverMVA$new(m)$avg_table()
  x <- function(cls) a$Tput[a$Station == "D" & a$JobClass == cls]
  # Uniform popularity over 5 items with 2 cached: hit ratio 2/5 under RR.
  expect_equal(x("Hit") + x("Miss"), 2, tolerance = 1e-6)
  expect_equal(x("Hit") / 2, 2 / 5, tolerance = 1e-6)
})
