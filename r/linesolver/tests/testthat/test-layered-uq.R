# The two model families that do not travel as a line-model Network document: a
# LayeredNetwork (sent to the engine as its .lqnx file) and a Network whose
# service is uncertain (a Prior, solved by SolverUQ over an inner solver).

lqn_serial <- function() {
  # A reference task T1 (10 users, think time 100, demand 1.6 on P1) calling
  # E2 once per cycle; E2 is served by a single-threaded T2 (demand 5 + 1 on P2).
  LayeredNetwork$new(paste(c(
    '<?xml version="1.0" encoding="UTF-8"?>',
    '<lqn-model name="lqn_serial" description="serial">',
    ' <processor name="P1" scheduling="ps" multiplicity="1">',
    '  <task name="T1" scheduling="ref" think-time="100" multiplicity="10">',
    '   <entry name="E1" type="NONE"/>',
    '   <task-activities>',
    '    <activity name="AS1" host-demand-mean="1.6" bound-to-entry="E1"/>',
    '    <activity name="AS2" host-demand-mean="0.0"><synch-call calls-mean="1" dest="E2"/></activity>',
    '    <precedence><pre><activity name="AS1"/></pre><post><activity name="AS2"/></post></precedence>',
    '   </task-activities>',
    '  </task>',
    ' </processor>',
    ' <processor name="P2" scheduling="ps" multiplicity="1">',
    '  <task name="T2" scheduling="fcfs" multiplicity="1">',
    '   <entry name="E2" type="NONE"/>',
    '   <task-activities>',
    '    <activity name="AS3" host-demand-mean="5.0" bound-to-entry="E2"/>',
    '    <activity name="AS4" host-demand-mean="1.0"/>',
    '    <precedence><pre><activity name="AS3"/></pre><post><activity name="AS4"/></post></precedence>',
    '    <reply-entry name="E2"><reply-activity name="AS4"/></reply-entry>',
    '   </task-activities>',
    '  </task>',
    ' </processor>',
    '</lqn-model>'), collapse = "\n"))
}

needs_capi <- function()
  skip_if_not(capi_available(), "the engine is not built into this installation")

test_that("SolverLN solves a LayeredNetwork within the asymptotic bounds", {
  needs_capi()
  a <- SolverLN$new(lqn_serial())$avg_table()
  expect_s3_class(a, "data.frame")
  x <- a$Tput[a$Node == "T1"]
  expect_length(x, 1L)
  # A closed cycle of N = 10 users, think Z = 100, total demand D = 7.6 and a
  # bottleneck demand of 6 (the single T2 thread): X <= min(N / (Z + D), 1 / 6),
  # and X >= N / (Z + N * D), the pessimistic bound.
  expect_lte(x, min(10 / 107.6, 1 / 6) + 1e-9)
  expect_gte(x, 10 / (100 + 10 * 7.6) - 1e-9)
  # Every call to E2 is served by T2: the entry's throughput is the caller's.
  expect_equal(a$Tput[a$Node == "E2"], x, tolerance = 1e-6)
})

test_that("SolverLQNS solves the same LayeredNetwork, or refuses by name", {
  needs_capi()
  r <- tryCatch(SolverLQNS$new(lqn_serial())$avg_table(), error = identity)
  if (inherits(r, "error")) {
    # No lqns binary on this host: the engine says so with a typed condition.
    expect_true(inherits(r, "line:unsupported") || inherits(r, "line:tool"),
                info = conditionMessage(r))
    skip(paste("lqns is not usable here:", conditionMessage(r)))
  }
  ln <- SolverLN$new(lqn_serial())$avg_table()
  expect_equal(r$Tput[r$Node == "T1"], ln$Tput[ln$Node == "T1"], tolerance = 0.05)
})

test_that("SolverUQ averages an M/M/1 over a discrete service prior", {
  needs_capi()
  m <- Network$new("mm1-prior")
  s <- Source$new(m, "Src"); q <- Queue$new(m, "Q", SchedStrategy$FCFS); k <- Sink$new(m, "Snk")
  a <- OpenClass$new(m, "A")
  s$set_arrival(a, Exp(1))
  q$set_service(a, Prior(list(Exp(2), Exp(4)), c(0.5, 0.5)))
  m$link(serial_routing(s, q, k))
  t <- SolverUQ$new(m, uq_solver = "mva")$avg_table()
  # With mu = 2, an M/M/1 at lambda = 1 has QLen = RespT = 1; with mu = 4 both
  # are 1/3. Each alternative has weight 1/2, so the prior means are 2/3.
  expect_equal(t$QLen[t$Station == "Q"], 2 / 3, tolerance = 1e-6)
  expect_equal(t$RespT[t$Station == "Q"], 2 / 3, tolerance = 1e-6)
  expect_equal(t$Tput[t$Station == "Q"], 1, tolerance = 1e-6)
  # Without an inner solver UQ has nothing to average.
  expect_error(SolverUQ$new(m)$avg_table(), class = "line:input")
})
