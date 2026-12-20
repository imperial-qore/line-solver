# SolverMAM method `censor` (successive censoring of connected level-dependent
# QBDs, Baer et al. 2022) driven from R. R implements no solver: the method is
# the C++ engine's, so what this file pins is that an R-built model and R's
# spelling of the knobs reach it, and that the answer is the engine's own.
#
# Censoring is exact on the truncated chain, so every engine case compares the
# AvgTable against SolverCTMC on the SAME truncation at 1e-8, the tolerance of
# the twins (same models and names):
#   C++     line-test.git/cpp/tests/test_mam_censor.cpp
#   MATLAB  line-test.git/test/testsMisc/test_mam_censor.m
#   Python  line-test.git/python/tests/test_mam_censor.py
#   JAR     jline.solvers.mam.MamCensorTest
#
# Engine cases skip BY NAME when common/line-cli is not built.

censor_cli <- function() {
  cand <- c(Sys.getenv("LINE_CLI_BINARY"))
  r <- line_dev_root()
  if (!is.null(r)) cand <- c(cand, file.path(r, "common", "line-cli"))
  cand <- Filter(function(p) nzchar(p) && file.exists(p), cand)
  if (!length(cand))
    skip("common/line-cli is not built; set LINE_CLI_BINARY or build it")
  cand[[1]]
}

# Run one AvgTable solve. The knobs go through opts_to_argv(), the function the
# R6 solvers use, so the flag spelling under test is R's own.
censor_run <- function(model, solver, opts = list()) {
  cli <- censor_cli()
  f <- tempfile(fileext = ".json"); on.exit(unlink(f))
  save_model(model, f)
  out <- suppressWarnings(system2(cli,
    c("-f", shQuote(f), "-s", solver, "-a", "avg", "-o", "json", opts_to_argv(opts)),
    stdout = TRUE, stderr = TRUE))
  list(status = attr(out, "status"), out = out)
}

censor_avg <- function(model, solver, opts = list()) {
  r <- censor_run(model, solver, opts)
  if (!is.null(r$status) && r$status != 0L)
    stop("line-cli failed: ", paste(tail(r$out, 3), collapse = "\n"), call. = FALSE)
  doc <- jsonlite::fromJSON(tail(r$out, 1), simplifyVector = TRUE)
  doc$avg$method <- doc$method
  doc$avg
}

# censor against CTMC at the same cutoff (NULL: none, for a closed model).
expect_censor_matches_ctmc <- function(model, cutoff = NULL, extra = list()) {
  base <- if (is.null(cutoff)) list() else list(cutoff = cutoff)
  want <- censor_avg(model, "ctmc", base)
  got <- censor_avg(model, "mam", c(list(method = "censor"), base, extra))
  expect_identical(got$method, "censor")
  expect_identical(got$Station, want$Station)
  expect_identical(got$JobClass, want$JobClass)
  # ABSOLUTE 1e-8 as in the twins: expect_equal's tolerance is relative under
  # testthat 3e (waldo ignores `scale`), so the bound is written out.
  for (col in c("QLen", "Util", "RespT", "Tput")) {
    expect_identical(length(got[[col]]), length(want[[col]]))
    expect_lte(max(abs(got[[col]] - want[[col]])), 1e-8,
               label = paste0("max |censor - CTMC| on ", col))
  }
}

# Model 1: S Exp(1) -> Q FCFS Exp(2) -> K.
censor_mm1 <- function() {
  m <- Network$new("mm1")
  s <- Source$new(m, "S"); q <- Queue$new(m, "Q", SchedStrategy$FCFS); k <- Sink$new(m, "K")
  a <- OpenClass$new(m, "A")
  s$set_arrival(a, Exp(1)); q$set_service(a, Exp(2))
  m$link(serial_routing(s, q, k))
  m
}

# Model 2: S Exp(1) -> Q1 FCFS Erlang(phase rate 4, 2 phases) -> Q2 FCFS Exp(3) -> K.
censor_tandem <- function() {
  m <- Network$new("tandem")
  s <- Source$new(m, "S")
  q1 <- Queue$new(m, "Q1", SchedStrategy$FCFS); q2 <- Queue$new(m, "Q2", SchedStrategy$FCFS)
  k <- Sink$new(m, "K")
  a <- OpenClass$new(m, "A")
  s$set_arrival(a, Exp(1)); q1$set_service(a, Erlang(4, 2)); q2$set_service(a, Exp(3))
  m$link(serial_routing(s, q1, q2, k))
  m
}

# Model 3: closed N = 6, Q1 FCFS Exp(1) <-> Q2 FCFS HyperExp(0.4, 0.5, 3.0), reference Q1.
censor_cyclic <- function() {
  m <- Network$new("cyclic")
  q1 <- Queue$new(m, "Q1", SchedStrategy$FCFS); q2 <- Queue$new(m, "Q2", SchedStrategy$FCFS)
  c1 <- ClosedClass$new(m, "C", 6, q1)
  q1$set_service(c1, Exp(1)); q2$set_service(c1, HyperExp(c(0.4, 0.6), c(0.5, 3.0)))
  m$link(serial_routing(q1, q2))
  m
}

# Model 4: Delay D and PS Queue Q; C1 (N = 3) and C2 (N = 2), both referenced at D.
censor_delayps <- function() {
  m <- Network$new("delayps")
  d <- Delay$new(m, "D"); q <- Queue$new(m, "Q", SchedStrategy$PS)
  c1 <- ClosedClass$new(m, "C1", 3, d); c2 <- ClosedClass$new(m, "C2", 2, d)
  d$set_service(c1, Exp(1)); d$set_service(c2, Exp(0.5))
  q$set_service(c1, Exp(2)); q$set_service(c2, Exp(1.5))
  P <- RoutingMatrix$new(m)
  for (r in list(c1, c2)) { P$set(r, r, d, q, 1); P$set(r, r, q, d, 1) }
  m$link(P)
  m
}

# Model 5: S MMPP2(1.0, 0.5, 0.2, 0.3) -> Q FCFS, 2 servers, Exp(1), capacity 12 -> K.
censor_mapm2 <- function() {
  m <- Network$new("mapm2")
  s <- Source$new(m, "S"); q <- Queue$new(m, "Q", SchedStrategy$FCFS); k <- Sink$new(m, "K")
  a <- OpenClass$new(m, "A")
  s$set_arrival(a, MMPP2(1.0, 0.5, 0.2, 0.3)); q$set_service(a, Exp(1))
  q$set_number_of_servers(2); q$set_capacity(12)
  m$link(serial_routing(s, q, k))
  m
}

# Model 8: S Exp(1) -> Router R -> Q FCFS Exp(2) -> K. The Router is stateful but
# not a station, the regression for the per-station layout of the state space.
censor_router <- function() {
  m <- Network$new("router")
  s <- Source$new(m, "S"); rt <- Router$new(m, "R")
  q <- Queue$new(m, "Q", SchedStrategy$FCFS); k <- Sink$new(m, "K")
  a <- OpenClass$new(m, "A")
  s$set_arrival(a, Exp(1)); q$set_service(a, Exp(2))
  m$link(serial_routing(s, rt, q, k))
  m
}

test_that("censor and its knobs reach the CLI in its own spellings", {
  # A level station given as a name and as a number both travel as written;
  # the engine reads a value that is wholly numeric as the 1-based index.
  expect_identical(
    opts_to_argv(list(method = "censor", cutoff = 8, censor_level = "Q2")),
    c("--method", "censor", "--cutoff", "8", "--censor-level", "Q2"))
  expect_identical(opts_to_argv(list(censor_level = 3)), c("--censor-level", "3"))
  expect_identical(opts_to_argv(list(censor_states_max = 1e4)),
                   c("--censor-states-max", "10000"))
})

test_that("censor: M/M/1 matches CTMC at cutoff 30", {
  expect_censor_matches_ctmc(censor_mm1(), 30)
})

test_that("censor: Erlang-Exp tandem matches CTMC at cutoff 8", {
  expect_censor_matches_ctmc(censor_tandem(), 8)
})

test_that("censor: closed cyclic Exp-HyperExp pair matches CTMC", {
  expect_censor_matches_ctmc(censor_cyclic())
})

test_that("censor: two-class delay and PS queue matches CTMC", {
  expect_censor_matches_ctmc(censor_delayps())
})

test_that("censor: MMPP2 into a 2-server finite queue matches CTMC at cutoff 12", {
  expect_censor_matches_ctmc(censor_mapm2(), 12)
})

test_that("censor: an explicit level station, by name and by 1-based index", {
  expect_censor_matches_ctmc(censor_tandem(), 8, list(censor_level = "Q2"))
  # stations are S, Q1, Q2
  expect_censor_matches_ctmc(censor_tandem(), 8, list(censor_level = 3))
})

test_that("censor: a level station that names no station is refused as LINE:input:Argument", {
  r <- censor_run(censor_mm1(), "mam",
                  list(method = "censor", cutoff = 30, censor_level = "Nope"))
  expect_false(is.null(r$status) || r$status == 0L)
  expect_match(paste(r$out, collapse = "\n"), "LINE:input:Argument", fixed = TRUE)
})

test_that("censor: a Router ahead of the queue matches CTMC at cutoff 20", {
  expect_censor_matches_ctmc(censor_router(), 20)
})

test_that("censor: a chain above censor_states_max is refused as LINE:unsupported:StateSpace", {
  # mm1 at cutoff 30 is a 31-state chain; a cap of 31 admits it
  r <- censor_run(censor_mm1(), "mam",
                  list(method = "censor", cutoff = 30, censor_states_max = 20))
  expect_false(is.null(r$status) || r$status == 0L)
  expect_match(paste(r$out, collapse = "\n"), "LINE:unsupported:StateSpace", fixed = TRUE)
  expect_identical(censor_avg(censor_mm1(), "mam",
                              list(method = "censor", cutoff = 30,
                                   censor_states_max = 31))$method, "censor")
})

test_that("the censor-only knobs are refused by any other method", {
  r <- censor_run(censor_mm1(), "mam", list(method = "dec.source", censor_states_max = 31))
  expect_false(is.null(r$status) || r$status == 0L)
  expect_match(paste(r$out, collapse = "\n"), "--censor-states-max", fixed = TRUE)
  r <- censor_run(censor_mm1(), "mam", list(cutoff = 30))
  expect_false(is.null(r$status) || r$status == 0L)
  expect_match(paste(r$out, collapse = "\n"), "--cutoff", fixed = TRUE)
})
