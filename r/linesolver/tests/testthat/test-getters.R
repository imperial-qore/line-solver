# The typed getters against the engine's own analysis vocabulary. SOLVER_GETTERS
# claims that every name `line-cli --help-all` lists under -a has exactly one R
# method; this holds it to that, so a new analysis in the engine fails here
# until it has an R spelling.

closed_two_station <- function() {
  m <- Network$new("cqn")
  d <- Delay$new(m, "Think"); q <- Queue$new(m, "Q", SchedStrategy$PS)
  c1 <- ClosedClass$new(m, "C", 2, d)
  d$set_service(c1, Exp(1)); q$set_service(c1, Exp(2))
  m$link(serial_routing(d, q))
  m
}

help_analyses <- function() {
  txt <- capi_run("--help-all", collect_json = FALSE)$text
  lines <- strsplit(txt, "\n", fixed = TRUE)[[1]]
  i <- grep("^  -a, --analysis", lines)
  expect_length(i, 1L)
  j <- i
  while (j < length(lines) && !grepl("^  -", lines[[j + 1L]])) j <- j + 1L
  block <- paste(trimws(lines[i:j]), collapse = " ")
  # "analysis: avg, node, ..., interval. A COMMA LIST ..."
  vocab <- sub("^.*?analysis:\\s*", "", block, perl = TRUE)
  vocab <- sub("\\.\\s+[A-Z].*$", "", vocab)
  trimws(strsplit(vocab, ",", fixed = TRUE)[[1]])
}

test_that("every analysis the engine names has exactly one R method", {
  skip_if_not(capi_available(), "the engine is not built into this installation")
  cli <- help_analyses()
  expect_gt(length(cli), 30)
  tables <- c("avg", "node", "sys", "chain")
  r <- c(tables, vapply(linesolver:::SOLVER_GETTERS, `[[`, "", 1L))
  expect_equal(anyDuplicated(r), 0L)
  expect_setequal(r, cli)
})

test_that("every getter is a method of every network solver", {
  s <- SolverMVA$new(mm1())
  for (g in names(linesolver:::SOLVER_GETTERS))
    expect_true(is.function(s[[g]]), info = g)
})

test_that("getters reach the engine and return its answer", {
  skip_if_not(capi_available(), "the engine is not built into this installation")
  m <- mm1()
  ctmc <- SolverCTMC$new(m, cutoff = 10)
  sp <- ctmc$get_state_space()
  expect_true(length(sp) > 0)
  # M/M/1, lambda = 1, mu = 2: RespT ~ Exp(1), so its median is log(2). The
  # engine inverts the CDF it tabulates on a grid (mam_percentiles_from_cdf),
  # which reads 0.69403 here: a 1.3e-3 relative grid error, not a wrong law.
  pr <- SolverMAM$new(m)$get_perct_resp_t(percentiles = 50)
  expect_equal(pr$respt[[1]]$percentiles[[1]], log(2), tolerance = 5e-3)
  # Delay demand 1, PS demand 1/2, N = 2: G = 1^2/2! + 1*(1/2) + (1/2)^2 = 1.25.
  nc <- SolverNC$new(closed_two_station())$get_norm_const()
  expect_equal(nc$logNormConstAggr, log(1.25), tolerance = 1e-9)
  # A solver that does not serve an analysis refuses it by name.
  expect_error(SolverMVA$new(m)$get_generator(), class = "line:unsupported")
})

test_that("MVA tail levels and CTMC truncation reach R", {
  skip_if_not(capi_available(), "the engine is not built into this installation")
  model <- Network$new("delay")
  source <- Source$new(model, "Source")
  delay <- Delay$new(model, "Delay")
  sink <- Sink$new(model, "Sink")
  jobs <- OpenClass$new(model, "C")
  source$set_arrival(jobs, Exp(0.8))
  delay$set_service(jobs, Det(1))
  model$link(serial_routing(source, delay, sink))
  levels <- c(99, 99.9, 99.99)
  row <- SolverMVA$new(model)$get_perct_resp_t(percentiles = levels)$respt[[1]]
  expect_equal(row$method, "service-law")
  expect_equal(unlist(row$percentileLevels), levels)
  expect_equal(unlist(row$percentiles), rep(1, 3))

  meta <- solver_meta(SolverCTMC$new(mm1(), cutoff = 10)$avg_table())
  expect_equal(meta$truncation$boundaryMass, 0.5^10 / sum(0.5^(0:10)))
})
