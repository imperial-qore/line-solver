# The random model generators.
#
# TWO HALVES, and they skip differently. Specification assembly is pure R and
# always runs; drawing a model needs the engine, because nothing is drawn on
# this side, and those cases skip BY NAME when the C ABI is absent so an
# engine-less tree produces named skips rather than a quiet pass.

needs_engine <- function() {
  if (!capi_available()) skip(paste("the LINE engine is not available:", capi_status()))
}

# --- specification assembly, no engine -------------------------------------

test_that("a generator starts with no specification and accumulates one", {
  g <- NetworkGenerator$new()
  expect_identical(g$spec(), list(kind = "network"))
  g$set_seed(23000)
  g$set_varying_service_rates(TRUE)
  expect_identical(g$spec(), list(kind = "network", seed = 23000L,
                                  varyingServiceRates = TRUE))
})

test_that("the seed given to the constructor is the seed in the specification", {
  expect_identical(NetworkGenerator$new(seed = 7)$spec()$seed, 7L)
  expect_identical(LayeredNetworkGenerator$new(seed = 7)$spec()$seed, 7L)
})

test_that("setters chain", {
  g <- NetworkGenerator$new()
  g$set_seed(1)$set_model_name("nw2")$set_topology("cyclic")
  expect_identical(g$spec()$name, "nw2")
  expect_identical(g$spec()$topology, "cyclic")
})

test_that("a specification is one line of JSON with unboxed scalars", {
  j <- gen_spec_json(list(kind = "network", seed = 23000L, varyingServiceRates = TRUE))
  expect_identical(j, '{"kind":"network","seed":23000,"varyingServiceRates":true}')
  # A range stays an ARRAY: auto_unbox must not collapse the two-element pair.
  expect_identical(gen_spec_json(list(populationRange = c(1, 5))),
                   '{"populationRange":[1,5]}')
})

test_that("a specification refuses a value the engine would have to refuse", {
  g <- NetworkGenerator$new()
  expect_error(g$set_seed(1.5), "whole number")
  expect_error(g$set_seed(c(1, 2)), "whole number")
  expect_error(g$set_varying_service_rates("yes"), "TRUE or FALSE")
  expect_error(g$set_model_name(""), "non-empty string")
  expect_error(g$set_topology("spiral"), "expected 'rand' or 'cyclic'")

  h <- LayeredNetworkGenerator$new()
  expect_error(h$set_population_range(c(5, 1)), "lo <= hi")
  expect_error(h$set_population_range(1), "c\\(lo, hi\\)")
  expect_error(h$set_task_inf_probability(1.5), "probability in \\[0, 1\\]")
  expect_error(h$set_proc_inf_probability(-0.1), "probability in \\[0, 1\\]")
})

test_that("a layered generator's ranges reach the specification as pairs", {
  g <- LayeredNetworkGenerator$new(seed = 1)
  g$set_population_range(c(1, 5))
  g$set_host_demand_range(c(0.1, 2))
  g$set_task_inf_probability(0.3)
  expect_identical(g$spec()$populationRange, c(1, 5))
  expect_identical(g$spec()$hostDemandRange, c(0.1, 2))
  expect_identical(g$spec()$taskInfProbability, 0.3)
})

test_that("a LayeredNetwork refuses text that is not an .lqnx document", {
  expect_error(LayeredNetwork$new("hello"), "not an .lqnx document")
  expect_error(LayeredNetwork$new(c("a", "b")), "single string")
})

test_that("a LayeredNetwork reads its own document", {
  xml <- paste0('<?xml version="1.0"?>\n',
                '<lqn-model name="demo">\n',
                '  <processor name="p1"><task name="t1">',
                '<entry name="e1"/></task></processor>\n',
                '</lqn-model>\n')
  lqn <- LayeredNetwork$new(xml)
  expect_identical(lqn$name(), "demo")
  expect_identical(lqn$lqnx(), xml)
  f <- tempfile(fileext = ".lqnx"); on.exit(unlink(f))
  lqn$save(f)
  expect_true(grepl("<lqn-model", paste(readLines(f), collapse = "\n"), fixed = TRUE))
})

# --- drawing, which needs the engine ---------------------------------------

test_that("a generated network is a Network the package can read back", {
  needs_engine()
  g <- NetworkGenerator$new(seed = 23000)
  m <- g$generate(queues = 3, delays = 1, open_classes = 1, closed_classes = 1)
  expect_s3_class(m, "Network")
  types <- vapply(m$nodes(), function(n) class(n)[[1]], character(1))
  expect_equal(sum(types == "Queue"), 3)
  expect_equal(sum(types == "Delay"), 1)
  # An open class brings a Source and a Sink with it.
  expect_equal(sum(types == "Source"), 1)
  expect_equal(sum(types == "Sink"), 1)
  expect_equal(length(m$classes()), 2)
  # And the engine accepts what it just produced, which is the round trip.
  expect_true(validate_model(m))
})

test_that("a generated closed network has no Source and no Sink", {
  needs_engine()
  m <- NetworkGenerator$new(seed = 4242)$generate(queues = 2, delays = 1,
                                                  open_classes = 0, closed_classes = 1)
  types <- vapply(m$nodes(), function(n) class(n)[[1]], character(1))
  expect_equal(sum(types %in% c("Source", "Sink")), 0)
  expect_equal(length(m$classes()), 1)
})

test_that("the same seed draws the same network", {
  needs_engine()
  draw <- function() {
    g <- NetworkGenerator$new(seed = 99991)
    g$set_varying_service_rates(TRUE)
    g$set_random_cs_nodes(TRUE)
    save_model(g$generate(queues = 3, delays = 1, closed_classes = 1))
  }
  expect_identical(draw(), draw())
})

test_that("a generated network solves", {
  needs_engine()
  m <- NetworkGenerator$new(seed = 11)$generate(queues = 2, delays = 1,
                                                open_classes = 0, closed_classes = 1)
  a <- MVA$new(m)$avg_table()
  expect_true(nrow(a) > 0)
  # Every reported mean is finite, which is the cheapest end-to-end check that
  # the generated routing is the one the solver read.
  expect_true(all(is.finite(a$QLen)))
})

test_that("a generated layered network is an .lqnx document with the shape asked for", {
  needs_engine()
  g <- LayeredNetworkGenerator$new(seed = 23000)
  g$set_population_range(c(1, 5))
  g$set_think_time_range(c(0.5, 2))
  g$set_task_inf_probability(0.3)
  g$set_proc_inf_probability(0.2)
  g$set_task_multi_range(c(1, 4))
  g$set_proc_multi_range(c(1, 3))
  g$set_host_demand_range(c(0.1, 2))
  g$set_synch_call_range(c(1, 3))
  lqn <- g$generate(clients = 2, levels = 2, tasks = 5, processors = 2)

  expect_s3_class(lqn, "LayeredNetwork")
  expect_identical(lqn$name(), "lnw")
  xml <- lqn$lqnx()
  # Two client hosts plus two shared processors; two clients plus five servers.
  expect_equal(lengths(regmatches(xml, gregexpr("<processor", xml, fixed = TRUE))), 4)
  expect_equal(lengths(regmatches(xml, gregexpr("<task ", xml, fixed = TRUE))), 7)

  # THE CROSS-CODEBASE GOLDEN. These are MATLAB's numbers after rng(23000)
  # for this shape and these ranges: every generator replays MATLAB's stream in
  # its draw order and this binding reaches the same stream, so a change that
  # moves them has reordered a draw.
  expect_true(grepl('host-demand-mean="1.8570395190838416"', xml, fixed = TRUE))
  expect_true(grepl('host-demand-mean="1.7877776378194494"', xml, fixed = TRUE))
  expect_true(grepl('calls-mean="2.9868798134654444"', xml, fixed = TRUE))
})

test_that("the same seed draws the same layered network", {
  needs_engine()
  draw <- function() {
    g <- LayeredNetworkGenerator$new(seed = 424242)
    g$set_host_demand_range(c(0.1, 2))
    g$generate(clients = 3, levels = 2, tasks = 7, processors = 3)$lqnx()
  }
  expect_identical(draw(), draw())
})

test_that("the generator refuses a shape the engine cannot draw", {
  needs_engine()
  g <- LayeredNetworkGenerator$new(seed = 1)
  # More levels than tasks: every level must carry a task.
  expect_error(g$generate(clients = 1, levels = 4, tasks = 3, processors = 1),
               "levels is greater")
  expect_error(g$generate(clients = 1, levels = 1, tasks = 3, processors = 4),
               "processors is greater")
})
