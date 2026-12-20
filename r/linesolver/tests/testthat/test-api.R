# The engine's API registry as R sees it. Every ported function is in exactly
# one of four places: callable through api_invoke ("api"), refused with a stated
# reason ("library"), reached through a model analysis ("model"), or a wiring
# gap ("unwired"), which must be empty. A refusal is checked BY CALLING, so the
# partition cannot drift from what api_invoke actually does.

needs_capi <- function()
  skip_if_not(capi_available(), "the engine is not built into this installation")

test_that("the registry partitions into api, library and model, with no gaps", {
  needs_capi()
  all <- api_list(NULL)
  expect_true(all(c("function", "domain", "arithmetic", "access", "reason") %in% names(all)))
  expect_equal(anyDuplicated(all[["function"]]), 0L)
  expect_true(all(all$access %in% c("api", "library", "model", "unwired")))
  expect_equal(all[["function"]][all$access == "unwired"], character(0))
  expect_true(all(all$domain[all$access == "model"] %in% c("sn", "lqn")))
  lib <- all[all$access == "library", ]
  expect_true(all(nzchar(lib$reason)))
  expect_true(all(is.na(all$reason[all$access != "library"])))
  expect_identical(api_list()[["function"]], all[["function"]][all$access == "api"])
  expect_gt(nrow(api_list()), 300)
  expect_error(api_list("bogus"), "unknown access")
})

test_that("every library-only function is refused with its reason", {
  needs_capi()
  lib <- api_list("library")
  for (k in seq_len(nrow(lib))) {
    f <- lib[["function"]][[k]]
    e <- tryCatch(api_invoke(f, list()), error = identity)
    expect_s3_class(e, "line:unsupported")
    expect_match(conditionMessage(e), "has no named-JSON-argument form", fixed = TRUE, info = f)
  }
})

test_that("every model-level function points at the solver analyses", {
  needs_capi()
  mdl <- api_list("model")
  for (f in mdl[["function"]]) {
    e <- tryCatch(api_invoke(f, list()), error = identity)
    expect_s3_class(e, "line:unsupported")
    expect_match(conditionMessage(e), "-s <solver> -a <analysis>", fixed = TRUE, info = f)
  }
})

test_that("an exposed function rejects an argument it does not take", {
  needs_capi()
  for (f in api_list()[["function"]]) {
    e <- tryCatch(api_invoke(f, list(no_such_argument_xyz = 1)), error = identity)
    expect_true(inherits(e, "error"), info = f)
  }
})

test_that("api_invoke answers across the domains", {
  needs_capi()
  # Product-form closed network, two stations, populations (2, 1): the
  # normalizing constant by convolution, exact and in double.
  L <- matrix(c(0.6, 0.4, 0.2, 0.3), 2)
  ca <- api_invoke("pfqn_ca", list(L = L, N = c(2, 1)))
  ex <- api_invoke("pfqn_ca", list(L = L, N = c(2, 1)), arith = "exact")
  expect_equal(ca$results$lG, log(eval(parse(text = sub(" / ", "/",
    paste0(ex$results$G$num, "/", ex$results$G$den))))), tolerance = 1e-12)
  # Exact CTMC: the generator [[-1, 1], [3, -3]] has stationary law (3/4, 1/4).
  p <- api_invoke("ctmc_solve", list(Q = matrix(c(-1, 3, 1, -3), 2)), arith = "exact")
  expect_equal(vapply(p$results$p, function(x) paste0(x$num, "/", x$den), ""),
               c("3/4", "1/4"))
  # The generator is NOT symmetric, so a missing transpose on the way in would
  # give (1/4, 3/4) instead.
  pd <- api_invoke("ctmc_solve", list(Q = matrix(c(-1, 3, 1, -3), 2)))
  expect_equal(unlist(pd$results$p), c(0.75, 0.25), tolerance = 1e-12)
})

test_that("the seeded Monte Carlo functions take a required seed", {
  needs_capi()
  seeded <- c("pfqn_cftp", "pfqn_is", "pfqn_ld_is", "pfqn_ls", "pfqn_mcmc",
              "pfqn_mci", "pfqn_mmsample2", "ctmc_rand", "ctmc_simulate",
              "m3pp_rand", "infer_gibbs")
  expect_true(all(seeded %in% api_list()[["function"]]))
  # The same seed is the same stream, and the estimate sits near the brute
  # force G = 389/4 of L = [1 2; 3 1], N = (2, 1), Z = (1, 0.5).
  L <- matrix(c(1, 3, 2, 1), 2)
  a <- list(D = L, N = c(2, 1), Z = c(1, 0.5), I = 50000, seed = 9)
  g1 <- api_invoke("pfqn_mci", a)$results$G
  expect_identical(g1, api_invoke("pfqn_mci", a)$results$G)
  expect_equal(g1, 97.25, tolerance = 0.05)
  e <- tryCatch(api_invoke("pfqn_mci", a[names(a) != "seed"]), error = identity)
  expect_true(inherits(e, "error"))
  expect_match(conditionMessage(e), "seed is required", fixed = TRUE)
  # pfqn_is: options.proposal picks the ordering proposal; 'counts' is the
  # default, all three are unbiased, and anything else is refused.
  isa <- function(p) {
    o <- list(samples = 20000, seed = 11)
    if (!is.null(p)) o$proposal <- sc(p)  # a JSON string, not a 1-array
    api_invoke("pfqn_is", list(L = L, N = c(2, 1), Z = c(1, 0.5),
                               options = o))$results$G
  }
  expect_identical(isa(NULL), isa("counts"))
  for (p in c("counts", "uniform", "mixture"))
    expect_equal(isa(p), 97.25, tolerance = 0.05)
  e <- tryCatch(isa("bogus"), error = identity)
  expect_true(inherits(e, "error"))
  expect_match(conditionMessage(e), "options.proposal", fixed = TRUE)
  # ctmc_rand: an n x n generator whose rows sum to zero.
  q <- api_invoke("ctmc_rand", list(n = 4, seed = 21))$results$Q
  q <- do.call(rbind, lapply(q, unlist))
  expect_equal(dim(q), c(4L, 4L))
  expect_equal(rowSums(q), rep(0, 4), tolerance = 1e-12)
})
