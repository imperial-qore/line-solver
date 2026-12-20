# The solver layer's own logic, which is argument construction. None of this
# needs an engine, and all of it is a silent wrong answer when it is wrong.

test_that("a numeric knob does not reach the CLI in R's default notation", {
  # as.character(1e5) is "1e+05", which the CLI's integer parsers read as far as
  # the "e" and then refuse. Whole numbers must print as integers.
  expect_identical(opt_value(100000), "100000")
  expect_identical(opt_value(1e5), "100000")
  expect_identical(opt_value(1e9), "1000000000")
  expect_identical(opt_value(0.5), "0.5")
  expect_identical(opt_value(1e-8), "0.00000001")
  expect_identical(opt_value(c(1, 2, 3)), "1,2,3")
  expect_identical(opt_value("mm1"), "mm1")
})

test_that("option names become the CLI's own flag spellings", {
  expect_identical(opts_to_argv(list(method = "mm1")), c("--method", "mm1"))
  expect_identical(opts_to_argv(list(samples = 1e5)), c("--samples", "100000"))
  expect_identical(opts_to_argv(list(d = 23000)), c("-d", "23000"))
  # The CLI spells these two with an underscore and everything else with a dash;
  # getting it wrong produces "unknown option", which is loud.
  expect_identical(opts_to_argv(list(iter_max = 50)), c("--iter_max", "50"))
  expect_identical(opts_to_argv(list(max_states = 10)), c("--max-states", "10"))
  # A TRUE is a bare switch and a FALSE is an absent one, not "--flag false".
  expect_identical(opts_to_argv(list(equilibria = TRUE)), "--equilibria")
  expect_identical(opts_to_argv(list(equilibria = FALSE)), character(0))
})

test_that("each solver carries its own -s name, and the four exceptions are right", {
  expect_identical(solver_flag("MVA"), "mva")
  expect_identical(solver_flag("CTMC"), "ctmc")
  # FLD is spelled `fluid` on the command line; LDES is `ldes`.
  expect_identical(solver_flag("FLD"), "fluid")
  expect_identical(solver_flag("LDES"), "ldes")
})

test_that("a solver refuses anything that is not a Network", {
  expect_error(MVA$new(list()), "takes a Network")
  expect_error(MVA$new("not a model"), "takes a Network")
})

test_that("constructing a solver runs nothing", {
  m <- mm1()
  s <- MVA$new(m)
  expect_false(s$is_solved())
  expect_s3_class(s, "SolverMVA")
  expect_s3_class(s, "NetworkSolver")
})

test_that("the payload is picked out of the envelope by exclusion, not by guess", {
  doc <- list(arith = "double", method = "mm1", iter = 1L,
              avg = list(type = "AvgTable", QLen = list(1)))
  expect_identical(payload_of(doc, "avg")$type, "AvgTable")
  # And without being told the name, which is what a caller using `analysis()`
  # with an alias would hit.
  expect_identical(payload_of(doc)$type, "AvgTable")
  expect_error(payload_of(list(arith = "double", method = "x")), "no payload")
})

test_that("an API matrix argument reaches the row-major wire as written", {
  # A layout bug is SILENT for every symmetric argument and wrong for every
  # other one, across every exposed registry function that takes a matrix. A
  # square fixture proves nothing, so this one is 2x3. emit() already writes a
  # matrix row by row; an extra t() on top (the former wire_arg) sent the
  # transpose, so Q[i, j] must arrive as row i, column j and nothing else.
  M <- matrix(1:6, nrow = 2, ncol = 3)
  w <- parse_doc(to_wire_json(list(M = M)))$M
  expect_length(w, 2L)
  expect_equal(unlist(w[[1]]), M[1, ])
  expect_equal(unlist(w[[2]]), M[2, ])
  # A non-matrix vector is a flat array, not a one-row matrix.
  expect_equal(unlist(parse_doc(to_wire_json(list(v = c(1, 2, 3))))$v), c(1, 2, 3))
})
