# The four traps between the engine's JSON and an R data.frame. Each of them is
# a wrong ANSWER rather than an error, which is why each gets its own test.

test_that("a column's type comes from the column, not from its data", {
  # jsonlite's simplification is data-dependent: all-integers give an integer
  # vector, one null gives a list, one element gives a scalar. Column types
  # would then vary with the numbers in them.
  expect_identical(num_column(list(1, 2, 3)), c(1, 2, 3))
  expect_identical(num_column(list(1L, 2L)), c(1, 2))
  expect_identical(num_column(list(1)), 1)
  expect_identical(chr_column(list("a")), "a")
})

test_that("a null in a table is NA and never zero", {
  # -s env and -s lqns legitimately report NaN for columns they do not compute.
  # An unknown residence time shown as 0 is a wrong number that looks right.
  v <- num_column(list(1, NULL, 3))
  expect_equal(v[1], 1)
  expect_true(is.na(v[2]))
  expect_equal(v[3], 3)
  expect_false(isTRUE(v[2] == 0))
})

test_that("a missing indexBase refuses to index-convert rather than guessing", {
  # In R this is a trap with no error attached: NULL - 1L is integer(0), so an
  # index arithmetic on a missing base yields an empty result rather than a
  # failure, and the table silently comes back with no rows.
  expect_true(is.na(index_base(list(type = "AvgTable"))))
  expect_equal(index_base(list(indexBase = 0)), 0L)
  expect_error(to_r_index(c(0, 1), list(type = "AvgTable")), "no indexBase")
  expect_identical(to_r_index(c(0, 1), list(indexBase = 0)), c(1L, 2L))
})

test_that("-n and -c pass through unchanged, and that is deliberate", {
  # The C++ CLI is 1-based where the JAR and both Python CLIs are 0-based, and
  # that happens to be R's own convention. A bare pass-through would look like
  # an oversight, so the identity is named and asserted.
  expect_identical(cli_node_index(1), 1L)
  expect_identical(cli_node_index(c(2, 3)), c(2L, 3L))
  expect_error(cli_node_index(0), "is.numeric|>= 1|not TRUE")
})

test_that("cells are formatted to five significant digits, one cell at a time", {
  # NOT print(df, digits = 5): format.data.frame computes one format for a whole
  # column, so a single wide value widens every cell beside it and the column
  # stops matching what the other four codebases print.
  expect_identical(format_cell(1), "1")
  expect_identical(format_cell(1 / 3), "0.33333")
  expect_identical(format_cell(123456), "1.2346e+05")
  expect_identical(format_cell(1e-6), "1.0000e-06")
  expect_identical(format_cell(0), "0")
  expect_identical(format_cell(NA_real_), "NaN")
  expect_identical(format_cell(Inf), "Inf")
})

test_that("the metric matrices are a full grid even though the table is not", {
  # emit_avg_table_named drops any (station, class) row whose six metrics are
  # all exactly zero, so the table's dimensions do not imply the model's and a
  # reshape would silently produce the wrong shape.
  tbl <- new_avg_table(list(
    Station = c("Queue"), JobClass = c("Class1"), QLen = c(1.0)
  ), list(method = "mm1", arith = "double", iter = 1L))
  M <- avg_matrix(tbl, "QLen", c("Source", "Queue"), c("Class1"))
  expect_equal(dim(M), c(2L, 1L))
  expect_equal(M["Queue", "Class1"], 1.0)
  # The dropped row was zero, so zero is the VALUE here, not a gap. This is the
  # asymmetry with the table path, which must keep NA.
  expect_equal(M["Source", "Class1"], 0)
})

test_that("a non-converged solve warns rather than being read as a solution", {
  # The same model warns under Python; silence here would let a caller conclude
  # the R answer was the better one.
  expect_warning(warn_if_unconverged(list(converged = FALSE, iter = 100L)),
                 "did not converge")
  expect_silent(warn_if_unconverged(list(converged = TRUE, iter = 3L)))
  # NULL is "not an iterative method", not "did not converge".
  expect_silent(warn_if_unconverged(list(converged = NULL, iter = NA_integer_)))
})

test_that("a table keeps the engine's column order, not the JSON object's", {
  # The envelope's keys arrive sorted, so reconstructing the reference order has
  # to be explicit or the table prints in an order no other codebase uses.
  payload <- list(ArvR = list(0, 1), JobClass = list("C", "C"), QLen = list(0, 1),
                  ResidT = list(0, 1), RespT = list(0, 1), Station = list("S", "Q"),
                  Tput = list(1, 1), Util = list(0, 0.5), type = "AvgTable")
  tbl <- table_from_payload(payload, list(method = "mm1", arith = "double", iter = 1L))
  expect_identical(names(tbl),
                   c("Station", "JobClass", "QLen", "Util", "RespT", "ResidT",
                     "ArvR", "Tput"))
})

test_that("tget returns zero for a dropped pair and the value for a present one", {
  tbl <- new_avg_table(list(Station = "Queue", JobClass = "Class1", QLen = 1.0),
                       list(method = "mm1", arith = "double", iter = 1L))
  expect_equal(tget(tbl, "QLen", "Queue", "Class1"), 1.0)
  expect_equal(tget(tbl, "QLen", "Source", "Class1"), 0)
  expect_error(tget(tbl, "Nope", "Queue"), "no column")
})

test_that("a NAMED list is a nested structure, never a column", {
  # `-s ldes` carries a CI that is an OBJECT (QNCI, RNCI, ...) with six entries
  # against a two-row table. Read as a column it first crashed inside vapply,
  # and then, once that was patched, recycled the real columns from two rows to
  # six. A silently tripled table is worse than a crash.
  payload <- list(
    Station = list("Source", "Queue"),
    JobClass = list("C", "C"),
    QLen = list(0, 1),
    CI = list(QNCI = list(1, 2), RNCI = list(3, 4), TNCI = list(5, 6)),
    type = "AvgTable")
  tbl <- table_from_payload(payload, list(method = "ldes", arith = "double",
                                          iter = NA_integer_))
  expect_equal(nrow(tbl), 2L)
  expect_false("CI" %in% names(tbl))
  expect_identical(attr(tbl, "line_skipped"), "CI")
})

test_that("the row count comes from the key columns and nothing is recycled", {
  payload <- list(
    Station = list("Source", "Queue"),
    JobClass = list("C", "C"),
    QLen = list(0, 1),
    longer = list(1, 2, 3, 4, 5, 6),
    type = "AvgTable")
  tbl <- table_from_payload(payload, list(method = "x", arith = "double",
                                          iter = NA_integer_))
  expect_equal(nrow(tbl), 2L)
  expect_identical(attr(tbl, "line_skipped"), "longer")
  expect_identical(tbl$Station, c("Source", "Queue"))
})

test_that("a column of non-scalars is not folded into the table", {
  payload <- list(Station = list("Q"), pair = list(list(1, 2)), type = "AvgTable")
  tbl <- table_from_payload(payload, list(method = "x", arith = "double",
                                          iter = NA_integer_))
  expect_identical(attr(tbl, "line_skipped"), "pair")
})

test_that("the non-convergence warning names the right quantity", {
  # An iterative solver spent iterations; a SIMULATOR did not reach its
  # confidence target and carries no iteration count at all. "after NA
  # iterations" describes neither.
  expect_warning(warn_if_unconverged(list(converged = FALSE, iter = 100L)),
                 "after 100 iterations")
  expect_warning(warn_if_unconverged(list(converged = FALSE, iter = NA_integer_)),
                 "did not converge")
  expect_warning(warn_if_unconverged(list(converged = FALSE, iter = NA_integer_)),
                 "samples")
})

test_that("CTMC truncation stays with the table as solver metadata", {
  cap <- list(list(10), list(10))
  payload <- list(Station = list("Queue"), QLen = list(3.96944),
                  truncation = list(cutoff = cap, boundaryMass = 0.050814))
  table <- table_from_payload(payload, list())
  expect_equal(nrow(table), 1)
  expect_equal(solver_meta(table)$truncation$cutoff, matrix(10, nrow = 2))
  expect_equal(solver_meta(table)$truncation$boundaryMass, 0.050814)
  expect_null(attr(table, "line_skipped"))
})
