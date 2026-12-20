# The distribution constructors are plain functions while every node and class
# is an R6 generator, so `Exp$new(1)` is the mistake the API invites. These
# guard the message that mistake gets, and the list that carries it.

test_that("a distribution constructor refuses $new by name", {
  err <- tryCatch(Exp$new(1), error = function(e) conditionMessage(e))
  expect_true(is.character(err))
  expect_match(err, "Exp is a function, not an R6 generator", fixed = TRUE)
  expect_match(err, "write Exp(...)", fixed = TRUE)
  # `[[` is the same mistake spelled differently and gets the same answer.
  err2 <- tryCatch(Exp[["new"]](1), error = function(e) conditionMessage(e))
  expect_match(err2, "not an R6 generator", fixed = TRUE)
})

test_that("marking a constructor leaves it an ordinary function", {
  expect_true(is.function(Exp))
  expect_s3_class(Exp(1), "line_dist")
  expect_equal(Exp(2)$params$lambda, 2)
  # still usable where a function is expected
  ds <- lapply(c(1, 2), Exp)
  expect_equal(vapply(ds, function(d) d$params$lambda, numeric(1)), c(1, 2))
})

test_that("printing a constructor does not leak its marking", {
  out <- paste(utils::capture.output(print(Exp)), collapse = "\n")
  expect_false(grepl("line_ctor_name", out, fixed = TRUE))
  expect_false(grepl("line_dist_ctor", out, fixed = TRUE))
})

# THE ANTI-DRIFT CHECK. .DIST_CTORS is written out by hand, so a distribution
# added to distributions.R without being added to it would silently keep R's
# default `object of type 'closure' is not subsettable`. Re-derive the set from
# the namespace and require the two to agree.
test_that("every distribution constructor is marked", {
  ns <- asNamespace("linesolver")
  exported <- getNamespaceExports(ns)
  derived <- Filter(function(nm) {
    obj <- get(nm, envir = ns)
    if (!is.function(obj)) return(FALSE)
    body_txt <- paste(deparse(body(obj)), collapse = " ")
    grepl(".dist(", body_txt, fixed = TRUE) ||
      grepl(".dist_block(", body_txt, fixed = TRUE)
  }, exported)
  marked <- Filter(function(nm) inherits(get(nm, envir = ns), "line_dist_ctor"),
                   exported)
  expect_setequal(derived, marked)
  # A FLOOR, NOT A COUNT. expect_setequal() passes vacuously if both sides are
  # empty (a renamed .dist, say), so this only has to be high enough to prove
  # the derivation found something. Asserting the exact number instead would
  # make every new distribution a failing test.
  expect_gt(length(marked), 20L)
})
