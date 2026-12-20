# A Ctrl-C that arrives AFTER the engine has finished returns the completed
# result with a warning instead of raising line:interrupt (approved 2026-12-06).
#
# The engine polls the host's interrupt only after it emits a document and
# between the analyses of a comma list, so an interrupt envelope carries every
# document that was completed. These cases drive the R side of that rule with
# the envelope the ABI returns (line::cli::run sets error.id = line:interrupt,
# status 2, and keeps the collected documents), so they need no engine.

interrupt_envelope <- function(docs) {
  jsonlite::toJSON(list(
    abi = 1L, status = 2L,
    documents = as.list(docs),
    text = "", diagnostics = "",
    error = list(id = "line:interrupt",
                 message = "the run was interrupted by the host")),
    auto_unbox = TRUE)
}

avg_doc <- '{"arith":"double","method":"ssa","avg":{"Station":["Q"],"QLen":[1]}}'
sys_doc <- '{"arith":"double","method":"ssa","sys":{"Chain":["c1"],"SysRespT":[2]}}'

test_that("one analysis, one document: the interrupt came after the work", {
  res <- capi_parse_envelope(interrupt_envelope(avg_doc))
  argv <- c("-s", "ssa", "-a", "avg", "-o", "json")
  expect_true(interrupted_after_completion(argv, res))
  expect_warning(kept <- keep_completed_result(res),
                 class = "line_interrupt_after_completion")
  expect_identical(kept$status, 0L)
  expect_null(kept$error)
  expect_true(kept$interrupted)
  expect_identical(kept$documents[[1L]]$avg$QLen[[1L]], 1L)
})

test_that("a comma list stopped before its last analysis still raises", {
  res <- capi_parse_envelope(interrupt_envelope(avg_doc))
  argv <- c("-s", "ssa", "-a", "avg,sys", "-o", "json")
  expect_false(interrupted_after_completion(argv, res))
  cond <- tryCatch(capi_stop(res), condition = function(e) e)
  expect_s3_class(cond, "line:interrupt")
})

test_that("a comma list interrupted after its last document is complete", {
  res <- capi_parse_envelope(interrupt_envelope(c(avg_doc, sys_doc)))
  expect_true(interrupted_after_completion(
    c("-s", "ssa", "-a", "avg, sys", "-o", "json"), res))
  # `all` expands to avg and sys in the engine's analysis_list().
  expect_true(interrupted_after_completion(c("-a", "all", "-o", "json"), res))
  one <- capi_parse_envelope(interrupt_envelope(avg_doc))
  expect_false(interrupted_after_completion(c("-a", "all", "-o", "json"), one))
})

test_that("the last -a wins, as in the engine's parser", {
  expect_identical(requested_units(c("-a", "avg,sys", "-a", "avg")), 1L)
  expect_identical(requested_units(c("--analysis", "avg,sys,tran")), 3L)
  expect_identical(requested_units(c("--find-solver-all", "-o", "json")), 1L)
})

test_that("no document, or a different error, is never kept", {
  none <- capi_parse_envelope(interrupt_envelope(character(0)))
  expect_false(interrupted_after_completion(c("-a", "avg"), none))
  other <- capi_parse_envelope(jsonlite::toJSON(list(
    abi = 1L, status = 2L, documents = list(avg_doc), text = "",
    diagnostics = "", error = list(id = "line:unsupported", message = "no")),
    auto_unbox = TRUE))
  expect_false(interrupted_after_completion(c("-a", "avg"), other))
})
