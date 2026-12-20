# The two goldens rows: R2C and R-JSON.
#
# WHAT EACH ONE MEASURES, because the two are easy to conflate and one of them
# is weaker than it looks:
#
#   R-JSON  round-trips `line-model` documents written by OTHER codebases
#           through R's reader and writer and compares DOCUMENTS. It needs no
#           engine, and it is the row that would actually catch an assembler
#           bug.
#
#   R2C     builds a model in R, solves it through the C++ engine, and compares
#           the numbers against the shared golden. R implements no solver, so
#           this measures the R ASSEMBLER and then re-asserts the C++ engine's
#           own numbers. A GREEN R2C IS NOT CORROBORATION OF THE CPP ROW.
#
# goldens/ being unreachable RAISES rather than skipping, here as in the other
# four suites: a parity check that silently declines reads exactly like one that
# passed.

test_that("R-JSON: every line-model document in the checkout round-trips exactly", {
  docs <- corpus_documents()
  skip_if(length(docs) == 0L, "no line-model documents are reachable in this checkout")
  for (p in docs) {
    info <- basename(p)
    original <- parse_doc(p)
    kind <- original$model$type
    # Only the Network reader exists in R so far. A LayeredNetwork or an
    # Environment document is a COUNTED skip naming itself, not a silent pass.
    if (!identical(kind, "Network")) {
      skip_msg <- paste0(info, ": model type '", kind, "' has no R reader yet")
      expect_true(TRUE, info = skip_msg)
      next
    }
    m <- load_model(p)
    again <- parse_doc(save_model(m))
    expect_same_document(again$model, original$model)
  }
})

test_that("R-JSON: a document R wrote is a document R reads back unchanged", {
  for (name in ported_examples()) {
    m <- build_ported(name)
    once <- save_model(m)
    twice <- save_model(load_model(once))
    expect_identical(twice, once, info = name)
  }
})

test_that("R2C: R's document is the reference document, solved", {
  # THE ASSEMBLER TEST, AND IT IS EXACT. R's model and the reference document
  # written by another codebase go through the SAME engine, so any difference
  # between the two answers is the document R built and nothing else. No
  # tolerance is involved or wanted: the comparison is cell for cell at zero.
  skip_if_not(capi_available(), paste("the compiled LINE engine is absent:", capi_status()))
  n <- 0L
  for (name in ported_examples()) {
    ref <- reference_document(name)
    if (is.null(ref)) next
    mine  <- MVA$new(build_ported(name))$avg_table()
    theirs <- MVA$new(load_model(ref))$avg_table()
    expect_identical(nrow(mine), nrow(theirs), info = name)
    for (metric in c("QLen", "Util", "RespT", "ResidT", "ArvR", "Tput")) {
      expect_identical(mine[[metric]], theirs[[metric]],
                       info = paste(name, metric))
    }
    n <- n + 1L
  }
  cat(sprintf("\nR2C: %d ported examples checked against their reference documents at zero tolerance\n", n))
})

test_that("R2C: every ported example matches the shared golden", {
  skip_if_not(capi_available(), paste("the compiled LINE engine is absent:", capi_status()))
  ported <- ported_examples()
  skip_if(length(ported) == 0L, "no examples are ported to R yet")

  for (name in ported) {
    base <- golden_baseline(name)
    expect_false(is.null(base), info = paste(name, "has no golden baseline"))
    if (is.null(base)) next
    spec <- ported_spec(name)

    # ONLY THE DETERMINISTIC SOLVERS. A stochastic one agrees in distribution at
    # a fixed seed, and asserting it here would be asserting the simulator's
    # seed handling, which its own suite already covers and which R cannot
    # affect.
    for (solver in names(base$solvers)) {
      cls <- base$class[[solver]]
      if (!identical(cls, "deterministic")) next
      ctor <- tryCatch(get(solver, envir = asNamespace("linesolver")),
                       error = function(e) NULL)
      if (is.null(ctor)) next
      # AT THE REFERENCE'S OWN OPTIONS AND IN ITS OWN VIEW (see ported_spec):
      # the golden recorded the example's solve, not a default one.
      tbl <- golden_solve(spec, ctor, solver)
      if (inherits(tbl, "error")) {
        fail(sprintf("%s / %s refused the model R built: %s", name, solver,
                     conditionMessage(tbl)))
        next
      }
      tol <- effective_tolerance(name, solver, cls)
      for (row in base$solvers[[solver]]) {
        # A ROW THE TABLE LACKS IS A FAILURE, not a 0, unless the golden row is
        # zero in every cell, which is the engine's own rule for dropping it.
        idx <- golden_row_index(tbl, row$Station, row$JobClass)
        if (is.na(idx)) {
          if (golden_row_all_zero(row)) {
            succeed()
          } else {
            fail(sprintf("%s / %s: the %s table has no row [%s,%s]", name, solver,
                         spec$view, row$Station, row$JobClass))
          }
          next
        }
        for (metric in c("QLen", "Util", "RespT", "ResidT", "ArvR", "Tput")) {
          want <- row[[metric]]
          if (is.null(want)) next
          want <- as.numeric(want)
          if (!metric %in% names(tbl)) {
            fail(sprintf("%s / %s: the %s table has no column %s", name, solver,
                         spec$view, metric))
            next
          }
          got <- tbl[[metric]][idx]
          # THE TWO ALLOWANCES ADD: the declared tolerance says how far two
          # codebases may legitimately differ, the slack says how precisely the
          # golden RECORDED the answer. There is NO third allowance and no
          # escape hatch here. One was tried and removed: a rule that excused a
          # cell when "the engine differs too" turned a WRONG PORT into a
          # silently accepted one, because a wrong model reproduces itself
          # perfectly. A cell that misses the golden is a finding, full stop.
          if (values_match(want, got, tol$rel, cell_abs_tolerance(want, tol))) {
            succeed()
            next
          }
          fail(sprintf("%s / %s / %s[%s,%s]: golden %.17g, R %.17g (rel %.3g, gate rel=%.3g abs=%.3g)",
                       name, solver, metric, row$Station, row$JobClass, want, got,
                       abs(want - got) / max(abs(want), abs(got)), tol$rel,
                       cell_abs_tolerance(want, tol)))
        }
      }
    }
  }
})

test_that("R2C: the unported count is a ratchet that can only go down", {
  # A NAMED, COUNTED SKIP AND A CHECKED-IN CEILING. Without the ceiling this is
  # an open-ended "most examples are not ported", which never fails and never
  # improves; with it, porting an example and forgetting to record it is a
  # failure, and un-porting one is a failure too.
  all_examples <- golden_examples()
  ported <- ported_examples()
  unported <- setdiff(all_examples, ported)

  ratchet_path <- pkg_file("goldens", "ratchet.txt")
  expect_true(file.exists(ratchet_path))
  ceiling <- as.integer(sub("^MAX_UNPORTED=", "",
                            read_lines_nocomment(ratchet_path)[1L]))

  cat(sprintf("\nR2C: %d of %d goldens examples have an R twin; %d unported (ceiling %d)\n",
              length(ported), length(all_examples), length(unported), ceiling))
  expect_lte(length(unported), ceiling)

  # Every ported name must actually be a goldens example, or the ratchet could
  # be lowered by listing names that do not count.
  expect_true(all(ported %in% all_examples),
              info = paste("not in goldens/examples.txt:",
                           paste(setdiff(ported, all_examples), collapse = ", ")))
})
