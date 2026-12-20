# The golden harness of test-parity-static.R, checked WITHOUT the engine: how a
# golden row finds its row in a result table, when an absent row may pass, and
# that every twin's declared solver options and view are well formed. The R2C
# test itself needs the compiled engine; these do not, so a harness defect shows
# up even where the engine is absent.

meta0 <- list(method = "exact", arith = "double", iter = 1L)

test_that("a golden row is found by its two labels, in every view's columns", {
  avg <- new_avg_table(list(Station = c("Delay", "Queue1"), JobClass = c("C1", "C1"),
                            QLen = c(1, 2)), meta0)
  expect_identical(golden_row_index(avg, "Queue1", "C1"), 2L)
  node <- new_avg_table(list(Node = c("Cache", "Cache"), JobClass = c("HitClass", "MissClass"),
                             Tput = c(0.4, 0.6)), meta0)
  expect_identical(golden_row_index(node, "Cache", "MissClass"), 2L)
  chain <- new_avg_table(list(Station = c("Queue 0", "Queue 1"), Chain = c("Chain1", "Chain1"),
                              JobClasses = c("(Class1)", "(Class1)"), QLen = c(0.1, 0.2)), meta0)
  expect_identical(golden_row_index(chain, "Queue 1", "Chain1"), 2L)
})

test_that("a row the table lacks is NA, never a zero", {
  # The defect this replaces: tget() reads an absent pair as 0, so a CHAIN golden
  # row looked up in a per-class table "matched" every golden cell that was 0.
  avg <- new_avg_table(list(Station = "Queue 1", JobClass = "Class1", QLen = 1), meta0)
  expect_true(is.na(golden_row_index(avg, "Queue 1", "Chain1")))
  expect_true(is.na(golden_row_index(avg, "Source 1", "Class1")))
})

test_that("a golden key split at the wrong space is matched on its joined form", {
  # oqn_cs_routing's goldens read station `Source 1`, class `Class A` as
  # Station = 'Source 1 Class', JobClass = 'A' (compare._rejoin_split_labels).
  avg <- new_avg_table(list(Station = c("Source 1", "Queue 1"),
                            JobClass = c("Class A", "Class A"), Tput = c(1.8, 1.8)), meta0)
  expect_identical(golden_row_index(avg, "Source 1 Class", "A"), 1L)
  expect_identical(golden_row_index(avg, "Queue 1 Class", "A"), 2L)
  # Only when the joined form is UNIQUE in the table: two rows reading the same
  # line once joined identify nothing.
  amb <- new_avg_table(list(Station = c("A B", "A"), JobClass = c("C", "B C"),
                            QLen = c(1, 2)), meta0)
  expect_true(is.na(golden_row_index(amb, "A B C", "")))
})

test_that("only a golden row that is zero in every recorded cell may be absent", {
  expect_true(golden_row_all_zero(list(Station = "S", JobClass = "C", QLen = 0, Tput = 0)))
  expect_false(golden_row_all_zero(list(Station = "S", JobClass = "C", QLen = 0, Tput = 0.5)))
  expect_false(golden_row_all_zero(list(Station = "S", JobClass = "C", QLen = 0, ResidT = "NaN")))
  expect_false(golden_row_all_zero(list(Station = "S", JobClass = "C")))
})

test_that("every twin declares well-formed solver options and a known view", {
  for (name in ported_examples()) {
    spec <- ported_spec(name)
    expect_true(spec$view %in% names(GOLDEN_VIEWS), info = name)
    if (length(spec$options) == 0L) next
    base <- golden_baseline(name)
    expect_false(is.null(base), info = name)
    # An option block keyed by a solver the golden does not hold is a typo that
    # would silently leave the real solver at its defaults.
    expect_true(all(names(spec$options) %in% names(base$solvers)),
                info = paste(name, "declares options for",
                             paste(setdiff(names(spec$options), names(base$solvers)),
                                   collapse = ", ")))
    for (s in names(spec$options)) {
      expect_true(is.list(spec$options[[s]]) && !is.null(names(spec$options[[s]])),
                  info = paste(name, s))
    }
  }
})

test_that("the twins that need options or a view declare them", {
  # The fourteen twins whose goldens were recorded with solver options or read
  # from a chain, node or cache table: without the declaration they cannot
  # match, which is why they were held out of the tree until 2026-12-12.
  want <- list(
    oqn_cs_routing = list(view = "avg", opt = "CTMC"),
    cqn_repairmen_multi = list(view = "avg", opt = "MVA"),
    mqn_multiserver_ps = list(view = "avg", opt = c("CTMC", "MVA")),
    cqn_multichain_cs = list(view = "chain", opt = character(0)),
    cs_implicit = list(view = "chain", opt = character(0)),
    cache_replc_rr = list(view = "node", opt = "FLD"),
    retrieval_simple = list(view = "cache", opt = character(0)))
  for (name in names(want)) {
    spec <- ported_spec(name)
    expect_identical(spec$view, want[[name]]$view, info = name)
    expect_setequal(as.character(names(spec$options)), want[[name]]$opt)
  }
  expect_identical(ported_spec("cqn_repairmen_multi")$options$MVA$multiserver, "softmin")
  expect_identical(ported_spec("oqn_cs_routing")$options$CTMC$cutoff, "1,1,0;3,3,0;0,0,3")
})
