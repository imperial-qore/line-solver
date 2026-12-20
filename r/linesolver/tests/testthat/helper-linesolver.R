# Where the shared cross-codebase data lives. RESOLUTION ORDER MIRRORS THE
# OTHER FOUR SUITES (python/tests/parity/goldens.py and its twins), and like
# them this RAISES rather than skipping: a parity check that silently declines
# reads exactly like a parity check that passed. goldens/ itself lives in
# line-test.git since 2026-09-12; see goldens_root().
line_dev_root <- function() {
  for (p in c(Sys.getenv("LINE_DEV"),
              normalizePath("../../../..", mustWork = FALSE),
              normalizePath("../../..", mustWork = FALSE))) {
    if (nzchar(p) && file.exists(file.path(p, "doc", "line-model.schema.json")))
      return(p)
  }
  NULL
}

schema_path <- function() {
  r <- line_dev_root()
  if (is.null(r)) skip("the LINE checkout is not reachable; set LINE_DEV")
  file.path(r, "doc", "line-model.schema.json")
}

# Compare two parsed documents for EQUALITY OF VALUES, with key order
# normalised and zero numeric tolerance.
#
# Not identical(): R's storage type is not a property of the document. A writer
# that emits 2.0 and one that emits 2 produce the same JSON number, and
# jsonlite reads the first as double and the second as integer. Comparing
# storage would fail a round-trip that is in fact exact.
canon <- function(x) {
  if (is.list(x)) {
    x <- lapply(x, canon)
    if (!is.null(names(x))) x <- x[order(names(x))]
    return(x)
  }
  if (is.numeric(x)) return(as.numeric(x))
  x
}

expect_same_document <- function(a, b) {
  testthat::expect_true(isTRUE(all.equal(canon(a), canon(b), tolerance = 0)))
}

parse_doc <- function(txt_or_path) {
  txt <- if (length(txt_or_path) == 1L && file.exists(txt_or_path))
    paste(readLines(txt_or_path, warn = FALSE), collapse = "\n") else txt_or_path
  jsonlite::fromJSON(txt, simplifyVector = FALSE)
}

mm1 <- function() {
  m <- Network$new("M/M/1")
  s <- Source$new(m, "Source")
  q <- Queue$new(m, "Queue", SchedStrategy$FCFS)
  k <- Sink$new(m, "Sink")
  c1 <- OpenClass$new(m, "Class1")
  s$set_arrival(c1, Exp(1))
  q$set_service(c1, Exp(2))
  m$link(serial_routing(s, q, k))
  m
}

# The goldens tree. RAISES when unreachable, for the reason above.
goldens_root <- function() {
  g <- Sys.getenv("LINE_GOLDENS")
  if (nzchar(g) && dir.exists(g)) return(g)
  t <- Sys.getenv("LINE_TEST_DIR")
  r <- line_dev_root()
  if (!nzchar(t) && is.null(r)) {
    stop("goldens/ is unreachable and this is a parity check: set LINE_GOLDENS ",
         "or LINE_TEST_DIR. A parity check that skips reads exactly like one that passed.",
         call. = FALSE)
  }
  # goldens/ moved to line-test.git on 2026-09-12: look there ($LINE_TEST_DIR,
  # then the sibling of the MAIN checkout, then the sibling of this one) before
  # the in-tree path older checkouts carry. The main checkout comes from git's
  # common dir, as in jar/run-tests.sh, so a git worktree finds the same sibling.
  main_parent <- NULL
  if (!is.null(r)) {
    common <- tryCatch(suppressWarnings(system2(
      "git", c("-C", shQuote(r), "rev-parse", "--path-format=absolute", "--git-common-dir"),
      stdout = TRUE, stderr = FALSE)), error = function(e) character(0))
    if (length(common) == 1L && nzchar(common)) main_parent <- dirname(dirname(common))
  }
  cand <- c(if (nzchar(t)) file.path(t, "goldens"),
            if (!is.null(main_parent)) file.path(main_parent, "line-test.git", "goldens"),
            if (!is.null(r)) file.path(dirname(r), "line-test.git", "goldens"),
            if (!is.null(r)) file.path(r, "goldens"))
  for (p in cand) if (dir.exists(p)) return(normalizePath(p))
  stop("goldens/ is unreachable (tried ", paste(cand, collapse = ", "),
       "): set LINE_GOLDENS or LINE_TEST_DIR.", call. = FALSE)
}

read_lines_nocomment <- function(path) {
  ls <- readLines(path, warn = FALSE)
  ls <- trimws(ls)
  ls[nzchar(ls) & !startsWith(ls, "#")]
}

golden_examples <- function() read_lines_nocomment(file.path(goldens_root(), "examples.txt"))

golden_baseline <- function(name) {
  p <- file.path(goldens_root(), "baselines", paste0(name, ".json"))
  if (!file.exists(p)) return(NULL)
  jsonlite::fromJSON(p, simplifyVector = FALSE)
}

# The tolerance for one (example, solver) pair, from the shared policy. R does
# not carry its own numbers and must not invent a tolerance: every other
# consumer reads this same file.
golden_tolerance <- function(example) {
  p <- file.path(goldens_root(), "test_tolerances.json")
  if (!file.exists(p)) return(1e-6)
  tol <- jsonlite::fromJSON(p, simplifyVector = FALSE)
  v <- tol[[example]]
  if (is.null(v)) 1e-6 else as.numeric(v)
}

pkg_file <- function(...) {
  # Works both under pkgload::load_all (inst/ is not yet installed) and against
  # an installed package.
  p <- system.file(..., package = "linesolver")
  if (nzchar(p)) return(p)
  file.path("..", "..", "inst", ...)
}

ported_examples <- function() {
  p <- pkg_file("goldens", "ported.txt")
  if (!file.exists(p)) return(character(0))
  read_lines_nocomment(p)
}

# Run one ported example script and return the model it built.
build_ported <- function(name) ported_spec(name)$model

# Run one ported example script and return everything it declares: the `model`,
# and, when the reference example solves with options or reads a table other
# than getAvgTable, the two things a twin then spells out beside it:
#
#   solver_options  a list keyed by the GOLDEN's solver name ("CTMC", "MVA",
#                   ...), each entry the R solver options the reference passed
#                   (`list(CTMC = list(cutoff = 3))`). A golden is recorded with
#                   the example's own options, so solving at the defaults asks a
#                   different question: oqn_cs_routing's CTMC is enumerated at a
#                   per-(station,class) cutoff matrix, cqn_repairmen_multi's MVA
#                   row is the softmin multiserver rule.
#   golden_view     the table the reference prints and the golden holds: "avg"
#                   (getAvgTable, the default), "chain" (getAvgChainTable) or
#                   "node" (getAvgNodeTable) or "cache" (getAvgCacheTable,
#                   one row per Cache node and read class).
#
# Both are DATA OF THE EXAMPLE, copied from the reference script, and not a
# harness knob: a twin that set an option the reference does not would be
# scoring a different model against the golden.
ported_spec <- function(name) {
  p <- pkg_file("examples", paste0(name, ".R"))
  if (!file.exists(p)) {
    stop("the ported list names '", name, "' but inst/examples/", name,
         ".R does not exist", call. = FALSE)
  }
  env <- new.env(parent = globalenv())
  source(p, local = env)
  opt <- if (exists("solver_options", envir = env, inherits = FALSE))
    get("solver_options", envir = env) else list()
  view <- if (exists("golden_view", envir = env, inherits = FALSE))
    get("golden_view", envir = env) else "avg"
  if (!is.list(opt) || (length(opt) > 0L && is.null(names(opt)))) {
    stop(name, ": solver_options must be a list keyed by solver name", call. = FALSE)
  }
  if (!(is.character(view) && length(view) == 1L && view %in% names(GOLDEN_VIEWS))) {
    stop(name, ": golden_view must be one of ",
         paste(names(GOLDEN_VIEWS), collapse = ", "), call. = FALSE)
  }
  list(model = get("model", envir = env), options = opt, view = view)
}

# The table each golden view is read from.
GOLDEN_VIEWS <- list(avg = "avg_table", chain = "avg_chain_table",
                     node = "avg_node_table", cache = "get_cache_avg_table")

# Solve one example with one golden solver, at the reference's own options and
# in the reference's own view. Returns the table or the error.
golden_solve <- function(spec, ctor, solver) {
  opts <- spec$options[[solver]]
  if (is.null(opts)) opts <- list()
  tryCatch({
    s <- do.call(ctor$new, c(list(spec$model), opts))
    s[[GOLDEN_VIEWS[[spec$view]]]]()
  }, error = function(e) e)
}

# THE ROW OF A RESULT TABLE A GOLDEN ROW NAMES, or NA. Not `tget`, whose
# documented contract is to read an absent pair as 0: in a parity check that
# turned every golden row the table could not have (a CHAIN row looked up in a
# per-class table, a cache row in a station table) into a comparison against 0,
# which passes wherever the golden is 0 and reads as coverage it is not.
#
# The two label columns are whichever the view has (Station or Node, then
# JobClass or Chain). A golden key whose labels were split at the wrong space
# when it was read off a printed table (`Station='Source 1 Class',
# JobClass='A'` for station `Source 1`, class `Class A`, in oqn_cs_routing) is
# matched on the joined form, exactly as compare._rejoin_split_labels does on the
# python side: only when that joined form is unique in the table.
golden_row_index <- function(tbl, station, jobclass) {
  k1 <- intersect(c("Station", "Node"), names(tbl))[1L]
  k2 <- intersect(c("JobClass", "Chain"), names(tbl))[1L]
  if (is.na(k1) || is.na(k2)) {
    stop("a result table without two label columns: ",
         paste(names(tbl), collapse = ", "), call. = FALSE)
  }
  hit <- which(tbl[[k1]] == station & tbl[[k2]] == jobclass)
  if (length(hit) == 0L) {
    joined <- trimws(paste(tbl[[k1]], tbl[[k2]]))
    hit <- which(joined == trimws(paste(station, jobclass)))
    if (length(hit) > 1L) hit <- integer(0)
  }
  if (length(hit) > 1L) {
    stop(sprintf("the table carries the row [%s,%s] %d times", station, jobclass,
                 length(hit)), call. = FALSE)
  }
  if (length(hit) == 0L) NA_integer_ else hit
}

# The C++ engine DROPS a row whose six metrics are all exactly zero
# (emit_avg_table_named), so a golden row that is zero in every cell it records
# is legitimately absent. Any other absent row is a failure: the table does not
# carry what the golden claims, and reading it as 0 would hide that.
golden_row_all_zero <- function(row) {
  vals <- unlist(lapply(c("QLen", "Util", "RespT", "ResidT", "ArvR", "Tput"),
                        function(m) if (is.null(row[[m]])) NULL else as.numeric(row[[m]])))
  length(vals) > 0L && all(!is.na(vals) & vals == 0)
}

# Every line-model document this checkout carries, for the document round-trip.
corpus_documents <- function() {
  r <- line_dev_root()
  if (is.null(r)) return(character(0))
  # doc/latex/exdata holds the model of every manual example as each codebase
  # saved it (~565 documents, MATLAB and python spellings both), which is the
  # widest set of shapes a reader meets in practice. About 40 s in all. Its
  # *.meta.json files are run records beside each model (script, status,
  # elapsed; their "model" is the model's FILE NAME), not documents.
  cands <- c(file.path(r, "example.json"), file.path(r, "example_lqn.json"),
             list.files(file.path(r, "ldes"), pattern = "\\.json$", full.names = TRUE),
             list.files(file.path(r, "doc", "latex", "exdata"), pattern = "\\.json$",
                        full.names = TRUE, recursive = TRUE))
  cands <- cands[!grepl("\\.meta\\.json$", cands)]
  cands[file.exists(cands)]
}

# A THIN PORT OF THE SHARED TOLERANCE POLICY, which is what every other
# consumer carries too (goldens/README.md). R does not get to invent a
# tolerance: the policy is data in goldens/tolerance_policy.json precisely so
# that five suites read one file instead of five copies that drift.
tolerance_policy <- function() {
  if (is.null(the_test$policy)) {
    the_test$policy <- jsonlite::fromJSON(
      file.path(goldens_root(), "tolerance_policy.json"), simplifyVector = FALSE)
  }
  the_test$policy
}
the_test <- new.env(parent = emptyenv())

solver_family <- function(solver) sub(":.*$", "", solver)

# An override is matched on the EXACT key, a swept FAMILY:method included, while
# the class falls back to the family. The asymmetry is deliberate and is
# documented in python/tests/parity/tolerance.py: a class says what KIND of
# solver this is, an override is a measurement of one arm.
tolerance_for <- function(example, solver, solver_class) {
  p <- tolerance_policy()
  for (ov in p$overrides) {
    if (identical(ov$example, example) && identical(ov$solver, solver)) {
      return(list(rel = ov$rel, abs = ov$abs))
    }
  }
  cls <- if (identical(solver_class, "stochastic") ||
             solver_family(solver) %in% unlist(p$stochasticSolvers))
    "stochastic" else "deterministic"
  d <- p$classes[[cls]]
  list(rel = d$rel, abs = d$abs)
}

effective_tolerance <- function(example, solver, solver_class) {
  t <- tolerance_for(example, solver, solver_class)
  extra <- golden_tolerance_raw(example)
  if (!is.null(extra) && extra > 0) {
    extra <- extra * (1 + 1e-9) + 1e-12
    t$abs <- if (is.null(t$abs)) extra else max(t$abs, extra)
  }
  t
}

golden_tolerance_raw <- function(example) {
  if (is.null(the_test$tol)) {
    the_test$tol <- jsonlite::fromJSON(
      file.path(goldens_root(), "test_tolerances.json"), simplifyVector = FALSE)
  }
  v <- the_test$tol[[example]]
  if (is.null(v)) NULL else as.numeric(v)
}

# The comparator, cell for cell. An exact port of values_match: NaN on either
# side is a skip, the absolute test wins outright when it applies, and below the
# near-zero threshold the relative test is replaced by the absolute one.
values_match <- function(expected, actual, rel, abs_tol) {
  if (is.na(expected) || is.na(actual)) return(TRUE)
  if (expected == actual) return(TRUE)
  d <- abs(expected - actual)
  if (!is.null(abs_tol) && d <= abs_tol) return(TRUE)
  denom <- max(abs(expected), abs(actual))
  nz <- tolerance_policy()$nearZero
  if (denom < nz$threshold) return(d <= nz$abs)
  !is.null(rel) && (d / denom) <= rel
}

# The reference document for a ported example: the same model, written by
# another codebase. Comparing R's solve against THIS document's solve is the
# assembler test, and it is exact -- both go through the same engine, so any
# difference is the document R built.
# ONLY WHERE THE FIXTURE REALLY IS THE EXAMPLE'S MODEL. `ldes/mm1_tandem.json`
# looks like `test_gallery_mm1_tandem` and is not: the fixture has service rate
# 10 and the gallery example has service MEAN 0.9, so their answers differ by
# 99%, not by a rounding. It is deliberately absent from this table -- a wrong
# reference here would turn a wrong port into a silently "verified" one.
REFERENCE_DOCUMENTS <- list(
  test_gallery_mm1                   = "ldes/mm1.json",
  test_gallery_mm1_ps                = "ldes/mm1_ps.json",
  test_gallery_mm1_multiclass        = "ldes/mm1_multiclass.json",
  test_gallery_mm1_ps_multiclass     = "ldes/mm1_ps_multiclass.json",
  test_gallery_mm1_tandem_multiclass = "ldes/mm1_tandem_multiclass.json"
)

reference_document <- function(name) {
  rel <- REFERENCE_DOCUMENTS[[name]]
  if (is.null(rel)) return(NULL)
  r <- line_dev_root()
  if (is.null(r)) return(NULL)
  p <- file.path(r, rel)
  if (file.exists(p)) p else NULL
}

# HALF A UNIT IN THE LAST DIGIT THE GOLDEN ACTUALLY CARRIES.
#
# A port of compare.golden_slack, and it is not optional: a golden is written
# from a PRINTED table at five significant digits, so `cqn_repairmen` records
# 2.222 where the value is 2.2220273. No engine can match that at a 1e-6
# relative gate, and the gate is not what is wrong -- the golden is simply known
# to 5e-5 and not to its last bit.
#
# The unit comes from the value's MAGNITUDE, not from how many digits it happens
# to show: a golden written 1.0 came from a printer that would have shown
# 1.0004, so it is known to 5e-5. A golden carrying MORE than five digits is
# honoured at its own precision. An exact zero gets nothing, because 0.0 is what
# a printer shows for a cell that really is zero and a half-unit there would
# absorb a genuine 0.04.
GOLDEN_SIGFIGS <- 5L

golden_sigfigs <- function(v) {
  if (v == 0 || is.na(v) || is.infinite(v)) return(GOLDEN_SIGFIGS)
  for (k in 1:17) if (as.numeric(sprintf("%.*g", k, v)) == v) return(k)
  17L
}

golden_slack <- function(expected) {
  if (expected == 0 || is.na(expected) || is.infinite(expected)) return(0)
  digits <- max(GOLDEN_SIGFIGS, golden_sigfigs(expected))
  exponent <- floor(log10(abs(expected)))
  0.5 * 10^(exponent - digits + 1)
}

# THE TWO ALLOWANCES ADD, they are not maxed. The declared tolerance says how
# far two codebases may legitimately differ; the slack says how precisely the
# golden recorded the answer. Taking the larger loses the knife edge a generated
# per-example tolerance sits on.
cell_abs_tolerance <- function(expected, tol) {
  golden_slack(expected) + (if (is.null(tol$abs)) 0 else tol$abs)
}
