# Engine ACCEPTANCE: every model this package builds must be accepted by the
# LINE engine. network_reader.h refuses by name, so an assembler bug surfaces
# as a named refusal rather than as a wrong number.
#
# Skips BY NAME when the engine is absent, so an unbuilt tree produces named
# skips and never looks like a pass.

line_cli <- function() {
  cand <- c(Sys.getenv("LINE_CLI_BINARY"))
  r <- line_dev_root()
  if (!is.null(r)) cand <- c(cand, file.path(r, "common", "line-cli"))
  cand <- Filter(function(p) nzchar(p) && file.exists(p), cand)
  if (!length(cand))
    skip("common/line-cli is not built; set LINE_CLI_BINARY or build it")
  cand[[1]]
}

solve_avg <- function(model, solver = "mva") {
  cli <- line_cli()
  f <- tempfile(fileext = ".json"); on.exit(unlink(f))
  save_model(model, f)
  out <- suppressWarnings(system2(cli,
    c("-f", shQuote(f), "-s", solver, "-a", "avg", "-o", "json"),
    stdout = TRUE, stderr = FALSE))
  # The engine prints a solver banner before the JSON; the last line is the
  # document. (The C ABI removes the need for this by capturing at the emit
  # sites, which is exactly why it exists.)
  jsonlite::fromJSON(tail(out, 1), simplifyVector = TRUE)$avg
}

test_that("the engine solves an R-built M/M/1 to the analytical answer", {
  a <- solve_avg(mm1())
  i <- which(a$Station == "Queue")
  # lambda = 1, mu = 2: rho = 1/2, QLen = rho/(1-rho) = 1, RespT = 1/(mu-lambda) = 1
  expect_equal(a$QLen[i], 1, tolerance = 1e-9)
  expect_equal(a$RespT[i], 1, tolerance = 1e-9)
  expect_equal(a$Util[i], 0.5, tolerance = 1e-9)
  expect_equal(a$Tput[i], 1, tolerance = 1e-9)
})

test_that("three solvers agree on an R-built closed multiserver model", {
  m <- Network$new("MRP")
  d <- Delay$new(m, "WorkingState")
  q <- Queue$new(m, "RepairQueue", SchedStrategy$FCFS)
  q$set_number_of_servers(2)
  cc <- ClosedClass$new(m, "Machines", 3, d)
  d$set_service(cc, Exp(0.5)); q$set_service(cc, Exp(4.0))
  m$link(serial_routing(d, q))

  ref <- solve_avg(m, "ctmc")          # exact
  expect_equal(sum(ref$QLen), 3, tolerance = 1e-9)   # population is conserved
  for (s in c("mva", "nc"))
    expect_equal(solve_avg(m, s)$QLen, ref$QLen, tolerance = 1e-6)
})

# line_version() carries the class "line_version" in BOTH arms, so print() says
# what the build is instead of dumping a nested list, and an engine-less install
# says why it has no engine rather than printing NULL fields.
test_that("line_version prints the package, the engine and its features", {
  v <- line_version()
  expect_s3_class(v, "line_version")
  out <- capture.output(res <- print(v))
  expect_identical(res, v)
  expect_identical(out[[1]], paste0("linesolver ", v$package))
  if (!isTRUE(v$available)) {
    expect_match(out[[2]], "^engine: +absent \\(")
    skip("the engine is not built into this installation")
  }
  expect_match(out[[2]], paste0("^engine: +", v$cli, " \\(ABI ", v$abi, "\\)$"))
  f <- unlist(v$features)
  expect_true(length(f) > 0)
  expect_length(grep("^features: ", out), 1)
  for (nm in names(f)) expect_match(out[grep("^features: ", out)], paste0(nm, "="), fixed = TRUE)
})

test_that("an engine-less line_version prints why it has no engine", {
  v <- structure(list(package = "9.9.9", available = FALSE, why = "built without the LINE engine"),
                 class = "line_version")
  out <- capture.output(print(v))
  expect_identical(out, c("linesolver 9.9.9", "engine:    absent (built without the LINE engine)"))
})
