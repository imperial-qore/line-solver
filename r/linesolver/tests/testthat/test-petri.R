# Petri-net places and transitions, token and FLUID (FSPN). Pure document
# tests: no engine is needed to build, write and read these models.

# A closed two-place SPN with one fluid place P_f fed by T1 and drained by T2.
fspn <- function() {
  m <- Network$new("fspn")
  p1 <- Place$new(m, "P1"); p2 <- Place$new(m, "P2")
  pf <- Place$new(m, "Pf")
  t1 <- Transition$new(m, "T1"); t2 <- Transition$new(m, "T2")
  c1 <- ClosedClass$new(m, "C", 2, p1)
  p1$set_initial_state(2); p2$set_initial_state(0)
  pf$set_fluid(); pf$set_fluid_capacity(5); pf$set_fluid_level(1.5)
  a <- t1$add_mode("Fill")
  t1$set_distribution(a, Exp(2))
  t1$set_timing_strategy(a, TimingStrategy$TIMED)
  t1$set_enabling_conditions(a, c1, p1, 1)
  t1$set_firing_outcome(a, c1, p2, 1)
  t1$set_fluid_rate(a, pf, 0.5)
  t1$set_fluid_guard(a, pf, "<=", 4)
  b <- t2$add_mode("Drain")
  t2$set_distribution(b, Exp(1))
  t2$set_timing_strategy(b, TimingStrategy$TIMED)
  t2$set_number_of_servers(b, Inf)
  t2$set_enabling_conditions(b, c1, p2, 1)
  t2$set_firing_outcome(b, c1, p1, 1)
  t2$set_fluid_rate(b, pf, -0.25)
  t2$set_fluid_impulse(b, pf, -1)
  t2$set_fluid_rate_dependence(b, pf, list(levels = c(0, 5), values = c(0, 1)))
  P <- RoutingMatrix$new(m)
  P$set(c1, c1, p1, t1, 1); P$set(c1, c1, t1, p2, 1)
  P$set(c1, c1, p2, t2, 1); P$set(c1, c1, t2, p1, 1)
  m$link(P)
  m
}

node_of <- function(doc, nm)
  Filter(function(n) identical(n$name, nm), doc$model$nodes)[[1]]

test_that("a fluid place writes fluid, fluidCapacity and fluidLevel", {
  doc <- parse_doc(save_model(fspn(), pretty = FALSE))
  pf <- node_of(doc, "Pf")
  expect_true(isTRUE(pf$fluid))
  expect_identical(pf$fluidCapacity, 5L)
  expect_identical(pf$fluidLevel, 1.5)
  # A token place carries none of the three.
  p1 <- node_of(doc, "P1")
  expect_null(p1$fluid); expect_null(p1$fluidCapacity); expect_null(p1$fluidLevel)
  expect_equal(unlist(p1$initialState), 2)
})

test_that("an unbounded fluid place omits fluidCapacity", {
  m <- fspn(); pf <- m$get_node("Pf")
  pf$set_fluid_capacity(Inf)
  expect_null(node_of(parse_doc(save_model(m, pretty = FALSE)), "Pf")$fluidCapacity)
  pf$set_fluid(FALSE)
  pfj <- node_of(parse_doc(save_model(m, pretty = FALSE)), "Pf")
  expect_null(pfj$fluid); expect_null(pfj$fluidLevel)
})

test_that("a mode writes its fluid arcs as arrays naming the place", {
  doc <- parse_doc(save_model(fspn(), pretty = FALSE))
  fill <- node_of(doc, "T1")$modes[[1]]
  expect_identical(fill$name, "Fill")
  expect_identical(fill$fluidRates, list(list(node = "Pf", rate = 0.5)))
  expect_identical(fill$fluidGuards, list(list(node = "Pf", op = "<=", threshold = 4L)))
  expect_identical(fill$enablingConditions,
                   list(list(node = "P1", class = "C", count = 1L)))
  drain <- node_of(doc, "T2")$modes[[1]]
  expect_identical(drain$numServers, "Infinity")
  expect_identical(drain$fluidImpulses, list(list(node = "Pf", delta = -1L)))
  dep <- drain$fluidRateDependence[[1]]
  expect_identical(dep$node, "Pf")
  expect_equal(unlist(dep$levels), c(0, 5))
  expect_equal(unlist(dep$values), c(0, 1))
})

test_that("setting a fluid arc again replaces it, and the neutral value removes it", {
  m <- fspn(); t1 <- m$get_node("T1"); pf <- m$get_node("Pf")
  t1$set_fluid_rate("Fill", pf, 2)
  t1$set_fluid_guard(1, "Pf", ">=", 1)
  fill <- node_of(parse_doc(save_model(m, pretty = FALSE)), "T1")$modes[[1]]
  expect_identical(fill$fluidRates, list(list(node = "Pf", rate = 2L)))
  expect_identical(fill$fluidGuards, list(list(node = "Pf", op = ">=", threshold = 1L)))
  t1$set_fluid_rate("Fill", pf, 0)
  t1$set_fluid_guard("Fill", pf, NULL)
  fill <- node_of(parse_doc(save_model(m, pretty = FALSE)), "T1")$modes[[1]]
  expect_null(fill$fluidRates); expect_null(fill$fluidGuards)
})

test_that("a function-valued rate dependence is tabulated on 201 levels over the capacity", {
  m <- fspn(); t2 <- m$get_node("T2")
  t2$set_fluid_rate_dependence("Drain", "Pf", function(x) x / 5)
  dep <- node_of(parse_doc(save_model(m, pretty = FALSE)), "T2")$modes[[1]]$fluidRateDependence[[1]]
  lv <- unlist(dep$levels); vv <- unlist(dep$values)
  expect_length(lv, 201L)
  expect_identical(lv[1], 0); expect_identical(lv[201], 5)
  expect_equal(vv, lv / 5, tolerance = 0)
})

test_that("an unbounded place tabulates over max(10, 10*max(1, level, |guards|))", {
  m <- fspn(); pf <- m$get_node("Pf"); t2 <- m$get_node("T2")
  pf$set_fluid_capacity(NULL)
  t2$set_fluid_rate_dependence("Drain", pf, function(x) 1)
  top <- function() {
    dep <- node_of(parse_doc(save_model(m, pretty = FALSE)), "T2")$modes[[1]]$fluidRateDependence[[1]]
    as.numeric(utils::tail(unlist(dep$levels), 1))
  }
  expect_identical(top(), 40)          # the guard <= 4 on T1 dominates level 1.5
  m$get_node("T1")$set_fluid_guard("Fill", pf, NULL)
  expect_identical(top(), 15)          # now the initial level 1.5
  pf$set_fluid_level(0.2)
  expect_identical(top(), 10)          # the floor
})

test_that("a rate dependence that does not return a number is refused at save", {
  m <- fspn()
  m$get_node("T2")$set_fluid_rate_dependence("Drain", "Pf", function(x) "high")
  expect_error(save_model(m), "must return one number per level")
})

test_that("references the model cannot resolve are refused by name", {
  m <- fspn(); t1 <- m$get_node("T1")
  expect_error(t1$set_fluid_rate("Nope", "Pf", 1), "no mode named 'Nope'")
  expect_error(t1$set_fluid_rate(3, "Pf", 1), "out of range")
  expect_error(t1$set_fluid_rate("Fill", "Px", 1), "is not in model")
  expect_error(t1$set_fluid_rate("Fill", "T2", 1), "fluid arc must name a Place")
  expect_error(t1$set_fluid_guard("Fill", "Pf", ">", 1), "must be")
  expect_error(t1$set_fluid_rate_dependence("Fill", "Pf", 3), "is a function")
  expect_error(t1$set_fluid_rate_dependence("Fill", "Pf", list(levels = 0:2, values = 1)),
               "as many")
  expect_error(t1$add_mode("Fill"), "already exists")
})

test_that("an FSPN round-trips through its own document", {
  once <- save_model(fspn(), pretty = FALSE)
  back <- load_model(once)
  expect_true(isTRUE(back$get_node("Pf")$spec$fluid))
  expect_identical(back$get_node("T2")$get_modes(), "Drain")
  expect_same_document(parse_doc(once), parse_doc(save_model(back, pretty = FALSE)))
})

test_that("a tabulated function re-emits the same grid after a round trip", {
  m <- fspn()
  m$get_node("T2")$set_fluid_rate_dependence("Drain", "Pf", function(x) exp(-x))
  once <- save_model(m, pretty = FALSE)
  expect_same_document(parse_doc(once),
                       parse_doc(save_model(load_model(once), pretty = FALSE)))
})

test_that("the SPN documents in the checkout round-trip through R unchanged", {
  r <- line_dev_root()
  if (is.null(r)) skip("the LINE checkout is not reachable; set LINE_DEV")
  files <- list.files(file.path(r, "doc", "latex", "exdata", "basic"),
                      pattern = "^spn_[^.]*\\.json$", full.names = TRUE)
  if (!length(files)) skip("no SPN documents in this checkout")
  for (f in files) {
    orig <- parse_doc(f)
    back <- parse_doc(save_model(load_model(f), pretty = FALSE))
    expect_same_document(orig, back)
  }
})

# Case G of the FSPN marking-dependent rates: three on-off sources, the On flow
# scaled by min(1, 2/k) with k the tokens on On (the input place of Toff).
onoff_flowdep <- function() {
  m <- Network$new("G")
  poff <- Place$new(m, "Off"); pon <- Place$new(m, "On")
  buf <- Place$new(m, "Buf1"); buf$set_fluid(); buf$set_fluid_capacity(3)
  ton <- Transition$new(m, "Ton"); toff <- Transition$new(m, "Toff")
  jc <- ClosedClass$new(m, "Source", 3, poff)
  m1 <- ton$add_mode("switchOn"); ton$set_distribution(m1, Exp(1))
  ton$set_enabling_conditions(m1, jc, poff, 1); ton$set_firing_outcome(m1, jc, pon, 1)
  m2 <- toff$add_mode("switchOff"); toff$set_distribution(m2, Exp(2))
  toff$set_enabling_conditions(m2, jc, pon, 1); toff$set_firing_outcome(m2, jc, poff, 1)
  ton$set_number_of_servers(m1, Inf); toff$set_number_of_servers(m2, Inf)
  ton$set_fluid_rate(m1, buf, -2 / 3); toff$set_fluid_rate(m2, buf, 1.5 - 2 / 3)
  toff$set_fluid_flow_dependence(m2, buf, function(M) min(1, 2 / max(M["On", "Source"], 1)))
  P <- RoutingMatrix$new(m)
  P$set(jc, jc, poff, ton, 1); P$set(jc, jc, ton, pon, 1)
  P$set(jc, jc, pon, toff, 1); P$set(jc, jc, toff, poff, 1)
  m$link(P)
  poff$set_initial_state(3); pon$set_initial_state(0)
  m
}

test_that("a fluid flow dependence is tabulated over its read places and round-trips", {
  m <- onoff_flowdep()
  once <- save_model(m, pretty = FALSE)
  fd <- node_of(parse_doc(once), "Toff")$modes[[1]]$fluidFlowDependence
  expect_length(fd, 1L)
  fd <- fd[[1]]
  expect_identical(fd$node, "Buf1")
  expect_identical(unlist(fd$read), "On")
  expect_identical(fd$slots, list(list(node = "On", class = "Source")))
  expect_identical(as.numeric(unlist(fd$cutoffs)), 3)
  scl <- vapply(fd$scaling, as.numeric, numeric(1))
  expect_identical(sort(names(scl)), c("0", "1", "2", "3"))
  expect_equal(unname(scl[c("0", "1", "2", "3")]), c(1, 1, 1, 2 / 3), tolerance = 1e-15)
  expect_same_document(parse_doc(once), parse_doc(save_model(load_model(once), pretty = FALSE)))
})

test_that("an explicit read set is written in node order, and NULL removes the dependence", {
  m <- onoff_flowdep(); toff <- m$get_node("Toff")
  toff$set_fluid_flow_dependence("switchOff", "Buf1", function(M) 1 + M["Off", "Source"],
                                 read = list("On", m$get_node("Off")))
  fd <- node_of(parse_doc(save_model(m, pretty = FALSE)), "Toff")$modes[[1]]$fluidFlowDependence[[1]]
  expect_identical(unlist(fd$read), c("Off", "On"))
  expect_identical(as.numeric(unlist(fd$cutoffs)), c(3, 3))
  expect_identical(as.numeric(fd$scaling[["2,0"]]), 3)   # slot 0 (Off) fastest-varying
  toff$set_fluid_flow_dependence("switchOff", "Buf1", NULL)
  expect_null(node_of(parse_doc(save_model(m, pretty = FALSE)), "Toff")$modes[[1]]$fluidFlowDependence)
  expect_error(toff$set_fluid_flow_dependence("switchOff", "Buf1", function(M) 1, read = "Ton"),
               "must be Place nodes")
  expect_error(toff$set_fluid_flow_dependence("switchOff", "Buf1", 2), "function of the marking")
})

# fixtures/spn_fluid_ref_G.json is case G of line-test.git python/tests/test_fluid_spn.py
# (_refnet('G')) saved by native Python's save_model, so these two tests read a document
# another edition wrote. LINE_FSPN_MDEP_JSON / LINE_SPN_FIRINGDEP_JSON point them elsewhere,
# e.g. at a MATLAB-saved copy.
other_edition_doc <- function(var) {
  f <- Sys.getenv(var)
  if (!nzchar(f)) f <- test_path("fixtures", "spn_fluid_ref_G.json")
  if (!file.exists(f)) stop(var, " names a missing file: ", f)
  f
}

test_that("a case G document saved by another edition re-emits its fluid flow dependences unchanged", {
  f <- other_edition_doc("LINE_FSPN_MDEP_JSON")
  # Only the flow dependences are compared here; firingRateDependence has its own tests.
  flowdeps <- function(doc) lapply(Filter(function(n) identical(n$type, "Transition"), doc$model$nodes),
                                   function(n) lapply(n$modes, function(md) md$fluidFlowDependence))
  orig <- parse_doc(f)
  expect_true(length(unlist(flowdeps(orig))) > 0)
  expect_equal(canon(flowdeps(parse_doc(save_model(load_model(f), pretty = FALSE)))), canon(flowdeps(orig)),
               tolerance = 0)
})

# A marking-dependent FIRING rate: Toff of case G fires at 2 * g(M), g reading its enabling slot (On, Source).
test_that("a firing-rate dependence is tabulated over the enabling slots and round-trips", {
  m <- onoff_flowdep(); toff <- m$get_node("Toff")
  toff$set_firing_rate_dependence("switchOff", function(M) 1 / max(M["On", "Source"], 1))
  once <- save_model(m, pretty = FALSE)
  frm <- node_of(parse_doc(once), "Toff")$modes[[1]]$firingRateDependence
  expect_identical(frm$slots, list(list(node = "On", class = "Source")))
  expect_identical(as.numeric(unlist(frm$cutoffs)), 10)   # On is unbounded: cut off at 10 tokens
  scl <- vapply(frm$scaling, as.numeric, numeric(1))
  expect_identical(names(scl), as.character(0:10))
  expect_equal(unname(scl), c(1, 1 / (1:10)), tolerance = 1e-15)
  expect_null(node_of(parse_doc(once), "Ton")$modes[[1]]$firingRateDependence)
  expect_same_document(parse_doc(once), parse_doc(save_model(load_model(once), pretty = FALSE)))
})

test_that("a firing-rate lattice is node-major, cut off at capacity, and NULL removes it", {
  m <- onoff_flowdep(); toff <- m$get_node("Toff")
  m$get_node("On")$set_capacity(2); m$get_node("Off")$set_capacity(1)
  toff$set_enabling_conditions("switchOff", "Source", "Off", 1)   # Off precedes On in node order
  toff$set_firing_rate_dependence(1, function(M) 1 + M["Off", "Source"] + 10 * M["On", "Source"])
  frm <- node_of(parse_doc(save_model(m, pretty = FALSE)), "Toff")$modes[[1]]$firingRateDependence
  expect_identical(vapply(frm$slots, function(s) s$node, character(1)), c("Off", "On"))
  expect_identical(as.numeric(unlist(frm$cutoffs)), c(1, 2))
  expect_identical(names(frm$scaling), c("0,0", "1,0", "0,1", "1,1", "0,2", "1,2"))
  expect_identical(as.numeric(frm$scaling[["1,2"]]), 22)
  toff$set_firing_rate_dependence("switchOff", NULL)
  expect_null(node_of(parse_doc(save_model(m, pretty = FALSE)), "Toff")$modes[[1]]$firingRateDependence)
})

test_that("a firing-rate dependence is refused on an immediate or non-exponential mode", {
  m <- onoff_flowdep(); ton <- m$get_node("Ton")
  ton$set_timing_strategy("switchOn", TimingStrategy$IMMEDIATE)
  expect_error(ton$set_firing_rate_dependence("switchOn", function(M) 1), "IMMEDIATE")
  ton$set_timing_strategy("switchOn", TimingStrategy$TIMED)
  ton$set_distribution("switchOn", Erlang(1, 2))
  expect_error(ton$set_firing_rate_dependence("switchOn", function(M) 1), "exponentially")
  expect_error(m$get_node("Toff")$set_firing_rate_dependence(1, 2), "function of the")
})

test_that("a firing-rate lattice written by another edition re-emits unchanged", {
  f <- other_edition_doc("LINE_SPN_FIRINGDEP_JSON")
  frdeps <- function(doc) lapply(Filter(function(n) identical(n$type, "Transition"), doc$model$nodes),
                                 function(n) lapply(n$modes, function(md) md$firingRateDependence))
  orig <- parse_doc(f)
  expect_true(length(unlist(frdeps(orig))) > 0)
  expect_equal(canon(frdeps(parse_doc(save_model(load_model(f), pretty = FALSE)))), canon(frdeps(orig)),
               tolerance = 0)
})
