test_that("enum members are the wire strings themselves", {
  expect_identical(SchedStrategy$FCFS, "FCFS")
  expect_identical(RoutingStrategy$PROB, "PROB")
  expect_identical(ReplacementStrategy$LRU, "LRU")
})

test_that("an unknown member is refused, not NULL", {
  # A bare named list returns NULL for a typo, so Queue$new(m,"Q",
  # SchedStrategy$FCFSS) would build a Queue with NO scheduling key and the
  # model would solve as something else with nothing naming the cause.
  expect_error(SchedStrategy$FCFSS, "has no member 'FCFSS'")
  expect_error(RoutingStrategy$NOPE, "valid names are")
})

test_that("enum tables agree with the schema, modulo a justified exception list", {
  sch <- jsonlite::fromJSON(schema_path(), simplifyVector = FALSE)$`$defs`
  # Python defines these and the schema enum has not caught up; see enums.R.
  known_drift <- list(
    SchedStrategy = c("FSP", "JOIN", "LAS", "OI", "RAND"),
    RoutingStrategy = "SDR")
  for (nm in c("SchedStrategy", "RoutingStrategy", "DropRule",
               "ReplacementStrategy", "ImpatienceType")) {
    want <- unlist(sch[[nm]]$enum)
    have <- names(unclass(get(nm)))
    expect_true(all(want %in% have),
                info = sprintf("%s: schema names missing from R: %s", nm,
                               paste(setdiff(want, have), collapse = ", ")))
    extra <- setdiff(have, c(want, known_drift[[nm]]))
    expect_identical(extra, character(0),
                     info = sprintf("%s: R has names in neither the schema nor the drift list: %s",
                                    nm, paste(extra, collapse = ", ")))
  }
})

test_that("the Petri-net enums agree with the schema's inline enums", {
  sch <- jsonlite::fromJSON(schema_path(), simplifyVector = FALSE)$`$defs`
  expect_setequal(names(unclass(TimingStrategy)),
                  unlist(sch$TransitionMode$properties$timingStrategy$enum))
  # NORMAL is a reader alias of Normal: read, never written.
  want <- unlist(sch$Node$properties$departureDiscipline$additionalProperties$enum)
  expect_setequal(names(unclass(DepartureDiscipline)), setdiff(want, "NORMAL"))
})
