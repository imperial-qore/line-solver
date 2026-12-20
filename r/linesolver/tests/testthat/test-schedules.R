# The SCHEDULE families (MAPt, PHt) and the MARKED ones (MPH, MMAPt, MPHt,
# BMMAPt), which reach the engine as documents and nothing else.
#
# This package derives nothing, so what there is to test is the SHAPE the
# document carries: a segment must stay a 2-D array however small, a mark must
# stay an outer level rather than being flattened into its segments, and a batch
# must stay an outer level again inside the mark. jsonlite collapses every one
# of those by default, so each is a real trap and not a formality.

test_that("a schedule's segments stay arrays of arrays", {
  d <- MAPt(c(0, 1, 3), list(matrix(-4), matrix(-8)), list(matrix(4), matrix(8)))
  doc <- parse_doc(to_wire_json(dist_to_wire(d)))
  expect_identical(doc$type, "MAPt")
  # Two segments, each a 1x1 MATRIX: [[-4]], not -4 and not [-4].
  expect_length(doc$params$D0, 2L)
  expect_true(is.list(doc$params$D0[[1]]))
  expect_true(is.list(doc$params$D0[[1]][[1]]))
  expect_equal(doc$params$D0[[1]][[1]][[1]], -4)
  # `cyclic` is the one scalar and must NOT become a one-element array.
  expect_true(is.logical(doc$params$cyclic) && length(doc$params$cyclic) == 1L)
})

test_that("a marked schedule keeps the mark as an outer level", {
  blocks <- list(list(matrix(3.6), matrix(0.4)),
                 list(matrix(0.4), matrix(3.6)))
  d <- MMAPt(c(0, 12, 24), list(matrix(-4), matrix(-4)), blocks)
  doc <- parse_doc(to_wire_json(dist_to_wire(d)))
  expect_identical(doc$type, "MMAPt")
  expect_length(doc$params$D1k, 2L)            # marks
  expect_length(doc$params$D1k[[1]], 2L)       # segments of mark 1
  expect_equal(doc$params$D1k[[1]][[1]][[1]][[1]], 3.6)
  expect_equal(doc$params$D1k[[2]][[1]][[1]][[1]], 0.4)
})

test_that("a BMMAPt keeps mark, then batch, then segment", {
  # The oqn_bmmapt schedule: Premium in pairs by day and singly by night,
  # Economy the other way round. Only the BLOCKS travel -- the engine derives
  # the batch-aggregated D1k and the aggregate D1 -- so the document cannot
  # carry a level that disagrees with the blocks summing to it.
  blocks <- list(
    list(list(matrix(0.0), matrix(0.4)), list(matrix(3.6), matrix(0.0))),
    list(list(matrix(0.4), matrix(0.0)), list(matrix(0.0), matrix(3.6))))
  d <- BMMAPt(c(0, 12, 24), list(matrix(-4), matrix(-4)), blocks)
  doc <- parse_doc(to_wire_json(dist_to_wire(d)))
  expect_identical(doc$type, "BMMAPt")
  expect_length(doc$params$D1kb, 2L)              # marks
  expect_length(doc$params$D1kb[[1]], 2L)         # batch sizes of mark 1
  expect_length(doc$params$D1kb[[1]][[1]], 2L)    # segments of (mark 1, batch 1)
  expect_equal(doc$params$D1kb[[1]][[2]][[1]][[1]][[1]], 3.6)  # pairs by day
  expect_equal(doc$params$D1kb[[2]][[2]][[2]][[1]][[1]], 3.6)  # pairs by night
  # Named exactly: `$` partial-matches, so `doc$params$D1k` would find `D1kb`.
  expect_setequal(names(doc$params), c("breakpoints", "D0", "D1kb", "cyclic"))
})

test_that("a dense batch axis is required, not inferred", {
  # A mark that spans fewer batch sizes than another is refused rather than
  # zero-padded: the engine's blocks are dense and a ragged document would be
  # read with the sizes shifted.
  expect_error(
    BMMAPt(c(0, 1, 2), list(matrix(-4), matrix(-4)),
           list(list(list(matrix(2), matrix(2)), list(matrix(2), matrix(2))),
                list(list(matrix(4), matrix(4))))),
    "batch axis is dense", fixed = TRUE)
})

test_that("breakpoints must bound the segments", {
  expect_error(MAPt(c(0, 1), list(matrix(-4), matrix(-4)), list(matrix(4), matrix(4))),
               "one longer", fixed = TRUE)
  expect_error(MMAPt(c(0, 1), list(matrix(-4), matrix(-4)), list(list(matrix(4), matrix(4)))),
               "one longer", fixed = TRUE)
  expect_error(BMMAPt(c(0, 1), list(matrix(-4), matrix(-4)),
                      list(list(list(matrix(4), matrix(4))))),
               "one longer", fixed = TRUE)
})

test_that("a marked Source binds one class per mark and says so on the wire", {
  # The binding IS the order of `markedClasses`, and every bound class carries
  # the same process: that is what tells the engine these are one stream and not
  # K independent copies of it.
  blocks <- list(
    list(list(matrix(0.0), matrix(0.4)), list(matrix(3.6), matrix(0.0))),
    list(list(matrix(0.4), matrix(0.0)), list(matrix(0.0), matrix(3.6))))
  arv <- BMMAPt(c(0, 12, 24), list(matrix(-4), matrix(-4)), blocks)
  m <- Network$new("bmmapt")
  s <- Source$new(m, "Source"); q <- Queue$new(m, "Queue"); k <- Sink$new(m, "Sink")
  p <- OpenClass$new(m, "Premium"); e <- OpenClass$new(m, "Economy")
  s$set_marked_arrival(arv, list(p, e))
  q$set_service(p, Exp(16)); q$set_service(e, Exp(16))
  m$link(serial_routing(s, q, k))
  doc <- parse_doc(save_model(m, pretty = FALSE))
  src <- doc$model$nodes[[1]]
  expect_identical(unlist(src$markedClasses), c("Premium", "Economy"))
  expect_identical(src$service$Premium$type, "BMMAPt")
  expect_identical(src$service$Economy$type, "BMMAPt")
  expect_error(s$set_marked_arrival(arv, list(p, p)), "distinct classes", fixed = TRUE)
})

test_that("an arrival batch reaches the wire as its own key", {
  m <- Network$new("batch")
  s <- Source$new(m, "Source"); q <- Queue$new(m, "Queue"); k <- Sink$new(m, "Sink")
  c1 <- OpenClass$new(m, "C1")
  s$set_arrival(c1, Exp(2))
  s$set_arrival_batch(c1, Geometric(0.5))
  q$set_service(c1, Exp(8))
  m$link(serial_routing(s, q, k))
  doc <- parse_doc(save_model(m, pretty = FALSE))
  expect_identical(doc$model$nodes[[1]]$arrivalBatch$C1$type, "Geometric")
})

test_that("every schedule family survives load_model as itself", {
  # The reader arm is written by hand, because the parameters nest two or three
  # list levels above the matrix and the flat array path cannot see that. A
  # family missing from it does not degrade quietly -- `load_model` refuses the
  # document by name -- but a family read with the levels TRANSPOSED would, so
  # each case checks a value that only survives the right nesting.
  rt <- function(d) {
    m <- Network$new("rt")
    s <- Source$new(m, "Source"); q <- Queue$new(m, "Queue"); k <- Sink$new(m, "Sink")
    c1 <- OpenClass$new(m, "C1")
    s$set_arrival(c1, d)
    q$set_service(c1, Exp(16))
    m$link(serial_routing(s, q, k))
    # Out, back in, and out again: the second document is what the reader
    # rebuilt, so comparing values in it exercises the reader arm and not just
    # the writer.
    once <- save_model(m, pretty = FALSE)
    twice <- save_model(load_model(once), pretty = FALSE)
    expect_same_document(parse_doc(once), parse_doc(twice))
    parse_doc(twice)$model$nodes[[1]]$service$C1
  }

  d <- rt(MAPt(c(0, 1, 3), list(matrix(-4), matrix(-8)), list(matrix(4), matrix(8))))
  expect_identical(d$type, "MAPt")
  expect_equal(d$params$D1[[2]][[1]][[1]], 8)

  d <- rt(PHt(c(0, 1, 3), list(c(1), c(1)), list(matrix(-4), matrix(-8))))
  expect_identical(d$type, "PHt")
  expect_equal(d$params$S[[2]][[1]][[1]], -8)

  d <- rt(MPH(c(0.6, 0.4), matrix(c(-5, 2, 1, -4), 2, 2, byrow = TRUE),
              list(c(2, 1), c(3, 2))))
  expect_identical(d$type, "MPH")
  expect_equal(unlist(d$params$exit[[2]]), c(3, 2))

  blocks <- list(list(matrix(3.6), matrix(0.4)), list(matrix(0.4), matrix(3.6)))
  d <- rt(MMAPt(c(0, 12, 24), list(matrix(-4), matrix(-4)), blocks))
  expect_identical(d$type, "MMAPt")
  # Mark 1 by day is 3.6 and by night 0.4: transposing mark and segment would
  # give 3.6 and 0.4 the other way round and still round-trip in shape.
  expect_equal(d$params$D1k[[1]][[1]][[1]][[1]], 3.6)
  expect_equal(d$params$D1k[[1]][[2]][[1]][[1]], 0.4)

  bblocks <- list(
    list(list(matrix(0.0), matrix(0.4)), list(matrix(3.6), matrix(0.0))),
    list(list(matrix(0.4), matrix(0.0)), list(matrix(0.0), matrix(3.6))))
  d <- rt(BMMAPt(c(0, 12, 24), list(matrix(-4), matrix(-4)), bblocks))
  expect_identical(d$type, "BMMAPt")
  # Mark 1, batch 2, segment 1 is the 3.6 "pairs by day" block. Any two of the
  # three axes swapped moves it.
  expect_equal(d$params$D1kb[[1]][[2]][[1]][[1]][[1]], 3.6)
  expect_equal(d$params$D1kb[[1]][[1]][[2]][[1]][[1]], 0.4)
  expect_equal(d$params$D1kb[[2]][[2]][[2]][[1]][[1]], 3.6)
})
