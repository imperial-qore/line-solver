# One test per jsonlite trap. Each of these fails loudly if someone later
# "simplifies" the serialiser.

test_that("full precision survives: toJSON's digits=4 default would not", {
  # 3.000000000003 is literally in example.json. With jsonlite's default this
  # serialises as 3 and the model silently becomes a different model.
  m <- Network$new("p"); d <- Delay$new(m, "D"); q <- Queue$new(m, "Q")
  c1 <- ClosedClass$new(m, "C", 1, d)
  d$set_service(c1, Exp(3.000000000003)); q$set_service(c1, Exp(1))
  m$link(serial_routing(d, q))
  doc <- parse_doc(save_model(m, pretty = FALSE))
  expect_identical(doc$model$nodes[[1]]$service$C$params$lambda, 3.000000000003)
})

test_that("a one-element array stays an array", {
  # auto_unbox = TRUE would collapse a single-phase HyperExp's p[] to a scalar.
  m <- Network$new("u"); s <- Source$new(m, "S"); q <- Queue$new(m, "Q")
  k <- Sink$new(m, "K"); c1 <- OpenClass$new(m, "C")
  s$set_arrival(c1, Exp(1))
  q$set_service(c1, HyperExp(c(1), c(2)))
  m$link(serial_routing(s, q, k))
  p <- parse_doc(save_model(m, pretty = FALSE))$model$nodes[[2]]$service$C$params
  expect_true(is.list(p$p) && length(p$p) == 1L)
  expect_true(is.list(p$lambda) && length(p$lambda) == 1L)
})

test_that("a scalar field stays a scalar", {
  doc <- parse_doc(save_model(mm1(), pretty = FALSE))
  expect_true(is.character(doc$model$name) && length(doc$model$name) == 1L)
  expect_true(is.numeric(doc$model$nodes[[1]]$service$Class1$params$lambda))
  expect_length(doc$model$nodes[[1]]$service$Class1$params$lambda, 1L)
})

test_that("non-finite values take the wire's own spelling", {
  # The canonical spelling is the STRING "Infinity"/"-Infinity" and null for
  # NaN. The C++ reader also accepts "Inf"/"NaN", which is jsonlite's NATIVE
  # spelling -- so a writer that did nothing here would be accepted by C++ and
  # rejected by the JAR and MATLAB. That near-miss is what this guards.
  expect_identical(as.character(to_wire_json(list(a = sc(Inf)))),  '{"a":"Infinity"}')
  expect_identical(as.character(to_wire_json(list(a = sc(-Inf)))), '{"a":"-Infinity"}')
  expect_identical(as.character(to_wire_json(list(a = sc(NaN)))),  '{"a":null}')
  expect_identical(as.character(to_wire_json(list(a = c(1, Inf, 3)))),
                   '{"a":[1,"Infinity",3]}')
})

test_that("a matrix serialises row-major", {
  # Tested with a 2x3: a square fixture passes under either convention and so
  # proves nothing, which is how a transposed D0 ships.
  expect_identical(as.character(to_wire_json(list(m = matrix(1:6, 2, byrow = TRUE)))),
                   '{"m":[[1,2,3],[4,5,6]]}')
  expect_identical(as.character(to_wire_json(list(m = matrix(1:6, 2, byrow = FALSE)))),
                   '{"m":[[1,3,5],[2,4,6]]}')
})

test_that("empty maps are dropped, since absent means not configured", {
  expect_identical(as.character(to_wire_json(list(a = list(), b = sc(1)))), '{"b":1}')
})

test_that("the infinite-multiplicity sentinel is Java's Integer.MAX_VALUE", {
  expect_identical(INF_MULTIPLICITY, 2147483647L)
})

test_that("numbers take their shortest ROUND-TRIPPING form", {
  # The wire convention is the shortest decimal literal that reads back as the
  # same double, which is what Python's repr() and nlohmann both emit.
  #
  # This is a REGRESSION TEST for a real bug. jsonlite's digits = NA is
  # documented as "maximum precision" and is exact for most values, so it
  # passes any test written with round numbers -- and silently rounds 1/3 to
  # 15 digits and 0.1+0.2 to 0.3. Round-tripping example.json through it
  # changed two values by one ulp.
  num <- function(v) sub("\\}$", "", sub('^\\{"x":', "", to_wire_json(list(x = sc(v)))))
  expect_identical(num(0.1), "0.1")                    # shortest
  expect_identical(num(0.8), "0.8")
  expect_identical(num(0.5), "0.5")
  expect_identical(num(2), "2")
  expect_identical(num(1/3), "0.3333333333333333")     # 16 digits, not 15
  expect_identical(num(0.1 + 0.2), "0.30000000000000004")
  for (v in c(0.1, 1/3, pi, 0.1 + 0.2, 3.000000000003, 1e-300, 0.8, 1e15))
    expect_identical(as.numeric(num(v)), v)            # every one is exact
})
