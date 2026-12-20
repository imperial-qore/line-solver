# `r/` -- the R edition of LINE

Two halves, and the split between them is the design:

| | |
|---|---|
| `linesolver/` | **the R package.** The only thing `R CMD build` sees. |
| `capi/` | **the C ABI** over the C++ engine, which the package links. |

`capi/` is a SIBLING of the package and not a child, so that
`R CMD build r/linesolver` physically cannot reach it. Nesting it and relying
on `.Rbuildignore` would make one missing line ship 17 MB of C++ inside an R
package.

## What this is, and is not

This is a **binding**, not a fifth codebase. MATLAB, the JAR, native Python and
C++ each implement the solvers; R declares models and hands them to the C++
engine. So `r/` is outside the `m,j,p,c` default scope in `CLAUDE.md`: a new
solver feature does not acquire an R twin, it acquires an R *spelling* only if
the model format changes.

The commit prefix is `r`, appended last, so a change touching both trees is
`c,r`.

## The shape of it

```
r/
  capi/                          the C ABI, a SIBLING of the package
    include/line/capi/line_capi.h  the frozen surface: nine C99 functions
    src/line_capi.cpp              the only new C++ translation unit
    line_capi.map                  version script: those nine names, nothing else
    CMakeLists.txt                 add_subdirectory(../../cpp), links line_cli_core
    make.sh                        cpp/make.sh's conventions, including its flock
  tests/capi_smoke.c             the header compiled and run as C99
  linesolver/                    THE R PACKAGE
  run-tests.sh                   native, or --docker for a stock R
  docker/Dockerfile              pinned rocker/r-base
```

Inside `cpp/` the binding adds one seam and changes nothing else:
`include/line/cli/cli_run.h` declares `line::cli::run`, `src/cli/line_cli_main.cpp`
is the binary's ten-line `main`, and `line_cli.cpp` becomes the static library
`line_cli_core` that both it and the ABI link. **`line-cli` is byte-identical
afterwards**, which is the acceptance test for that change.

## Using it

```r
model  <- Network$new("M/M/1")
source <- Source$new(model, "Source")
queue  <- Queue$new(model, "Queue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "Sink")
cls    <- OpenClass$new(model, "Class1")
source$set_arrival(cls, Exp(1))
queue$set_service(cls, Exp(2))
model$link(serial_routing(source, queue, sink))

MVA$new(model)$avg_table()
```

The whole `line-cli` vocabulary is reachable, because the vocabulary IS the
argument vector and the ABI carries it verbatim: every solver, every `-a`
analysis, `--api`, `--find-solver`. There is no knob struct to widen when a
flag is added.

```r
MVA$new(model)$analysis("cdf-respt", raw = TRUE)   # any -a, by name
find_solver(model)                                  # with the refusal reasons
api_invoke("pfqn_ca", list(L = matrix(...), N = c(2, 1)))
api_list()                                          # what api_invoke can call
api_list(NULL)                                      # and what it cannot, with why
```

## Two installs, both supported

The package has a pure-R half (build a model, read and write `line-model` JSON)
and a compiled half (solve it). **An installation with no engine is a reduced
package, not a broken one**: it makes R a first-class *producer* of models the
other four editions solve, on a machine with no LINE build at all. It says so at
attach, `capi_available()` reports it, and every solver refuses by name.

```sh
# prefer a prebuilt engine
LINE_CAPI_LIB=/path/to/libline_capi.a LINE_CAPI_INCLUDE=/path/to/include \
    R CMD INSTALL linesolver

# or build one first (about 30 minutes, 18 GB of RAM at peak)
cd capi && ./make.sh

# or decline the engine and install the R half
LINE_CAPI_BUILD=no R CMD INSTALL linesolver
```

`configure` probes in a fixed order and echoes every hit into the install log.
An explicit `LINE_CAPI_LIB` gets that file **or an error**, never a fallback.
Every other hit is proved by compiling and RUNNING a program that calls
`line_capi_abi_version()`, because a library from another revision links
perfectly well and then misbehaves at the first solve.

See `vignette("installation")` for the feature matrix, the two-BLAS hazard, the
external-program solvers, Windows, and why this is not on CRAN.

## Documentation

| | |
|---|---|
| `doc/LINE-user-r.pdf` | the user manual, standalone |
| `doc/LINE-primer-r.pdf` | the primer and all 17 tutorials in R |
| `doc/LINE-examples-r.pdf` | the worked-example inventory |
| `doc/LINE-internals-r.pdf` | the engine's internals plus a chapter on this binding |
| `doc/cheatsheet/LINE-cheatsheet-r.pdf` | the one-page quick reference |
| `doc/linesolver-manual.pdf` | the per-function reference, generated from `man/` by `R CMD Rd2pdf` |
| `vignette("getting-started")` | the first model, end to end |
| `vignette("installation")` | the engine, its features, the hazards |
| `vignette("solvers")` | solvers, analyses, reading results |
| `NEWS.md` | what this release is, and its known limitations |

The manuals are produced by `doc/generate-manuals.sh` (the internals one by
`doc/latex-internals/build.sh`, which it calls) and none is committed, as with
every other manual here. The cheatsheet is the exception: it is built by
`doc/generate-cheatsheet.sh` and its PDF is tracked, like the other
four editions'. Only the USER manual is standalone: those sources
render one body four ways through `\Matlab`/`\Java`/`\Python`/`\Cpp`, and at
most of their ~870 sites the honest R arm would be "there is no R spelling of
this". The primer, examples, internals and cheatsheet all use the shared body,
because there the switches are additive: `\Rlang{}` and the `RLANG` block
environment were added without touching a single existing site.

## Building and testing

```sh
./run-tests.sh                  # testthat, the C99 header check, R CMD check
./run-tests.sh --docker         # testthat and the C99 check inside the r/docker/Dockerfile image
./run-tests.sh --tests-only     # just testthat, seconds
```

The suite is also phase 10 ("R binding") of the top-level `./run-tests.sh`.
`--docker` builds its image from `r/docker/Dockerfile` unless `LINE_R_IMAGE`
names one, mounts the checkout at its own path plus `line-test.git`, and passes
`LINE_DEV` and `LINE_TEST_DIR` into the container.

`LINE_DEV` points the suite at the checkout (for `doc/line-model.schema.json`
and `example.json`); it is inferred from the package location when unset.
`goldens/` is looked up in order: `LINE_GOLDENS`, then `$LINE_TEST_DIR/goldens`,
then the sibling `line-test.git/goldens`, then an in-tree `goldens/`. `LINE_CAPI_LIB` is needed for `R CMD check`, which copies the package to
a temporary directory where the relative engine searches find nothing.

Three absences, three deliberately different behaviours:

| Absent | Behaviour |
|---|---|
| `goldens/` | **raises.** A parity check that skips reads exactly like one that passed. |
| the engine | a **named** skip. The document half of the suite still runs. |
| an R twin for a goldened example | a named, counted skip against a checked-in list. |

## Notes for anyone editing this

- **The package is `linesolver` and cannot be `line-solver`.** R permits only
  letters, numbers and dot in a package name, so the PyPI and GitHub spelling
  is not portable: `tools:::.check_package_description` answers "Malformed
  package name" and an install dies at `Invalid DESCRIPTION file`. `line.solver`
  is legal but dots are R's S3 dispatch separator, and this package defines
  `print.line_avg_table` and friends, so `print.line.solver` would be ambiguous
  to a reader. A bare `line` would mask `stats::line`. The hyphenated name
  survives in `URL:`, which is where it is actually read.
- **Numbers are emitted by hand, not by `jsonlite::toJSON`.** Its `digits = NA`
  is documented as maximum precision and is actually 15 significant digits, so
  it turns `1/3` into a different double and `0.1 + 0.2` into `0.3`. It is
  exact for round numbers, which is why it passes any test written with them.
  `R/wire.R` emits the shortest round-tripping decimal instead, which is the
  convention the schema states and the other writers use.
- **Enumerations cross as names, never ordinals**, because the numeric values
  differ across codebases. The R value *is* the wire string, so there is no
  lookup table that can drift, and `SchedStrategy$TYPO` refuses rather than
  returning `NULL`.
- **The R side derives nothing.** No visit ratios, no chains, no station
  partition, no moment fitting. `network_reader.h` refuses bad models by name;
  a second place that computed any of it is a second place it can disagree.
  Which nodes are stations comes from `model_index()`, which asks the engine.
- **Result columns are assembled explicitly**, with `simplifyVector = FALSE`.
  jsonlite's simplification is data-dependent: an all-integer column becomes an
  integer vector, the same column with one `null` becomes a list. Column types
  would otherwise depend on the numbers in them.
- **The `--api` wire is row-major and R's `matrix()` is column-major.** The shim
  transposes. This is silent for every symmetric argument and wrong for every
  other one, across every exposed registry function that takes a matrix, so the
  test uses a 2x3 and never a square.
- **`-n` and `-c` are 1-based in the C++ CLI**, which is R's own convention and
  the one place that CLI deliberately differs from the JAR and both Python CLIs.
  The pass-through is an identity function with a name and a test, so nobody
  later "fixes" it by subtracting one.

For an ordinary stationary CTMC with an artificial population cutoff, `solver_meta(solver$avg_table())$truncation` contains the station-by-class cutoff matrix and `boundaryMass`, the probability of touching at least one artificial limit. Increase the cutoff and compare the metric at successive values. For MVA, the raw percentile result labels delay quantiles `service-law` and mean-matched queue quantiles `exponential-fit`.
