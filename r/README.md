# LINE Solver for R

The R edition of the [LINE solver](http://line-solver.sf.net) for queueing models.

The R package `linesolver` is a binding over the C++ engine, not a fifth
implementation of the solvers. Models are declared in R and every solve is
delegated to the C++ engine, while MATLAB, Java, Python and C++ each implement
the solution algorithms. For this reason, a new solver feature does not need an
R counterpart, and the R code changes only when the JSON model format changes.

## Folder layout

The folder contains two parts, i.e., the R package and the C interface to the
C++ engine that the package links.

| Folder | Content |
|---|---|
| `linesolver/` | The R package, which is the only folder that `R CMD build` reads. |
| `capi/` | The C interface (C ABI) over the C++ engine. |

The `capi/` folder is placed next to the package rather than inside it, so that
`R CMD build r/linesolver` cannot include it. If it were nested in the package
and excluded through `.Rbuildignore`, a single missing line in that file would
add 17 MB of C++ sources to the R package.

```
r/
  capi/                            the C interface
    include/line/capi/line_capi.h  the public header, nine C99 functions
    src/line_capi.cpp              the only C++ source added by the binding
    line_capi.map                  linker version script exporting the nine functions
    CMakeLists.txt                 add_subdirectory(../../cpp), links line_cli_core
    make.sh                        build script, same conventions as cpp/make.sh
  tests/capi_smoke.c               compiles and runs the header as C99
  linesolver/                      the R package
  run-tests.sh                     test driver, natively or with --docker
  docker/Dockerfile                pinned rocker/r-base image
```

The binding adds one interface to `cpp/` and changes nothing else in it. The
header `include/line/cli/cli_run.h` declares `line::cli::run`,
`src/cli/line_cli_main.cpp` holds the ten-line `main` of the `line-cli` binary,
and `line_cli.cpp` is compiled into the static library `line_cli_core`, which
both `line-cli` and the C interface link. The `line-cli` binary is
byte-identical before and after this change, and this is the test we used to
accept it.

## Quick start

The following script solves an M/M/1 queue with MVA:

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

The C interface passes the `line-cli` argument vector to the engine unchanged,
so every solver, every analysis selected with `-a`, `--api` and `--find-solver`
are available from R. Since the options are not mapped onto a structure, a new
`line-cli` flag needs no change in the C interface.

```r
MVA$new(model)$analysis("cdf-respt", raw = TRUE)   # any -a analysis, by name
find_solver(model)                                  # with the reasons for each refusal
api_invoke("pfqn_ca", list(L = matrix(...), N = c(2, 1)))
api_list()                                          # functions api_invoke can call
api_list(NULL)                                      # functions it cannot call, and why
```

For a stationary CTMC with a population cutoff,
`solver_meta(solver$avg_table())$truncation` returns the cutoff matrix, by
station and class, together with `boundaryMass`, which is the probability that
at least one cutoff is reached. To check the effect of the truncation, increase
the cutoff and compare the metrics obtained at successive values. In the raw
percentile results of MVA, the quantiles of a delay station are labelled
`service-law`, and those of a queue, which are computed from an exponential
distribution with the same mean, are labelled `exponential-fit`.

## Installation

The package has a pure R part, which builds models and reads and writes the
`line-model` JSON document, and a compiled part, which solves them. An
installation without the engine is therefore still usable as a model editor,
and the models it produces can be solved by the other four editions of LINE.
In this case the package reports the missing engine when it is attached,
`capi_available()` returns `FALSE`, and every solver stops with an error that
names the reason.

```sh
# install with a prebuilt engine
LINE_CAPI_LIB=/path/to/libline_capi.a LINE_CAPI_INCLUDE=/path/to/include \
    R CMD INSTALL linesolver

# build the engine first (about 30 minutes, with a peak of 18 GB of RAM)
cd capi && ./make.sh

# install the R part only, without the engine
LINE_CAPI_BUILD=no R CMD INSTALL linesolver
```

The `configure` script searches for the engine in a fixed order and prints every
match in the installation log. If `LINE_CAPI_LIB` is set, it uses that file and
stops with an error if the file is not usable, without trying other locations.
Every other match is accepted only after a test program that calls
`line_capi_abi_version()` has been compiled and run, since a library built from
another revision links without errors and then fails at the first solve.

The vignette `vignette("installation")` describes the features of the engine,
the problems that arise when two BLAS libraries are loaded, the solvers that
call external programs, the installation on Windows, and the reasons why the
package is not on CRAN.

## Documentation

| Document | Content |
|---|---|
| `doc/LINE-user-r.pdf` | User manual |
| `doc/LINE-primer-r.pdf` | Primer, with the 17 tutorials in R |
| `doc/LINE-examples-r.pdf` | List of the worked examples |
| `doc/LINE-internals-r.pdf` | Internals of the engine, with a chapter on the R binding |
| `doc/cheatsheet/LINE-cheatsheet-r.pdf` | One-page quick reference |
| `doc/linesolver-manual.pdf` | Function reference, generated from `man/` by `R CMD Rd2pdf` |
| `vignette("getting-started")` | First model, from declaration to results |
| `vignette("installation")` | Engine, features and known problems |
| `vignette("solvers")` | Solvers, analyses and how to read the results |
| `NEWS.md` | Release notes and known limitations |

The manuals are generated by `doc/generate-manuals.sh`, which calls
`doc/latex-internals/build.sh` for the internals manual, and as for the other
editions they are not committed. The cheatsheet is instead generated by
`doc/generate-cheatsheet.sh` and its PDF is committed, like those of the other
four editions.

Only the user manual has its own source for R. The user manuals of the other
editions are generated from one shared source through the macros `\Matlab`,
`\Java`, `\Python` and `\Cpp`, and at most of its ~870 language-specific
passages R has no equivalent. The primer, the examples, the internals and the
cheatsheet use the shared source, since there the R text could be added with
the `\Rlang{}` macro and the `RLANG` environment without changing any existing
passage.

## Building and testing

```sh
./run-tests.sh                  # testthat, the C99 header check and R CMD check
./run-tests.sh --docker         # testthat and the C99 check in the r/docker/Dockerfile image
./run-tests.sh --tests-only     # testthat only, a few seconds
```

The suite also runs as phase 10 ("R binding") of the top-level `run-tests.sh`.
With `--docker`, the image is built from `r/docker/Dockerfile` unless
`LINE_R_IMAGE` names another one, the checkout and `line-test.git` are mounted
at their own paths, and `LINE_DEV` and `LINE_TEST_DIR` are passed to the
container.

`LINE_DEV` is the path of the checkout, from which the suite reads
`doc/line-model.schema.json` and `example.json`. If it is not set, it is derived
from the location of the package. The `goldens/` folder is searched in the
order `LINE_GOLDENS`, `$LINE_TEST_DIR/goldens`, the sibling
`line-test.git/goldens`, and an in-tree `goldens/`. `R CMD check` also needs
`LINE_CAPI_LIB`, because it copies the package to a temporary folder where the
relative searches for the engine find nothing.

Missing inputs are handled differently depending on what is missing:

| Missing | Behaviour |
|---|---|
| `goldens/` | The suite stops with an error, since a skipped parity check would be indistinguishable from a passed one. |
| The engine | The engine tests are skipped with a named reason, and the tests of the JSON document still run. |
| The R version of an example that has a golden | The example is skipped and counted, against a committed list. |

## Implementation notes

- **The package name is `linesolver`, not `line-solver`.** R accepts only
  letters, digits and dots in a package name, so the hyphenated name used on
  PyPI and GitHub is rejected by `tools:::.check_package_description` with
  "Malformed package name", and the installation fails with `Invalid
  DESCRIPTION file`. The name `line.solver` is valid, but in R the dot also
  separates the generic from the class in S3 methods, and since the package
  defines methods such as `print.line_avg_table`, a name like
  `print.line.solver` would be ambiguous. A plain `line` would mask
  `stats::line`. The hyphenated name appears in the `URL:` field only.
- **Numbers are written to JSON by the package, not by `jsonlite::toJSON`.**
  The documentation of `digits = NA` states that it gives maximum precision,
  but it prints 15 significant digits, so `1/3` is read back as a different
  double and `0.1 + 0.2` as `0.3`. Round numbers are written exactly, so tests
  that use only round numbers do not reveal the problem. `R/wire.R` writes the
  shortest decimal that reads back to the same double, as stated by the schema
  and done by the other writers.
- **Enumerations are exchanged by name, never by ordinal**, because their
  numeric values differ across codebases. The R value of an enumeration is its
  JSON string, so no lookup table is needed, and an undefined member such as
  `SchedStrategy$TYPO` raises an error instead of returning `NULL`.
- **The R code computes no derived quantity.** Visit ratios, chains, the set of
  stations and moment fitting are all left to the engine, and
  `network_reader.h` rejects invalid models with a named error. A second
  implementation of any of these in R could disagree with the engine. The list
  of stations is obtained from the engine through `model_index()`.
- **Result columns are built explicitly from the JSON**, which is parsed with
  `simplifyVector = FALSE`. With simplification, jsonlite returns an integer
  vector for a column of integers and a list for the same column with one
  `null`, so the column types would depend on the values.
- **The `--api` interface uses row-major matrices, while `matrix()` in R is
  column-major**, and the package transposes them. A missing transposition
  goes unnoticed for symmetric arguments and gives wrong results for all
  others, so the test uses a 2x3 matrix and not a square one.
- **The `-n` and `-c` options of the C++ CLI are 1-based**, as in R. This is
  the only place where the C++ CLI differs on purpose from the JAR and the two
  Python CLIs. The package passes the values through a named identity function
  with its own test, so that a later edit does not subtract one.
