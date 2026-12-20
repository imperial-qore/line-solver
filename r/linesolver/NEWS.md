# linesolver (development)

## Model coverage

* New node types `Fork`, `Join` (`set_strategy()`, `set_quorum()`), `Cache`
  (hit and miss classes, item popularity via `set_read()`, access graph and
  per-class access costs, admission probability, item sizes and cost caps,
  delayed-hit retrieval) and `Logger`, and the G-network `SignalClass`
  (negative, reply and catastrophe signals, open or closed).
* Service-node setters for the remaining station features of the
  `line-model` schema: `set_sched_param()`, `set_patience()`,
  `set_orbit_impatience()`, `set_retrial()`, `set_balking()`,
  `set_delay_off()`, `set_switchover()`, `set_polling_type()`,
  `add_server_type()`, `set_hetero_sched_policy()`,
  `set_class_dependence()` and `set_joint_dependence()` (an R function is
  tabulated over the cutoff lattice), `set_order_independent()` and
  `set_swap_graph()`. Every node takes `set_state_prior()`, the WRROBIN
  `set_routing_weight()` and the SQ(d) `set_routing_sq_choices()`.
* Job classes take `set_deadline()`, a class-wide `set_patience()`,
  `set_reference_class()` and `set_reply_signal_class()`.
* `Network$add_region()` declares a finite capacity region,
  `Network$set_reward()` a CTMC reward, and `Network$set_global_dependence()`
  the Whittle scaling phi(n).
* Distributions `MMAP`, `BMAP`, `MarkedMMPP`, `Cox2`, and the uncertainty
  priors `Prior` and `PriorContinuous`. PH and APH now write their
  sub-generator as `ph.T`, the schema's name (the C++ reader refused `ph.A`).
* `set_wire_key()` on nodes and classes sets any schema key directly, for a
  feature with no typed setter yet.
* `load_model()` reads the new node and class types and keeps every key it has
  no typed form for, re-emitting it verbatim, so a document using any feature
  of the schema survives a round trip through R. A distribution family the
  package has no constructor for is held the same way.

## Installation

* The release tarball bundles a prebuilt engine for Windows x86-64 beside the
  Linux one (`inst/engine/windows-x86_64/`), linked by `configure.win` with
  Winsock and winpthreads.

## Solving

* `LQNS` and `UQ` join the solvers, and every solver accepts a
  `LayeredNetwork` (it runs through `-i lqnx`, read from a temporary file
  because neither layered reader takes standard input). `avg_table()` on a
  layered model returns one row per processor, task, entry and activity, with
  columns `Node`, `NodeType`, `QLen`, `Util`, `RespT`, `ResidT` and `Tput`
  (`NA` where the element does not define the metric). Typed getters for each
  analysis the engine publishes.
* `api_invoke()` reaches the whole `--api` table of the C++ engine. A matrix
  argument is now sent as is: it used to be transposed twice, which gave a
  wrong answer for every non-symmetric matrix. The seeded Monte Carlo
  functions (`pfqn_is`, `pfqn_mci`, `pfqn_mcmc`, `ctmc_simulate`,
  `m3pp_rand`, `infer_gibbs` and five more) are reachable too: each takes a
  required `seed`, and the same seed returns the same result.
* `pfqn_is` and `pfqn_ld_is` take `options$proposal`, the ordering proposal
  of the importance sampler: `"counts"` (the new default, a uniform shuffle of
  the jobs, much lower variance on unbalanced populations), `"uniform"` (the
  old rule) or `"mixture"`. The same seed now gives a different estimate.
* `api_list()` returns a data.frame with each function's `access`: `api`
  (callable through `api_invoke()`), `library` (refused, with the `reason`),
  or `model` (reached as a solver analysis). It returns the `api` rows by
  default; `api_list(NULL)` returns every row.
* `SolverMAM` method `"censor"` (the network CTMC solved as connected
  level-dependent QBDs) takes its options: `cutoff` truncates the open classes
  as `SolverCTMC` does, `censor_level` picks the level station by name or
  1-based index, and `censor_states_max` caps the chain it solves (default
  10000). For example
  `SolverMAM$new(model, method = "censor", cutoff = 8, censor_level = "Q2")`.
* A Ctrl-C that arrives after the engine has finished no longer discards the
  result. The engine notices an interrupt only after it emits a document, so a
  press during the last solve of a run used to end it with a `line:interrupt`
  error once the work was already done. The completed result is now returned
  with a warning of class `line_interrupt_after_completion`; an interrupt that
  stops a comma list of analyses before its last one still raises
  `line:interrupt`.

# linesolver 3.0.8.0

First release. `linesolver` is the R edition of LINE: it declares queueing
network models in R and analyses them with LINE's C++ engine, in process.

It is a **binding**, not a fifth implementation. MATLAB, the JAR, native Python
and C++ each implement the solvers; R declares models and hands them over. The
version number tracks the project, so `3.0.8.0` is the R edition of LINE 3.0.8.

## Two installations, both supported

The package has a pure-R half and a compiled half, and **an installation
without the engine is a reduced package, not a broken one**:

* Without the engine, models can be built, saved and loaded. That makes R a
  first-class *producer* of `line-model` documents the MATLAB, Java, Python and
  C++ editions solve, on a machine with no LINE build at all.
* With the engine, they can also be solved.

The package says which it has at attach; `capi_available()` and
`capi_status()` report it, and every solver refuses by name rather than
failing somewhere in `.Call`. See `vignette("installation")`.

## Building models

* R6 classes mirroring the Python and C++ spelling, with the
  register-on-construction idiom the other editions use, so
  `Source$new(model, "Source")` mutates `model` and there is nothing to assign
  back: `Network`, the nodes `Queue`, `Delay`, `Source`, `Sink`, `Router` and
  `ClassSwitch`, the classes `OpenClass`, `ClosedClass` and
  `SelfLoopingClass`, and `RoutingMatrix`.
* 38 distributions as plain functions, so the idiom is `Exp(1)` rather than
  `Exp$new(1)`.
* Enumerations as their own wire strings (`SchedStrategy$FCFS` is `"FCFS"`),
  because the numeric values differ across editions. A typo is **refused**
  rather than returning `NULL`, which would otherwise build a queue with no
  scheduling at all and solve it as something else.
* `serial_routing()` for the common topology; `RoutingMatrix` for the rest.
* Stochastic Petri nets: `Place` (initial marking, departure discipline, and
  service and servers for a queueing place) and `Transition`, whose firing
  modes carry a distribution, `TimingStrategy`, servers (`Inf` for an
  infinite-server mode), priority, weight and the enabling, inhibiting and
  outcome token arcs.
* Fluid stochastic Petri nets (FSPN): `Place$set_fluid()`,
  `set_fluid_capacity()` and `set_fluid_level()` declare a place holding one
  real level instead of tokens, and a `Transition` mode carries the fluid arcs
  `set_fluid_rate()`, `set_fluid_guard()`, `set_fluid_impulse()` and
  `set_fluid_rate_dependence()`. A rate dependence is given as a
  `levels`/`values` table or as an R function, which `save_model()` samples on
  201 levels over [0, L]: the place's capacity when finite, otherwise
  max(10, 10 * max(1, initial level, |guard thresholds on the place|)), the
  grid every other edition writes.
* `set_immediate_feedback()` on a service node and on a job class, the two
  spellings of the self-loop that keeps its server. They are a union and not
  alternatives, which is why both are carried: the node form marks one station
  for the classes named, the class form marks that class at every station, and
  a document declaring either must survive a round trip through R unchanged.
* One canonical method spelling, snake_case: `avg_table()`, `set_service()`,
  `set_arrival()`, `link()`.

## The portable document

* `save_model()` and `load_model()` read and write `line-model`, the JSON
  interchange shared with the other four editions.
* Numbers cross as their shortest round-tripping decimal, the convention the
  schema states and the other writers use. The emitter is hand-written for this
  reason: `jsonlite::toJSON(digits = NA)` is documented as maximum precision
  and is actually 15 significant digits, which silently changes a rate.
* Every `line-model` document in the LINE checkout round-trips exactly.

## Solving

* Thirteen solvers: `MVA`, `NC`, `CTMC`, `FLD`, `MAM`, `SSA`, `BA`, `AUTO`,
  `LDES`, `JMT`, `LN`, `ENV`, `AG`. Constructing one runs nothing; the first
  request for a result runs the engine and caches it.
* **The whole `line-cli` vocabulary is reachable**, not only the average
  tables, because the vocabulary *is* the argument vector and the binding
  carries it verbatim. `solver$analysis(name, ...)` reaches every `-a`
  analysis; `raw = TRUE` returns the parsed payload for anything that has no
  table shape.
* `find_solver()` reports every solver and method against a model **and the
  reason each refusal was made**.
* `model_index()`, `validate_model()`, `line_version()`, `api_list()` and
  `api_invoke()`.
* Results come back as a `data.frame` carrying the resolved method, arithmetic
  and iteration count, printed at five significant digits per cell to match
  what the other four editions print. A non-converged solve **warns**.
* `get_avg()` returns the six metrics as (station x class) matrices, built from
  the model rather than reshaped from the table: the engine drops any row whose
  metrics are all exactly zero, so the table is not a complete grid.

## Random model generation

* `NetworkGenerator` and `LayeredNetworkGenerator` draw random models to a
  specification, the R spelling of the generators MATLAB, the JAR and Python
  carry. **Nothing is drawn in R**: the specification is assembled and validated
  here and the draw happens in the engine, so a seed names one model rather than
  one per language binding.
* `NetworkGenerator$generate()` returns an ordinary `Network`, so it saves,
  validates and solves like any other. It is rejection-sampled, so every model
  it returns has each closed chain visiting its own reference station.
* `LayeredNetworkGenerator$generate()` returns a `LayeredNetwork`, a holder for
  the `.lqnx` document with `lqnx()`, `name()` and `save()`. A seeded draw
  reproduces the JAR's `jline.gen.LayeredNetworkGenerator` model for model.
* Both need the engine; without it they refuse by name like the solvers.

## Known limitations

* **Ctrl-C stops a run between units of work, not inside one solve.** The
  package installs an interrupt callback at load, and the engine polls it
  between the analyses of a comma list and after each document it emits; a
  pending interrupt then ends the run with an error of class `line:interrupt`.
  The engine's solver loops themselves take no callback, so a single long solve
  still runs to completion first. Bound one with `samples`, `iter_max` or
  `timespan`.
* `load_model()` reads a `Network`. A `LayeredNetwork` or an `Environment`
  document is refused by name rather than partially read; both are solvable
  through `-i lqnx` and `-s env` once built elsewhere.
* HiGHS is off in the default engine build, so some bounding problems take the
  dense tableau instead of the sparse LP. `line_version()$features` reports
  this and the other three build options before you run something affected.
* `LDES`, `JMT`, `LN` with `lqns`, and `LQNS` (`lqns`, or `qnsolver` for its
  `qns.*` methods on a flat network) run external programs and are
  unavailable without them. Each refuses naming what is missing.
* There is no source build of the engine on Windows. The release tarball
  carries a prebuilt Windows x86-64 engine, built with Rtools45's toolchain
  (GCC 14, UCRT), so it needs R 4.5 or newer; otherwise name an Rtools-built
  `libline_capi.a` with `LINE_CAPI_LIB`, or use the pure-R half.

## Distribution

Not on CRAN, and the reason is the engine rather than the package: one
translation unit peaks at 17.9 GB resident and ~27 minutes of CPU, against a
check budget measured in minutes. The 87 KB source tarball and a clean
`R CMD check` are not the obstacle. See `vignette("installation")`.
