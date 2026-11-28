# Getting-started tutorial translations

The `.lal` files in this directory are an experimental *model-declaration*
subset, compiled to existing native Python LINE model objects. From the repo root:

```python
from pathlib import Path
from line_solver.lal.network import parse_network, build_network
from line_solver import AG
source = Path('python/examples/advanced/lal/tut01_mm1.lal').read_text()
model = build_network(parse_network(source))
print(AG(model).avg_table())
```

A built model can also be embedded in a LAL composition, where each node becomes
an agent whose actions are keyed by LINE's `EventType`:

```python
from line_solver.lal import Composition
from line_solver import SolverCTMC
print(SolverCTMC(Composition(model)).getActTable())   # Queue.DEP[Class1], ...
```

The parsers admit Markovian laws only (`exp`, `erlang`, `erlang_mean_order`,
`hyperexp`, `ph`, `aph`, `coxian`, `map`, `mmpp2`, `mmap`, `bmap`, `mph`,
`immediate now`, `disabled`, with JSON matrices) and refuse any other law with
`LINE:unsupported:NonMarkovian`, as LAL does. The tutorials that use a trace
(`replayer`, tutorial 2) or a prior (tutorial 13) are therefore refused; they are
kept as the record of those LINE tutorials.

The 17 numbered tutorial model scenarios have declarations here. The supplementary
bound-analysis example is also included. The translations preserve the principal
model, not every analysis operation or tutorial variant:

- Tutorial 2 has trace-based and APH-fitted variants.
- Tutorial 4 has RAND and RROBIN variants.
- Tutorial 5 has initial and modified `completes` variants.
- Tutorial 9 accepts a routing parameter; the external optimization is parity-tested.
- Tutorial 10 declares the model; seeded event sampling is checked at the tutorial’s full 100,000-event budget.
- Tutorial 11 uses `line_solver.lal.layered.build_layered`.
- Tutorial 12 uses `line_solver.lal.environment.build_environment` with its
  companion `tut12_env_base.lal` source. Stage overrides are currently limited to
  exponential service rates. The original stage node name is retained.
- Tutorial 13 declares the prior; the external UQ posterior and average tables are parity-tested.
- Tutorial 14 has the random-dispatch PS, multi-server FCFS and round-robin PS model variants; the external comparison workflow is parity-tested at the original sample counts.
- Tutorials 16 and 17 declare their Petri nets; alternate reference models and
  simulation/analysis commands remain external and are parity-tested at the original sample counts.

The network parser uses one declaration per line and shell-like quoting, not the
finite-agent grammar in `line_solver.lal.core`. It is deliberately experimental:
not all LINE features are implemented, the forms are not a stable grammar, and
constructing a model does not imply SolverAG supports it. In particular the
existing AG structural restrictions still apply. These examples are built using
existing LINE APIs; they do not yet compile `sn.proc` or `sn.sync` into general
LAL agents. Parity tests compare selected LINE structure fields and process representations
against 12 original tutorial constructors, selected structure for tutorials 9,
10, 12 and 14, layered structure and calls for tutorial 11, environment transitions for
tutorial 12, and numerical results for all 17 numbered tutorial scenarios using deterministic results, seeded
simulation, or both, including original simulation budgets. These are not proofs of full semantic or numerical equivalence:
the comparisons do not prove equivalence for arbitrary parameters or seeds,
and output rendering is not verified. The `replayer` path in tutorial 2 is relative to the repository root.

See [PARITY.md](PARITY.md) for checks, limitations, and the full test command.
