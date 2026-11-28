# LINE Agent Language (LAL)

LAL captures the MARKOVIAN models LINE can declare, and nothing else. A
`Composition` is built from two kinds of part, which may be mixed freely:

* hand-declared agents, whose actions are declared one by one (`active`,
  `passive`, `immediate`, or guarded `command`s over typed variables), labelled,
  and synchronized;
* embedded LINE objects (`Network`, `Environment`, `LayeredNetwork`,
  `MarkovProcess`, `MarkovChain`, `Workflow`), each of whose nodes becomes an
  agent with actions keyed by LINE's own `EventType`.

Any non-Markovian specification is refused with
`LINE:unsupported:NonMarkovian` (`markov.py`); `coverage_table()` lists, feature
by feature, what is accepted, refused or still a gap.

A disabled passive partner blocks the active event; multiple enabled passive
alternatives are selected by normalized positive weights. An active action can
synchronize with multiple distinct passive agents; the event is blocked if any
passive agent is unavailable. Unconnected active actions are local. Marked
self-events remain in the event matrix but are excluded from the generator
diagonal.

Synchronization can change any number of distinct agents atomically. The
ordinary rule has one active endpoint, which supplies the rate, and passive
participants. A participant can represent an input, output or controller; its
state change determines its role. If any participant is disabled, no participant
changes state.

For several active suppliers, `model.synchronize_min(a.action('send'),
b.action('send'), passives=[c.action('receive')])` explicitly selects the
minimum of their enabled total rates. Each local active branch is selected in
proportion to its rate, each passive branch in proportion to its weight, and
all state changes are atomic. The synchronized event is named by the first
active endpoint. This is not a buffered join or a race of completion times.
The equivalent file syntax inside `system { ... }` is
`synchronize_min A.send, B.send -> C.receive;`.

Finite agents can also be declared programmatically:

```python
from line_solver.lal import Agent, Composition
from line_solver import SolverAG

producer = Agent('Producer', states=['ready', 'waiting'], initial='ready')
producer.active('ready', 'send', rate=2, target='waiting')
producer.passive('waiting', 'done', target='ready')
server = Agent('Server', states=['idle', 'busy'], initial='idle')
server.passive('idle', 'receive', target='busy')
server.active('busy', 'complete', rate=3, target='idle')
model = Composition(producer, server)
model.synchronize(producer.action('send'), server.action('receive'))
model.synchronize(server.action('complete'), producer.action('done'))
solver = SolverAG(model)
print(solver.getAvgTable())     # agent state probabilities
print(solver.getActTable())  # labelled event throughputs
```

Immediate actions fire in zero time with maximal progress: where any is
enabled only those of the highest `priority` fire, in proportion to their
weights, and timed actions wait; the vanishing states are eliminated by
stochastic complementation, and an immediate cycle with no exit is refused. A
timed action is disabled while a timed action of the same agent with a higher
`priority` is enabled. A rate or weight may be a callable of the joint state
(`view['Agent']`, `view.node(part, node)`, `view.jobs(part, node, cls)`).

Typed variables declare a structured local state:

```python
q = Agent('Q', vars={'n': range(0, 5)}, initial={'n': 0})
q.command('arr', rate=1.0, guard=lambda v: v['n'] < 4, update=lambda v: {'n': v['n'] + 1})
q.command('dep', rate=2.0, guard=lambda v: v['n'] > 0, update=lambda v: {'n': v['n'] - 1})
```

`Agent.array(proto, n)` replicates an agent, `Composition.hide(...)` makes
actions internal, a `Composition` nests inside another, and
`Composition.setReward(name, fn)` declares a state reward read back with
`solver.getAvgReward()`.

## Embedded LINE models

```python
from line_solver import Network, Source, Queue, Sink, OpenClass, Disabled, Exp, SchedStrategy
from line_solver.constants import EventType

net = Network('M')
src, q, snk = Source(net, 'Src'), Queue(net, 'Q', SchedStrategy.FCFS), Sink(net, 'Snk')
jobs = OpenClass(net, 'Jobs')
src.set_arrival(jobs, Disabled())          # arrivals come from a hand agent
q.set_service(jobs, Exp(4.0))
net.link(Network.serial_routing(src, q, snk))

mmap = Agent('Burst', states=['p0', 'p1'], initial='p0')
mmap.active('p0', 'phase', rate=1.0, target='p1').active('p1', 'phase', rate=0.5, target='p0')
mmap.active('p1', 'arr', rate=2.0, target='p1')
comp = Composition(mmap).add(net, cutoff=10)
comp.synchronize(mmap.action('arr'), comp.action(q, EventType.ARV, jobs))
solver = SolverCTMC(comp)
solver.getActTable()                       # Burst.arr, Q.DEP[Jobs], Q.ARV[Jobs], Snk.ARV[Jobs], ...
solver.getAvgAct(q, EventType.DEP, jobs)
```

An embedded `Network` reproduces SolverCTMC exactly: the embedding reads the
per-event arcs of SolverCTMC's own sync-action generator (see `embed.py`), so
vanishing states, blocking, Petri-net firings and fork firings are LINE's. A
node action is keyed `(node, EventType, class | mode)` and shown as
`'Node.EVENT[index]'`; a routing hop through a ClassSwitch, a Sink or a
stateless Router carries those nodes' `ARV`/`DEP` keys too. A hand agent may
inject arrivals of an OPEN class into a node, or join a node's events as a
passive observer or gate (`comp.synchronize(comp.action(q, EventType.DEP,
jobs), gate.action('pass'))`). An `Environment` is a stage agent with racing
phase-type clocks (or kernel arcs) over its stage networks, carrying the state
across a switch with the arc's reset; a `LayeredNetwork` is embedded through
LINE's `LQN2QN`; a `MarkovProcess` or `MarkovChain` is one agent (the latter in
discrete time, CTMC only); a `Workflow` is a renewal agent labelled by activity.
Call `comp.refresh()` after changing an embedded model.

The `atomic_transfer.py` example synchronizes two input agents and two output
agents in one event. `fork_join.py` uses an atomic fork, two independently
timed branches and a coordinator that releases the job on the last completion.
The latter covers one closed job; multiple jobs, matching and general LINE
fork–join policies require further modelling and validation. `inap` and
`inaprc` support finite multi-party events when all passive participants are
enabled in every state; they remain approximations.

`SolverCTMC(model)` uses the same finite CTMC backend as `SolverAG(model)`;
it provides the generator, labelled event filters, state and action tables,
stationary probabilities and transient probabilities from the declared initial
distribution. `SolverCTMC(model, method='mdd')` also supports a restricted
active/passive subset using MDD level aggregation. MDD requires deterministic
initial states and an irreducible reachable chain, does not support minimum-rate
events, and currently returns marginal state probabilities only. It is reported
as approximate unless the implementation's no-aggregation check certifies it.
The MDD reachability and irreducibility checks currently enumerate reachable
states and edges, although they do not build a global generator. The default
may fall back to MDD when the finite explicit state/memory limit is exceeded;
the selected method and fallback reason are recorded in the table attributes.

`SolverSSA(model)` samples the same finite event semantics on demand without
building a joint state space. `method='nrm'` uses next-reaction clocks and
updates clocks whose participants changed. Both support atomic active/passive
and minimum-rate events, marked self-events and shared MMAP phases. The state
and action tables are time averages with statistical metadata; choose `events`
(or `samples`), `seed` and `warmupfrac`. Confidence intervals, finite-horizon
analysis, paths and non-Markovian clocks are not yet available for LAL SSA.
If the path reaches an absorbing state, the tables report its limiting
occupancy and zero long-run event rates.

`SolverMAM(model)` supports finite QBDs, a single unbounded QBD queue,
open exponential Jackson networks, and conditional network decompositions.
Unbounded queues come from an embedded open `Network`: SolverMAM lowers its
Queue nodes (one open class each, Exp service on c servers or PH service on one
server, infinite or finite capacity, a full queue losing its arrivals under
DROP) and its Sources, together with hand agents that inject arrivals, into the
level and source agents its methods recognize (`mam_lowering.py`), keeping
LINE's event keys as labels. `getQueueTable()` reports measures for those
queues, and `getMAMResult()` identifies the selected method and exactness.
`getCompositionCapabilities()` and `getMAMDiagnostics()` expose the conditions
and approximations. For routed marked networks, visit thinning and any
Poisson approximation of repeated visits are explicitly recorded. Queue
response time uses Little's law from accepted entry to departure, including
time blocked at the queue's output.

When `SolverMAM(model)` reduces the offered traffic of a QBD level agent
(`lal_traffic_method='compress'` or `'interpos'`, or the default policy once
the exact phase limit is exceeded), the independent marked sources are replaced
by one fitted MMAP, and the source phases have no valid inverse mapping. The
state table then reports `Probability = NaN` on every row of every source
(non-level) agent, and the action table reports `Throughput = NaN` on every
`<source>._phase` row and on any label the reduced model does not fire. These
NaNs mean "not computed", not zero; `result.traffic['unavailable']` names them
and `result.traffic` carries the rate and count-covariance fit errors, which are
normalized per mark and by the corresponding count variances. Native network
decomposition also reports when service-phase-dependent routing is replaced by
mean routing probabilities or correlated service resets by independent PH
services; affected service-clock state probabilities are unavailable.

`get_struct()` is optional and derives a fresh finite CTMC for inspection. It
does not return a LINE `NetworkStruct`. SolverAG detects composition edits and
recomputes its results on the next query.

By default SolverAG analyzes a finite composition by explicitly building its
CTMC. The state table contains `Agent`, `State`, `Probability`; the action table
contains `Action`, `Throughput`. Both tables and the result identify the method
as `ctmc`. This first path supports at most 1,000 reachable states and 256 MiB
of estimated dense matrices; for multiple closed classes it calculates the
absorption weights from the declared initial state. It
does not provide queueing-network metrics. Ordinary network models continue to
use the existing AG backend.

`SolverAG(model, method='inap')` and `method='inaprc'` also support finite agents with
synchronizations when each passive action is enabled in every local state and
each isolated agent is irreducible. `inap` averages state-wise reversed rates;
`inaprc` uses a rate-conserving fixed point. Each result exposes `converged`,
`iterations`, `reversed_rates`, and
`rcat_residual`. It is reported as approximate even if the residual is small:
the residual alone does not establish every product-form condition or uniqueness
of the global equilibrium. Blocking interactions are refused by this method.
`solver.getAGDiagnostics()` also reports reversed rates by local state, the
fixed-point change, structural conditions and autonomous irreducibility. For a
small finite model, `solver.getAGDiagnostics(compare_ctmc=True)` compares the
normalized product of the local marginals with the reachable CTMC stationary
distribution and reports numerical errors, including marginal and action
throughput errors. The product's mass on states the CTMC never reaches is
reported separately as `unreachable_product_mass`, and
`unconditioned_total_variation` includes it; the other errors are conditioned
on the reachable states. This comparison is numerical, not a general product-form
proof. The default uses finite CTMC analysis when it fits;
if that exceeds the state limit (`lal_ctmc_max_states`, 1000 reachable states
by default) or the dense-memory limit and decomposition is supported,
it tries the exact rational certificate below and otherwise falls back to
`inaprc` or `meanfield`, recording the reason in the result tables.

`SolverAG(model, method='meanfield')` approximates joint agent states as
independent local marginals. It supports blocked passive actions, multi-party
events and general finite minimum-rate synchronizations. For minimum events it
computes the expectation of the minimum over the local rate distributions,
not the minimum of their means. Results remain approximate even if the fixed
point converges; correlations and population constraints can produce errors.
Each local chain must remain irreducible, and uniqueness of the mean-field
fixed point is not established.

`SolverAG(model, method='grouped', groups=[['Producer', 'Server']])` keeps
the declared agents' joint states and applies mean-field independence only
between groups. Agents not listed form singleton groups. Group-local states are
generated by projecting possible event effects; this can include combinations
that are unreachable in the global model. Each projected group is limited to
256 states by default (`group_max_states`), with a separate 256 MiB local-matrix
limit. With multiple groups the result is approximate and local group chains
must be irreducible. Putting every agent in one group uses the exact reachable
finite CTMC, including initial distributions and reducible chains, subject to
the group state and CTMC memory limits. `getAGDiagnostics()` reports group
sizes and `compare_ctmc=True` compares the product of group distributions,
as well as local marginals and action rates, against the finite CTMC.

`SolverAG(model, method='rcat')` requests a conservative product-form proof.
`SolverAG.listLALMethods()` lists the methods for compositions; use
`solver.supportsModelMethod(method)` to check structural prerequisites.
The implementation reconstructs candidate rational rates and verifies local
stationary and reversed-rate equations exactly for the binary input rates. It
requires either autonomous irreducibility for every agent or, for models with
at most 10,000 Cartesian states, verified full reachability. For a
multi-party event, all but at most one passive kernel must preserve its local
stationary distribution. The certificate is sufficient, not necessary: models
outside this subset may have a product form but are refused by this method.
The bounded search supports at most 12 states per agent and 12 synchronized
actions. A minimum-rate synchronization can be lowered only when one
active supplier is enabled and is the bottleneck in every local-state
combination, and all other suppliers are enabled in every state. The lowering
and certificate are exposed in `getAGDiagnostics()`. This is not general PIT
support or a solver for arbitrary state-dependent minimums.

A MAP or MMAP is declared by hand as one agent whose states are its phases,
with an action for the off-diagonal `D0` moves and one per mark; diagonal marked
events remain observable self-events. A LINE `MAP`, `MarkedMAP` or phase-type
law reaches a composition by embedding the `Network` whose Source or Queue
carries it. The finite-agent file format can be loaded as a composition with
`Composition.from_file(path)` or `Composition.from_string(text)`; it declares
states, an `initial` state or distribution (`initial [0.25, 0.75];`, one
probability per declared state, as `Agent.set_initial_distribution` does), `rate`,
`passive` and `immediate` (with `weight` and `priority`) actions, and
`synchronize`/`synchronize_min` lines:

```text
agent Workload {
    state phase_0, phase_1;
    initial phase_0;
    phase_0: (_phase, rate = 1) -> phase_1;
    phase_1: (_phase, rate = 2) -> phase_0;
    phase_0: (ordinary, rate = 3) -> phase_0;
    phase_1: (control, rate = 3) -> phase_1;
}
```

This finite-agent grammar and the experimental high-level tutorial format are
still separate parsers; `Composition.from_file` accepts the finite-agent grammar.

Run from the repository root:

```sh
PYTHONPATH=python python3 python/examples/advanced/lal/handshake.py
PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONPATH=python python3 -m pytest python/tests/test_lal_poc.py -q
```

The example sends the reachable generator to LINE's `ctmc_solve`. The optional
`get_struct()` inspection currently builds the full Cartesian product; SolverAG
instead generates only states reachable from the declared initial state.

The network, layered and environment declaration frontends
(`python/examples/advanced/lal/README.md`) build LINE model objects from text,
accept every Markovian law, refuse any other, and embed into a composition with
`Composition.add`. The product-form certificate covers only the sufficient
cases described above, and does not establish all RCAT conditions.
