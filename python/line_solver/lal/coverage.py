"""Coverage matrix of LAL against the model features LINE can declare.

LAL captures ALL and ONLY the Markovian models LINE declares. This module is
the checked-in record of that claim, one row per feature, so that a feature
LINE gains and LAL does not cover shows up as a missing row rather than as a
silent gap. ``coverage_table()`` returns it as a DataFrame; ``_kb/18-lal.md``
carries the same matrix in prose.

Columns:

* ``Family`` and ``Feature`` -- what LINE declares;
* ``Status`` -- ``accepted``, ``refused`` (outside the Markovian scope, with
  ``LINE:unsupported:NonMarkovian`` or the named error) or ``gap`` (Markovian,
  but not yet expressible, with the reason);
* ``Hand`` -- expressible by hand-declared agents;
* ``Embedded`` -- expressible by embedding the LINE object;
* ``Solvers`` -- LAL solver paths that interpret it;
* ``Reason`` -- the refusal or gap reason.
"""
from __future__ import annotations

ALL = 'CTMC, SSA(serial)'
_ROWS = []


def _row(family, feature, status, hand, embedded, solvers, reason=''):
    _ROWS.append((family, feature, status, hand, embedded, solvers, reason))


# --- laws -------------------------------------------------------------------
# MMPP is the MAP (Q - diag(lambda), diag(lambda)) and MarkedMMPP the MMAP with
# diagonal marked blocks; each is stored, gated and solved as that process.
for law in ('Exp', 'Erlang', 'HyperExp', 'PH', 'APH', 'Coxian', 'Cox2', 'MAP', 'MMPP2', 'MMPP',
            'MarkedMAP (MMAP)', 'MarkedMMPP', 'MPH'):
    _row('Law', law, 'accepted', 'yes (phases as states)', 'yes', ALL + ', MAM where recognized')
_row('Law', 'BMAP (arrivals)', 'accepted', 'yes (phases as states)', 'yes', ALL,
     'a batch arc departs the Source once per job and lands each job where it is routed; a BMAP '
     'service (bulk server) is refused by SolverCTMC')
_row('Law', 'Immediate', 'accepted', 'yes (immediate action)', 'yes', ALL,
     'zero-time: vanishing states are eliminated')
_row('Law', 'Disabled', 'accepted', 'yes (no transition)', 'yes', ALL)
for law in ('Det', 'Uniform', 'Gamma', 'Pareto', 'Weibull', 'Lognormal', 'LogLogistic', 'Normal',
            'Expolynomial', 'MassAtOrigin', 'Defective', 'Prior', 'MultivariateNormal'):
    _row('Law', law, 'refused', 'no', 'no', '', 'non-Markovian holding time')
for law in ('ME', 'CME', 'RAP'):
    _row('Law', law, 'refused', 'no', 'no', '', 'matrix-exponential law with no CTMC representation in general')
for law in ('DMAP', 'MMDP', 'MMDP2'):
    _row('Law', law, 'refused', 'no', 'no', '', 'discrete-time process')
for law in ('NHPP', 'NNPP', 'MAPt', 'PHt', 'MMAPt', 'MPHt', 'BMMAPt'):
    _row('Law', law, 'refused', 'no', 'no', '', 'time-inhomogeneous process')
for law in ('Geometric', 'Binomial', 'NegBinomial', 'Poisson', 'Zipf', 'Empirical', 'Bernoulli',
            'DiscreteUniform', 'DiscreteSampler', 'EmpiricalCdf'):
    _row('Law', f'{law} (holding time or batch size)', 'refused', 'no', 'no', '',
         'discrete law; accepted only as a cache popularity or fork task count')
_row('Law', 'Replayer, Trace', 'refused', 'no', 'no', '', 'trace-driven')

# --- network nodes and features ---------------------------------------------
for node in ('Source', 'Sink', 'Queue', 'Delay', 'Router', 'ClassSwitch', 'Fork', 'Join', 'Cache', 'Place',
             'Transition', 'Logger'):
    _row('Node', node, 'accepted', 'yes (agents with typed state)', 'yes, one agent per node', ALL,
         'non-stateful nodes are agents on the routing paths they lie on (sn.rtnodes)')
for sched in ('FCFS', 'LCFS', 'LCFSPR', 'LCFSPI', 'PS', 'DPS', 'GPS', 'INF', 'RAND/SIRO', 'HOL', 'SEPT', 'LEPT',
              'POLLING', 'LPS', 'PSPRIO/DPSPRIO/GPSPRIO', 'FCFS/LCFS priority and preemptive variants',
              'PAS/OI', 'RR', 'EXT (at a Source)'):
    _row('Scheduling', sched, 'accepted', 'yes', 'yes', ALL)
for sched in ('EDD', 'EDF', 'SETF', 'FSP'):
    _row('Scheduling', sched, 'refused', 'no', 'no', '',
         'deadline/elapsed-time policies need a per-job clock outside a memoryless CTMC')
for sched in ('SJF', 'LJF', 'SRPT', 'SRPTPRIO', 'PSJF', 'LRPT', 'FB/LAS'):
    _row('Scheduling', sched, 'refused', 'no', 'no', '',
         'size-based policies order jobs by their size, remaining or attained service, a per-job '
         'quantity outside a memoryless CTMC; SolverCTMC refuses them in every codebase')
for routing in ('PROB', 'RAND', 'RROBIN', 'WRROBIN', 'JSQ', 'SQ', 'SDR', 'FIRING', 'DISABLED'):
    _row('Routing', routing, 'accepted', 'yes (functional weights for state-dependent rules)', 'yes', ALL)
for feature in ('finite capacity, drop rules (DROP, BAS, BBS, RSRD, WAITQ)',
                'multiserver, heterogeneous servers', 'load/class/joint/global dependence',
                'class priorities', 'reneging (Exp patience)', 'retrial (Exp, unlimited)', 'balking',
                'breakdown and repair', 'polling (switchover)', 'switchover times',
                'negative signals and catastrophes', 'immediate feedback', 'marked arrivals (MMAP)',
                'cache replacement RR/FIFO/SFIFO/LRU/HLRU/CLIMB/QLRU, item sizes, retrieval',
                'fork-join (closed classes)', 'Petri-net modes, inhibitors, priorities, weights, firing-rate dependence'):
    _row('Network feature', feature, 'accepted', 'yes', 'yes', ALL)
_row('Network feature', 'finite capacity regions (DROP or WAITQ)', 'accepted', 'yes', 'yes', ALL,
     "read from SolverCTMC's augmented region generator: a refused job's arc carries its departure but "
     'no arrival, and a release carries the arrival of each job it lets in')
_row('Network feature', 'fork-join with open classes, quorum or partial joins', 'accepted', 'yes', 'yes', ALL,
     'a partial join fires on its quorum; an open chain through a Fork is truncated at the cutoff, '
     'which is how many fork-join jobs may be in progress at once')
_row('Network feature', 'server parallelism (FCFS)', 'accepted', 'yes', 'yes', ALL,
     'a class-r job holds n_r servers for its whole service; head-of-line jobs start while they fit')
_row('Network feature', 'setup and delay-off (FCFS)', 'accepted', 'yes', 'yes', ALL,
     'servers are OFF, in SETUP, ACTIVE or in DELAYOFF, with SETUP and DELAYOFF clock actions; '
     'SolverCTMC serves it at FCFS stations')
_row('Network feature', 'retrial with an attempt limit (open class, LINEAR policy)', 'accepted', 'yes', 'yes', ALL,
     'the orbit is split by the retries each job has failed; a job failing its last allowed retry is lost')
_row('Network feature', 'batch arrivals (Source.set_arrival_batch)', 'refused', 'no', 'no', '',
     'discrete batch-size law (a BMAP expresses Markovian batches)')
_row('Network feature', 'fluid places and transitions', 'refused', 'no', 'no', '', 'fluid, not a CTMC')
_row('Network feature', 'Markovian features SolverCTMC refuses', 'gap', 'case by case', 'no', '',
     "the embedding reads SolverCTMC's generator, so its refusal is the embedding's")

# --- other families -----------------------------------------------------------
_row('Family', 'Environment (competing PH clocks, kernel arcs)', 'accepted', 'yes', 'yes', ALL,
     'reset: keep, queue-length maps (clear, callables), resetStateFun')
_row('Family', 'Environment with a non-Markovian holding law', 'refused', 'no', 'no', '', 'semi-Markov')
_row('Family', 'LayeredNetwork (infinite-server tasks)', 'accepted', 'yes', 'yes, through LQN2QN', ALL,
     "LINE's own LQN2QN translation; what it refuses, LAL refuses")
_row('Family', 'LayeredNetwork with a finite task multiplicity', 'accepted', 'yes', 'yes, through LQN2QN', ALL,
     'LQN2QN admits a finite-multiplicity task through a WAITQ finite capacity region, which embeds '
     '(see the finite capacity regions row)')
_row('Family', 'MarkovProcess', 'accepted', 'yes', 'yes, one agent', ALL)
_row('Family', 'MarkovChain', 'accepted', 'yes (discrete-time agent)', 'yes, one agent', 'CTMC',
     'one part only; throughputs are per-step frequencies; SSA refuses it')
_row('Family', 'Workflow (series-parallel)', 'accepted', 'yes', 'yes, labelled by activity', ALL)
_row('Family', 'Workflow (not series-parallel)', 'accepted', 'yes', 'yes, completion events only', ALL,
     "LINE's block reduction does not attribute phases to activities")


def coverage_table():
    """The coverage matrix as a DataFrame (one row per feature)."""
    import pandas as pd
    return pd.DataFrame(_ROWS, columns=['Family', 'Feature', 'Status', 'Hand', 'Embedded', 'Solvers', 'Reason'])
