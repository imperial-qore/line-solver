"""
WorkflowNet - A Workflow Net (WF-net) model for performance analysis.

Native-Python twin of matlab/src/api/wfn/WorkflowNet.m, which is the reference.

A WF-net (van der Aalst, 1997/98) is a Petri net with exactly one source place
i (no incoming arcs), exactly one sink place o (no outgoing arcs), and every
place and transition on a directed path from i to o. A case is one token put
in i; it is complete when one token reaches o.

WorkflowNet does not have a solver of its own. It checks that the net is a
WF-net and that it is sound, and then either analyses one case exactly or
compiles the net into an ordinary Network:

    validate()                 structural WF-net conditions
    check_soundness(k)         k-soundness on the reachability graph
    get_cycle_time()           exact phase-type law of the case duration of one
                               case without contention (any sound net, PH timing)
    get_cycle_time_analysis()  moments, CDF, percentiles, expected firings per
                               transition and expected token-time per place
    get_resource_loads(lam)    per-resource load of an open stream of cases
    to_workflow()              equivalent Workflow, for block-structured nets
    to_network('forkjoin')     fork-join queueing network, block-structured nets
    to_network('spn')          stochastic Petri net with a case-counter place,
                               any sound net
    get_case_metrics(solver)   case throughput, WIP, cycle time and resource
                               utilisation from a solver of a compiled network

TIMING. A timed transition fires after a phase-type delay (Exp, Erlang,
HyperExp, Coxian, Cox2, APH, PH) under race semantics with enabling memory: a
transition disabled by a conflicting firing loses its progress. An immediate
transition fires in zero time; among the enabled immediate transitions only
those of the highest priority fire, chosen with probability proportional to
their weights.

SEMANTICS OF THE TWO NETWORK TARGETS WITH MANY CASES. The fork-join target
keeps case identity, since LINE joins only synchronise siblings of the same
job. The SPN target uses uncoloured tokens, so an AND-join may pair tokens of
different cases; its case-counter place gives the mean number of cases in the
system and, by Little's law, the exact mean cycle time under that semantics.
Percentiles are not available from it.

Example:
    wfn = WorkflowNet('SimpleWFN')
    i = wfn.add_place('i'); p = wfn.add_place('p'); o = wfn.add_place('o')
    t1 = wfn.add_transition('Task1', Exp(1.0))
    t2 = wfn.add_transition('Task2', Exp(2.0))
    wfn.add_arc(i, t1); wfn.add_arc(t1, p)
    wfn.add_arc(p, t2); wfn.add_arc(t2, o)
    is_sound, report = wfn.check_soundness()
    ph = wfn.get_cycle_time()          # hypoexponential, mean 1.5

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

from collections import deque
from dataclasses import dataclass, field
from math import factorial
from typing import Any, Callable, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import scipy.linalg
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from line_solver.api.io.errors import (LineInputError, LineInternalError, LineNumericalError,
                                       LineUnsupportedError)
from line_solver.constants import GlobalConstants, SchedStrategy
from line_solver.distributions.base import Distribution
from line_solver.distributions.continuous import Erlang, Exp, HyperExp, Immediate
from line_solver.distributions.markovian import MAP, PH, MarkedMAP
from line_solver.lang.classes import ClosedClass, OpenClass
from line_solver.lang.network import Network
from line_solver.lang.nodes import (Delay, Fork, Join, Place, Queue, Router, Sink, Source,
                                    TimingStrategy, Transition)
from line_solver.lang.workflow import Workflow

from .wfn_arc import WFNArc
from .wfn_place import WFNPlace
from .wfn_resource import WFNResource
from .wfn_transition import WFNTransition

# Names prefixed so that compiled networks never collide with user names.
RESERVED_PREFIX = 'wfn_'


def _input(msg, kind='Model'):
    return LineInputError(msg, error_id='LINE:input:%s' % kind)


def _unsupported(msg, kind='Structure'):
    return LineUnsupportedError(msg, error_id='LINE:unsupported:%s' % kind)


@dataclass
class SoundnessReport:
    """Result of WorkflowNet.check_soundness; markings are integer vectors over places."""
    k: int = 1
    verdict: str = 'unknown'          # 'sound', 'unsound' or 'unknown'
    state_space_size: int = 0
    deadlocks: List[np.ndarray] = field(default_factory=list)
    no_option_to_complete: List[np.ndarray] = field(default_factory=list)
    improper_completion: List[np.ndarray] = field(default_factory=list)
    dead_transitions: List[str] = field(default_factory=list)
    unbounded: bool = False
    unbounded_witness: Optional[np.ndarray] = None
    unbounded_or_too_large: bool = False
    witnesses: List[str] = field(default_factory=list)

    def __str__(self) -> str:
        return WorkflowNet.format_report(self)


@dataclass
class CycleTimeAnalysis:
    """Result of WorkflowNet.get_cycle_time_analysis."""
    ph: PH
    mean: float
    moments: np.ndarray               # first three raw moments
    variance: float
    scv: float
    zero_time_prob: float             # probability that a case completes in zero time
    cdf: Callable                     # t -> P(duration <= t)
    percentile: Callable              # q in (0,1) -> q-quantile
    firings: pd.DataFrame             # Transition, ExpectedFirings
    place_time: pd.DataFrame          # Place, ExpectedTokenTime
    num_states: int                   # number of tangible transient states


@dataclass
class CaseMetrics:
    """Result of WorkflowNet.get_case_metrics."""
    target: str                       # 'forkjoin' or 'spn'
    mode: str                         # 'open' or 'closed'
    throughput: float = float('nan')  # cases completed per unit time
    wip: float = float('nan')         # mean number of cases in the system
    cycle_time: float = float('nan')  # mean case cycle time (Little's law)
    resources: pd.DataFrame = None    # Resource, Servers, Utilization
    tasks: pd.DataFrame = None        # Task, RespT (forkjoin) or Task, InService (spn)
    places: pd.DataFrame = None       # Place, QLen (spn only)


def _tree_eps():
    return {'type': 'eps', 't': -1, 'kids': [], 'probs': [], 'q': 0.0}


def _tree_collapse(kind, kids, probs):
    if not kids:
        return _tree_eps()
    if len(kids) == 1:
        return kids[0]
    return {'type': kind, 't': -1, 'kids': kids, 'probs': probs, 'q': 0.0}


def _tree_seq(parts):
    kids = []
    for p in parts:
        if p['type'] == 'eps':
            continue
        if p['type'] == 'seq':
            kids.extend(p['kids'])
        else:
            kids.append(p)
    return _tree_collapse('seq', kids, [])


def _tree_and(parts):
    kids = []
    for p in parts:
        if p['type'] == 'eps':
            continue
        if p['type'] == 'and':
            kids.extend(p['kids'])
        else:
            kids.append(p)
    return _tree_collapse('and', kids, [])


def _tree_xor(parts, probs):
    kids = []
    pr = []
    for p, pj in zip(parts, probs):
        if p['type'] == 'xor':
            kids.extend(p['kids'])
            pr.extend([pj * x for x in p['probs']])
        else:
            kids.append(p)
            pr.append(pj)
    if all(x['type'] == 'eps' for x in kids):
        return _tree_eps()
    return {'type': 'xor', 't': -1, 'kids': kids, 'probs': pr, 'q': 0.0}


def _tree_loop(do_part, redo_part, q):
    return {'type': 'loop', 't': -1, 'kids': [do_part, redo_part], 'probs': [], 'q': q}


def _bfs(A, starts) -> np.ndarray:
    """Nodes reachable from STARTS in the boolean adjacency matrix A (dense or sparse)."""
    A = sp.csr_matrix(A)
    n = A.shape[0]
    visited = np.zeros(n, dtype=bool)
    starts = list(np.atleast_1d(starts))
    visited[starts] = True
    queue = deque(starts)
    while queue:
        cur = queue.popleft()
        row = A.indices[A.indptr[cur]:A.indptr[cur + 1]]
        for nxt in row:
            if not visited[nxt]:
                visited[nxt] = True
                queue.append(nxt)
    return visited


def _enabling_degree(Pre, m) -> np.ndarray:
    nT = Pre.shape[1]
    deg = np.zeros(nT)
    for t in range(nT):
        ins = np.nonzero(Pre[:, t])[0]
        deg[t] = np.min(np.floor(m[ins] / Pre[ins, t]))
    return deg


def _untimed_reachability(Pre, C, m0, cap):
    """
    Breadth-first reachability graph of a P/T net.

    E rows are (from, to, transition). STATUS is 'complete', 'cap' or
    'unbounded'; for the latter WITNESS holds the covering marking and the
    ancestor it strictly covers.
    """
    nT = Pre.shape[1]
    M = [np.array(m0, dtype=int)]
    parent = [-1]
    keys = {tuple(M[0]): 0}
    E = []
    head = 0
    while head < len(M):
        m = M[head]
        for t in range(nT):
            if np.all(m >= Pre[:, t]):
                m2 = m + C[:, t]
                key = tuple(m2)
                to = keys.get(key)
                if to is None:
                    a = head
                    while a >= 0:
                        if np.all(m2 >= M[a]) and np.any(m2 > M[a]):
                            return np.array(M), E, 'unbounded', (m2, M[a].copy())
                        a = parent[a]
                    if len(M) >= cap:
                        return np.array(M), E, 'cap', None
                    M.append(m2)
                    parent.append(head)
                    to = len(M) - 1
                    keys[key] = to
                E.append((head, to, t))
        head += 1
    return np.array(M), E, 'complete', None


def _after_firing(m, ph, dc, t, Pre, ord_):
    """
    Marking and phases after transition T fires.

    Phases of transitions disabled by the firing are dropped (enabling
    memory), and so is the phase of T itself, which starts a fresh firing if
    it is still enabled.
    """
    m2 = m + dc
    deg = _enabling_degree(Pre, m2)
    ph2 = ph.copy()
    ph2[deg == 0] = 0
    ph2[t] = 0
    ph2[ord_ <= 1] = 0
    return np.concatenate([m2, ph2])


def _ph_representation(dist, name):
    # Exp, Erlang, HyperExp and the PH family (APH, Coxian, Cox2); MAPs, marked
    # processes, ME, RAP and MMDP are not renewal phase-type laws
    if isinstance(dist, (Exp, Erlang, HyperExp, PH)):
        alpha = np.asarray(dist.getInitProb(), dtype=float).ravel()
        S = np.atleast_2d(np.asarray(dist.getD0(), dtype=float))
        if abs(np.sum(alpha) - 1) > GlobalConstants.CoarseTol or np.any(alpha < -GlobalConstants.FineTol):
            raise _unsupported('The firing law of transition "%s" has a defective or negative initial vector.'
                               % name, 'Distribution')
        return alpha, S
    raise _unsupported(('Transition "%s" has a %s firing law; the exact single-case analysis needs a phase-type '
                        'law (Exp, Erlang, HyperExp, Coxian, Cox2, APH, PH). Compile with to_network(\'spn\') and '
                        'use a simulator (SolverSSA, SolverLDES) for other laws.') % (name, type(dist).__name__),
                       'Distribution')


def _ph_cdf(alpha, Q, t):
    tt = np.atleast_1d(np.asarray(t, dtype=float))
    F = np.zeros(tt.shape)
    e = np.ones(Q.shape[0])
    for j, tj in enumerate(tt):
        if tj <= 0:
            F[j] = 1 - np.sum(alpha)
        else:
            F[j] = 1 - alpha @ scipy.linalg.expm(Q * tj) @ e
    return F if np.ndim(t) > 0 else float(F[0])


def _ph_quantile(alpha, Q, q, mu):
    qq = np.atleast_1d(np.asarray(q, dtype=float))
    x = np.zeros(qq.shape)
    for j, qj in enumerate(qq):
        if not (0 < qj < 1):
            raise _input('Percentile levels must lie in (0,1).', 'Argument')
        if _ph_cdf(alpha, Q, 0.0) >= qj:
            x[j] = 0.0
            continue
        hi = mu
        while _ph_cdf(alpha, Q, hi) < qj:
            hi = 2 * hi
        lo = 0.0
        for _ in range(200):
            mid = (lo + hi) / 2
            if _ph_cdf(alpha, Q, mid) < qj:
                lo = mid
            else:
                hi = mid
            if hi - lo <= 1e-12 * max(1.0, hi):
                break
        x[j] = (lo + hi) / 2
    return x if np.ndim(q) > 0 else float(x[0])


def _choice_resolvable(comp, head_imm, head_prio, place_name):
    ok = all(head_imm[c] for c in comp) and all(head_prio[c] == head_prio[comp[0]] for c in comp)
    why = ''
    if not ok:
        why = ('the choice at place "%s" is not resolved by immediate transitions of equal priority, so it is a '
               'race or a priority choice that the block structure cannot express') % place_name
    return ok, why


def _name_list(objs, idx):
    s = ', '.join('"%s"' % objs[j].name for j in idx)
    return s if s else 'none'


def _line_servers(servers):
    # a LINE Transition spells an unlimited server count as MaxInt
    return GlobalConstants.MaxInt if not np.isfinite(servers) else int(servers)


def _set_transition_timing(line_t, m, w, servers):
    if w.timing == TimingStrategy.IMMEDIATE:
        line_t.set_timing_strategy(m, TimingStrategy.IMMEDIATE)
        line_t.set_firing_weights(m, w.weight)
        line_t.set_firing_priorities(m, w.priority)
    else:
        line_t.set_timing_strategy(m, TimingStrategy.TIMED)
        line_t.set_distribution(m, w.distribution)
        line_t.set_number_of_servers(m, _line_servers(servers))
        line_t.set_firing_priorities(m, w.priority)


class WorkflowNet:
    """
    A Workflow Net (WF-net) model for performance analysis; see the module docstring.

    Attributes:
        places, transitions, arcs: elements of the net, in creation order
        source_place, sink_place: source i and sink o, set by validate() if not given
        resources: WFNResource objects
        arrival_process: interarrival distribution of cases (open analysis), or None
        closed_cases: number of concurrent cases (closed analysis), 0 = open
        state_cap: largest reachability graph explored before giving up
    """

    ReservedPrefix = RESERVED_PREFIX

    def __init__(self, name: str):
        self.name = name
        self.places: List[WFNPlace] = []
        self.transitions: List[WFNTransition] = []
        self.arcs: List[WFNArc] = []
        self.source_place: Optional[WFNPlace] = None
        self.sink_place: Optional[WFNPlace] = None
        self.resources: List[WFNResource] = []
        self.arrival_process: Optional[Distribution] = None
        self.closed_cases: int = 0
        self.state_cap: float = 1e5
        self._place_map: Dict[str, int] = {}
        self._transition_map: Dict[str, int] = {}
        self._compiled: Optional[Dict[str, Any]] = None

    # ------------------------------------------------------------------ building

    def add_place(self, name: str, initial_marking: int = 0) -> WFNPlace:
        """
        Add a place. INITIAL_MARKING is informational: the analyses always
        start from k tokens in the source place, as WF-net soundness does.
        """
        name = str(name)
        self._check_new_name(name)
        place = WFNPlace(self, name, initial_marking)
        place.index = len(self.places)
        self.places.append(place)
        self._place_map[name] = place.index
        return place

    def add_transition(self, name: str, distribution=None, timing=None, servers=None,
                       priority=None, weight=None) -> WFNTransition:
        """
        Add a transition.

        Args:
            name: Transition name
            distribution: Firing-time distribution (default Exp(1)); an Immediate
                distribution makes the transition immediate
            timing: TimingStrategy.TIMED or TimingStrategy.IMMEDIATE
            servers: Concurrent firings allowed (default inf, i.e. no contention
                unless a resource is assigned)
            priority: Firing priority of an immediate transition (default 1)
            weight: Firing weight of an immediate transition (default 1)
        """
        if distribution is None:
            distribution = Exp(1)
        if timing is None:
            timing = TimingStrategy.IMMEDIATE if isinstance(distribution, Immediate) else TimingStrategy.TIMED
        if servers is None:
            servers = np.inf
        if priority is None:
            priority = 1
        if weight is None:
            weight = 1
        if timing == TimingStrategy.IMMEDIATE:
            distribution = Immediate.getInstance()
        elif isinstance(distribution, Immediate):
            raise _input('Timed transition "%s" cannot have an Immediate distribution; declare it '
                         'TimingStrategy.IMMEDIATE.' % name, 'Argument')
        if not servers >= 1:
            raise _input('Number of servers must be at least 1.', 'Argument')
        if not (weight > 0) or not (priority > 0):
            raise _input('Firing weight and priority must be positive.', 'Argument')
        name = str(name)
        self._check_new_name(name)
        transition = WFNTransition(self, name, distribution, timing, servers, priority, weight)
        transition.index = len(self.transitions)
        self.transitions.append(transition)
        self._transition_map[name] = transition.index
        return transition

    def add_arc(self, source, target, weight: int = 1) -> WFNArc:
        """
        Add an arc from a place to a transition or vice versa.

        SOURCE and TARGET are WFNPlace/WFNTransition objects of this net or
        their names; WEIGHT is a positive integer (default 1).
        """
        if isinstance(source, str):
            source = self._get_place_or_transition(source)
        if isinstance(target, str):
            target = self._get_place_or_transition(target)
        self._check_owned(source)
        self._check_owned(target)
        if (isinstance(source, WFNPlace) and isinstance(target, WFNPlace)) or \
                (isinstance(source, WFNTransition) and isinstance(target, WFNTransition)):
            raise _input('Arcs must connect a place to a transition or vice versa, not two places or two '
                         'transitions.')
        if not (weight >= 1) or weight != round(weight):
            raise _input('Arc %s -> %s has weight %g; arc weights must be positive integers.'
                         % (source.name, target.name, weight))
        arc = WFNArc(self, source, target, int(weight))
        self.arcs.append(arc)
        return arc

    def set_source(self, place) -> None:
        """Declare the source place (checked by validate)."""
        if isinstance(place, str):
            place = self.get_place(place)
        if not isinstance(place, WFNPlace):
            raise _input('Source must be a WFNPlace object.')
        self._check_owned(place)
        self.source_place = place

    def set_sink(self, place) -> None:
        """Declare the sink place (checked by validate)."""
        if isinstance(place, str):
            place = self.get_place(place)
        if not isinstance(place, WFNPlace):
            raise _input('Sink must be a WFNPlace object.')
        self._check_owned(place)
        self.sink_place = place

    def set_resource(self, transition, name: str, servers=None, scheduling=None) -> WFNResource:
        """
        Assign a shared resource to a timed transition.

        A resource is shared by every task that names it and by every case.
        Calling it again with an existing NAME reuses that resource; SERVERS
        and SCHEDULING, when given, update it.
        """
        if isinstance(transition, str):
            transition = self.get_transition(transition)
        if not isinstance(transition, WFNTransition):
            raise _input('First argument must be a transition.', 'Argument')
        self._check_owned(transition)
        if transition.timing == TimingStrategy.IMMEDIATE:
            raise _input('Immediate transition "%s" takes no time and cannot hold a resource.' % transition.name,
                         'Argument')
        if np.isfinite(transition.servers):
            raise _input(('Transition "%s" already limits its own concurrency to %d servers; a task is constrained '
                          'either by its own servers or by a shared resource, not both.')
                         % (transition.name, transition.servers), 'Argument')
        name = str(name)
        resource = next((r for r in self.resources if r.name == name), None)
        if resource is None:
            resource = WFNResource(name, 1 if servers is None else servers,
                                   SchedStrategy.FCFS if scheduling is None else scheduling)
            self.resources.append(resource)
        else:
            if servers is not None:
                resource.set_servers(servers)
            if scheduling is not None:
                resource.set_scheduling(scheduling)
        transition.resource = resource
        return resource

    def set_arrival_process(self, process, param=None) -> None:
        """
        Set the stream of cases for open analysis.

            set_arrival_process('poisson', rate)
            set_arrival_process('map', map_obj)
            set_arrival_process(dist)        any interarrival distribution
            set_arrival_process('none')      clears it
        """
        if isinstance(process, Distribution):
            self.arrival_process = process
            return
        kind = str(process).lower()
        if kind == 'none':
            self.arrival_process = None
        elif kind == 'poisson':
            if not np.isscalar(param) or isinstance(param, (str, bool)) or not (param > 0):
                raise _input('A Poisson stream needs a positive rate.', 'Argument')
            self.arrival_process = Exp(param)
        elif kind == 'map':
            if not isinstance(param, (MAP, MarkedMAP)):
                raise _input('A MAP stream needs a MAP object.', 'Argument')
            self.arrival_process = param
        else:
            raise _input('Unknown arrival process type: %s' % process, 'Argument')

    def set_closed_cases(self, k: int) -> None:
        """Set k concurrent cases (closed analysis); 0 = open."""
        if not np.isscalar(k) or isinstance(k, (str, bool)) or k < 0 or k != round(k):
            raise _input('The number of closed cases must be a non-negative integer.', 'Argument')
        self.closed_cases = int(k)

    def set_state_cap(self, cap) -> None:
        """Set the largest state space explored by the analyses."""
        if not np.isscalar(cap) or isinstance(cap, (str, bool)) or not (cap >= 1):
            raise _input('The state cap must be a positive number.', 'Argument')
        self.state_cap = cap

    def get_place(self, name) -> WFNPlace:
        """Get a place by name."""
        if isinstance(name, WFNPlace):
            return name
        name = str(name)
        if name not in self._place_map:
            raise _input('Place "%s" not found.' % name)
        return self.places[self._place_map[name]]

    def get_transition(self, name) -> WFNTransition:
        """Get a transition by name."""
        if isinstance(name, WFNTransition):
            return name
        name = str(name)
        if name not in self._transition_map:
            raise _input('Transition "%s" not found.' % name)
        return self.transitions[self._transition_map[name]]

    def get_incidence(self) -> Tuple[np.ndarray, np.ndarray]:
        """Input and output arc weights (Pre, Post), places x transitions."""
        nP = len(self.places)
        nT = len(self.transitions)
        Pre = np.zeros((nP, nT), dtype=int)
        Post = np.zeros((nP, nT), dtype=int)
        for arc in self.arcs:
            if isinstance(arc.source, WFNPlace):
                Pre[arc.source.index, arc.target.index] += arc.weight
            else:
                Post[arc.target.index, arc.source.index] += arc.weight
        return Pre, Post

    # ------------------------------------------------------------------ structure and soundness

    def validate(self) -> None:
        """
        Check the structural WF-net conditions.

        Requires exactly one place without incoming arcs (the source i),
        exactly one place without outgoing arcs (the sink o), and every place
        and transition on a directed path from i to o, which is strong
        connectivity once the arc o -> i is added. A declared source or sink
        must be that place. On success source_place and sink_place are set; on
        failure a LINE:input:Model error names the offending nodes.
        """
        if not self.places:
            raise _input('A workflow net must have at least one place.')
        if not self.transitions:
            raise _input('A workflow net must have at least one transition.')
        Pre, Post = self.get_incidence()
        for t, tr in enumerate(self.transitions):
            if not np.any(Pre[:, t]):
                raise _input('Transition "%s" has no input place, so it is not on a path from the source.' % tr.name)
            if not np.any(Post[:, t]):
                raise _input('Transition "%s" has no output place, so it is not on a path to the sink.' % tr.name)
        src_cand = list(np.nonzero(Post.sum(axis=1) == 0)[0])
        snk_cand = list(np.nonzero(Pre.sum(axis=1) == 0)[0])
        if len(src_cand) != 1:
            raise _input('A WF-net has exactly one source place (a place without incoming arcs); found %d: %s.'
                         % (len(src_cand), _name_list(self.places, src_cand)))
        if len(snk_cand) != 1:
            raise _input('A WF-net has exactly one sink place (a place without outgoing arcs); found %d: %s.'
                         % (len(snk_cand), _name_list(self.places, snk_cand)))
        src, snk = src_cand[0], snk_cand[0]
        if self.source_place is not None and self.source_place.index != src:
            raise _input('Place "%s" was declared the source, but "%s" is the only place without incoming arcs.'
                         % (self.source_place.name, self.places[src].name))
        if self.sink_place is not None and self.sink_place.index != snk:
            raise _input('Place "%s" was declared the sink, but "%s" is the only place without outgoing arcs.'
                         % (self.sink_place.name, self.places[snk].name))
        nP = len(self.places)
        nT = len(self.transitions)
        A = np.block([[np.zeros((nP, nP)), Pre > 0], [(Post > 0).T, np.zeros((nT, nT))]]) > 0
        fwd = _bfs(A, [src])
        bwd = _bfs(A.T, [snk])
        off = np.nonzero(~(fwd & bwd))[0]
        if off.size > 0:
            names = [self.places[j].name if j < nP else self.transitions[j - nP].name for j in off]
            raise _input('Not a WF-net: %s not on a path from source "%s" to sink "%s".'
                         % (', '.join('"%s"' % n for n in names), self.places[src].name, self.places[snk].name))
        self.source_place = self.places[src]
        self.sink_place = self.places[snk]

    def check_soundness(self, k: int = 1, state_cap=None) -> Tuple[bool, SoundnessReport]:
        """
        Decide k-soundness on the reachability graph.

        From the marking with K tokens in the source the net is k-sound when
        (1) the final marking, K tokens in the sink, is reachable from every
        reachable marking (option to complete), (2) no reachable marking puts
        K tokens in the sink together with other tokens (proper completion)
        and (3) every transition fires in some reachable marking (no dead
        transitions). The untimed net is explored, as soundness is a property
        of the net, not of its timing. A marking that strictly covers one of
        its ancestors proves the net unbounded, hence unsound. If STATE_CAP
        markings (default: the state_cap attribute) are explored first, the
        verdict is 'unknown', never 'sound'.

        Returns:
            (is_sound, report) with report a SoundnessReport.
        """
        if k is None:
            k = 1
        if state_cap is None:
            state_cap = self.state_cap
        if not np.isscalar(k) or isinstance(k, (str, bool)) or k < 1 or k != round(k):
            raise _input('k must be a positive integer.', 'Argument')
        k = int(k)
        self.validate()
        Pre, Post = self.get_incidence()
        nP = len(self.places)
        s = self.source_place.index
        o = self.sink_place.index
        m0 = np.zeros(nP, dtype=int)
        m0[s] = k
        mf = np.zeros(nP, dtype=int)
        mf[o] = k

        report = SoundnessReport(k=k)
        M, E, status, witness = _untimed_reachability(Pre, Post - Pre, m0, state_cap)
        report.state_space_size = M.shape[0]
        if status == 'unbounded':
            report.verdict = 'unsound'
            report.unbounded = True
            report.unbounded_witness = witness[0]
            report.witnesses.append('unbounded: %s strictly covers its ancestor %s'
                                    % (self._marking_string(witness[0]), self._marking_string(witness[1])))
            return False, report
        if status == 'cap':
            report.verdict = 'unknown'
            report.unbounded_or_too_large = True
            report.witnesses.append('state cap of %d markings reached before the reachability graph was complete'
                                    % state_cap)
            return False, report

        n = M.shape[0]
        is_final = np.all(M == mf, axis=1)
        outdeg = np.zeros(n, dtype=int)
        for (a, _, _) in E:
            outdeg[a] += 1
        for i in np.nonzero((outdeg == 0) & ~is_final)[0]:
            report.deadlocks.append(M[i].copy())
            report.witnesses.append('deadlock: %s enables no transition' % self._marking_string(M[i]))
        for i in np.nonzero((M[:, o] >= k) & ~is_final)[0]:
            report.improper_completion.append(M[i].copy())
            report.witnesses.append('improper completion: %s' % self._marking_string(M[i]))
        coreach = np.zeros(n, dtype=bool)
        if np.any(is_final):
            if not E:
                coreach = is_final.copy()
            else:
                Ea = np.array(E)
                Ar = sp.csr_matrix((np.ones(len(E)), (Ea[:, 1], Ea[:, 0])), shape=(n, n))
                coreach = _bfs(Ar, list(np.nonzero(is_final)[0]))
        for i in np.nonzero(~coreach)[0]:
            report.no_option_to_complete.append(M[i].copy())
            if outdeg[i] > 0:
                report.witnesses.append('no option to complete: from %s the final marking is unreachable'
                                        % self._marking_string(M[i]))
        fired = np.zeros(len(self.transitions), dtype=bool)
        for (_, _, t) in E:
            fired[t] = True
        for t in np.nonzero(~fired)[0]:
            report.dead_transitions.append(self.transitions[t].name)
            report.witnesses.append('dead transition: "%s" never fires' % self.transitions[t].name)
        is_sound = bool(np.any(is_final)) and not report.deadlocks and not report.improper_completion \
            and not report.no_option_to_complete and not report.dead_transitions
        report.verdict = 'sound' if is_sound else 'unsound'
        return is_sound, report

    # ------------------------------------------------------------------ single-case analysis

    def get_cycle_time(self) -> PH:
        """
        Exact case cycle time of one case without contention.

        The reachability graph of the timed net from one token in the source
        becomes an absorbing CTMC whose absorbing state is the final marking;
        immediate transitions are folded out of it, so the case duration is
        exactly phase-type for any sound net with phase-type timing,
        series-parallel or not. Requires 1-soundness.
        """
        return self.get_cycle_time_analysis().ph

    def get_cycle_time_analysis(self) -> CycleTimeAnalysis:
        """Full single-case analysis; see CycleTimeAnalysis for the fields."""
        alpha, Q, info = self._single_case_chain()
        n = Q.shape[0]
        if n == 0 or np.sum(alpha) <= GlobalConstants.FineTol:
            raise _unsupported('Every case of "%s" completes in zero time, so its cycle time has no phase-type law.'
                               % self.name)
        negQT = (-Q).T
        Nrow = np.linalg.solve(negQT, alpha)
        m = np.zeros(3)
        v = alpha.copy()
        for j in range(3):
            v = np.linalg.solve(negQT, v)
            m[j] = factorial(j + 1) * np.sum(v)
        variance = m[1] - m[0] ** 2
        firings = info['firings0'] + Nrow @ info['Rfire'] + Nrow @ info['Gfire']
        mean = m[0]
        return CycleTimeAnalysis(
            ph=PH(alpha, Q),
            mean=mean,
            moments=m,
            variance=variance,
            scv=variance / mean ** 2,
            zero_time_prob=1 - np.sum(alpha),
            cdf=lambda t: _ph_cdf(alpha, Q, t),
            percentile=lambda q: _ph_quantile(alpha, Q, q, mean),
            firings=pd.DataFrame({'Transition': [t.name for t in self.transitions],
                                  'ExpectedFirings': firings}),
            place_time=pd.DataFrame({'Place': [p.name for p in self.places],
                                     'ExpectedTokenTime': Nrow @ info['Mtang']}),
            num_states=n)

    def get_resource_loads(self, lam=None) -> pd.DataFrame:
        """
        Per-resource load of an open stream of cases.

        Returns a DataFrame with one row per resource and per task with a
        finite server count: the offered load LAM * sum_t E[firings of t] *
        E[time of t] divided by the servers, using the expected firings of one
        case. The open system is stable only if every load is below 1. LAM
        defaults to the rate of the arrival process.
        """
        if lam is None:
            if self.arrival_process is None:
                raise _input('Give LAMBDA or set an arrival process.', 'Argument')
            lam = 1 / self.arrival_process.getMean()
        an = self.get_cycle_time_analysis()
        f = an.firings['ExpectedFirings'].to_numpy()
        names, servers, demand = [], [], []
        for res in self.resources:
            d = 0.0
            for t, tr in enumerate(self.transitions):
                if tr.resource is res:
                    d += f[t] * tr.distribution.getMean()
            names.append(res.name)
            servers.append(res.servers)
            demand.append(d)
        for t, tr in enumerate(self.transitions):
            if tr.timing == TimingStrategy.TIMED and np.isfinite(tr.servers):
                names.append(tr.name)
                servers.append(tr.servers)
                demand.append(f[t] * tr.distribution.getMean())
        servers = np.array(servers, dtype=float)
        demand = np.array(demand, dtype=float)
        load = lam * demand / servers if len(names) > 0 else np.zeros(0)
        return pd.DataFrame({'Resource': names, 'Servers': servers, 'DemandPerCase': demand,
                             'Load': load, 'Stable': load < 1})

    # ------------------------------------------------------------------ block structure and Workflow

    def is_block_structured(self) -> bool:
        """
        True if the net reduces to a process tree.

        The net is reduced by five rules until nothing applies: fold a
        single-input single-output transition between two places into a
        place, fold a single-input single-output place between two
        transitions into a transition, merge parallel places (AND block),
        merge parallel transitions (XOR block, choices resolved by immediate
        transitions of equal priority, in proportion to their weights) and
        absorb a self-loop transition (geometric loop). It is block-structured
        if it reduces to one place.
        """
        self.validate()
        return self._reduce_to_tree()[0]

    def to_workflow(self) -> Workflow:
        """
        Equivalent Workflow of a block-structured net.

        Each timed transition becomes an activity with its distribution and
        each block the Workflow precedence of the same meaning. Immediate
        transitions take no time and disappear; where a fork or join needs an
        anchor that the net does not provide, an Immediate activity named
        wfn_aux_<n> is added. Workflow.Loop executes its body a geometric
        number of times >= 1, so a loop with work on its return path is
        refused. Workflow models an Immediate activity at rate
        GlobalConstants.Immediate, so its toPH() agrees with get_cycle_time()
        up to that rate, not to machine precision.
        """
        self._require_sound(1)
        ok, tree, reason = self._reduce_to_tree()
        if not ok:
            raise _unsupported('toWorkflow requires a block-structured WF-net: %s' % reason)
        for tr in self.transitions:
            tr.workflow_activity = None
        st = {'wf': Workflow('%s_workflow' % self.name), 'naux': 0}
        self._wf_branch(tree, st)
        return st['wf']

    # ------------------------------------------------------------------ compilation to networks

    def to_network(self, target: str = None, check_soundness: bool = True) -> Network:
        """
        Compile the workflow net to a LINE Network.

        TARGET:
          'forkjoin' - block-structured nets. AND-split -> Fork, AND-join ->
                       Join, XOR and loops -> probabilistic routing, a task ->
                       Delay (no contention), a Queue of its own (finite
                       servers) or the Queue of its resource. Tasks sharing a
                       resource are told apart by class. Solvers: MVA (fork-join
                       approximations), JMT, LDES.
          'spn'      - any sound net, as a stochastic Petri net with a
                       case-counter place. A task on a resource becomes an
                       immediate acquire followed by the timed task, which
                       releases the resource; waiting tasks take a free server
                       in random order, in proportion to their weights,
                       whatever the resource scheduling (the fork-join target
                       honours it). Its transitions create and destroy tokens
                       (an AND-split makes two of one), which SolverSSA and
                       SolverLDES simulate; SolverCTMC and SolverJMT do not
                       support that.

        Open analysis (set_arrival_process) gives a Source and a Sink; closed
        analysis (set_closed_cases(k)) recirculates k cases through a
        zero-time restart. The soundness gate (k-soundness, k the number of
        closed cases or 1) is on by default; pass check_soundness=False to
        skip it on nets too large to explore.
        """
        if not target:
            raise _input("Target must be specified as 'forkjoin' or 'spn'.", 'Argument')
        if self.closed_cases == 0 and self.arrival_process is None:
            raise _input('Set an arrival process (open analysis) or set_closed_cases(k) (closed analysis) before '
                         'compiling to a Network.')
        if self.closed_cases > 0 and self.arrival_process is not None:
            raise _input("Both an arrival process and closed cases are set; clear one of them "
                         "(set_arrival_process('none') or set_closed_cases(0)).")
        self.validate()
        if check_soundness:
            self._require_sound(max(1, self.closed_cases))
        kind = str(target).lower()
        if kind == 'forkjoin':
            return self._compile_to_fork_join()
        if kind == 'spn':
            return self._compile_to_spn()
        raise _input('Unknown compilation target: %s' % target, 'Argument')

    def get_case_metrics(self, solver) -> CaseMetrics:
        """
        Case-level metrics from a solver of a compiled net.

        SOLVER must be built on the network returned by the last to_network
        call; see CaseMetrics for the fields.
        """
        c = self._compiled
        if c is None or getattr(solver, 'model', None) is not c['network']:
            raise _input('The solver is not built on the network returned by the last toNetwork call of this '
                         'WorkflowNet.', 'Argument')
        Q, U, R, T = solver.getAvg()[:4]
        Q, U, R, T = (np.atleast_2d(np.asarray(x, dtype=float)) for x in (Q, U, R, T))
        stations = c['network'].get_stations()

        def st(node):
            return stations.index(node)

        metrics = CaseMetrics(target=c['target'], mode=c['mode'])
        if c['target'] == 'forkjoin':
            if c['mode'] == 'open':
                X = c['lambda']
                metrics.cycle_time = WorkflowNet._fj_tree_time(c['tree'], c, R, st, [0])
                metrics.wip = X * metrics.cycle_time
            else:
                X = T[st(c['restart']), 0]
                metrics.wip = c['k']
                metrics.cycle_time = c['k'] / X
            metrics.throughput = X
            metrics.tasks = pd.DataFrame({'Task': [tk['name'] for tk in c['tasks']],
                                          'RespT': [R[st(tk['node']), tk['class']] for tk in c['tasks']]})
            metrics.resources = pd.DataFrame({'Resource': [r['name'] for r in c['resources']],
                                              'Servers': [r['servers'] for r in c['resources']],
                                              'Utilization': [float(np.sum(U[st(r['node']), :]))
                                                              for r in c['resources']]})
            metrics.places = pd.DataFrame()
        else:
            ci = st(c['counter'])
            metrics.wip = float(np.sum(Q[ci, :]))
            X = c['lambda'] if c['mode'] == 'open' else float(np.sum(T[ci, :]))
            metrics.throughput = X
            metrics.cycle_time = metrics.wip / X
            metrics.places = pd.DataFrame({'Place': [p.name for p in c['places']],
                                           'QLen': [float(np.sum(Q[st(p), :])) for p in c['places']]})
            metrics.tasks = pd.DataFrame({'Task': [b['name'] for b in c['busy']],
                                          'InService': [float(np.sum(Q[st(b['place']), :])) for b in c['busy']]})
            util = []
            for r in c['resources']:
                busy = sum(float(np.sum(Q[st(c['busy'][b]['place']), :])) for b in r['busy'])
                util.append(busy / r['servers'])
            metrics.resources = pd.DataFrame({'Resource': [r['name'] for r in c['resources']],
                                              'Servers': [r['servers'] for r in c['resources']],
                                              'Utilization': util})
        return metrics

    # ------------------------------------------------------------------ PNML and Network import

    def save_pnml(self, filename: str) -> None:
        """
        Write the net to PNML with one token in the source.

        Builds the plain Petri net (no case counter, no resources) and writes
        it with save_pnml, so that WorkflowNet.from_pnml reads it back with its
        timing.
        """
        from line_solver.io.pnml_io import save_pnml
        self.validate()
        save_pnml(self._build_plain_network(1), filename)

    @staticmethod
    def from_pnml(filename: str, net_name: str = None) -> 'WorkflowNet':
        """
        Create a WorkflowNet from a PNML file.

        Reads the net with load_pnml and converts it with from_network; the
        source and sink are found from the structure. A file from another tool
        is untimed and reads with every transition exponential at rate 1 (see
        load_pnml).
        """
        from line_solver.io.pnml_io import load_pnml
        return WorkflowNet.from_network(load_pnml(filename, net_name or None))

    @staticmethod
    def from_network(model: Network) -> 'WorkflowNet':
        """
        Create a WorkflowNet from a LINE Petri net.

        Copies the places, the transitions and their arcs of a single-class
        Network made of Place and Transition nodes. A transition must have
        exactly one mode and no inhibitor arcs or firing-rate dependence, since
        a WF-net transition has one firing rule. The result is validated.
        """
        if not isinstance(model, Network):
            raise _input('Argument must be a LINE Network object.', 'Argument')
        if model.get_number_of_classes() != 1:
            raise _unsupported('A WF-net has uncoloured tokens; the Network must have exactly one class.',
                               'MultiClass')
        net = WorkflowNet('%s_wfn' % model.get_name())
        nodes = model.get_nodes()
        for nd in nodes:
            if isinstance(nd, Place):
                st = nd.get_state()
                st = 0 if st is None or np.size(st) == 0 else float(np.sum(st))
                new_place = net.add_place(nd.get_name(), st)
                new_place.network_place = nd
            elif not isinstance(nd, Transition):
                raise _unsupported('Node "%s" is a %s; a WF-net holds only places and transitions.'
                                   % (nd.get_name(), type(nd).__name__), 'Node')
        for nd in nodes:
            if not isinstance(nd, Transition):
                continue
            if nd.get_number_of_modes() != 1:
                raise _unsupported('Transition "%s" has %d modes; a WF-net transition has exactly one firing rule.'
                                   % (nd.get_name(), nd.get_number_of_modes()), 'Transition')
            nd._grow_modes()
            if np.any(np.isfinite(np.asarray(nd._inhibiting_conditions[0], dtype=float))):
                raise _unsupported('Transition "%s" has inhibitor arcs, which WF-nets do not have.' % nd.get_name(),
                                   'Transition')
            if nd._firing_rate_dependence[0] is not None:
                raise _unsupported('Transition "%s" has a marking-dependent firing rate, which WF-net analysis does '
                                   'not support.' % nd.get_name(), 'Transition')
            timing = nd._timing_strategies[0]
            dist = Immediate.getInstance() if timing == TimingStrategy.IMMEDIATE else nd._distributions[0]
            servers = nd._number_of_servers[0]
            if servers >= GlobalConstants.MaxInt:
                servers = np.inf
            new_t = net.add_transition(nd.get_name(), dist, timing, servers,
                                       nd._firing_priorities[0], nd._firing_weights[0])
            new_t.network_transition = nd
            e_in = np.asarray(nd._enabling_conditions[0], dtype=float)[:, 0]
            e_out = np.asarray(nd._firing_outcomes[0], dtype=float)[:, 0]
            for j in np.nonzero(e_in > 0)[0]:
                net.add_arc(nodes[j].get_name(), nd.get_name(), int(round(e_in[j])))
            for j in np.nonzero(e_out > 0)[0]:
                if not isinstance(nodes[j], Place):
                    raise _unsupported('Transition "%s" fires into "%s", which is not a place.'
                                       % (nd.get_name(), nodes[j].get_name()), 'Node')
                net.add_arc(nd.get_name(), nodes[j].get_name(), int(round(e_out[j])))
        net.validate()
        return net

    @staticmethod
    def format_report(report: SoundnessReport) -> str:
        """One-line summary of a soundness report."""
        if report.verdict == 'sound':
            return '%d-sound, %d reachable markings' % (report.k, report.state_space_size)
        s = '; '.join(report.witnesses)
        return s if s else report.verdict

    # ------------------------------------------------------------------ internals

    def _check_new_name(self, name: str) -> None:
        if name in self._place_map or name in self._transition_map:
            raise _input('A place or transition named "%s" already exists in workflow net "%s".' % (name, self.name))
        if name.startswith(RESERVED_PREFIX):
            raise _input('Names starting with "%s" are reserved for compiled networks: "%s".'
                         % (RESERVED_PREFIX, name))

    def _check_owned(self, obj) -> None:
        if isinstance(obj, WFNPlace):
            ok = 0 <= obj.index < len(self.places) and self.places[obj.index] is obj
        elif isinstance(obj, WFNTransition):
            ok = 0 <= obj.index < len(self.transitions) and self.transitions[obj.index] is obj
        else:
            ok = False
        if not ok:
            raise _input('Element is not a place or transition of workflow net "%s".' % self.name)

    def _get_place_or_transition(self, name: str):
        if name in self._place_map:
            return self.places[self._place_map[name]]
        if name in self._transition_map:
            return self.transitions[self._transition_map[name]]
        raise _input('No place or transition named "%s" found.' % name)

    def _marking_string(self, m) -> str:
        parts = ['%s:%d' % (self.places[p].name, m[p]) for p in np.nonzero(m)[0]]
        return '[' + ', '.join(parts) + ']'

    def _require_sound(self, k: int) -> None:
        is_sound, report = self.check_soundness(k)
        if report.verdict == 'unknown':
            raise LineNumericalError(('Soundness of "%s" (k=%d) is undecided: %s. Raise state_cap, or skip the gate '
                                      'where the method allows it.') % (self.name, k, self.format_report(report)),
                                     error_id='LINE:numerical:StateSpace')
        if not is_sound:
            raise _unsupported('The WF-net "%s" is not %d-sound, so the case cycle time is undefined: %s'
                               % (self.name, k, self.format_report(report)))

    def _single_case_chain(self):
        """
        Absorbing CTMC of one case, immediate states folded.

        A state is the marking plus the phase of every enabled phase-type
        transition with more than one phase. Zero-time states (an immediate
        transition is enabled, or a newly enabled transition still has to draw
        its initial phase) are eliminated by solving for their absorption
        probabilities into tangible states, and the expected immediate firings
        are carried along.
        """
        self._require_sound(1)
        Pre, Post = self.get_incidence()
        C = Post - Pre
        nP = len(self.places)
        nT = len(self.transitions)
        is_imm = np.zeros(nT, dtype=bool)
        prio = np.zeros(nT)
        wgt = np.zeros(nT)
        srv = np.zeros(nT)
        pha = [None] * nT
        phS = [None] * nT
        ord_ = np.zeros(nT, dtype=int)
        for t, tr in enumerate(self.transitions):
            is_imm[t] = tr.timing == TimingStrategy.IMMEDIATE
            prio[t] = tr.priority
            wgt[t] = tr.weight
            srv[t] = tr.servers
            if not is_imm[t]:
                pha[t], phS[t] = _ph_representation(tr.distribution, tr.name)
                ord_[t] = len(pha[t])
        mf = np.zeros(nP, dtype=int)
        mf[self.sink_place.index] = 1
        m0 = np.zeros(nP, dtype=int)
        m0[self.source_place.index] = 1

        S = [np.concatenate([m0, np.zeros(nT, dtype=int)])]
        keys = {tuple(S[0]): 0}
        kind = []                      # 1 = zero-time, 2 = tangible, 3 = absorbing
        ef, et, ev, el = [], [], [], []
        head = 0
        while head < len(S):
            x = S[head]
            m = x[:nP]
            ph = x[nP:]
            deg = _enabling_degree(Pre, m)
            succ, val, lab = [], [], []
            if np.array_equal(m, mf):
                kind.append(3)
            elif np.any(deg[is_imm] > 0):
                kind.append(1)
                en = np.nonzero(is_imm & (deg > 0))[0]
                en = en[prio[en] == np.max(prio[en])]
                for t in en:
                    succ.append(_after_firing(m, ph, C[:, t], t, Pre, ord_))
                    val.append(wgt[t] / np.sum(wgt[en]))
                    lab.append(t)
            else:
                act = np.minimum(deg, srv)
                multi = np.nonzero(~is_imm & (ord_ > 1) & (act > 1))[0]
                if multi.size > 0:
                    t = multi[0]
                    raise _unsupported(('Transition "%s" is enabled %d times at once with a %d-phase firing law; '
                                        'the exact single-case analysis keeps one phase per transition, so it '
                                        'supports concurrent firings only for exponential laws.')
                                       % (self.transitions[t].name, act[t], ord_[t]), 'Distribution')
                need = np.nonzero(~is_imm & (ord_ > 1) & (act > 0) & (ph == 0))[0]
                if need.size > 0:
                    kind.append(1)
                    t = need[0]
                    for j in np.nonzero(pha[t] > 0)[0]:
                        y = x.copy()
                        y[nP + t] = j + 1
                        succ.append(y)
                        val.append(pha[t][j])
                        lab.append(-1)
                else:
                    kind.append(2)
                    en = np.nonzero(~is_imm & (act > 0))[0]
                    if en.size == 0:
                        raise LineInternalError('Sound net "%s" reached a dead marking %s in the timed chain.'
                                                % (self.name, self._marking_string(m)),
                                                error_id='LINE:internal:Invariant')
                    for t in en:
                        if ord_[t] == 1:
                            succ.append(_after_firing(m, ph, C[:, t], t, Pre, ord_))
                            val.append(-phS[t][0, 0] * act[t])
                            lab.append(t)
                        else:
                            j = ph[t] - 1
                            for j2 in np.nonzero(phS[t][j, :] > 0)[0]:
                                if j2 != j:
                                    y = x.copy()
                                    y[nP + t] = j2 + 1
                                    succ.append(y)
                                    val.append(phS[t][j, j2])
                                    lab.append(-1)
                            exit_rate = -np.sum(phS[t][j, :])
                            if exit_rate > GlobalConstants.FineTol:
                                succ.append(_after_firing(m, ph, C[:, t], t, Pre, ord_))
                                val.append(exit_rate)
                                lab.append(t)
            for e in range(len(succ)):
                key = tuple(succ[e])
                to = keys.get(key)
                if to is None:
                    to = len(S)
                    if to + 1 > self.state_cap:
                        raise LineNumericalError('The single-case chain of "%s" exceeds the state cap of %d states.'
                                                 % (self.name, self.state_cap), error_id='LINE:numerical:StateSpace')
                    S.append(np.asarray(succ[e], dtype=int))
                    keys[key] = to
                ef.append(head)
                et.append(to)
                ev.append(val[e])
                el.append(lab[e])
            head += 1

        kind = np.array(kind)
        ef = np.array(ef, dtype=int)
        et = np.array(et, dtype=int)
        ev = np.array(ev, dtype=float)
        el = np.array(el, dtype=int)
        n = len(S)
        iZ = np.nonzero(kind == 1)[0]
        iT = np.nonzero(kind == 2)[0]
        iA = np.nonzero(kind == 3)[0]
        pos = np.zeros(n, dtype=int)
        pos[iZ] = np.arange(iZ.size)
        pos[iT] = np.arange(iT.size)
        pos[iA] = np.arange(iA.size)
        nZ = iZ.size
        nTT = iT.size
        from_z = kind[ef] == 1 if ef.size else np.zeros(0, dtype=bool)
        from_t = kind[ef] == 2 if ef.size else np.zeros(0, dtype=bool)
        to_kind = kind[et] if et.size else np.zeros(0, dtype=int)
        # zero-time part: probabilities
        if nZ > 0:
            sel = from_z & (to_kind == 1)
            PZZ = sp.csc_matrix((ev[sel], (pos[ef[sel]], pos[et[sel]])), shape=(nZ, nZ))
            sel = from_z & (to_kind == 2)
            PZT = sp.csc_matrix((ev[sel], (pos[ef[sel]], pos[et[sel]])), shape=(nZ, nTT)).toarray()
            sel = from_z & (to_kind == 3)
            PZA = sp.csc_matrix((ev[sel], (pos[ef[sel]], np.zeros(np.count_nonzero(sel), dtype=int))),
                                shape=(nZ, 1)).toarray()
            lz = from_z & (el >= 0)
            CZ = sp.csc_matrix((ev[lz], (pos[ef[lz]], el[lz])), shape=(nZ, nT)).toarray()
            lu = spla.splu(sp.identity(nZ, format='csc') - PZZ)
            BT = lu.solve(PZT) if nTT > 0 else np.zeros((nZ, 0))
            BA = lu.solve(PZA)
            FZ = lu.solve(CZ)
        else:
            BT = np.zeros((0, nTT))
            BA = np.zeros((0, 1))
            FZ = np.zeros((0, nT))
        # tangible part: rates
        Q = np.zeros((nTT, nTT))
        Rfire = np.zeros((nTT, nT))
        Gfire = np.zeros((nTT, nT))
        for e in np.nonzero(from_t)[0]:
            s = pos[ef[e]]
            r = ev[e]
            Q[s, s] -= r
            if el[e] >= 0:
                Rfire[s, el[e]] += r
            k2 = kind[et[e]]
            if k2 == 2:
                Q[s, pos[et[e]]] += r
            elif k2 == 1:
                z = pos[et[e]]
                Q[s, :] += r * BT[z, :]
                Gfire[s, :] += r * FZ[z, :]
        info = {'Rfire': Rfire, 'Gfire': Gfire,
                'Mtang': np.array([S[i][:nP] for i in iT], dtype=float).reshape(nTT, nP)}
        if kind[0] == 2:
            alpha = np.zeros(nTT)
            alpha[pos[0]] = 1.0
            info['firings0'] = np.zeros(nT)
        elif kind[0] == 1:
            alpha = BT[pos[0], :].copy()
            info['firings0'] = FZ[pos[0], :].copy()
        else:
            alpha = np.zeros(0)
            info['firings0'] = np.zeros(nT)
        info['zeroTimeAbsorption'] = BA
        return alpha, Q, info

    def _reduce_to_tree(self):
        """
        Reduce a block-structured WF-net to a process tree.

        Tree nodes are dicts with key type in {'eps','task','seq','and','xor',
        'loop'}: 'task' carries the transition index t, 'seq'/'and'/'xor' carry
        kids, 'xor' carries probs and 'loop' carries kids [do, redo] and the
        repeat probability q: the case runs do, then with probability q runs
        redo and starts over. Immediate transitions become 'eps'.
        """
        Pre, Post = self.get_incidence()
        reason = ''
        if np.any(Pre > 1) or np.any(Post > 1):
            return False, None, 'an arc has weight greater than one'
        pre = Pre > 0
        post = Post > 0
        nP = len(self.places)
        nT = len(self.transitions)
        alive_p = np.ones(nP, dtype=bool)
        alive_t = np.ones(nT, dtype=bool)
        src = self.source_place.index
        snk = self.sink_place.index
        ptree = [_tree_eps() for _ in range(nP)]
        ttree = [None] * nT
        head_imm = np.zeros(nT, dtype=bool)
        head_w = np.zeros(nT)
        head_prio = np.zeros(nT)
        for t, tr in enumerate(self.transitions):
            if tr.timing == TimingStrategy.IMMEDIATE:
                ttree[t] = _tree_eps()
                head_imm[t] = True
            else:
                ttree[t] = {'type': 'task', 't': t, 'kids': [], 'probs': [], 'q': 0.0}
            head_w[t] = tr.weight
            head_prio[t] = tr.priority

        def nz(v):
            return list(np.nonzero(v)[0])

        changed = True
        while changed:
            changed = False
            # R1: fold transition t between p1 and p2 into place p1
            for t in nz(alive_t):
                ins = nz(pre[:, t])
                outs = nz(post[:, t])
                if len(ins) == 1 and len(outs) == 1 and ins[0] != outs[0]:
                    p1, p2 = ins[0], outs[0]
                    if nz(pre[p1, :]) == [t] and nz(post[p2, :]) == [t]:
                        ptree[p1] = _tree_seq([ptree[p1], ttree[t], ptree[p2]])
                        pre[p1, :] = pre[p2, :]
                        pre[p2, :] = False
                        post[p2, :] = False
                        pre[:, t] = False
                        post[:, t] = False
                        alive_t[t] = False
                        alive_p[p2] = False
                        if p2 == snk:
                            snk = p1
                        changed = True
            # R2: fold place p between t1 and t2 into transition t1
            for p in nz(alive_p):
                if p == src or p == snk:
                    continue
                prod = nz(post[p, :])
                cons = nz(pre[p, :])
                if len(prod) == 1 and len(cons) == 1 and prod[0] != cons[0]:
                    t1, t2 = prod[0], cons[0]
                    if nz(post[:, t1]) == [p] and nz(pre[:, t2]) == [p]:
                        ttree[t1] = _tree_seq([ttree[t1], ptree[p], ttree[t2]])
                        post[:, t1] = post[:, t2]
                        pre[:, t2] = False
                        post[:, t2] = False
                        pre[p, :] = False
                        post[p, :] = False
                        alive_t[t2] = False
                        alive_p[p] = False
                        changed = True
            # R3: AND block, parallel places with the same single producer and consumer
            ap = nz(alive_p)
            for a in ap:
                if not alive_p[a] or a == src or a == snk:
                    continue
                pa = nz(post[a, :])
                ca = nz(pre[a, :])
                if len(pa) != 1 or len(ca) != 1:
                    continue
                for b in [x for x in ap if x > a]:
                    if not alive_p[b] or b == src or b == snk:
                        continue
                    if nz(post[b, :]) == pa and nz(pre[b, :]) == ca:
                        ptree[a] = _tree_and([ptree[a], ptree[b]])
                        pre[b, :] = False
                        post[b, :] = False
                        alive_p[b] = False
                        changed = True
            # R4: XOR block, parallel transitions with the same single input and output
            at = nz(alive_t)
            for a in at:
                if not alive_t[a]:
                    continue
                ia = nz(pre[:, a])
                oa = nz(post[:, a])
                if len(ia) != 1 or len(oa) != 1:
                    continue
                for b in [x for x in at if x > a]:
                    if not alive_t[b]:
                        continue
                    if nz(pre[:, b]) == ia and nz(post[:, b]) == oa:
                        comp = nz(pre[ia[0], :])
                        okc, why = _choice_resolvable(comp, head_imm, head_prio, self.places[ia[0]].name)
                        if not okc:
                            reason = why
                            continue
                        wa, wb = head_w[a], head_w[b]
                        ttree[a] = _tree_xor([ttree[a], ttree[b]], [wa / (wa + wb), wb / (wa + wb)])
                        head_w[a] = wa + wb
                        pre[:, b] = False
                        post[:, b] = False
                        alive_t[b] = False
                        changed = True
            # R5: loop, a transition whose only input and only output is p
            for t in nz(alive_t):
                ins = nz(pre[:, t])
                outs = nz(post[:, t])
                if len(ins) == 1 and ins == outs:
                    p = ins[0]
                    comp = nz(pre[p, :])
                    if len(comp) < 2:
                        continue
                    okc, why = _choice_resolvable(comp, head_imm, head_prio, self.places[p].name)
                    if not okc:
                        reason = why
                        continue
                    q = head_w[t] / np.sum(head_w[comp])
                    ptree[p] = _tree_loop(ptree[p], ttree[t], q)
                    pre[:, t] = False
                    post[:, t] = False
                    alive_t[t] = False
                    changed = True
        ok = not np.any(alive_t) and np.count_nonzero(alive_p) == 1
        tree = None
        if ok:
            tree = ptree[nz(alive_p)[0]]
        elif not reason:
            reason = ('the reduction to series, AND, XOR and loop blocks stops with transitions %s left, so the net '
                      'is not block-structured') % _name_list(self.transitions, nz(alive_t))
        return ok, tree, reason

    def _wf_branch(self, node, st):
        """Emit NODE as a self-contained fragment, return its head and tail activities."""
        typ = node['type']
        if typ == 'task':
            h = self._wf_task(node['t'], st)
            tl = h
        elif typ == 'seq':
            kids = list(node['kids'])
            if kids[0]['type'] == 'task':
                h = self._wf_task(kids[0]['t'], st)
                kids.pop(0)
            else:
                h = WorkflowNet._wf_aux(st)
            if kids and kids[-1]['type'] == 'task':
                tl = self._wf_task(kids[-1]['t'], st)
                kids.pop()
            elif not kids:
                tl = h
            else:
                tl = WorkflowNet._wf_aux(st)
            if h != tl:
                self._wf_emit(_tree_seq(kids), h, tl, st)
        elif typ == 'eps':
            h = WorkflowNet._wf_aux(st)
            tl = h
        else:
            h = WorkflowNet._wf_aux(st)
            tl = WorkflowNet._wf_aux(st)
            self._wf_emit(node, h, tl, st)
        return h, tl

    def _wf_emit(self, node, pre, post, st) -> None:
        """Emit precedences leading from activity PRE through NODE to activity POST."""
        wf = st['wf']
        typ = node['type']
        if typ == 'eps':
            wf.addPrecedence(Workflow.Serial(pre, post))
        elif typ == 'task':
            a = self._wf_task(node['t'], st)
            wf.addPrecedence(Workflow.Serial(pre, a))
            wf.addPrecedence(Workflow.Serial(a, post))
        elif typ == 'seq':
            kids = node['kids']
            cur = pre
            i = 0
            while i < len(kids):
                k = kids[i]
                if k['type'] == 'task':
                    a = self._wf_task(k['t'], st)
                    wf.addPrecedence(Workflow.Serial(cur, a))
                    cur = a
                    i += 1
                else:
                    if i < len(kids) - 1 and kids[i + 1]['type'] == 'task':
                        nxt = self._wf_task(kids[i + 1]['t'], st)
                        step = 2
                    elif i == len(kids) - 1:
                        nxt = post
                        step = 1
                    else:
                        nxt = WorkflowNet._wf_aux(st)
                        step = 1
                    self._wf_emit(k, cur, nxt, st)
                    cur = nxt
                    i += step
            if cur != post:
                wf.addPrecedence(Workflow.Serial(cur, post))
        elif typ in ('and', 'xor'):
            heads, tails = [], []
            for kid in node['kids']:
                h, tl = self._wf_branch(kid, st)
                heads.append(h)
                tails.append(tl)
            if typ == 'and':
                wf.addPrecedence(Workflow.AndFork(pre, heads))
                wf.addPrecedence(Workflow.AndJoin(tails, post))
            else:
                wf.addPrecedence(Workflow.OrFork(pre, heads, np.asarray(node['probs'], dtype=float)))
                wf.addPrecedence(Workflow.OrJoin(tails, post))
        elif typ == 'loop':
            if node['kids'][1]['type'] != 'eps':
                raise _unsupported('toWorkflow cannot express a loop with work on its return path: Workflow.Loop '
                                   'repeats a single body a geometric number of times. get_cycle_time and '
                                   'to_network handle this net.')
            h, _ = self._wf_branch(node['kids'][0], st)
            wf.addPrecedence(Workflow.Loop(pre, [h, post], 1 / (1 - node['q'])))

    def _wf_task(self, t, st) -> str:
        tr = self.transitions[t]
        if st['wf'].getActivity(tr.name) is None:
            tr.workflow_activity = st['wf'].addActivity(tr.name, tr.distribution)
        return tr.name

    @staticmethod
    def _wf_aux(st) -> str:
        st['naux'] += 1
        name = '%saux_%d' % (RESERVED_PREFIX, st['naux'])
        st['wf'].addActivity(name, Immediate.getInstance())
        return name

    def _resource_index(self, tr) -> int:
        if tr.resource is None:
            return -1
        for j, r in enumerate(self.resources):
            if r is tr.resource:
                return j
        return -1

    def _compile_to_fork_join(self) -> Network:
        """Fork-join queueing network of a block-structured net."""
        ok, tree, reason = self._reduce_to_tree()
        if not ok:
            raise _unsupported("toNetwork('forkjoin') requires a block-structured WF-net: %s. Use toNetwork('spn')."
                               % reason)
        closed = self.closed_cases > 0
        network = Network('%s_forkjoin' % self.name)
        # tasks on a resource shared with another task need their own class
        nT = len(self.transitions)
        use_count = np.zeros(len(self.resources), dtype=int)
        for tr in self.transitions:
            r = self._resource_index(tr)
            if r >= 0:
                use_count[r] += 1
        g = []
        if closed:
            g.append({'kind': 'endpoint', 'node': Delay(network, RESERVED_PREFIX + 'restart'), 'cls': -1})
        else:
            g.append({'kind': 'endpoint', 'node': Source(network, RESERVED_PREFIX + 'source'), 'cls': -1})
            g.append({'kind': 'sink', 'node': Sink(network, RESERVED_PREFIX + 'sink'), 'cls': -1})
        fj = {'g': g, 'E': [], 'nfork': 0, 'taskVertex': [-1] * nT, 'resNode': [None] * len(self.resources),
              'taskNode': [None] * nT, 'joins': []}
        # vertex classes are filled in after the classes exist; cls holds a task index (-1 = case class)
        vin = WorkflowNet._fj_vertex(fj, 'virt', None, -1)
        vout = WorkflowNet._fj_vertex(fj, 'virt', None, -1)
        fj['E'].append((0, vin, 1.0, 0))
        fj['E'].append((vout, 0 if closed else 1, 1.0, 0))
        self._fj_emit(tree, vin, vout, fj, network)
        dist = WorkflowNet._fj_resolve(fj, network)
        # classes
        if closed:
            case_class = ClosedClass(network, 'Case', self.closed_cases, fj['g'][0]['node'], 0)
        else:
            case_class = OpenClass(network, 'Case', 0)
        classes = [case_class]
        cls_of = np.zeros(nT, dtype=int)
        for t, tr in enumerate(self.transitions):
            r = self._resource_index(tr)
            if r >= 0 and use_count[r] > 1:
                if closed:
                    classes.append(ClosedClass(network, 'Case_' + tr.name, 0, fj['g'][0]['node'], 0))
                else:
                    classes.append(OpenClass(network, 'Case_' + tr.name, 0))
                cls_of[t] = len(classes) - 1
            else:
                cls_of[t] = 0
        vcls = [cls_of[v['cls']] if v['cls'] >= 0 else 0 for v in fj['g']]
        # service
        if closed:
            fj['g'][0]['node'].set_service(case_class, Immediate.getInstance())
        else:
            fj['g'][0]['node'].set_arrival(case_class, self.arrival_process)
        tasks = []
        for t, tr in enumerate(self.transitions):
            if fj['taskVertex'][t] >= 0:
                nd = fj['g'][fj['taskVertex'][t]]['node']
                nd.set_service(classes[cls_of[t]], tr.distribution)
                tasks.append({'name': tr.name, 'node': nd, 'class': int(cls_of[t])})
        # routing
        acc: Dict[Tuple[int, int, int, int], float] = {}
        for (u, v, p) in dist:
            r = vcls[u]
            s = r if fj['g'][v]['kind'] == 'sink' else vcls[v]
            acc[(r, s, u, v)] = acc.get((r, s, u, v), 0.0) + p
        P = network.init_routing_matrix()
        for (r, s, u, v), p in acc.items():
            P.set(classes[r], classes[s], fj['g'][u]['node'], fj['g'][v]['node'], p)
        network.link(P)
        res = []
        for r, resource in enumerate(self.resources):
            if fj['resNode'][r] is not None:
                res.append({'name': resource.name, 'servers': resource.servers, 'node': fj['resNode'][r]})
        for t, tr in enumerate(self.transitions):
            if fj['taskNode'][t] is not None:
                res.append({'name': tr.name, 'servers': tr.servers, 'node': fj['taskNode'][t]})
        c = {'network': network, 'target': 'forkjoin', 'k': self.closed_cases}
        if closed:
            c.update(mode='closed', **{'lambda': float('nan')}, restart=fj['g'][0]['node'])
        else:
            c.update(mode='open', **{'lambda': 1 / self.arrival_process.getMean()}, restart=None)
        c['tasks'] = tasks
        c['tree'] = tree
        c['joins'] = fj['joins']
        c['taskStation'] = [fj['g'][fj['taskVertex'][t]]['node'] if fj['taskVertex'][t] >= 0 else None
                            for t in range(nT)]
        c['taskClass'] = cls_of
        c['resources'] = res
        self._compiled = c
        return network

    def _fj_emit(self, node, vin, vout, fj, network) -> None:
        """Add the flow graph of NODE between virtual vertices VIN and VOUT."""
        typ = node['type']
        E = fj['E']
        if typ == 'eps':
            E.append((vin, vout, 1.0, 0))
        elif typ == 'task':
            t = node['t']
            tr = self.transitions[t]
            r = self._resource_index(tr)
            if r >= 0:
                if fj['resNode'][r] is None:
                    res = self.resources[r]
                    fj['resNode'][r] = Queue(network, res.name, res.scheduling)
                    fj['resNode'][r].set_number_of_servers(res.servers)
                nd = fj['resNode'][r]
            elif np.isfinite(tr.servers):
                nd = Queue(network, tr.name, SchedStrategy.FCFS)
                nd.set_number_of_servers(tr.servers)
                fj['taskNode'][t] = nd
            else:
                nd = Delay(network, tr.name)
            v = WorkflowNet._fj_vertex(fj, 'station', nd, t)
            fj['taskVertex'][t] = v
            E.append((vin, v, 1.0, 0))
            E.append((v, vout, 1.0, 0))
        elif typ == 'seq':
            cur = vin
            kids = node['kids']
            for j, kid in enumerate(kids):
                nxt = vout if j == len(kids) - 1 else WorkflowNet._fj_vertex(fj, 'virt', None, -1)
                self._fj_emit(kid, cur, nxt, fj, network)
                cur = nxt
        elif typ == 'xor':
            for kid, pj in zip(node['kids'], node['probs']):
                b = WorkflowNet._fj_vertex(fj, 'virt', None, -1)
                E.append((vin, b, pj, 0))
                self._fj_emit(kid, b, vout, fj, network)
        elif typ == 'loop':
            v1 = WorkflowNet._fj_vertex(fj, 'virt', None, -1)
            v2 = WorkflowNet._fj_vertex(fj, 'virt', None, -1)
            v3 = WorkflowNet._fj_vertex(fj, 'virt', None, -1)
            E.append((vin, v1, 1.0, 0))
            self._fj_emit(node['kids'][0], v1, v2, fj, network)
            E.append((v2, v3, node['q'], 0))
            self._fj_emit(node['kids'][1], v3, v1, fj, network)
            E.append((v2, vout, 1 - node['q'], 0))
        elif typ == 'and':
            fj['nfork'] += 1
            fk = Fork(network, '%sfork%d' % (RESERVED_PREFIX, fj['nfork']))
            jn = Join(network, '%sjoin%d' % (RESERVED_PREFIX, fj['nfork']), fk)
            fj['joins'].append(jn)
            vf = WorkflowNet._fj_vertex(fj, 'fork', fk, -1)
            vj = WorkflowNet._fj_vertex(fj, 'join', jn, -1)
            E.append((vin, vf, 1.0, 0))
            for kid in node['kids']:
                b = WorkflowNet._fj_vertex(fj, 'virt', None, -1)
                bo = WorkflowNet._fj_vertex(fj, 'virt', None, -1)
                E.append((vf, b, 1.0, 1))
                self._fj_emit(kid, b, bo, fj, network)
                E.append((bo, vj, 1.0, 0))
            E.append((vj, vout, 1.0, 0))

    @staticmethod
    def _fj_vertex(fj, kind, node, cls) -> int:
        fj['g'].append({'kind': kind, 'node': node, 'cls': cls})
        return len(fj['g']) - 1

    @staticmethod
    def _fj_resolve(fj, network):
        """
        Eliminate virtual vertices; route a fork branch through a Router when it is not deterministic.

        Returns rows (from, to, probability) between physical vertices.
        """
        nv = len(fj['g'])
        E = fj['E']
        is_virt = np.array([v['kind'] == 'virt' for v in fj['g']])
        W = np.zeros((nv, nv))
        for (a, b, p, _) in E:
            W[a, b] += p
        iv = np.nonzero(is_virt)[0]
        ip = np.nonzero(~is_virt)[0]
        Iv = np.eye(iv.size) - W[np.ix_(iv, iv)]
        if iv.size > 0 and np.linalg.cond(Iv) > 1 / GlobalConstants.FineTol:
            raise _unsupported('The net has a loop of zero-time choices that repeats with probability one, so a '
                               'case never leaves it.')
        Res = np.linalg.solve(Iv, W[np.ix_(iv, ip)]) if iv.size > 0 else np.zeros((0, ip.size))
        vpos = np.full(nv, -1)
        vpos[iv] = np.arange(iv.size)
        ppos = np.full(nv, -1)
        ppos[ip] = np.arange(ip.size)
        dist = []
        nrouter = 0
        for u in ip:
            if fj['g'][u]['kind'] == 'sink':
                continue
            outs = [e for e in E if e[0] == u]
            if fj['g'][u]['kind'] == 'fork':
                for e in outs:
                    d = Res[vpos[e[1]], :]
                    tgt = np.nonzero(d > GlobalConstants.FineTol)[0]
                    if tgt.size == 1 and abs(d[tgt[0]] - 1) < GlobalConstants.FineTol:
                        dist.append((u, ip[tgt[0]], 1.0))
                    else:
                        nrouter += 1
                        rt = Router(network, '%srouter%d' % (RESERVED_PREFIX, nrouter))
                        r = WorkflowNet._fj_vertex(fj, 'router', rt, -1)
                        dist.append((u, r, 1.0))
                        for j in tgt:
                            dist.append((r, ip[j], d[j]))
            else:
                d = np.zeros(ip.size)
                for e in outs:
                    v = e[1]
                    if is_virt[v]:
                        d += e[2] * Res[vpos[v], :]
                    else:
                        d[ppos[v]] += e[2]
                for j in np.nonzero(d > GlobalConstants.FineTol)[0]:
                    dist.append((u, ip[j], d[j]))
        return dist

    @staticmethod
    def _fj_tree_time(node, c, R, st, jidx) -> float:
        """
        Mean case time through NODE from the per-visit response times of a fork-join network.

        An AND block takes the mean of its branch times plus the response time
        of its join: a join reports the synchronisation wait averaged over the
        sibling tasks, one per branch, and every sibling leaves the block when
        the last one arrives. Joins are visited in the preorder _fj_emit
        created them in; JIDX is a one-element list holding the join counter.
        """
        typ = node['type']
        if typ == 'eps':
            return 0.0
        if typ == 'task':
            t = node['t']
            return R[st(c['taskStation'][t]), c['taskClass'][t]]
        if typ == 'seq':
            return sum(WorkflowNet._fj_tree_time(k, c, R, st, jidx) for k in node['kids'])
        if typ == 'xor':
            return sum(pj * WorkflowNet._fj_tree_time(k, c, R, st, jidx)
                       for k, pj in zip(node['kids'], node['probs']))
        if typ == 'loop':
            d = WorkflowNet._fj_tree_time(node['kids'][0], c, R, st, jidx)
            r = WorkflowNet._fj_tree_time(node['kids'][1], c, R, st, jidx)
            return (d + node['q'] * r) / (1 - node['q'])
        # 'and'
        jn = c['joins'][jidx[0]]
        jidx[0] += 1
        y = [WorkflowNet._fj_tree_time(k, c, R, st, jidx) for k in node['kids']]
        return float(np.mean(y)) + R[st(jn), 0]   # _fj_emit routes every task into a join in the case class

    def _compile_to_spn(self) -> Network:
        """
        Stochastic Petri net with a case-counter place.

        Arrivals (open) or the k recirculating cases (closed) wait in
        wfn_arrivals; the immediate wfn_start moves one into the source and
        adds a token to wfn_cases, and the immediate wfn_end takes the token
        in the sink together with one of wfn_cases. The mean of wfn_cases is
        therefore the mean number of cases in the system.
        """
        closed = self.closed_cases > 0
        Pre, Post = self.get_incidence()
        nP = len(self.places)
        nT = len(self.transitions)
        for t, tr in enumerate(self.transitions):
            if tr.resource is not None:
                for p in np.nonzero(Pre[:, t])[0]:
                    rivals = [x for x in np.nonzero(Pre[p, :])[0] if x != t]
                    if rivals:
                        raise _unsupported(('Task "%s" holds resource "%s" and competes for place "%s" with %s; in '
                                            'the SPN the resource is acquired by an immediate transition, which '
                                            'would always win that race.')
                                           % (tr.name, tr.resource.name, self.places[p].name,
                                              _name_list(self.transitions, rivals)))
        pre = RESERVED_PREFIX
        network = Network('%s_spn' % self.name)
        if not closed:
            source = Source(network, pre + 'source')
            sink = Sink(network, pre + 'sink')
        pl = [Place(network, p.name) for p in self.places]
        p_arr = Place(network, pre + 'arrivals')
        p_cnt = Place(network, pre + 'cases')
        nR = len(self.resources)
        p_res = [Place(network, pre + 'res_' + r.name) for r in self.resources]
        tr_ = [None] * nT
        acq = [None] * nT
        p_busy = [None] * nT
        for t, w in enumerate(self.transitions):
            tr_[t] = Transition(network, w.name)
            if w.resource is not None:
                acq[t] = Transition(network, pre + 'acq_' + w.name)
                p_busy[t] = Place(network, pre + 'busy_' + w.name)
        t_start = Transition(network, pre + 'start')
        t_end = Transition(network, pre + 'end')
        if closed:
            # resource tokens are tokens of the same uncoloured class, so they count in the population
            n_res = sum(r.servers for r in self.resources)
            jc = ClosedClass(network, 'Case', self.closed_cases + n_res, p_arr, 0)
        else:
            jc = OpenClass(network, 'Case', 0)
            source.set_arrival(jc, self.arrival_process)
        R = network.init_routing_matrix()

        def route(a, b):
            R.set(jc, jc, a, b, 1.0)

        # start and end
        src_pl = pl[self.source_place.index]
        snk_pl = pl[self.sink_place.index]
        m = t_start.add_mode('start')
        t_start.set_timing_strategy(m, TimingStrategy.IMMEDIATE)
        t_start.set_enabling_conditions(m, jc, p_arr, 1)
        t_start.set_firing_outcome(m, jc, src_pl, 1)
        t_start.set_firing_outcome(m, jc, p_cnt, 1)
        route(p_arr, t_start)
        route(t_start, src_pl)
        route(t_start, p_cnt)
        m = t_end.add_mode('end')
        t_end.set_timing_strategy(m, TimingStrategy.IMMEDIATE)
        t_end.set_enabling_conditions(m, jc, snk_pl, 1)
        t_end.set_enabling_conditions(m, jc, p_cnt, 1)
        route(snk_pl, t_end)
        route(p_cnt, t_end)
        if closed:
            t_end.set_firing_outcome(m, jc, p_arr, 1)
            route(t_end, p_arr)
        else:
            t_end.set_firing_outcome(m, jc, sink, 1)
            route(t_end, sink)
            route(source, p_arr)
        busy = []
        res_info = [{'name': r.name, 'servers': r.servers, 'busy': []} for r in self.resources]
        for t, w in enumerate(self.transitions):
            r = self._resource_index(w)
            if r < 0:
                m = tr_[t].add_mode(w.name)
                _set_transition_timing(tr_[t], m, w, w.servers)
                for p in np.nonzero(Pre[:, t])[0]:
                    tr_[t].set_enabling_conditions(m, jc, pl[p], int(Pre[p, t]))
                    route(pl[p], tr_[t])
                for p in np.nonzero(Post[:, t])[0]:
                    tr_[t].set_firing_outcome(m, jc, pl[p], int(Post[p, t]))
                    route(tr_[t], pl[p])
            else:
                ma = acq[t].add_mode('acq_' + w.name)
                acq[t].set_timing_strategy(ma, TimingStrategy.IMMEDIATE)
                acq[t].set_firing_weights(ma, w.weight)
                acq[t].set_firing_priorities(ma, w.priority)
                for p in np.nonzero(Pre[:, t])[0]:
                    acq[t].set_enabling_conditions(ma, jc, pl[p], int(Pre[p, t]))
                    route(pl[p], acq[t])
                acq[t].set_enabling_conditions(ma, jc, p_res[r], 1)
                route(p_res[r], acq[t])
                acq[t].set_firing_outcome(ma, jc, p_busy[t], 1)
                route(acq[t], p_busy[t])
                m = tr_[t].add_mode(w.name)
                _set_transition_timing(tr_[t], m, w, np.inf)
                tr_[t].set_enabling_conditions(m, jc, p_busy[t], 1)
                route(p_busy[t], tr_[t])
                for p in np.nonzero(Post[:, t])[0]:
                    tr_[t].set_firing_outcome(m, jc, pl[p], int(Post[p, t]))
                    route(tr_[t], pl[p])
                tr_[t].set_firing_outcome(m, jc, p_res[r], 1)
                route(tr_[t], p_res[r])
                busy.append({'name': w.name, 'place': p_busy[t]})
                res_info[r]['busy'].append(len(busy) - 1)
        network.link(R)
        for p in pl:
            p.set_state([0])
        p_cnt.set_state([0])
        for pb in p_busy:
            if pb is not None:
                pb.set_state([0])
        for r in range(nR):
            p_res[r].set_state([self.resources[r].servers])
        p_arr.set_state([self.closed_cases if closed else 0])
        c = {'network': network, 'target': 'spn', 'k': self.closed_cases}
        if closed:
            c.update(mode='closed', **{'lambda': float('nan')})
        else:
            c.update(mode='open', **{'lambda': 1 / self.arrival_process.getMean()})
        c['counter'] = p_cnt
        c['places'] = pl
        c['busy'] = busy
        c['resources'] = [ri for ri in res_info if ri['servers'] > 0 and ri['busy']]
        self._compiled = c
        return network

    def _build_plain_network(self, k: int) -> Network:
        """The net itself as a closed LINE Petri net, k tokens in the source."""
        Pre, Post = self.get_incidence()
        model = Network(self.name)
        pl = [Place(model, p.name) for p in self.places]
        tr = [Transition(model, t.name) for t in self.transitions]
        jc = ClosedClass(model, 'Case', k, pl[self.source_place.index], 0)
        R = model.init_routing_matrix()
        for t, w in enumerate(self.transitions):
            m = tr[t].add_mode(w.name)
            _set_transition_timing(tr[t], m, w, w.servers)
            for p in np.nonzero(Pre[:, t])[0]:
                tr[t].set_enabling_conditions(m, jc, pl[p], int(Pre[p, t]))
                R.set(jc, jc, pl[p], tr[t], 1.0)
            for p in np.nonzero(Post[:, t])[0]:
                tr[t].set_firing_outcome(m, jc, pl[p], int(Post[p, t]))
                R.set(jc, jc, tr[t], pl[p], 1.0)
        model.link(R)
        for p, place in enumerate(pl):
            place.set_state([k if p == self.source_place.index else 0])
        return model

    def __repr__(self) -> str:
        return (f"WorkflowNet(name='{self.name}', places={len(self.places)}, "
                f"transitions={len(self.transitions)}, arcs={len(self.arcs)})")

    # camelCase aliases, as the rest of line_solver.lang provides
    addPlace = add_place
    addTransition = add_transition
    addArc = add_arc
    setSource = set_source
    setSink = set_sink
    setResource = set_resource
    setArrivalProcess = set_arrival_process
    setClosedCases = set_closed_cases
    setStateCap = set_state_cap
    getPlace = get_place
    getTransition = get_transition
    getIncidence = get_incidence
    checkSoundness = check_soundness
    getCycleTime = get_cycle_time
    getCycleTimeAnalysis = get_cycle_time_analysis
    getResourceLoads = get_resource_loads
    isBlockStructured = is_block_structured
    toWorkflow = to_workflow
    toNetwork = to_network
    getCaseMetrics = get_case_metrics
    savePNML = save_pnml
    fromPNML = from_pnml
    fromNetwork = from_network
    formatReport = format_report
