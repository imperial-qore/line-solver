"""On-demand Gillespie simulation of finite LAL compositions."""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
import heapq

import numpy as np
import pandas as pd

from .core import event_kernel, events as _events, model_features, selected


@dataclass
class LALSSAResult:
    state_table: pd.DataFrame
    action_table: pd.DataFrame
    events: int
    duration: float
    absorbed: bool
    method: str = 'ssa'
    rewards: dict | None = None


def _dependencies(snapshot, labels):
    deps = {label: {label.split('.', 1)[0]} for label in labels}
    from .core import passive_endpoints
    for active, passive in snapshot.syncs:
        deps[f'{active[0]}.{active[1]}'].update(a for a, _ in passive_endpoints(passive))
    for active, passive in snapshot.min_syncs:
        deps[f'{active[0][0]}.{active[0][1]}'].update(a for a, _ in (*active, *passive))
    return deps


def _nrm_events(snapshot, labels, outgoing, initial, rng, limit):
    """Next-reaction clocks with dependency-based clock updates.

    Local alternatives are refreshed from the current state; clock maintenance
    only touches events reading an agent changed by the last firing. The heap
    avoids scanning all clocks to find the next reaction.
    """
    deps = _dependencies(snapshot, labels)
    names = list(snapshot.agents)
    state = initial
    time = 0.0
    versions = {label: 0 for label in labels}
    rates = {label: 0.0 for label in labels}
    scheduled = {label: float('inf') for label in labels}
    heap = []

    def alternatives(current, selected=None):
        # Store each move as the local updates it makes, not as a joint target.
        # An event is refreshed only when an agent it reads changes, so a joint
        # target cached earlier would restore stale states of other agents.
        groups = {label: [] for label in (labels if selected is None else selected)}
        for target, label, rate in outgoing(current, include=selected):
            if rate > 0:
                delta = tuple((i, after) for i, (before, after) in enumerate(zip(current, target)) if before != after)
                groups[label].append((delta, rate))
        return groups

    def update(label, new_rate, fired=False):
        old_rate, old_time = rates[label], scheduled[label]
        if not np.isfinite(new_rate):
            raise ValueError('Total enabled event rate must be finite')
        if new_rate == 0:
            new_time = float('inf')
        elif fired or old_rate == 0:
            new_time = time + rng.exponential(1.0 / new_rate)
        else:
            new_time = time + (old_rate / new_rate) * max(0.0, old_time - time)
        rates[label], scheduled[label] = new_rate, new_time
        versions[label] += 1
        if np.isfinite(new_time):
            heapq.heappush(heap, (new_time, versions[label], label))

    groups = alternatives(state)
    for label in labels:
        update(label, sum(r for _, r in groups[label]))
    for _ in range(limit):
        while heap and (heap[0][1] != versions[heap[0][2]]):
            heapq.heappop(heap)
        if not heap:
            return state
        event_time, _, label = heapq.heappop(heap)
        duration = event_time - time
        time = event_time
        options = groups[label]
        draw = rng.random() * rates[label]
        cumulative = 0.0
        delta = options[-1][0]
        for candidate, rate in options:
            cumulative += rate
            if draw < cumulative:
                delta = candidate
                break
        previous = state
        target = list(state)
        for i, value in delta:
            target[i] = value
        state = tuple(target)
        yield previous, state, label, duration
        changed = {names[i] for i, (before, after) in enumerate(zip(previous, state)) if before != after}
        affected = {name for name in labels if name == label or deps[name] & changed}
        groups.update(alternatives(state, affected))
        for name in labels:
            if name in affected:
                update(name, sum(r for _, r in groups[name]), fired=name == label)
        if len(heap) > max(100, 4 * len(labels)):
            heap = [(scheduled[name], versions[name], name) for name in labels if np.isfinite(scheduled[name])]
            heapq.heapify(heap)


# consecutive zero-time firings after which an immediate cycle is reported
_IMMEDIATE_CYCLE_LIMIT = 1_000_000


def _simulate_extended(snapshot, *, events, seed, warmupfrac, method):
    """Serial simulation of compositions with immediate, functional or embedded actions.

    Immediate events fire in zero time with maximal progress and priorities, as
    in ``compile_model``; their firings are counted in the throughputs but take
    no time. Embedded LINE models contribute their own events.
    """
    from ..api.io.errors import LineUnsupportedError
    from .ctmc import agent_state_rows
    if any(a.discrete for a in snapshot.agents.values()):
        raise LineUnsupportedError('SolverSSA simulates continuous time; a discrete-time composition '
                                   '(MarkovChain) has no holding times to sample.', error_id='LINE:unsupported:Model')
    if method != 'ssa':
        raise LineUnsupportedError('the next-reaction method (nrm) supports timed hand-declared agents only; '
                                   'use the serial method for immediate, functional or embedded actions.',
                                   error_id='LINE:unsupported:Method')
    labels, outgoing = _events(snapshot)
    rng = np.random.default_rng(seed)
    agents = list(snapshot.agents.values())
    state = tuple(a.embedded.initial if a.embedded is not None else
                  a.initial if a.initial_distribution is None else
                  a.states[int(rng.choice(len(a.states), p=a.initial_distribution))] for a in agents)
    vanishing_parts = [(i, a.embedded.vanishing) for i, a in enumerate(agents)
                       if a.embedded is not None and a.embedded.vanishing]
    warmup = int(events * warmupfrac)
    occupied, counts = defaultdict(float), defaultdict(int)
    elapsed, measured, absorbed, zero_run = 0.0, 0, False, 0
    for step in range(events):
        evs = [e for e in outgoing(state) if e.rate > 0]
        if not evs:
            absorbed = True
            break
        immediate = any(e.immediate for e in evs)
        if immediate or any(state[i] in v for i, v in vanishing_parts):
            evs = selected(evs)
        total = sum(e.rate for e in evs)
        if not np.isfinite(total):
            raise ValueError('Total enabled event rate must be finite')
        duration = 0.0 if immediate else rng.exponential(1.0 / total)
        zero_run = zero_run + 1 if immediate else 0
        if zero_run > _IMMEDIATE_CYCLE_LIMIT:
            raise LineUnsupportedError('the immediate actions form a cycle that never returns to a tangible state.',
                                       error_id='LINE:unsupported:Model')
        draw, cumulative, chosen = rng.random() * total, 0.0, evs[-1]
        for e in evs:
            cumulative += e.rate
            if draw < cumulative:
                chosen = e
                break
        if step >= warmup:
            occupied[state] += duration
            elapsed += duration
            for label in chosen.labels:
                counts[label] += 1
            measured += 1
        state = chosen.target
    if absorbed:
        occupied.clear()
        occupied[state] = 1.0
        counts.clear()
        elapsed = float('inf')
    if not absorbed and elapsed <= 0:
        raise ValueError('SSA produced no positive measurement time')
    weights = occupied if absorbed else {s: t / elapsed for s, t in occupied.items()}
    states = list(weights)
    rows = agent_state_rows(snapshot, states, np.array([weights[s] for s in states]))
    from .ctmc import is_hidden, reward_values
    action_rows = [(str(label), 0.0 if absorbed else counts[label] / elapsed) for label in labels
                   if not is_hidden(snapshot, str(label))]
    result = LALSSAResult(pd.DataFrame(rows, columns=['Agent', 'State', 'Probability']),
                          pd.DataFrame(action_rows, columns=['Action', 'Throughput']),
                          measured, elapsed, absorbed, method)
    result.rewards = reward_values(snapshot, states, np.array([weights[s] for s in states]))
    return result


def simulate(snapshot, *, events, seed, warmupfrac=0, method='ssa'):
    """Simulate event races without constructing the joint state space."""
    if not isinstance(events, (int, np.integer)) or isinstance(events, bool) or events <= 0:
        raise ValueError('SSA event budget must be a positive integer')
    if not np.isfinite(warmupfrac) or not 0 <= warmupfrac < 1:
        raise ValueError('warmupfrac must be in [0, 1)')
    if model_features(snapshot) or any(a.discrete for a in snapshot.agents.values()):
        return _simulate_extended(snapshot, events=events, seed=seed, warmupfrac=warmupfrac, method=method)
    labels, outgoing = event_kernel(snapshot)
    rng = np.random.default_rng(seed)
    agents = list(snapshot.agents.values())
    state = tuple(a.initial if a.initial_distribution is None else
                  a.states[int(rng.choice(len(a.states), p=a.initial_distribution))] for a in agents)
    warmup = int(events * warmupfrac)
    occupied = defaultdict(float)
    counts = defaultdict(int)
    elapsed = 0.0
    measured = 0
    absorbed = False
    def serial():
        current = state
        for _ in range(events):
            transitions = [(target, label, rate) for target, label, rate in outgoing(current) if rate > 0]
            total = sum(x[2] for x in transitions)
            if not np.isfinite(total):
                raise ValueError('Total enabled event rate must be finite')
            if total == 0:
                return
            duration = rng.exponential(1.0 / total)
            choice = rng.random() * total
            cumulative = 0.0
            target, label = transitions[-1][:2]
            for candidate, name, rate in transitions:
                cumulative += rate
                if choice < cumulative:
                    target, label = candidate, name
                    break
            yield current, target, label, duration
            current = target

    if method not in ('ssa', 'nrm'):
        raise ValueError('Unknown LAL SSA method')
    stream = serial() if method == 'ssa' else _nrm_events(snapshot, labels, outgoing, state, rng, events)
    steps = 0
    for step, (previous, target, label, duration) in enumerate(stream):
        steps += 1
        if step >= warmup:
            occupied[previous] += duration
            elapsed += duration
            counts[label] += 1
            measured += 1
        state = target
    if steps < events:
            # The limiting occupation is the reached absorbing state; all
            # preceding events have zero long-run throughput.
        occupied.clear()
        occupied[state] = 1.0
        counts.clear()
        elapsed = float('inf')
        absorbed = True
    if not absorbed and elapsed <= 0:
        raise ValueError('SSA produced no positive measurement time')
    weights = occupied if absorbed else {s: t / elapsed for s, t in occupied.items()}
    rows = [(a.name, local, sum(p for state, p in weights.items() if state[i] == local))
            for i, a in enumerate(agents) for local in a.states]
    from .ctmc import is_hidden, reward_values
    action_rows = [(label, 0.0 if absorbed else counts[label] / elapsed) for label in labels
                   if not is_hidden(snapshot, label)]
    result = LALSSAResult(pd.DataFrame(rows, columns=['Agent', 'State', 'Probability']),
                          pd.DataFrame(action_rows, columns=['Action', 'Throughput']),
                          measured, elapsed, absorbed, method)
    visited = list(weights)
    result.rewards = reward_values(snapshot, visited, np.array([weights[s] for s in visited]))
    return result
