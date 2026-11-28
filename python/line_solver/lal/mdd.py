"""MDD aggregation for finite LAL active/passive compositions."""
from itertools import product

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from ..api.io.errors import LineUnsupportedError
from ..api.mdd import mdd_mcd, mdd_reachset
from .core import passive_endpoints, validate_model


def solve_mdd(snapshot, *, max_states=100000):
    """Build a local-event descriptor, exact reachability and MDD marginals.

    The present explicit-frontier reachability and irreducibility check store
    states and edges, but never allocate a global generator or probability
    vector. MCD aggregation is approximate unless its structural certificate
    says otherwise. Reducible chains are refused because MCD's initialization
    does not implement initial-distribution absorption weights.
    """
    validate_model(snapshot)
    if snapshot.min_syncs:
        raise LineUnsupportedError('MDD has no descriptor for minimum-rate synchronization.',
                                   error_id='LINE:unsupported:Synchronization')
    agents = list(snapshot.agents.values())
    names = {a.name: i for i, a in enumerate(agents)}
    indexes = [{s: i for i, s in enumerate(a.states)} for a in agents]
    if any(a.initial_distribution is not None and np.count_nonzero(a.initial_distribution) != 1 for a in agents):
        raise LineUnsupportedError('LAL MDD requires deterministic initial states.', error_id='LINE:unsupported:Initial')
    init = tuple(a.states.index(a.initial) if a.initial_distribution is None else
                 int(np.flatnonzero(a.initial_distribution)[0]) for a in agents)
    sync = {a: passive_endpoints(p) for a, p in snapshot.syncs}
    events = []
    for i, agent in enumerate(agents):
        for action in dict.fromkeys(t.action for t in agent.transitions if t.role == 'active'):
            active = np.zeros((len(agent.states), len(agent.states)))
            for t in agent.transitions:
                if t.role == 'active' and t.action == action:
                    active[indexes[i][t.source], indexes[i][t.target]] += t.value
            levels, matrices = [i], [active]
            for other, label in sync.get((agent.name, action), ()):
                j = names[other]
                block = np.zeros((len(agents[j].states), len(agents[j].states)))
                for t in agents[j].transitions:
                    if t.role == 'passive' and t.action == label:
                        block[indexes[j][t.source], indexes[j][t.target]] += t.value
                sums = block.sum(axis=1)
                block = np.divide(block, sums[:, None], out=np.zeros_like(block), where=sums[:, None] > 0)
                levels.append(j); matrices.append(block)
            events.append({'lev': levels, 'W': matrices, 'label': f'{agent.name}.{action}'})
    if not events:
        raise LineUnsupportedError('LAL MDD requires at least one active event.', error_id='LINE:unsupported:Structure')

    expanded = 0
    def successors(state, check=True):
        nonlocal expanded
        if check:
            expanded += 1
            if expanded > max_states:
                raise LineUnsupportedError(f'LAL MDD reachability exceeds {max_states} states.',
                                           error_id='LINE:unsupported:StateSpace')
        result = set()
        for event in events:
            local = [np.flatnonzero(block[state[level]] > 0) for level, block in zip(event['lev'], event['W'])]
            for targets in product(*local):
                target = list(state)
                for level, value in zip(event['lev'], targets):
                    target[level] = int(value)
                result.add(tuple(target))
        return result

    domain = [len(a.states) for a in agents]
    mdd = mdd_reachset(domain, init, successors)
    states = mdd.enumerate()
    # Check irreducibility without constructing the rate generator.
    lookup = {tuple(s): i for i, s in enumerate(states)}
    rows, cols = [], []
    for i, state in enumerate(states):
        for target in successors(tuple(state), check=False):
            rows.append(i); cols.append(lookup[target])
            if len(rows) > 1000000:
                raise LineUnsupportedError('LAL MDD irreducibility check exceeds 1000000 edges.',
                                           error_id='LINE:unsupported:StateSpace')
    graph = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(states), len(states)))
    ncomponents, _ = connected_components(graph, directed=True, connection='strong')
    if ncomponents != 1:
        raise LineUnsupportedError('LAL MDD currently requires an irreducible reachable chain.',
                                   error_id='LINE:unsupported:ReducibleCTMC')
    result = mdd_mcd(mdd.to_struct(), {'K': len(agents), 'domain': domain, 'events': events})
    rows = []
    for i, agent in enumerate(agents):
        k = len(agents) - 1 - i
        values = result['Mrows'][k][:, 1]
        marginal = np.bincount(values, weights=result['pik'][k], minlength=len(agent.states))
        rows.extend((agent.name, name, float(marginal[j])) for j, name in enumerate(agent.states))
    table = pd.DataFrame(rows, columns=['Agent', 'State', 'Probability'])
    return table, result
