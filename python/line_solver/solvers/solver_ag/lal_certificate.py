"""Conservative exact-arithmetic RCAT certificate for finite LAL agents.

All computations use exact rational values of the supplied binary floats.
Global uniqueness is checked by autonomous irreducibility or, for small
models, full Cartesian reachability. Local equations are checked exactly.
"""
from fractions import Fraction
from itertools import product
import math

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from ...lal.core import event_kernel, passive_endpoints


def full_reachability(snapshot, limit=10000):
    """Check whether one initial state reaches the entire Cartesian space."""
    agents = list(snapshot.agents.values())
    count = math.prod(len(agent.states) for agent in agents)
    if count > limit:
        return False, f'Full Cartesian reachability exceeds the {limit}-state certificate limit.'
    _, outgoing = event_kernel(snapshot)
    initial = tuple(agent.initial for agent in agents)
    seen = {initial}
    frontier = [initial]
    for state in frontier:
        for target, _, rate in outgoing(state):
            if rate > 0 and target not in seen:
                seen.add(target)
                frontier.append(target)
    if len(seen) != count:
        return False, (f'Only {len(seen)} of {count} Cartesian states are reachable; '
                       'global irreducibility was not established.')
    return True, None


def _stationary(q):
    n = len(q)
    matrix = [[q[j][i] for j in range(n)] + [Fraction(0)] for i in range(n - 1)]
    matrix.append([Fraction(1)] * n + [Fraction(1)])
    for column in range(n):
        pivot = next((i for i in range(column, n) if matrix[i][column]), None)
        if pivot is None:
            return None
        matrix[column], matrix[pivot] = matrix[pivot], matrix[column]
        scale = matrix[column][column]
        matrix[column] = [v / scale for v in matrix[column]]
        for row in range(n):
            if row == column:
                continue
            scale = matrix[row][column]
            if scale:
                matrix[row] = [a - scale * b for a, b in zip(matrix[row], matrix[column])]
        if any(v.numerator.bit_length() > 4096 or v.denominator.bit_length() > 4096
               for row in matrix for v in row):
            return None
    result = [row[-1] for row in matrix]
    return result if all(v > 0 for v in result) else None


def certify(snapshot, estimated_rates, tol):
    """Try a bounded exact certificate; failure is not a counterexample."""
    agents = list(snapshot.agents.values())
    if snapshot.min_syncs or len(snapshot.syncs) > 12 or any(len(a.states) > 12 for a in agents):
        return None, 'Certificate supports at most 12 actions and 12 states per finite agent.'
    index = [{state: i for i, state in enumerate(agent.states)} for agent in agents]
    names = {agent.name: i for i, agent in enumerate(agents)}
    active_synced = {a for a, _ in snapshot.syncs}
    local = [[[Fraction(0) for _ in agent.states] for _ in agent.states] for agent in agents]
    autonomous = True
    for k, agent in enumerate(agents):
        for t in agent.transitions:
            if t.role == 'active' and (agent.name, t.action) not in active_synced:
                local[k][index[k][t.source]][index[k][t.target]] += Fraction.from_float(t.value)
        graph = np.array([[float(i != j and local[k][i][j] > 0) for j in range(len(agent.states))]
                          for i in range(len(agent.states))])
        if connected_components(csr_matrix(graph), directed=True, connection='strong')[0] != 1:
            autonomous = False

    actions = []
    for endpoint, partner in snapshot.syncs:
        partners = passive_endpoints(partner)
        ai = names[endpoint[0]]
        blocks = []
        for k, label, role in [(ai, endpoint[1], 'active'),
                               *((names[name], label, 'passive') for name, label in partners)]:
            n = len(agents[k].states)
            block = [[Fraction(0) for _ in range(n)] for _ in range(n)]
            for t in agents[k].transitions:
                if t.role == role and t.action == label:
                    block[index[k][t.source]][index[k][t.target]] += Fraction.from_float(t.value)
            if role == 'passive':
                for row in block:
                    total = sum(row)
                    if total <= 0:
                        return None, 'A passive action is disabled.'
                    for j in range(n):
                        row[j] /= total
            blocks.append((k, block))
        actions.append((ai, blocks[0][1], blocks[1:]))

    candidates = []
    for value in estimated_rates:
        if not np.isfinite(value) or value <= 0:
            return None, 'A positive finite reversed rate is required.'
        values = []
        for denominator in (1, 10, 100, 1000, 10000, 100000, 1000000):
            x = Fraction.from_float(float(value)).limit_denominator(denominator)
            if x > 0 and abs(float(x) - value) <= max(10 * tol, 1e-12) and x not in values:
                values.append(x)
        if not values:
            return None, 'No bounded rational rate candidate matches the fixed point.'
        candidates.append(values)
    for attempt, rates in enumerate(product(*candidates)):
        if attempt >= 128:
            return None, 'Rational-rate candidate search exceeds its limit.'
        marginals = []
        for k, agent in enumerate(agents):
            n = len(agent.states)
            off = [row.copy() for row in local[k]]
            for rate, (ai, active, partners) in zip(rates, actions):
                if ai == k:
                    off = [[off[i][j] + active[i][j] for j in range(n)] for i in range(n)]
                for pi, passive in partners:
                    if pi == k:
                        off = [[off[i][j] + rate * passive[i][j] for j in range(n)] for i in range(n)]
            for i in range(n):
                off[i][i] = Fraction(0)
                off[i][i] = -sum(off[i])
            pi = _stationary(off)
            if pi is None:
                break
            marginals.append(pi)
        if len(marginals) != len(agents):
            continue
        if all(all(sum(marginals[ai][i] * active[i][j] for i in range(len(active))) == rate * marginals[ai][j]
                   for j in range(len(active))) for rate, (ai, active, _) in zip(rates, actions)):
            # Multi-way product balance has cross terms for passive marginals.
            # Requiring all but at most one passive kernel to preserve its local
            # marginal makes every such cross term vanish exactly.
            valid = True
            for _, _, partners in actions:
                noninvariant = 0
                for pi, passive in partners:
                    marginal = marginals[pi]
                    if any(sum(marginal[i] * passive[i][j] for i in range(len(passive))) != marginal[j]
                           for j in range(len(passive))):
                        noninvariant += 1
                if noninvariant > 1:
                    valid = False
                    break
            if not valid:
                continue
            if not autonomous:
                connected, reason = full_reachability(snapshot)
                if not connected:
                    return None, reason
            # Positive product-form stationary mass and full reachability from
            # one state imply that the finite global chain is irreducible.
            return {'rates': rates, 'marginals': marginals,
                    'irreducibility': 'autonomous' if autonomous else 'full_reachability'}, None
    return None, 'No candidate satisfies the exact reversed-rate and multi-party balance conditions.'
