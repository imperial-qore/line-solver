"""Shared finite CTMC analysis for LAL compositions.

This explicitly enumerated method is not an RCAT or product-form solution.
The reachable state space is decomposed into closed classes, with their weights
determined by absorption probabilities from the specified initial state.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from ..api.mc import ctmc_solve
from ..api.io.errors import LineUnsupportedError
from .core import compile_model, StateSpaceLimitError


@dataclass
class LALCTMCResult:
    states: list
    probabilities: np.ndarray
    state_table: pd.DataFrame
    action_table: pd.DataFrame
    compiled: object
    method: str = 'ctmc'
    rewards: dict | None = None


def is_hidden(snapshot, label):
    """True when ``Composition.hide`` removed ``label`` from the action tables."""
    for h in snapshot.hidden:
        if h == label or (h.endswith('[*]') and (label == h[:-3] or label.startswith(h[:-3] + '['))):
            return True
    return False


def reward_values(snapshot, states, probs):
    """Stationary expectation of every declared reward, ``{name: value}``."""
    from .core import StateView
    if not snapshot.rewards:
        return {}
    index = {name: i for i, name in enumerate(snapshot.agents)}
    out = {}
    for name, fn in snapshot.rewards.items():
        out[name] = float(sum(p * float(fn(StateView(index, s, snapshot))) for s, p in zip(states, probs) if p))
    return out


def agent_state_rows(snapshot, states, probs):
    """Marginal state probabilities of every agent, as ``(Agent, State, Probability)`` rows.

    An embedded LINE model contributes one agent per stateful node, whose
    state is the node's row of LINE's state space, plus the stage agent of an
    embedded Environment.
    """
    rows = []
    for index, agent in enumerate(snapshot.agents.values()):
        emb = agent.embedded
        if emb is None:
            for state in agent.states:
                probability = sum(probs[i] for i, joint in enumerate(states) if joint[index] == state)
                rows.append((agent.name, state, probability))
            continue
        prefix = f'{emb.prefix}.' if emb.prefix else ''
        if hasattr(emb, 'stage_of'):
            marg = {}
            for i, joint in enumerate(states):
                stage = emb.stage_of(joint[index])
                marg[stage] = marg.get(stage, 0.0) + probs[i]
            names = [getattr(m, 'name', None) or f'stage{e}' for e, m in enumerate(emb.env.getEnsemble())]
            for stage in sorted(marg):
                rows.append((f'{prefix}Env', str(names[stage]), marg[stage]))
        for node, isf in emb.node_states():
            marg = {}
            for i, joint in enumerate(states):
                label = emb.node_state_label(joint[index], isf)
                marg[label] = marg.get(label, 0.0) + probs[i]
            for label, probability in marg.items():
                rows.append((f'{prefix}{node}', label, probability))
    return rows


def solve_composition(model, max_states=None, max_dense_bytes=256 * 1024 * 1024, *, snapshot=None):
    """Solve a finite composition, respecting its initial state if reducible.

    ``max_states`` bounds the reachable states; ``None`` leaves only the
    dense-storage bound, which also caps enumeration when it is smaller.
    """
    snapshot = model._model() if snapshot is None else snapshot
    try:
        compiled = compile_model(snapshot, reachable_only=True, max_states=max_states,
                                 max_dense_bytes=max_dense_bytes)
    except StateSpaceLimitError as exc:
        raise LineUnsupportedError(
            f'LAL CTMC: {exc}.',
            error_id='LINE:unsupported:StateSpace') from exc
    q = compiled.generator
    seen = set(np.flatnonzero(compiled.initial_distribution > 0).tolist())
    pending = sorted(seen)
    for i in pending:
        for j in np.flatnonzero(q[i] > 0):
            j = int(j)
            if j not in seen:
                seen.add(j)
                pending.append(j)
    reachable = np.asarray(sorted(seen), dtype=int)
    qr = q[np.ix_(reachable, reachable)]
    graph = qr.copy()
    np.fill_diagonal(graph, 0.0)
    count, labels = connected_components(csr_matrix(graph), directed=True, connection='strong')
    closed = []
    for label in range(count):
        members = np.flatnonzero(labels == label)
        others = np.flatnonzero(labels != label)
        if not np.any(graph[np.ix_(members, others)] > 0):
            closed.append(members)
    recurrent_rows = set(np.concatenate(closed).tolist())
    transient = np.array([i for i in range(len(reachable)) if i not in recurrent_rows], dtype=int)
    initial_weights = compiled.initial_distribution[reachable]
    weights = np.zeros(len(closed))
    for k, members in enumerate(closed):
        weights[k] = initial_weights[members].sum()
        if len(transient):
            flow = qr[np.ix_(transient, members)].sum(axis=1)
            absorption = np.linalg.solve(-qr[np.ix_(transient, transient)], flow)
            weights[k] += initial_weights[transient] @ absorption
    probs = np.zeros(len(compiled.states))
    for weight, members in zip(weights, closed):
        recurrent = reachable[members]
        probs[recurrent] = weight * np.asarray(ctmc_solve(q[np.ix_(recurrent, recurrent)]), dtype=float).ravel()
    state_table = pd.DataFrame(agent_state_rows(snapshot, compiled.states, probs),
                               columns=['Agent', 'State', 'Probability'])
    action_table = pd.DataFrame(
        [(str(label), float(probs @ matrix.sum(axis=1))) for label, matrix in compiled.events.items()
         if not is_hidden(snapshot, str(label))],
        columns=['Action', 'Throughput'])
    rewards = reward_values(snapshot, compiled.states, probs)
    if any(a.discrete for a in snapshot.agents.values()):
        action_table.attrs['time'] = 'discrete'   # throughputs are per-step frequencies
    state_table.attrs['method'] = 'ctmc'
    action_table.attrs['method'] = 'ctmc'
    return LALCTMCResult(compiled.states, probs, state_table, action_table, compiled, rewards=rewards)
