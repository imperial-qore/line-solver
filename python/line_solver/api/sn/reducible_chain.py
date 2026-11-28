"""
Refusal of a closed chain whose (station,class) routing is reducible.

Native Python twin of matlab/src/api/sn/sn_reducible_chain_refusal.m. A chain
is a set of CLASSES (a connected component of class switching), but a job moves
over (stateful node, class) PAIRS. Class switching can join two classes into
one chain while splitting their pairs into disjoint closed sets; jobs then never
cross between the sets, so each set holds a population fixed by the initial
state, whereas the product-form solvers normalize the whole chain population
over every set at once and return a stationary mixture that no initial state
produces (test_CQN_Reduc_1: X = 0.48327 in every cell against the exact
0.282609 and 0.695652). The exact answer is the product form with one chain per
closed set, which the class-based chain cannot express, so SolverMVA and
SolverNC refuse the model instead.
"""

import numpy as np


_REFUSAL = ('Chain %d splits into %d closed sets of (station,class) pairs that jobs '
            'cannot move between, so each set holds a population fixed by the initial state, '
            'while a chain is a set of classes whose population is normalized over all of them. '
            'A reducible class-switching chain is not supported by the solver; use SolverCTMC, '
            'SolverSSA or SolverJMT.')


def sn_reducible_chain_refusal(sn) -> str:
    """
    The by-name refusal of the first closed chain whose (station,class) routing
    has more than one closed communicating class reachable from the reference
    stations, or '' when there is none. The pairs searched are those reachable
    from (refstat[r], r) over the classes r of the chain that hold jobs; a closed
    set counts only if it carries routing. A chain holding a single job is never
    refused (absorption-weighted mixture, exact). Chains are numbered from 1 in the
    message, as in MATLAB.
    """
    rt = getattr(sn, 'rt', None)
    chains = getattr(sn, 'chains', None)
    if rt is None or chains is None or np.size(rt) == 0 or np.size(chains) == 0:
        return ''
    from ...lib.kpctoolbox.mc import stronglyconncomp
    K = int(sn.nclasses)
    A = np.asarray(rt, dtype=float) != 0
    nnodes = A.shape[0]
    chains = np.atleast_2d(np.asarray(chains))
    njobs = np.asarray(sn.njobs, dtype=float).ravel()
    refstat = np.asarray(sn.refstat).ravel().astype(int)
    st2sf = np.asarray(sn.stationToStateful).ravel().astype(int)
    for c in range(int(sn.nchains)):
        inchain = np.nonzero(chains[c, :])[0]
        if inchain.size == 0 or not np.all(np.isfinite(njobs[inchain])):
            continue  # open or mixed chain: populations are not conserved
        if float(np.sum(njobs[inchain])) <= 1.0:
            # One job has no population to split: its time average is the
            # mixture of the closed sets weighted by its absorption
            # probabilities from the reference pair, which the visit ratios
            # already hold (cs_transient_class: 0.375/0.625, exact).
            continue
        seed = [int(st2sf[refstat[r]]) * K + int(r) for r in inchain if njobs[r] > 0]
        if not seed:
            continue
        reach = np.zeros(nnodes, dtype=bool)
        reach[seed] = True
        frontier = np.array(seed, dtype=int)
        while frontier.size:
            nxt = np.nonzero(A[frontier, :].any(axis=0))[0]
            nxt = nxt[~reach[nxt]]
            reach[nxt] = True
            frontier = nxt
        idx = np.nonzero(reach)[0]
        scc, isrec = stronglyconncomp(A[np.ix_(idx, idx)].astype(float))
        routed = A[idx, :].any(axis=1)
        nclosed = 0
        for s in np.nonzero(isrec)[0]:
            if routed[scc == s + 1].any():
                nclosed += 1
        if nclosed > 1:
            return _REFUSAL % (c + 1, nclosed)
    return ''
