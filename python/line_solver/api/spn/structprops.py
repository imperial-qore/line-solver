"""
Structural properties of a stochastic Petri net, from its incidence matrix C
alone, by linear programming, and its net class.

Per level or event, a covering LP (one per property; maximise sum t subject to
0 <= t <= 1, t <= z, z >= 0 in the cone) decides whether some vector of the
cone is positive on that coordinate; a property holds when every coordinate
is covered (M. Silva, E. Teruel, J.M. Colom, "Linear algebraic and linear
programming techniques for the analysis of place/transition net systems",
LNCS 1491 (1998) 309-373):
    bounded       y > 0 with y' C <= 0: bounded for every initial marking
    conservative  y > 0 with y' C = 0 (a positive P-invariant)
    consistent    x > 0 with C x = 0 (a positive T-invariant)
    repetitive    x > 0 with C x >= 0
The class flags need an ORDINARY net (all arc weights 1): state machine, marked
graph, free choice, extended free choice, asymmetric choice (Murata 1989,
Sec. VII).

IGNORED. C carries neither inhibitor arcs, priorities nor the precedence of
immediate events; 'ignored' lists those present ('inhibitor', 'immediate',
'priority'), and when it is not empty the structural verdicts are about the
underlying untimed P/T net, not the GSPN; spn_reachprops honours them.

See also: spn_sinvariants, spn_tinvariants, spn_properties.
"""

# Copyright (c) 2012-2026, Imperial College London
# All rights reserved.

from typing import Dict

import numpy as np
from scipy.optimize import linprog

from ..io.logging import line_error
from ._net import _build


def _cover(A, le):
    """Coordinates on which some z >= 0 with A z <= 0 (le) or A z = 0 is positive."""
    A = np.asarray(A, dtype=float)
    m, N = A.shape
    c = np.concatenate([np.zeros(N), -np.ones(N)])
    Tz = np.hstack([-np.eye(N), np.eye(N)])
    if le:
        Aub = np.vstack([np.hstack([A, np.zeros((m, N))]), Tz])
        bub = np.zeros(m + N)
        Aeq, beq = None, None
    else:
        Aub, bub = Tz, np.zeros(N)
        Aeq = np.hstack([A, np.zeros((m, N))])
        beq = np.zeros(m)
    bounds = [(0, None)] * N + [(0, 1)] * N
    res = linprog(c, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=bounds, method='highs')
    if res.status != 0 or res.x is None or not np.all(np.isfinite(res.x)):
        line_error('spn_structprops', 'the covering linear program returned no solution, '
                   'although z = 0 is feasible', error_id='LINE:numerical:Infeasible')
    return res.x[N:] > 0.5


def spn_structprops(sn) -> Dict[str, object]:
    """LP structural checks and net class of a net.

    Returns
    -------
    dict with 'places', 'transitions', 'modes', 'bounded', 'boundedlevels',
    'conservative', 'conservedlevels', 'consistent', 'consistentevents',
    'repetitive', 'repetitiveevents', 'ordinary', 'statemachine',
    'markedgraph', 'freechoice', 'efc', 'asymmetric' and 'ignored'.
    """
    net = _build(sn, 'spn_structprops')
    C = net.C
    bl = _cover(C.T, True)
    cl = _cover(C.T, False)
    ce = _cover(C, False)
    re = _cover(-C, True)
    takes = net.Pre > 0
    feeds = net.Post > 0
    ordinary = bool(np.all(net.Pre[takes] == 1) and np.all(net.Post[feeds] == 1))
    statemachine = ordinary and bool(np.all(takes.sum(axis=0) == 1) and np.all(feeds.sum(axis=0) == 1))
    markedgraph = ordinary and bool(np.all(takes.sum(axis=1) == 1) and np.all(feeds.sum(axis=1) == 1))
    fc = efc = ac = ordinary
    n = net.n
    for p in range(n):
        if takes[p, :].sum() > 1 and np.any(takes[:, takes[p, :]].sum(axis=0) != 1):
            fc = False
        for q in range(n):
            a, b = takes[p, :], takes[q, :]
            if np.any(a & b):
                if not np.array_equal(a, b):
                    efc = False
                if np.any(a & ~b) and np.any(b & ~a):
                    ac = False
    return {'places': list(net.places), 'transitions': list(net.transitions), 'modes': list(net.modes),
            'bounded': bool(np.all(bl)), 'boundedlevels': bl,
            'conservative': bool(np.all(cl)), 'conservedlevels': cl,
            'consistent': bool(np.all(ce)), 'consistentevents': ce,
            'repetitive': bool(np.all(re)), 'repetitiveevents': re,
            'ordinary': ordinary, 'statemachine': statemachine, 'markedgraph': markedgraph,
            'freechoice': fc, 'efc': efc, 'asymmetric': ac, 'ignored': list(net.ignored)}
