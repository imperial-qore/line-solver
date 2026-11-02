"""
Fluid Stochastic Petri Net (FSPN) predicates and structural rules on a NetworkStruct.

A FLUID place (Place.set_fluid) holds one real level in [0, fluidcap] instead of
a token count per class. Its level is moved by Transition.set_fluid_rate (a
flow while a mode runs) and Transition.set_fluid_impulse (a jump on firing), and
read by Transition.set_fluid_guard and Transition.set_fluid_rate_dependence.

Mirrors MATLAB sn_is_fluid_place.m, sn_has_fluid_places.m and sn_fluid_refusal.m.
"""

import numpy as np
from typing import Tuple

from .network_struct import NodeType


def _nodeparam(sn, ind):
    npm = getattr(sn, 'nodeparam', None)
    if npm is None:
        return None
    if isinstance(npm, dict):
        return npm.get(ind, None)
    return npm[ind] if ind < len(npm) else None


def _field(p, name, default=None):
    if p is None:
        return default
    if isinstance(p, dict):
        return p.get(name, default)
    return getattr(p, name, default)


def _is_immediate(t) -> bool:
    """A per-mode timing strategy denoting an immediate mode: the TimingStrategy enum (value 1) or 'IMMEDIATE'."""
    if t is None:
        return False
    name = getattr(t, 'name', None)
    if name is not None:
        return name == 'IMMEDIATE'
    try:
        return int(t) == 1
    except (TypeError, ValueError):
        return str(t).upper() == 'IMMEDIATE'


def sn_is_fluid_place(sn, ind: int) -> bool:
    """Whether node ``ind`` (0-based) is a FLUID place, i.e. holds one real level instead of a token count per class.

    Args:
        sn: NetworkStruct
        ind: node index (0-based)

    Returns:
        True for a fluid place
    """
    if sn.nodetype[ind] != NodeType.PLACE:
        return False
    return bool(_field(_nodeparam(sn, ind), 'fluid', False))


def sn_has_fluid_places(sn) -> bool:
    """Whether the model is a Fluid Stochastic Petri Net.

    True when it holds a fluid place (Place.set_fluid) or a transition mode with
    a fluid arc (set_fluid_rate, set_fluid_guard, set_fluid_impulse,
    set_fluid_rate_dependence, set_fluid_flow_dependence).

    Args:
        sn: NetworkStruct

    Returns:
        True when any fluid construct is declared
    """
    for ind in range(sn.nnodes):
        p = _nodeparam(sn, ind)
        if p is None:
            continue
        nt = sn.nodetype[ind]
        if nt == NodeType.PLACE:
            if _field(p, 'fluid', False):
                return True
        elif nt == NodeType.TRANSITION:
            for name in ('fluidrate', 'fluidguard', 'fluidimpulse', 'fluiddep', 'fluidflowdep'):
                lst = _field(p, name, None)
                if not lst:
                    continue
                for c in lst:
                    if c is not None and (len(c) > 0 if isinstance(c, list) else np.asarray(c).size > 0):
                        return True
    return False


def sn_fluid_refusal(sn) -> Tuple[bool, str]:
    """The structural rules of a Fluid Stochastic Petri Net, shared by every solver that declares FluidPlace.

    A fluid place holds a level, not tokens, so a token arc on it, an initial
    token marking or a Source routed into it is refused; a fluid arc must name a
    fluid place; an immediate mode carries no flow, since it runs for zero time;
    and only an exponential clock can be re-timed by a level.

    Args:
        sn: NetworkStruct

    Returns:
        (ok, reason): ok is True when no rule is broken (always for a net with no fluid); reason is '' when ok
    """
    from ...constants import ProcessType
    names = list(sn.nodenames)
    fluid = np.array([sn_is_fluid_place(sn, ind) for ind in range(sn.nnodes)], dtype=bool)
    connmatrix = np.asarray(sn.connmatrix) if getattr(sn, 'connmatrix', None) is not None else None
    for ind in np.flatnonzero(fluid):
        isf = int(sn.nodeToStateful[ind]) if getattr(sn, 'nodeToStateful', None) is not None else -1
        st = getattr(sn, 'state', None)
        if st is not None and 0 <= isf < len(st) and st[isf] is not None:
            s_arr = np.asarray(st[isf], dtype=float)
            if s_arr.size > 0 and np.any(s_arr > 0):
                return False, ('fluid place %s holds an initial token marking; a fluid place holds a level, set '
                               'with set_fluid_level' % names[ind])
        if connmatrix is not None:
            for src in range(sn.nnodes):
                if sn.nodetype[src] == NodeType.SOURCE and connmatrix[src, ind]:
                    return False, ('Source %s is routed into fluid place %s; a fluid place receives fluid only '
                                   'through set_fluid_rate and set_fluid_impulse' % (names[src], names[ind]))
    exp_id = int(ProcessType.EXP.value)
    for ind in range(sn.nnodes):
        if sn.nodetype[ind] != NodeType.TRANSITION:
            continue
        p = _nodeparam(sn, ind)
        if p is None or _field(p, 'fluidrate', None) is None:
            continue
        nmodes = int(_field(p, 'nmodes', 0))
        modenames = _field(p, 'modenames', [])
        timing = _field(p, 'timingstrategies', [])
        procid = np.atleast_1d(_field(p, 'firingprocid', np.array([], dtype=int)))
        for m in range(nmodes):
            mname = modenames[m] if m < len(modenames) else str(m + 1)
            for arc in ('enabling', 'inhibiting', 'firing'):
                A = np.asarray(_field(p, arc)[m], dtype=float)
                if A.ndim < 2 or A.shape[0] < sn.nnodes:
                    continue
                sub = A[fluid, :]
                # an absent inhibitor arc is stored as inf, not 0
                hit = np.flatnonzero(np.any(np.isfinite(sub) & (sub != 0), axis=1))
                if hit.size > 0:
                    fi = np.flatnonzero(fluid)
                    return False, ('mode %s of transition %s has a token %s arc on fluid place %s; a fluid '
                                   'place is read through set_fluid_guard and moved through '
                                   'set_fluid_rate/set_fluid_impulse' % (mname, names[ind], arc, names[fi[hit[0]]]))
            tm = timing[m] if m < len(timing) else None
            isimm = _is_immediate(tm)
            fr = np.asarray(_field(p, 'fluidrate')[m]).reshape(-1, 2)
            if isimm and fr.shape[0] > 0:
                return False, ('immediate mode %s of transition %s carries a fluid flow; an immediate mode '
                               'runs for zero time, so its flow moves nothing. Use set_fluid_impulse'
                               % (mname, names[ind]))
            fg = np.asarray(_field(p, 'fluidguard')[m]).reshape(-1, 3)
            fi_ = np.asarray(_field(p, 'fluidimpulse')[m]).reshape(-1, 2)
            fd = _field(p, 'fluiddep')[m] or []
            named = [int(x) for x in fr[:, 0]] + [int(x) for x in fg[:, 0]] + [int(x) for x in fi_[:, 0]]
            named += [int(n) for (n, _) in fd]
            ffl = _field(p, 'fluidflowdep', None)
            ffl = (ffl[m] or []) if ffl is not None and m < len(ffl) else []
            for d in ffl:
                if not np.any(fr[:, 0] == d['node']):
                    return False, ('mode %s of transition %s has a fluid flow dependence on place %s but no flow '
                                   'into or out of it; set the flow with set_fluid_rate first'
                                   % (mname, names[ind], names[int(d['node'])]))
                rd = [int(r) for r in d['read']]
                if any(sn.nodetype[r] != NodeType.PLACE or fluid[r] for r in rd):
                    return False, ('mode %s of transition %s has a fluid flow dependence reading a node that is '
                                   'not a token place; a flow multiplier reads the marking, and a level is read by '
                                   'set_fluid_rate_dependence' % (mname, names[ind]))
            bad = [n for n in named if not fluid[n]]
            if bad:
                return False, ('mode %s of transition %s has a fluid arc on place %s, which is not a fluid '
                               'place; declare it with set_fluid(True)' % (mname, names[ind], names[bad[0]]))
            if fd and (m >= procid.size or int(procid[m]) != exp_id):
                return False, ('mode %s of transition %s has a fluid rate dependence on a non-exponential '
                               'firing time; only an exponential clock can be re-timed by the level'
                               % (mname, names[ind]))
    return True, ''


__all__ = ['sn_is_fluid_place', 'sn_has_fluid_places', 'sn_fluid_refusal']
