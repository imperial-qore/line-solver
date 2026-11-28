"""
The 'ispn' method of SolverMAM: steady state of a stochastic Petri net with
exactly one unbounded place, solved as a quasi-birth-death process by the
matrix-geometric method (Haverkort 1998, ch. 17; spn_ispn).

Port of matlab/src/solvers/MAM/solver_mam_ispn.m. The net is flattened to
(place, class) levels, place-major as in spn_mdd, so level pp*R+k is class k in
place pp. An open class arriving from a Source to a Place becomes a timed
transition with no input place, firing at the arrival rate times the routing
probability; tokens a mode sends to a Sink are dropped. The unbounded level is
options.config['ispn_place'] when set (a place name, or 'place.class' in a
multiclass net), and otherwise the one level that no non-negative S-invariant
covers.

The measures are reported as SolverCTMC reports a Petri net: QN[ist,k] is the
mean number of class-k tokens in the place, UN = QN, TN[ist,k] the token rate
out of the place (the sum over the modes of their firing rate times the class-k
input multiplicity) and RN = QN / TN by Little's law. The Source row carries
the arrival rate.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

from typing import Dict, Tuple

import numpy as np

from ....constants import NodeType
from ...io.logging import line_error
from ...spn.ispn import spn_ispn, spn_ispn_covered

__all__ = ['solver_mam_ispn']

_CALLER = 'solver_mam_ispn'


def _param(nparam, name, default=None):
    if nparam is None:
        return default
    if isinstance(nparam, dict):
        return nparam.get(name, default)
    return getattr(nparam, name, default)


def _name(v) -> str:
    if v is None:
        return ''
    if hasattr(v, 'name'):
        return str(v.name).upper()
    return str(v).upper().split('.')[-1]


def _is_exp(pid) -> bool:
    if hasattr(pid, 'name'):
        return str(pid.name).upper() == 'EXP'
    from ....constants import ProcessType
    try:
        return int(pid) == int(ProcessType.EXP.value)
    except (TypeError, ValueError):
        return False


def _config(options) -> Dict:
    cfg = getattr(options, 'config', None) if options is not None else None
    if cfg is None and isinstance(options, dict):
        cfg = options.get('config')
    return cfg if isinstance(cfg, dict) else {}


def solver_mam_ispn(sn, options) -> Tuple:
    """Return (QN, UN, RN, TN, CN, XN, totiter, info) for a Place model."""
    R = int(sn.nclasses)
    nnodes = int(sn.nnodes)
    nodetype = np.asarray(sn.nodetype).ravel().astype(int)
    names = list(sn.nodenames)
    cnames = list(sn.classnames)
    places = [int(i) for i in np.nonzero(nodetype == int(NodeType.PLACE))[0]]
    transitions = [int(i) for i in np.nonzero(nodetype == int(NodeType.TRANSITION))[0]]
    if not places:
        line_error(_CALLER, 'the ispn method needs a model holding Place nodes',
                   error_id='LINE:input:Argument')
    allowed = {int(NodeType.PLACE), int(NodeType.TRANSITION), int(NodeType.SOURCE), int(NodeType.SINK)}
    for ind in range(nnodes):
        if nodetype[ind] not in allowed:
            line_error(_CALLER, 'node %s is neither a Place, a Transition, a Source nor a Sink; the '
                       'ispn method solves pure stochastic Petri nets' % names[ind],
                       error_id='LINE:unsupported:Structure')
    NP = len(places)
    PL = NP * R

    def lvl(pp, k):
        return pp * R + k

    pre_c, post_c, inh_c = [], [], []
    rate, imm, srv, tname, tnode, tmode = [], [], [], [], [], []

    # ---- modes of the transitions
    for ind in transitions:
        par = sn.nodeparam[ind] if sn.nodeparam is not None else None
        nmodes = int(_param(par, 'nmodes', 0) or 0)
        timing = _param(par, 'timingstrategies', None) or []
        fdep = _param(par, 'firingdep', None) or []
        fproc = _param(par, 'firingproc', None) or []
        fweight = _param(par, 'fireweight', None)
        enabling = _param(par, 'enabling', None) or []
        inhibiting = _param(par, 'inhibiting', None) or []
        firing = _param(par, 'firing', None) or []
        modenames = _param(par, 'modenames', None) or []
        nserv = np.asarray(_param(par, 'nmodeservers', np.ones(nmodes)), dtype=float).ravel()
        for m in range(nmodes):
            if m < len(fdep) and fdep[m] is not None:
                line_error(_CALLER, 'mode %d of transition %s has a marking-dependent firing rate, '
                           'which the ispn method does not support' % (m + 1, names[ind]),
                           error_id='LINE:unsupported:Structure')
            isimm = m < len(timing) and _name(timing[m]) == 'IMMEDIATE'
            if isimm:
                w = 1.0
                if fweight is not None and np.size(fweight) > m:
                    w = float(np.asarray(fweight, dtype=float).ravel()[m])
                r = w
            else:
                proc = fproc[m] if m < len(fproc) else None
                ok = proc is not None and len(proc) >= 2 and proc[0] is not None \
                    and np.atleast_2d(np.asarray(proc[0], dtype=float)).shape[0] == 1
                if not ok:
                    line_error(_CALLER, 'mode %d of transition %s has a non-exponential firing time; '
                               'the ispn method needs exponential or immediate transitions'
                               % (m + 1, names[ind]), error_id='LINE:unsupported:NonExponential')
                r = float(np.atleast_2d(np.asarray(proc[1], dtype=float))[0, 0])
            en = np.asarray(enabling[m], dtype=float).reshape(nnodes, R)
            ih = np.asarray(inhibiting[m], dtype=float).reshape(nnodes, R) \
                if m < len(inhibiting) and inhibiting[m] is not None else np.full((nnodes, R), np.inf)
            fi = np.asarray(firing[m], dtype=float).reshape(nnodes, R)
            a = np.zeros(PL)
            b = np.zeros(PL)
            h = np.full(PL, np.inf)
            for pp in range(NP):
                for k in range(R):
                    a[lvl(pp, k)] = max(0.0, en[places[pp], k])
                    b[lvl(pp, k)] = max(0.0, fi[places[pp], k])
                    h[lvl(pp, k)] = ih[places[pp], k]
            h[h <= 0] = np.inf          # a zero threshold is the "no arc" filler of older models
            ns = float(nserv[m]) if m < nserv.size else 1.0
            if ns >= 1e9:
                ns = np.inf             # GlobalConstants.MaxInt stands for infinite servers
            pre_c.append(a); post_c.append(b); inh_c.append(h)
            rate.append(r); imm.append(isimm); srv.append(ns)
            mn = modenames[m] if m < len(modenames) and modenames[m] else 'm%d' % (m + 1)
            tname.append('%s.%s' % (names[ind], mn)); tnode.append(ind); tmode.append(m)
    nmodes_tot = len(rate)

    # ---- arrivals from Sources, as transitions with no input place
    lam = np.zeros(R)
    srcst = np.full(R, -1, dtype=int)
    rtn = np.asarray(sn.rtnodes, dtype=float) if getattr(sn, 'rtnodes', None) is not None else None
    rates = np.asarray(sn.rates, dtype=float)
    n2s = np.asarray(sn.nodeToStation).ravel().astype(int)
    for ind in np.nonzero(nodetype == int(NodeType.SOURCE))[0]:
        ist = int(n2s[ind])
        for k in range(R):
            lk = rates[ist, k]
            if np.isnan(lk) or lk <= 0:
                continue
            if not _is_exp(sn.procid[ist][k] if not isinstance(sn.procid, np.ndarray) else sn.procid[ist, k]):
                line_error(_CALLER, 'class %s arrives at the Source with a non-exponential process; '
                           'the ispn method needs Poisson arrivals' % cnames[k],
                           error_id='LINE:unsupported:NonExponential')
            lam[k] += lk
            srcst[k] = ist
            for jnd in range(nnodes):
                for r in range(R):
                    pr = rtn[ind * R + k, jnd * R + r] if rtn is not None else 0.0
                    if pr <= 0:
                        continue
                    if jnd not in places:
                        line_error(_CALLER, 'the Source routes class %s to %s, which is not a Place'
                                   % (cnames[k], names[jnd]), error_id='LINE:unsupported:Structure')
                    b = np.zeros(PL)
                    b[lvl(places.index(jnd), r)] = 1.0
                    pre_c.append(np.zeros(PL)); post_c.append(b); inh_c.append(np.full(PL, np.inf))
                    rate.append(lk * pr); imm.append(False); srv.append(1.0)
                    tname.append('%s.%s' % (names[ind], cnames[k])); tnode.append(int(ind)); tmode.append(-1)

    pre = np.column_stack(pre_c) if pre_c else np.zeros((PL, 0))
    post = np.column_stack(post_c) if post_c else np.zeros((PL, 0))
    inh = np.column_stack(inh_c) if inh_c else np.zeros((PL, 0))

    # ---- initial marking
    m0 = np.zeros(PL)
    anyset = False
    n2sf = np.asarray(sn.nodeToStateful).ravel().astype(int)
    state = getattr(sn, 'state', None)
    for pp in range(NP):
        isf = int(n2sf[places[pp]])
        if state is not None and 0 <= isf < len(state) and state[isf] is not None and np.size(state[isf]) > 0:
            st = np.atleast_2d(np.asarray(state[isf], dtype=float))[0, :]
            if st.size >= R:
                m0[lvl(pp, 0):lvl(pp, 0) + R] = st[-R:]
                anyset = anyset or bool(np.any(st != 0))
    if not anyset:
        njobs = np.asarray(sn.njobs, dtype=float).ravel()
        refstat = np.asarray(sn.refstat).ravel().astype(int)
        s2n = np.asarray(sn.stationToNode).ravel().astype(int)
        for k in range(R):
            if np.isfinite(njobs[k]) and njobs[k] > 0:
                nd = int(s2n[refstat[k]])
                if nd in places:
                    m0[lvl(places.index(nd), k)] = njobs[k]

    # ---- level names and the unbounded level
    lname = []
    for pp in range(NP):
        for k in range(R):
            lname.append(names[places[pp]] if R == 1 else '%s.%s' % (names[places[pp]], cnames[k]))
    cfg = _config(options)
    want = cfg.get('ispn_place')
    if want:
        p0 = lname.index(want) if want in lname else None
        if p0 is None and R > 1 and want in [names[i] for i in places]:
            pp = [names[i] for i in places].index(want)
            blk = slice(lvl(pp, 0), lvl(pp, 0) + R)
            used = np.nonzero(np.any((pre[blk, :] != 0) | (post[blk, :] != 0), axis=1))[0]
            if used.size == 1:
                p0 = lvl(pp, int(used[0]))
        if p0 is None:
            line_error(_CALLER, "options.config.ispn_place = '%s' names no place level; the levels "
                       "are %s" % (want, ', '.join(lname)), error_id='LINE:input:Argument')
    else:
        covered = spn_ispn_covered(post - pre)
        used = np.any((pre != 0) | (post != 0), axis=1) | (m0 > 0)
        cand = np.nonzero(~covered & used)[0]
        if cand.size == 0:
            line_error(_CALLER, 'every place is covered by a non-negative S-invariant, so the net is '
                       'bounded and has a finite state space; solve it with SolverCTMC',
                       error_id='LINE:unsupported:Structure')
        elif cand.size > 1:
            line_error(_CALLER, 'the iSPN needs exactly one unbounded place, but %d places are not '
                       'covered by an S-invariant (%s); name the unbounded one with '
                       'options.config.ispn_place' % (cand.size, ', '.join(lname[i] for i in cand)),
                       error_id='LINE:unsupported:Structure')
        p0 = int(cand[0])

    # ---- solve
    iopt = {}
    if cfg.get('ispn_maxlevel') is not None:
        iopt['maxlevel'] = cfg['ispn_maxlevel']
    res = spn_ispn(pre, post, inh, np.asarray(rate, dtype=float), np.asarray(imm, dtype=bool),
                   np.asarray(srv, dtype=float), m0, p0, iopt)

    # ---- pack the analyzer contract
    M = int(sn.nstations)
    QN = np.zeros((M, R)); UN = np.zeros((M, R)); RN = np.zeros((M, R)); TN = np.zeros((M, R))
    tput = np.asarray(res['tput'], dtype=float).ravel()
    mm = np.asarray(res['meanmarking'], dtype=float).ravel()
    for pp in range(NP):
        ist = int(n2s[places[pp]])
        for k in range(R):
            l = lvl(pp, k)
            QN[ist, k] = mm[l]
            UN[ist, k] = QN[ist, k]
            TN[ist, k] = float(tput[:nmodes_tot] @ pre[l, :nmodes_tot])
            if TN[ist, k] > 0:
                RN[ist, k] = QN[ist, k] / TN[ist, k]
    XN = np.zeros((1, R)); CN = np.zeros((1, R))
    refstat = np.asarray(sn.refstat).ravel().astype(int)
    for k in range(R):
        if srcst[k] >= 0:
            TN[srcst[k], k] = lam[k]
            XN[0, k] = lam[k]
        elif 0 <= refstat[k] < M:
            XN[0, k] = TN[refstat[k], k]
        if XN[0, k] > 0:
            CN[0, k] = QN[:, k].sum() / XN[0, k]
    info = {'res': res, 'pre': pre, 'post': post, 'inh': inh, 'rate': np.asarray(rate),
            'imm': np.asarray(imm), 'srv': np.asarray(srv), 'm0': m0, 'p0': p0,
            'levelname': lname, 'transitionname': tname, 'transitionnode': tnode,
            'transitionmode': tmode}
    return QN, UN, RN, TN, CN, XN, 1, info
