"""
afterEvent handler for Join stations on FJ-augmented structs.

Port of matlab/src/lang/+State/afterEventJoin.m.
"""

import numpy as np
from ...constants import EventType, GlobalConstants


def after_event_join(sn, ind, inspace, event, job_class, is_simulation=False):
    """
    Handle afterEvent logic for Join stations on FJ-augmented structs
    (see ModelAdapter.fjtag). The join state is a plain per-class count
    vector [n_1..n_R] of buffered jobs: auxiliary-class entries count the
    sibling tasks waiting for synchronization.

    ARV (passive): buffer the arriving job/sibling.
    DEP in an original class r (active, immediate): enabled when a plain
    class-r job is buffered, or when some tag t has the full required
    sibling multiset present (all B branches, identity matching by tag).
    The firing consumes the siblings of the LOWEST complete tag and lets
    one class-r job depart.

    Returns (outspace, outrate, outprob).
    """
    R = int(sn.nclasses)
    inspace = np.atleast_2d(np.array(inspace, dtype=float))
    n = inspace[:, -R:].copy()  # per-class counts (rows x R)
    debt = inspace[:, :-R].copy()  # quorum stragglers per fired tag (see ModelAdapter.fjtag)

    outspace = None
    outrate = None
    outprob = np.ones((1, 1))
    fjp0 = None
    if sn.nodeparam is not None and ind in sn.nodeparam and isinstance(sn.nodeparam[ind], dict):
        fjp0 = sn.nodeparam[ind].get('fj', None)

    if event == EventType.ARV:
        # a straggler of a tag whose quorum already fired is discarded here
        slot = _debt_slot(fjp0, job_class)
        for row in range(n.shape[0]):
            if slot is not None and slot < debt.shape[1] and debt[row, slot] > 0:
                debt[row, slot] -= 1
            else:
                n[row, job_class] += 1
        outspace = np.hstack([debt, n]) if debt.shape[1] else n
        outrate = -1.0 * np.ones((outspace.shape[0], 1))  # passive, rate unspecified
        outprob = np.ones((outspace.shape[0], 1))
    elif event == EventType.DEP:
        fjp = None
        if sn.nodeparam is not None and ind in sn.nodeparam and isinstance(sn.nodeparam[ind], dict):
            fjp = sn.nodeparam[ind].get('fj', None)

        # auxiliary sibling classes never depart individually: they are
        # consumed only by the original-class join firing below
        isaux = False
        if fjp is not None:
            for rr in np.asarray(fjp['origclasses']).ravel():
                auxm = fjp['auxmatrix'][int(rr)]
                if auxm is not None and np.any(np.asarray(auxm) == job_class):
                    isaux = True
                    break
        if isaux:
            return None, None, np.ones((1, 1))

        rows_out = []
        for row in range(n.shape[0]):
            nrow = n[row, :].copy()
            drow = debt[row, :].copy()
            if nrow[job_class] > 0:
                # plain (non-forked) job buffered in the departing class
                nrow[job_class] = nrow[job_class] - 1
                rows_out.append(np.concatenate([drow, nrow]))
            elif fjp is not None and job_class < len(fjp['auxmatrix']) and fjp['auxmatrix'][job_class] is not None:
                auxm = np.asarray(fjp['auxmatrix'][job_class])  # B x T
                req = np.asarray(fjp['required'][job_class]).ravel()  # B
                T = auxm.shape[1]
                quorum = fjp.get('quorum') or []
                kq = quorum[job_class] if job_class < len(quorum) else None
                tstar = -1
                for t in range(T):
                    sib = nrow[auxm[:, t].astype(int)]
                    if kq is None:
                        ok = np.all(sib >= req)
                    else:
                        # QUORUM: a fresh tag (no stragglers pending) holding k siblings
                        ok = np.sum(sib) >= kq and drow[int(fjp['debtoff'][job_class]) + t] == 0
                    if ok:
                        tstar = t  # lowest complete tag, canonical consumption
                        break
                if tstar >= 0:
                    if kq is None:
                        nrow[auxm[:, tstar].astype(int)] = nrow[auxm[:, tstar].astype(int)] - req
                    else:
                        # the quorum is consumed; the rest are stragglers still on the branches
                        held = float(np.sum(nrow[auxm[:, tstar].astype(int)]))
                        nrow[auxm[:, tstar].astype(int)] = 0
                        drow[int(fjp['debtoff'][job_class]) + tstar] = float(np.sum(req)) - held
                    rows_out.append(np.concatenate([drow, nrow]))
        if rows_out:
            outspace = np.array(rows_out, dtype=float)
            outrate = GlobalConstants.Immediate * np.ones((outspace.shape[0], 1))
            outprob = np.ones((outspace.shape[0], 1))
        else:
            outspace = None
            outrate = None
            outprob = np.ones((1, 1))

    if is_simulation and outspace is not None and outspace.shape[0] > 1:
        tot_rate = np.sum(outrate)
        cum_rate = np.cumsum(outrate) / tot_rate
        firing_ctr = int(np.sum(np.random.rand() > cum_rate.ravel()))
        firing_ctr = min(firing_ctr, outspace.shape[0] - 1)
        outspace = outspace[firing_ctr:firing_ctr + 1, :]
        outrate = np.array([[tot_rate]])
        outprob = outprob[firing_ctr:firing_ctr + 1, :]

    return outspace, outrate, outprob


def _debt_slot(fjp, aux_class):
    """Column of the debt prefix that counts the stragglers of ``aux_class``'s tag, or None."""
    if fjp is None or not fjp.get('debtwidth'):
        return None
    for r in np.asarray(fjp['origclasses']).ravel():
        r = int(r)
        quorum = fjp.get('quorum') or []
        if r >= len(quorum) or quorum[r] is None:
            continue
        auxm = np.asarray(fjp['auxmatrix'][r])
        hit = np.argwhere(auxm == aux_class)
        if hit.size:
            return int(fjp['debtoff'][r]) + int(hit[0, 1])
    return None
