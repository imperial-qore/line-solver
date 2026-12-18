"""
LST of the class-1 renewal law of a station.

Port of MATLAB matlab/src/api/sn/sn_renewal_lst.m.
"""

import numpy as np


def sn_renewal_lst(sn, ist):
    """LST of the class-1 renewal law of station ``ist`` (0-based), or None.

    For a Markovian process whose (D0, D1) has rank(D1) <= 1 (a renewal PH
    law) returns LA(s) = pie (sI - D0)^{-1} D1 1 with pie = map_pie(D0, D1).
    A Markovian process with rank(D1) > 1 (a correlated MAP) is not renewal
    and gives None. For a non-Markovian law the LST callable stored in
    ``sn.lst[ist][0]`` is returned when present, else None.

    Args:
        sn: NetworkStruct
        ist: station index (0-based)

    Returns:
        callable s -> LA(s), or None
    """
    from ...constants import ProcessType
    from .proc_form import proc_to_map
    from ..mam.map_analysis import map_pie

    procid = getattr(sn, 'procid', None)
    pid = None
    if procid is not None:
        try:
            pid = procid[ist, 0]
        except (IndexError, TypeError, KeyError):
            try:
                pid = procid[ist][0]
            except (IndexError, TypeError, KeyError):
                pid = None
    if pid is not None and ProcessType.isMarkovian(pid):
        proc = getattr(sn, 'proc', None)
        try:
            entry = proc[ist][0]
        except (IndexError, TypeError, KeyError):
            return None
        D0, D1 = proc_to_map(entry)
        if D0 is None:
            return None
        D0 = np.asarray(D0, dtype=float)
        D1 = np.asarray(D1, dtype=float)
        if (D0.ndim == 2 and D0.shape[0] == D0.shape[1] and D0.shape == D1.shape
                and np.linalg.matrix_rank(D1) <= 1):
            # map_pie is pi*D1/(pi*D1*e); with D1 = u*v' (rank one) that is
            # v/sum(v) whenever pi*u > 0, which a nonnegative D1 guarantees on
            # the recurrent states. Skipping the CTMC solve matters: this runs
            # on every SolverMVA listValidMethods/analyze of an LN layer.
            rs = D1.sum(axis=1)
            if np.all(D1 >= 0) and rs.max() > 0:
                v = D1[int(np.argmax(rs))]
                pie = v / v.sum()
            else:
                pie = np.asarray(map_pie(D0, D1), dtype=float).flatten()
            e1 = D1 @ np.ones(D1.shape[0])
            n = D0.shape[0]
            I = np.eye(n)
            return lambda s: float(np.real(pie @ np.linalg.solve(s * I - D0, e1)))
        return None
    lst_all = getattr(sn, 'lst', None)
    try:
        h = lst_all[ist][0]
    except (IndexError, TypeError, KeyError):
        return None
    if callable(h):
        return lambda s: h(s)
    return None
