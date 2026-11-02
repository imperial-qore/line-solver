"""
Patience (time-to-abandon) handles derived from a NetworkStruct.

Native Python twin of matlab/src/api/sn/sn_patience_handles.m. The abandonment
solvers need the patience law as FUNCTIONS -- a complementary cdf and a hazard
rate -- not as moments, because that is what the underlying theory consumes:
Whitt's engineering solution reads the hazard near the origin, and the fluid
models integrate the ccdf. LINE stores the law as a MAP/PH pair, from which both
are available in closed form.
"""

from typing import Any, Callable, Dict, Optional

import numpy as np


_REFUSAL = ('The patience of this class is %s, not a Markovian law (the patience must be a '
            'Markovian law: Exp, Erlang, HyperExp, Coxian, APH or PH).')


def sn_patience_refusal(sn, ist: Optional[int] = None, r: Optional[int] = None) -> str:
    """
    The by-name refusal of a reneging patience that is not a Markovian law at
    station ``ist``, class ``r`` (every pair when both are None), or '' when
    there is none.

    The analytical solvers read the patience through its (D0, D1) pair in
    ``sn.impatienceProc``, which the struct carries for a Markovian law only; a
    Det, Gamma, Lognormal, Pareto, Uniform or Weibull patience is REFUSED, never
    replaced by an exponential of the same mean. SolverMAM, SolverMVA and
    SolverFLD raise this sentence in the gate and in the run.

    See also:
        matlab/src/api/sn/sn_patience_refusal.m
    """
    from ...lang.base import ImpatienceType
    cls = getattr(sn, 'impatienceClass', None)
    if cls is None:
        return ''
    cls = np.asarray(cls)
    if cls.ndim != 2:
        return ''
    if ist is None or r is None:
        for i in range(cls.shape[0]):
            for k in range(cls.shape[1]):
                why = sn_patience_refusal(sn, i, k)
                if why:
                    return why
        return ''
    if ist >= cls.shape[0] or r >= cls.shape[1] or int(cls[ist, r]) != int(ImpatienceType.RENEGING):
        return ''
    proc = getattr(sn, 'patienceProc', None) or getattr(sn, 'impatienceProc', None)
    if proc is not None:
        try:
            if proc[ist][r] is not None:
                return ''
        except (IndexError, KeyError, TypeError):  # no process stored for this (station, class)
            pass
    dists = getattr(sn, 'impatienceDist', None)
    try:
        dist = dists[ist][r] if dists is not None else None
    except (IndexError, KeyError, TypeError):  # no law stored for this (station, class)
        dist = None
    if dist is None:
        return ''  # reneging declared with no law at all: nothing to name
    return _REFUSAL % type(dist).__name__


_EXP_REFUSAL = ('The patience of this class is %s, not an exponential law (the patience must be an '
                'exponential law: Exp).')


def sn_patience_exp_refusal(sn, ist: Optional[int] = None, r: Optional[int] = None) -> str:
    """
    The by-name refusal of a reneging patience that is not EXPONENTIAL at
    station ``ist``, class ``r`` (every pair when both are None), or '' when
    there is none.

    The stricter twin of :func:`sn_patience_refusal`, worded in the same shape,
    for the analyses that read the patience as one memoryless rate: SolverCTMC
    and SolverSSA, whose RENEGE event keeps no patience phase per waiting job,
    and SolverMVA method 'erlanga', the M/M/s/r+M chain ('mgisrgi' takes any
    Markovian patience). Callers append their own redirect.

    See also:
        matlab/src/api/sn/sn_patience_exp_refusal.m
    """
    from ...lang.base import ImpatienceType
    from ...constants import ProcessType
    cls = getattr(sn, 'impatienceClass', None)
    types = getattr(sn, 'impatienceType', None)
    if cls is None or types is None:
        return ''
    cls = np.asarray(cls)
    types = np.asarray(types)
    if cls.ndim != 2 or types.shape != cls.shape:
        return ''
    if ist is None or r is None:
        for i in range(cls.shape[0]):
            for k in range(cls.shape[1]):
                why = sn_patience_exp_refusal(sn, i, k)
                if why:
                    return why
        return ''
    if ist >= cls.shape[0] or r >= cls.shape[1] or int(cls[ist, r]) != int(ImpatienceType.RENEGING):
        return ''
    # ProcessType is an Enum here, an integer id in the struct: compare on the value
    if int(types[ist, r]) == int(ProcessType.EXP.value):
        return ''
    dists = getattr(sn, 'impatienceDist', None)
    try:
        dist = dists[ist][r] if dists is not None else None
    except (IndexError, KeyError, TypeError):  # no law stored for this (station, class)
        dist = None
    if dist is not None:
        name = type(dist).__name__
    else:
        try:
            name = ProcessType(int(types[ist, r])).name
        except ValueError:  # an id no ProcessType carries: name the raw id
            name = str(int(types[ist, r]))
    return _EXP_REFUSAL % name


def sn_patience_handles(sn, ist: int, r: int) -> Optional[Dict[str, Any]]:
    """
    Build ccdf, pdf and hazard handles for the patience law of station ``ist``,
    class ``r``.

    Args:
        sn: the NetworkStruct
        ist: station index
        r: class index

    Returns:
        Dict with ``ccdf``, ``pdf``, ``hazard`` (callables), ``mean``,
        ``isExponential`` and ``rate``; ``None`` when the station-class pair has
        no Markovian reneging patience (a non-Markovian one is named by
        sn_patience_refusal).

    See also:
        matlab/src/api/sn/sn_patience_handles.m
    """
    from ...lang.base import ImpatienceType
    from ...constants import ProcessType

    cls = getattr(sn, 'impatienceClass', None)
    if cls is None or int(np.asarray(cls)[ist, r]) != int(ImpatienceType.RENEGING):
        return None
    proc = getattr(sn, 'patienceProc', None) or getattr(sn, 'impatienceProc', None)
    pair = None
    if proc is not None:
        try:
            pair = proc[ist][r]
        except (IndexError, KeyError, TypeError):  # no process stored for this (station, class)
            pair = None
    rate = float(np.asarray(getattr(sn, 'impatienceMu', np.zeros((1, 1))))[ist, r])
    ptype = int(np.asarray(getattr(sn, 'impatienceType', np.zeros((1, 1), dtype=int)))[ist, r])
    # ProcessType is an Enum here, an integer id in the struct: compare on
    # the value, since the enum numbering differs from MATLAB's anyway.
    is_exp = (ptype == ProcessType.EXP.value)

    if pair is None:
        # No (D0, D1) pair: a non-Markovian law (Det, Gamma, ...), which is refused
        # by name (sn_patience_refusal), never replaced by an exponential of the
        # same mean as it was before 2026-10-22.
        return None

    from ..mam.map_analysis import map_cdf, map_pdf
    D0 = np.asarray(pair[0], dtype=float)
    D1 = np.asarray(pair[1], dtype=float)

    def ccdf(t, _D0=D0, _D1=D1):
        return float(1.0 - map_cdf(_D0, _D1, np.atleast_1d(np.asarray(t, dtype=float)))[0])

    def pdf(t, _D0=D0, _D1=D1):
        return float(map_pdf(_D0, _D1, np.atleast_1d(np.asarray(t, dtype=float)))[0])

    def hazard(t):
        # h = f/(1-F). Past the point where the ccdf underflows the hazard is
        # the asymptotic decay rate, and returning the last finite ratio is
        # better conditioned than dividing two zeros.
        c = ccdf(t)
        if c <= 1e-300:
            return rate if rate > 0 else 0.0
        return pdf(t) / c

    return {
        'ccdf': ccdf,
        'pdf': pdf,
        'hazard': hazard,
        'mean': (1.0 / rate) if rate > 0 else float('inf'),
        'isExponential': is_exp,
        'rate': rate,
    }
