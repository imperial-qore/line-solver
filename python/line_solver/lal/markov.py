"""Markovian admission check for LAL compositions.

LAL captures the MARKOVIAN models LINE can declare, and nothing else. Every law
that reaches a composition, declared by hand or carried by an embedded LINE
object, is classified here, and anything outside the accepted set is refused
with ``LINE:unsupported:NonMarkovian`` rather than fitted.

The accepted set is EXPLICIT and deliberately narrower than
``ProcessType.isMarkovian``, which also admits ME and RAP (matrix-exponential
laws with no CTMC representation in general), DMAP (discrete time) and the
time-inhomogeneous marked schedules MMAPt, MPHt and BMMAPt.

Classification reads the DECLARED distribution object, never ``sn.proc``:
``sn.proc`` stores an Erlang mean-fit of Gamma, Weibull, Lognormal, Pareto and
Uniform, which a matrix-based test would wrongly pass.
"""
from __future__ import annotations

from ..api.io.errors import LineUnsupportedError
from ..distributions import base as _dbase
from ..distributions import continuous as _cont
from ..distributions import markovian as _mkv
from ..distributions.discrete import Replayer as _Replayer

ERROR_ID = 'LINE:unsupported:NonMarkovian'

# Order matters only for documentation: the refused subclasses of Markovian
# (ME, CME, RAP, DMAP, MMDP) are tested before the accepted ones.
_REFUSED_MARKOVIAN_SUBCLASSES = (_mkv.ME, _mkv.RAP, _mkv.DMAP, _mkv.MMDP)
_ACCEPTED_TIMED = (
    _cont.Exp, _cont.Erlang, _cont.HyperExp,
    _mkv.PH,            # with APH, Coxian, Cox2
    _mkv.MAP,           # with MMPP, MMPP2
    _mkv.MarkedMAP,     # with MPH, BMAP
    _mkv.MarkedMMPP,
)


def law_name(dist) -> str:
    """Return a short readable name of a law for refusal messages."""
    return type(dist).__name__


def classify(dist) -> str:
    """Classify one law as ``'timed'``, ``'immediate'`` or ``'disabled'``.

    Raises ``LineUnsupportedError`` (``LINE:unsupported:NonMarkovian``) for
    any law outside the accepted set. ``Immediate`` is tested before ``Det``
    because it subclasses it.
    """
    if isinstance(dist, _cont.Immediate):
        return 'immediate'
    if isinstance(dist, _cont.Disabled):
        return 'disabled'
    if isinstance(dist, _REFUSED_MARKOVIAN_SUBCLASSES):
        raise _refusal(dist, None)
    if isinstance(dist, _ACCEPTED_TIMED):
        return 'timed'
    raise _refusal(dist, None)


def check_markovian(dist, where: str = '') -> str:
    """Classify ``dist`` and name ``where`` in the refusal when it is refused."""
    try:
        return classify(dist)
    except LineUnsupportedError:
        raise _refusal(dist, where) from None


def _refusal(dist, where):
    place = f' at {where}' if where else ''
    return LineUnsupportedError(
        f'LAL admits only Markovian specifications; {law_name(dist)}{place} is not Markovian '
        '(accepted: Exp, Erlang, HyperExp, PH, APH, Coxian, Cox2, MAP, MMPP, MMPP2, BMAP, '
        'MMAP, MarkedMMPP, MPH, Immediate, Disabled).', error_id=ERROR_ID)


def _is_distribution(value) -> bool:
    return isinstance(value, _dbase.Distribution)


def _walk(value, path, out, depth, seen):
    """Collect (path, distribution) pairs held in plain containers.

    Model objects (nodes, classes, networks) are not descended into: each is
    walked from its own entry so that back-references do not loop.
    """
    if depth > 5 or id(value) in seen:
        return
    if _is_distribution(value):
        out.append((path, value))
        return
    if isinstance(value, dict):
        seen.add(id(value))
        for key, item in value.items():
            label = getattr(key, 'name', None) or getattr(key, '_name', None) or str(key)
            _walk(item, f'{path}[{label}]', out, depth + 1, seen)
    elif isinstance(value, (list, tuple, set, frozenset)):
        seen.add(id(value))
        for i, item in enumerate(value):
            _walk(item, f'{path}[{i}]', out, depth + 1, seen)


def object_laws(obj, prefix: str):
    """Return every distribution an object holds in its attributes."""
    out, seen = [], set()
    for attr, value in vars(obj).items():
        _walk(value, f'{prefix}.{attr.lstrip("_")}', out, 0, seen)
    return out


def check_network(network, where: str | None = None) -> None:
    """Refuse a ``Network`` holding any non-Markovian specification.

    Walks every node and job class, so that service, arrival, setup, delay-off,
    patience, retrial, switchover, breakdown, heterogeneous-server and Petri-net
    mode laws are all covered without naming each attribute. Batch arrivals
    (a discrete batch-size law) and fluid Petri-net places are refused as well.
    """
    from ..lang.nodes import Cache, Fork
    label = where or getattr(network, 'name', None) or getattr(network, '_name', 'Network')
    for node in network.get_nodes():
        name = node.get_name() if hasattr(node, 'get_name') else getattr(node, 'name', '?')
        # a cache draws its item popularity, and a fork its tasks per link,
        # from discrete laws that are not holding times; a trace is refused
        count_laws = isinstance(node, (Cache, Fork))
        if getattr(node, '_fluid', False):
            raise LineUnsupportedError(
                f'LAL admits only Markovian specifications; place {name} of {label} is a fluid place.',
                error_id=ERROR_ID)
        if getattr(node, '_arrival_batch', None):
            raise LineUnsupportedError(
                f'LAL admits only Markovian specifications; source {name} of {label} declares batch '
                'arrivals with a discrete batch-size law (use a BMAP for Markovian batches).',
                error_id=ERROR_ID)
        for path, dist in object_laws(node, f'{label}.{name}'):
            if count_laws and isinstance(dist, _dbase.DiscreteDistribution) and not isinstance(dist, _Replayer):
                continue
            check_markovian(dist, path)
    for jobclass in network.get_classes():
        cname = jobclass.get_name() if hasattr(jobclass, 'get_name') else getattr(jobclass, 'name', '?')
        for path, dist in object_laws(jobclass, f'{label}.{cname}'):
            check_markovian(dist, path)


def check_layered(lqn) -> None:
    """Refuse a ``LayeredNetwork`` with a non-Markovian demand, think time or arrival."""
    from ..layered import ItemEntry
    label = getattr(lqn, 'name', None) or getattr(lqn, '_name', None) or 'LayeredNetwork'
    seen = set()
    for value in vars(lqn).values():
        items = value.values() if isinstance(value, dict) else value if isinstance(value, (list, tuple)) else ()
        for element in items:
            if id(element) in seen or not hasattr(element, '__dict__') or _is_distribution(element):
                continue
            seen.add(id(element))
            ename = getattr(element, 'name', None) or getattr(element, '_name', '?')
            # an ItemEntry draws the item a cache access reads from a discrete
            # popularity law, as a network Cache does (check_network): it is not
            # a holding time; a trace is still refused
            item_entry = isinstance(element, ItemEntry)
            for path, dist in object_laws(element, f'{label}.{ename}'):
                if (item_entry and path == f'{label}.{ename}.access_prob'
                        and isinstance(dist, _dbase.DiscreteDistribution) and not isinstance(dist, _Replayer)):
                    continue
                check_markovian(dist, path)


def check_environment(env) -> None:
    """Refuse an ``Environment`` with a non-Markovian holding law or stage model."""
    label = getattr(env, 'name', None) or 'Environment'
    for path, dist in object_laws(env, label):
        check_markovian(dist, path)
    for stage_model in env.getEnsemble():
        check_network(stage_model)
