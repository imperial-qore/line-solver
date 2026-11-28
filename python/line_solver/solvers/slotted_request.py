"""The one reading of the discrete-time switch shared by NC, MAM and LDES.

MATLAB twin: matlab/src/solvers/line_slotted_request.m
"""

import math

from ..api.io.errors import LineInputError

__all__ = ['slotted_request']

_UNSET = object()


def _config_get(options, *names):
    """Return the first of ``names`` found in options.config, then on options."""
    if options is None:
        return _UNSET
    cfg = options.get('config') if isinstance(options, dict) else getattr(options, 'config', None)
    for holder in (cfg, options):
        if holder is None:
            continue
        for name in names:
            if isinstance(holder, dict):
                if name in holder and holder[name] is not None:
                    return holder[name]
            else:
                value = getattr(holder, name, None)
                if value is not None:
                    return value
    return _UNSET


def slotted_request(options):
    """Resolve the caller's time-scale request.

    Returns ``(mode, slot_length)``. ``mode`` is ``'discrete'`` when
    ``config['slotted']`` is true or ``config['timescale']`` is ``'discrete'``,
    ``'continuous'`` when the timescale is ``'continuous'``, and ``'auto'``
    otherwise; asking for slotted together with a continuous timescale is an
    error. What ``'auto'`` means is the solver's business: MAM infers the time
    scale from the laws (``sn_is_discrete_time``), NC and LDES read it as
    continuous.

    ``slot_length`` is ``config['slotlength']`` (alias ``slot_length``, default
    1), the lattice unit d in model time units. Every interarrival and service
    sample must be a positive multiple of d; a law keeps its meaning whatever d
    is.
    """
    timescale = _config_get(options, 'timescale')
    timescale = 'auto' if timescale is _UNSET else str(timescale).lower()
    slotted = _config_get(options, 'slotted')
    slotted = False if slotted is _UNSET else bool(slotted)
    d = _config_get(options, 'slotlength', 'slot_length')
    d = 1.0 if d is _UNSET else d

    if timescale not in ('auto', 'discrete', 'continuous'):
        raise LineInputError("options.config.timescale must be 'auto', 'discrete' or 'continuous'.",
                             error_id='LINE:input:Option')
    try:
        d = float(d)
    except (TypeError, ValueError):
        d = float('nan')
    if not math.isfinite(d) or d <= 0:
        raise LineInputError('options.config.slotlength must be a positive finite scalar.',
                             error_id='LINE:input:Option')
    if slotted and timescale == 'continuous':
        raise LineInputError("options.config.slotted=true asks for a discrete time scale but "
                             "options.config.timescale='continuous' asks for a continuous one.",
                             error_id='LINE:input:Option')
    return ('discrete' if slotted else timescale), d
