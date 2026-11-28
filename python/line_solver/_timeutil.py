"""Wall-clock time budget (``options.timeout``) shared by every native solver.

The budget lives on ONE per-context deadline stack (a ``contextvars`` variable,
so each thread and each asyncio task has its own), not on the options object,
so that a nested or composite solve draws on its caller's budget instead of
restarting it. Port of the MATLAB ``lineTimeout*`` helpers
(``matlab/src/io/lineTimeoutArm.m`` and siblings) and of the JAR
``jline.util.LineTimeout``.

- ``arm(budget)`` returns a context manager. A finite positive budget pushes a
  frame whose absolute deadline is the EARLIER of ``now + budget`` and the
  enclosing frame's deadline, so an inner solve can tighten the budget but
  never extend it. An infinite budget inside an armed frame pushes a frame
  with the enclosing deadline (same clock, its own latch); an infinite budget
  with nothing armed pushes nothing, and there is no budget at all.
- ``exceeded()`` is the cooperative checkpoint: True once the innermost
  deadline has passed, and it marks that frame TRIPPED.
- ``tripped()`` says whether a checkpoint of the innermost frame fired. This,
  and NOT a comparison of the elapsed time with the budget, decides whether a
  result is interim: a run that finished its loop and then overran while
  post-processing is complete. A tripped frame trips its parent when it pops.
- ``trip()`` marks the frame tripped without the clock, for a subprocess engine
  (LDES) that was handed ``remaining()`` and reports it stopped on it.
- ``remaining()`` is what is left (``inf`` when nothing is armed), to hand an
  external tool what is LEFT of the caller's budget.

The clock is ``time.monotonic``, so a wall-clock adjustment cannot fire or
defer a budget. A new thread starts with an empty stack; a solver that fans
work out to threads or processes passes ``remaining()`` to each worker, which
arms its own frame, and ORs the workers' flags.
"""

import contextvars
import math
import time

_STACK = contextvars.ContextVar('line_timeout_stack', default=())

#: Stride at which tight loops consult the clock (MATLAB and Python use 1024).
STRIDE = 1024

#: Error id raised where no valid partial result exists.
TIMEOUT_ID = 'LINE:numerical:Timeout'


class _Frame(object):
    __slots__ = ('deadline', 'budget', 'tripped')

    def __init__(self, deadline, budget):
        self.deadline = deadline
        self.budget = budget
        self.tripped = False


def _budget_of(budget):
    """The budget as a positive float, or None when it is not a budget."""
    if budget is None:
        return None
    try:
        b = float(budget)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(b) or b <= 0:
        return None
    return b


def budget_of(options):
    """``options.timeout`` (attribute or dict key) as a float, ``inf`` when absent."""
    if options is None:
        return float('inf')
    if isinstance(options, dict):
        t = options.get('timeout', None)
    else:
        t = getattr(options, 'timeout', None)
    b = _budget_of(t)
    return float('inf') if b is None else b


class TimeoutScope(object):
    """Context manager returned by :func:`arm`; pops its frame on exit.

    ``tripped`` reads the frame this scope pushed (False when it pushed none)
    and stays readable after the ``with`` block.
    """

    __slots__ = ('_budget', '_frame', '_token')

    def __init__(self, budget):
        self._budget = budget
        self._frame = None
        self._token = None

    def __enter__(self):
        own = _budget_of(self._budget)
        stack = _STACK.get()
        if own is None and not stack:
            return self
        now = time.monotonic()
        deadline = now + own if own is not None else float('inf')
        if stack:
            deadline = min(deadline, stack[-1].deadline)
        frame = _Frame(deadline, own if own is not None else stack[-1].budget)
        self._frame = frame
        self._token = _STACK.set(stack + (frame,))
        return self

    def __exit__(self, exc_type, exc, tb):
        if self._frame is None:
            return False
        try:
            _STACK.reset(self._token)
        except ValueError:
            # popped in a different context: drop this frame by identity
            stack = _STACK.get()
            _STACK.set(tuple(f for f in stack if f is not self._frame))
        stack = _STACK.get()
        if self._frame.tripped and stack:
            stack[-1].tripped = True
        return False

    @property
    def armed(self):
        return self._frame is not None

    @property
    def budget(self):
        """The budget the frame runs on (an outer one when this scope added none); ``inf`` unarmed."""
        return self._frame.budget if self._frame is not None else float('inf')

    @property
    def tripped(self):
        return self._frame is not None and self._frame.tripped


def arm(budget):
    """Arm a wall-clock budget of ``budget`` seconds for the enclosed block.

    ``budget`` may also be an options object or dict carrying ``timeout``.
    Use as ``with arm(options.timeout) as scope: ...``.
    """
    if budget is not None and not isinstance(budget, (int, float)):
        try:
            budget = float(budget)
        except (TypeError, ValueError):
            budget = budget_of(budget)
    return TimeoutScope(budget)


def is_armed():
    """True when some budget is armed in this context."""
    return bool(_STACK.get())


def remaining():
    """Seconds left on the innermost budget, floored at 0; ``inf`` when none is armed."""
    stack = _STACK.get()
    if not stack:
        return float('inf')
    return max(0.0, stack[-1].deadline - time.monotonic())


def exceeded():
    """Cooperative checkpoint: True when the innermost budget has run out (marks it tripped)."""
    stack = _STACK.get()
    if not stack:
        return False
    top = stack[-1]
    if top.tripped:
        return True
    if time.monotonic() > top.deadline:
        top.tripped = True
        return True
    return False


def tripped():
    """True when a checkpoint of the innermost armed budget fired."""
    stack = _STACK.get()
    return bool(stack) and stack[-1].tripped


def trip():
    """Mark the innermost armed budget tripped without the clock; no-op when none is armed."""
    stack = _STACK.get()
    if stack:
        stack[-1].tripped = True


class Ticker(object):
    """Amortised checkpoint: ``ticker()`` consults the clock once every ``stride`` calls."""

    __slots__ = ('_n', '_stride', 'fired')

    def __init__(self, stride=STRIDE):
        self._n = 0
        self._stride = int(stride)
        self.fired = False

    def __call__(self):
        if self.fired:
            return True
        self._n += 1
        if self._n % self._stride:
            return False
        if exceeded():
            self.fired = True
        return self.fired


def raise_timeout(message):
    """Raise ``LINE:numerical:Timeout``: the budget ran out with no valid partial result."""
    from line_solver.api.io.errors import LineNumericalError
    trip()
    raise LineNumericalError(message, error_id=TIMEOUT_ID)


def is_timeout_error(exc):
    """True when ``exc`` is a LINE error carrying ``LINE:numerical:Timeout``."""
    return getattr(exc, 'identifier', None) == TIMEOUT_ID


def kill_bound(grace=30.0):
    """Hard bound for a subprocess: ``remaining() + grace`` seconds, or None when no budget is armed.

    None means wait indefinitely: with no budget there is no deadline at all.
    """
    r = remaining()
    if not math.isfinite(r):
        return None
    return r + float(grace)


def maxtime_seconds():
    """``ceil(remaining())`` whole seconds (at least 1), or None when no budget is armed."""
    r = remaining()
    if not math.isfinite(r):
        return None
    return max(1, int(math.ceil(r)))
