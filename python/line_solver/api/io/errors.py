"""
The cross-codebase error vocabulary: ``LINE:<category>:<kind>``.

Every deliberate LINE failure carries one identifier, the same string as the
MATLAB error identifier, the Java ``LineException.getIdentifier()`` and the C++
``line::Error::id()``, so tests, SolverAUTO and the parity harness can ask WHY a
solver failed instead of matching message text. Categories and kinds are listed
in ``_kb/17-error-vocabulary.md``.

``LINE:Error`` is the legacy id of a diagnostic not yet classified; it is not a
category.

Port from:
    - matlab/src/io/line_error.m
    - jar/src/main/java/jline/io/ErrorId.java
"""

import re
from typing import Optional, Tuple

UNSUPPORTED = 'unsupported'
NUMERICAL = 'numerical'
INPUT = 'input'
EXTERNAL = 'external'
INTERNAL = 'internal'
CATEGORIES = (UNSUPPORTED, NUMERICAL, INPUT, EXTERNAL, INTERNAL)

UNCLASSIFIED = 'LINE:Error'
BAD_ERROR_ID = 'LINE:internal:BadErrorId'

_KIND = re.compile(r'[A-Za-z][A-Za-z0-9_]*\Z')
_FULL = re.compile(r'LINE:(unsupported|numerical|input|external|internal):([A-Za-z][A-Za-z0-9_]*)\Z')


def error_id(category: str, kind: str) -> str:
    """``LINE:<category>:<kind>``, or ``LINE:internal:BadErrorId`` when malformed."""
    if category not in CATEGORIES or not isinstance(kind, str) or not _KIND.match(kind):
        return BAD_ERROR_ID
    return 'LINE:%s:%s' % (category, kind)


def parse_error_id(ident: str) -> Tuple[Optional[str], Optional[str]]:
    """(category, kind) of an id; (None, None) for ``LINE:Error``.

    Anything outside the grammar parses as ``('internal', 'BadErrorId')``.
    """
    if ident == UNCLASSIFIED:
        return None, None
    m = _FULL.match(ident) if isinstance(ident, str) else None
    if m is None:
        return INTERNAL, 'BadErrorId'
    return m.group(1), m.group(2)


def normalize_error_id(ident: Optional[str]) -> str:
    """The id itself when valid, ``LINE:Error`` for None, ``BadErrorId`` otherwise."""
    if ident is None:
        return UNCLASSIFIED
    category, kind = parse_error_id(ident)
    return UNCLASSIFIED if category is None else 'LINE:%s:%s' % (category, kind)


class LineError(RuntimeError):
    """The exception every deliberate LINE diagnostic raises.

    A refusal such as "finite station capacity at station 'Queue2' is not
    supported by SolverNC" is a policy decision LINE made on purpose, not a
    crash, and its message says everything the caller needs. Giving it a type
    of its own lets that be caught (``except LineError``) and reported without
    being confused with an arbitrary ``RuntimeError`` raised by numpy, scipy or
    a bug in a solver.

    It subclasses ``RuntimeError``, which is what these sites raised before, so
    existing ``except RuntimeError`` handlers are unaffected.

    It carries ``identifier``, an id of the error vocabulary; one subclass per
    category lets a caller catch by category. A subclass built without an id
    gets ``LINE:<category>:<default_kind>``, ``Unspecified`` unless a narrower
    subclass (e.g. ``SjnStarvationError``) names its kind.

    Unlike the MATLAB twin (``matlab/src/io/line_error.m``, which throws with an
    EMPTY stack so the console prints the message alone) this keeps a traceback:
    pdb, IDEs and Jupyter all navigate by it, and a Python user expects one.
    ``NetworkSolver._ensureAvgResults`` trims analyzer frames for unsupported
    requests and preserves explicit exception causes.
    """

    category: Optional[str] = None
    default_kind: str = 'Unspecified'

    def __init__(self, *args, error_id: Optional[str] = None):
        super().__init__(*args)
        if error_id is None and self.category is not None:
            error_id = 'LINE:%s:%s' % (self.category, self.default_kind)
        self.identifier = normalize_error_id(error_id)
        if self.category is not None and parse_error_id(self.identifier)[0] != self.category:
            raise LineInternalError(
                f"{type(self).__name__} cannot carry error identifier {error_id!r}",
                error_id=BAD_ERROR_ID,
            )

    @property
    def kind(self) -> Optional[str]:
        return parse_error_id(self.identifier)[1]


class LineUnsupportedError(LineError, NotImplementedError):
    """A refusal: the solver, method or analysis does not cover the model or request."""
    category = UNSUPPORTED


class LineNumericalError(LineError, ArithmeticError):
    """The computation ran and cannot produce a trustworthy answer."""
    category = NUMERICAL


class LineUnsupportedValueError(LineUnsupportedError, ValueError):
    """A refusal raised where the site raised ``ValueError`` before the vocabulary.

    The category and id are ``LineUnsupportedError``'s; the extra base keeps the
    contract those sites had, so an ``except ValueError`` caller (and a test that
    asserts one) is unaffected, which is the rule ``LineError`` states for
    ``RuntimeError``. A NEW refusal raises ``LineUnsupportedError``.
    """


class LineNumericalValueError(LineNumericalError, ValueError):
    """A numerical failure raised where the site raised ``ValueError`` before.

    Same reasoning as ``LineUnsupportedValueError``.
    """


class LineInputError(LineError, ValueError):
    """The model, argument, option or file is malformed or inconsistent."""
    category = INPUT


class LineExternalError(LineError):
    """A tool, binary, service or bridge LINE depends on is missing or failed."""
    category = EXTERNAL


class LineInternalError(LineError):
    """An invariant LINE itself should guarantee was violated: a bug."""
    category = INTERNAL


_BY_CATEGORY = {
    UNSUPPORTED: LineUnsupportedError,
    NUMERICAL: LineNumericalError,
    INPUT: LineInputError,
    EXTERNAL: LineExternalError,
    INTERNAL: LineInternalError,
}


def make_line_error(message: str, error_id: Optional[str] = None) -> LineError:
    """The ``LineError`` subclass matching the id's category, carrying that id."""
    ident = normalize_error_id(error_id)
    category = parse_error_id(ident)[0]
    cls = _BY_CATEGORY.get(category, LineError)
    return cls(message, error_id=ident)


def error_id_of(exc: BaseException) -> str:
    """The vocabulary id of any exception: its own for a LineError, ``LINE:Error`` otherwise."""
    return getattr(exc, 'identifier', UNCLASSIFIED) if isinstance(exc, LineError) else UNCLASSIFIED


def is_error_category(exc: BaseException, category: str) -> bool:
    """True when ``exc`` is a LINE failure of the given category."""
    return parse_error_id(error_id_of(exc))[0] == category
