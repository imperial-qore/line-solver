"""
Validation of ``options.config`` key names against ``doc/line-config.schema.json``.

The schema is read through the generated ``config_schema`` table. The contract is
the same in all four codebases (see _kb/12-interfaces-and-docs.md, "The
``options.config`` schema"): a key is checked against the TARGET codebase, the one
``options.lang`` runs, and

1. a name that is neither a key nor an alias raises ``LINE:input:ConfigUnknown`` with a
   did-you-mean;
2. a key the target reads from ``options.config`` is accepted;
3. a key the target reads only from a top-level option raises
   ``LINE:input:ConfigMisplaced`` naming that option;
4. a key the target does not implement is accepted at its default only, else
   ``LINE:unsupported:ConfigKey`` naming the codebases that implement it.

Names and placements are checked, and a value whose JSON type differs from the schema's raises
``LINE:input:ConfigInvalid``; the owning solver is never checked: SolverLN,
SolverAUTO, SolverENV and the transform driver hand their whole options down to
sub-solvers, so a per-solver check would refuse legitimate calls.
"""

import dataclasses
from typing import Any, Dict, Iterable, Optional, Tuple

import numpy as np

from ..api.io.errors import LineInputError, LineUnsupportedError
from .config_schema import ALIASES, CONFIG_KEYS

# The ids are the cross-codebase vocabulary (_kb/17-error-vocabulary.md), the same in all four codebases.
UNKNOWN = 'LINE:input:ConfigUnknown'
MISPLACED = 'LINE:input:ConfigMisplaced'
UNSUPPORTED = 'LINE:unsupported:ConfigKey'
INVALID = 'LINE:input:ConfigInvalid'

# Top-level options of the native solvers. A config key spelling one of them is a misplaced option, not an unknown
# key: config={'seed': 1} is answered with ConfigMisplaced naming seed=..., as the manual (4.3.5) says.
TOP_LEVEL_OPTIONS = frozenset((
    'cache', 'confint', 'cutoff', 'force', 'init_sol', 'iter_max', 'iter_tol', 'keep', 'lang', 'method',
    'samples', 'seed', 'timeout', 'timespan', 'tol', 'tranfilter', 'verbose'))


def _type_ok(value: Any, jtype: Optional[str]) -> bool:
    """Whether *value* has the JSON-schema type *jtype* (None: unchecked)."""
    if jtype is None or value is None:
        return True
    if jtype in ('integer', 'number', 'boolean') and isinstance(value, (list, tuple, np.ndarray)):
        return all(_type_ok(v, jtype) for v in np.asarray(value, dtype=object).ravel())
    if isinstance(value, np.generic):
        value = value.item()
    if jtype == 'string':
        return isinstance(value, str)
    if jtype == 'boolean':
        return isinstance(value, bool) or (isinstance(value, (int, float)) and value in (0, 1))
    if jtype == 'integer':
        if isinstance(value, bool):
            return False
        if isinstance(value, int):
            return True
        return isinstance(value, float) and (value.is_integer() or not np.isfinite(value))
    if jtype == 'number':
        return isinstance(value, (int, float)) and not isinstance(value, bool)
    return True

# The schema column of each target and the name a message gives it.
_TARGETS = {'python': 'python', 'java': 'java', 'cpp': 'cpp', 'matlab': 'matlab'}
_CODEBASE_NAMES = (('matlab', 'MATLAB'), ('java', 'Java'), ('python', 'Python'), ('cpp', 'C++'))


def _check_value(name, entry, value):
    """A string value of a key that lists its admissible values must be one of them (case-insensitively)."""
    values = entry.get('values') or ()
    if values and isinstance(value, str) and value and value.lower() not in {v.lower() for v in values}:
        raise LineInputError("options.config.%s expects one of %s, got %r."
                             % (name, ', '.join("'%s'" % v for v in values), value), error_id=INVALID)


def _unknown(name):
    s = suggest(str(name))
    return LineInputError("Unknown options.config key '%s'.%s The accepted keys are listed in "
                          "doc/line-config.schema.json." % (name, (" Did you mean '%s'?" % s) if s else ''),
                          error_id=UNKNOWN)


def target_of(lang: Optional[str]) -> str:
    """The schema column a solve under *lang* is validated against ('python' when unset)."""
    lang = 'python' if lang is None else str(lang).lower()
    if lang not in _TARGETS:
        raise LineInputError("options.lang='%s' is not a LINE codebase; use 'python', 'java' or 'cpp'."
                             % lang, error_id='LINE:input:Option')
    return _TARGETS[lang]


def lookup(name: str) -> Optional[Tuple[str, Dict[str, Any]]]:
    """(canonical name, schema entry) of a key or alias, or None when the schema has neither."""
    canonical = name if name in CONFIG_KEYS else ALIASES.get(name)
    if canonical is None:
        return None
    return canonical, CONFIG_KEYS[canonical]


def suggest(name: str) -> Optional[str]:
    """The closest accepted spelling: a case-insensitive match, else the nearest within distance 2."""
    candidates = list(CONFIG_KEYS) + list(ALIASES)
    lower = str(name).lower()
    for c in candidates:
        if c.lower() == lower:
            return c
    best, best_dist = None, 3
    for c in candidates:
        d = _levenshtein(lower, c.lower())
        if d < best_dist:
            best, best_dist = c, d
    return best


def placements(entry: Dict[str, Any], target: str) -> Tuple[str, ...]:
    """The target's placements of a key, split on commas; empty when the target lacks it."""
    p = entry.get(target)
    if not p:
        return ()
    return tuple(s.strip() for s in str(p).split(',') if s.strip())


def config_items(cfg: Any) -> Iterable[Tuple[str, Any]]:
    """(name, value) pairs of a config given as a dict, OptionsDict, dataclass or plain object."""
    if cfg is None:
        return ()
    if isinstance(cfg, dict):
        return list(cfg.items())
    if dataclasses.is_dataclass(cfg) and not isinstance(cfg, type):
        return [(f.name, getattr(cfg, f.name)) for f in dataclasses.fields(cfg)]
    if hasattr(cfg, '__dict__'):
        return [(k, v) for k, v in vars(cfg).items() if not k.startswith('_')]
    raise LineInputError("options.config must be a dict or an attribute object, got %s."
                         % type(cfg).__name__, error_id='LINE:input:Option')


def _equals(value: Any, default: Any) -> bool:
    if isinstance(value, (np.ndarray, list, tuple)) or isinstance(default, (np.ndarray, list, tuple)):
        a, b = np.asarray(value, dtype=object), np.asarray(default, dtype=object)
        return a.shape == b.shape and bool(np.all(a == b))
    if isinstance(value, str) or isinstance(default, str):
        return isinstance(value, str) and isinstance(default, str) and value.lower() == default.lower()
    return bool(value == default)


def _is_default(name: str, entry: Dict[str, Any], value: Any, solver: Optional[str],
                defaults: Optional[Dict[str, Any]]) -> bool:
    """None, the default this call would use (the solver's own, else the schema's per-solver one), or the
    schema's GENERIC default, which generic option builders carry for every solver; the JAR's
    ConfigValidator and MATLAB's lineConfigValidate accept it too."""
    if value is None:
        return True
    default = entry.get('default')
    if default is not None and _equals(value, default):
        return True
    if defaults is not None and name in defaults:
        return _equals(value, defaults[name])
    sd = entry.get('solver_defaults') or {}
    if solver is not None and str(solver).upper() in sd:
        return _equals(value, sd[str(solver).upper()])
    return False


def validate_config(cfg: Any, target: str = 'python', solver: Optional[str] = None,
                    defaults: Optional[Dict[str, Any]] = None) -> None:
    """Raise for the first config key the *target* codebase would not honour.

    LineInputError ('LINE:input:ConfigUnknown' / 'ConfigMisplaced') or LineUnsupportedError
    ('LINE:unsupported:ConfigKey'); read the id from ``e.identifier``.

    Args:
        cfg: the config, a dict, OptionsDict, dataclass or attribute object; None is empty.
        target: 'python', 'java', 'cpp' (or 'matlab'), the codebase that runs the solve.
        solver: the solver name ('MVA', 'LN', ...), used only to pick a per-solver default.
        defaults: the solver's own config defaults, which win over the schema's.
    """
    column = _TARGETS.get(str(target).lower())
    if column is None:
        raise LineInputError("unknown config validation target '%s'." % target,
                             error_id='LINE:input:Argument')
    for name, value in config_items(cfg):
        found = lookup(str(name))
        if found is None:
            if str(name) in TOP_LEVEL_OPTIONS:
                raise LineInputError("options.config.%s is not a config key: '%s' is a top-level option; pass "
                                     "%s=... to the solver instead." % (name, name, name), error_id=MISPLACED)
            raise _unknown(name)
        canonical, entry = found
        if not _type_ok(value, entry.get('type')):
            raise LineInputError("options.config.%s expects a %s, got %r." % (name, entry.get('type'), value),
                                 error_id=INVALID)
        where = placements(entry, column)
        if column == 'cpp':
            # every cpp placement is a line-cli flag, which the dispatcher derives from the config
            if where:
                _check_value(name, entry, value)
                continue
        elif 'config' in where or any(p.startswith('config:') for p in where):
            _check_value(name, entry, value)
            continue
        elif where:
            fields = [p[len('option:'):] for p in where if p.startswith('option:')]
            raise LineInputError("options.config.%s is not read from options.config by %s, which takes it "
                                 "as the top-level option '%s'; pass %s=... to the solver instead."
                                 % (name, _codebase(column), fields[0], fields[0]), error_id=MISPLACED)
        if _is_default(canonical, entry, value, solver, defaults):
            continue
        impl = [label for col, label in _CODEBASE_NAMES if col != column and entry.get(col)]
        impl_txt = ('it is implemented in %s' % ', '.join(impl)) if impl else 'no codebase implements it'
        raise LineUnsupportedError("options.config.%s is not implemented by %s (%s); only its default (%r) "
                                   "is accepted there, got %r." % (name, _codebase(column), impl_txt,
                                                                   _default_of(entry, solver, defaults, canonical),
                                                                   value), error_id=UNSUPPORTED)


def validate_options(options: Any, solver: Optional[str] = None,
                     defaults: Optional[Dict[str, Any]] = None, lang: Optional[str] = None) -> None:
    """validate_config on ``options.config`` against the codebase ``options.lang`` (or *lang*) names."""
    if options is None:
        return
    if isinstance(options, dict):
        cfg = options.get('config')
        lang = lang if lang is not None else options.get('lang')
    else:
        cfg = getattr(options, 'config', None)
        lang = lang if lang is not None else getattr(options, 'lang', None)
    validate_config(cfg, target_of(lang), solver=solver, defaults=defaults)



def refuse_unforwarded(cfg: Any, forwarded: Iterable[str], boundary: str, solver: Optional[str] = None,
                       defaults: Optional[Dict[str, Any]] = None, hint: str = '') -> None:
    """Refuse a config key a bridge does not carry across *boundary*, unless it holds its default.

    The schema says what the TARGET codebase reads; a bridge that drives it through a command line
    carries only the keys it has a flag for. Every other key at a non-default value would be dropped
    on the way and the solve would answer under the default, so it is refused instead.
    """
    forwarded = set(forwarded)
    for name, value in config_items(cfg):
        found = lookup(str(name))
        if found is None:
            raise _unknown(name)
        canonical, entry = found
        if canonical in forwarded or _is_default(canonical, entry, value, solver, defaults):
            continue
        raise LineUnsupportedError("options.config.%s=%r cannot cross the %s boundary, which carries no flag "
                                   "for it, and only its default (%r) would be honoured there.%s"
                                   % (name, value, boundary, _default_of(entry, solver, defaults, canonical),
                                      (' ' + hint) if hint else ''), error_id=UNSUPPORTED)


def _default_of(entry, solver, defaults, name):
    if defaults is not None and name in defaults:
        return defaults[name]
    sd = entry.get('solver_defaults') or {}
    if solver is not None and str(solver).upper() in sd:
        return sd[str(solver).upper()]
    return entry.get('default')


def _codebase(column: str) -> str:
    return dict(_CODEBASE_NAMES)[column]


def _levenshtein(a: str, b: str) -> int:
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb)))
        prev = cur
    return prev[-1]
