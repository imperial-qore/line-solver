"""
Check a NetworkStruct against its contract (sn_contract): the native Python twin
of MATLAB's sn_validate.

Four kinds of violation are reported, one string each:
  - a required field is missing;
  - a field is not in the contract at all (a misspelled sn.nstation, or a new
    field that was never declared);
  - a value has a type the contract does not admit;
  - a non-empty value has a shape none of the field's shapes admits.
A None value is an empty one and is not checked further.

The check runs on a name-to-value mapping (vars(sn) by default), so a test can
drop or inject a field exactly as the MATLAB test does with rmfield.
Network.get_struct runs it once per rebuild at VerboseLevel.DEBUG or with
LINE_VALIDATE_SN=1 in the environment, and warns.
"""

import numbers
import os
import re
from typing import Any, Dict, List, Mapping, Optional

import numpy as np

from .sn_contract import SN_CONTRACT, SN_NATIVE, BY_PYTHON_NAME

_TERM = re.compile(r'^(\d*)([A-Z]*)$')


def sn_validate_requested() -> bool:
    """True when get_struct should validate: debug verbosity, or LINE_VALIDATE_SN=1."""
    from ...constants import GlobalConstants, VerboseLevel
    return GlobalConstants.getVerbose() == VerboseLevel.DEBUG or os.environ.get('LINE_VALIDATE_SN') == '1'


def sn_validate(sn: Any, mode: str = 'list') -> List[str]:
    """
    The contract violations of a NetworkStruct, empty when it conforms.

    Args:
        sn: a NetworkStruct, or a mapping from attribute name to value.
        mode: 'list' (default) returns the violations; 'error' raises
            LineInternalError with id LINE:internal:Contract when there are any.

    Returns:
        One string per violation.
    """
    fields: Mapping[str, Any] = sn if isinstance(sn, Mapping) else vars(sn)
    dims = {
        'M': _dim(fields, 'nstations'), 'K': _dim(fields, 'nclasses'), 'N': _dim(fields, 'nnodes'),
        'S': _dim(fields, 'nstateful'), 'C': _dim(fields, 'nchains'), 'R': _dim(fields, 'nregions'),
    }
    violations: List[str] = []
    for entry in SN_CONTRACT.values():
        if entry['group'] == 'required' and entry['python'] is not None and entry['python'] not in fields:
            violations.append('required field sn.%s is missing' % entry['python'])
    for name, value in fields.items():
        key = BY_PYTHON_NAME.get(name)
        if key is not None:
            types, shapes = SN_CONTRACT[key]['types'], SN_CONTRACT[key]['shapes']
        elif name in SN_NATIVE:
            types, shapes = SN_NATIVE[name]['types'], ()
        else:
            violations.append('sn.%s is not in sn_contract: misspelled, or a new field that was never declared'
                              % name)
            continue
        if value is None:
            continue
        if types and not any(_is_type(value, t) for t in types):
            violations.append('sn.%s is a %s, but the contract admits %s'
                              % (name, type(value).__name__, ' or '.join(types)))
            continue
        if not shapes or _is_empty(value):
            continue
        if not any(_shape_admits(value, s, dims) for s in shapes):
            violations.append('sn.%s is %s, but the contract admits %s' % (name, _describe(value), ' or '.join(shapes)))
    if mode == 'error' and violations:
        from ..io.errors import LineInternalError
        raise LineInternalError('NetworkStruct violates its contract:\n  ' + '\n  '.join(violations),
                                error_id='LINE:internal:Contract')
    return violations


def _dim(fields: Mapping[str, Any], name: str) -> float:
    v = fields.get(name)
    if isinstance(v, numbers.Real) and not isinstance(v, bool):
        return float(v)
    return float('nan')


def _is_type(value: Any, t: str) -> bool:
    if t == 'ndarray':
        return isinstance(value, np.ndarray)
    if t == 'list':
        return isinstance(value, list)
    if t == 'tuple':
        return isinstance(value, tuple)
    if t == 'dict':
        return isinstance(value, dict)
    if t == 'bool':
        return isinstance(value, (bool, np.bool_))
    if t == 'int':
        return isinstance(value, numbers.Integral) and not isinstance(value, (bool, np.bool_))
    if t == 'float':
        return isinstance(value, numbers.Real) and not isinstance(value, (bool, np.bool_))
    if t == 'str':
        return isinstance(value, str)
    if t == 'callable':
        return callable(value)
    if t == 'object':
        return True
    return False


def _is_empty(value: Any) -> bool:
    if isinstance(value, np.ndarray):
        return value.size == 0
    if isinstance(value, (list, tuple, dict, str)):
        return len(value) == 0
    return False


def _extent(value: Any) -> int:
    """A container's length or a vector's size; -1 for a value with no 1-D extent."""
    if isinstance(value, np.ndarray):
        if value.ndim <= 1 or sum(d != 1 for d in value.shape) <= 1:
            return int(value.size)
        return -1
    if isinstance(value, (list, tuple, dict)):
        return len(value)
    return -1


def _shape_admits(value: Any, shape: str, dims: Dict[str, float]) -> bool:
    parts = shape.split('x')
    if len(parts) == 1:
        if isinstance(value, np.ndarray) and value.ndim != 1:
            return False
        return _extent_admits(parts[0], _extent(value), dims)
    if len(parts) != 2:
        return False
    if isinstance(value, np.ndarray):
        return (value.ndim == 2 and _extent_admits(parts[0], value.shape[0], dims)
                and _extent_admits(parts[1], value.shape[1], dims))
    if not isinstance(value, (list, tuple, dict)):
        return False
    elements = list(value.values()) if isinstance(value, dict) else list(value)
    if not _extent_admits(parts[0], len(elements), dims):
        return False
    return all(x is None or _is_empty(x) or _extent_admits(parts[1], _extent(x), dims) for x in elements)


def _extent_admits(tok: str, n: int, dims: Dict[str, float]) -> bool:
    """'*' admits any extent; a trailing '?' makes the extent an upper bound."""
    if n < 0:
        return False
    upper = tok.endswith('?')
    if upper:
        tok = tok[:-1]
    if tok == '*':
        return True
    total = 0.0
    for term in tok.split('+'):
        m = _TERM.match(term)
        if m is None or not (m.group(1) or m.group(2)):
            return False
        f = float(m.group(1)) if m.group(1) else 1.0
        for ch in m.group(2):
            f *= dims.get(ch, float('nan'))
        total += f
    return n <= total if upper else n == total


def _describe(value: Any) -> str:
    if isinstance(value, np.ndarray):
        return 'an array of shape %s' % (tuple(value.shape),)
    if isinstance(value, (list, tuple, dict)):
        elements = list(value.values()) if isinstance(value, dict) else list(value)
        inner = sorted({'None' if x is None else str(_extent(x)) for x in elements})
        return 'of length %d (element extents %s)' % (len(elements), ','.join(inner))
    return 'a %s' % type(value).__name__
