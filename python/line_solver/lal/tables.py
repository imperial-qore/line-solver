"""Label lookups on LAL action tables (``getAvgAct`` / ``getActAvg``).

An action is named in one of four ways:

* a label string, exactly as it appears in ``getActTable()`` (a trailing
  ``[*]`` sums an index family, e.g. ``'Queue1.DEP[*]'``);
* an ``ActionRef`` of a hand-declared agent (``agent.action('x')``);
* a ``NodeRef`` from ``Composition.action(...)``, whose open class sums the
  family over classes;
* ``(node, EventType.X[, jobclass])``, resolved through ``Composition.action``.
"""
from __future__ import annotations

from ..api.io.errors import LineInputError


def _label_family(label: str):
    if label.endswith('[*]'):
        return label[:-3], True
    return label, False


def resolve_labels(composition, *args, mode=None):
    """Return ``(labels, family)``: exact labels, or a prefix summing a family."""
    from .builder import ActionRef, NodeRef
    if len(args) == 1 and isinstance(args[0], str):
        label, family = _label_family(args[0])
        return label, family
    if len(args) == 1 and isinstance(args[0], ActionRef):
        ref = args[0]
        labels = {t.label or f'{ref.agent.name}.{t.action}' for t in ref.agent._transitions if t.action == ref.name}
        if len(labels) != 1:
            raise LineInputError(f'{ref.agent.name}.{ref.name} has no single event label.', error_id='LINE:input:Argument')
        return labels.pop(), False
    if len(args) == 1 and isinstance(args[0], NodeRef):
        key = args[0].key
    elif len(args) in (2, 3):
        key = composition.action(*args, mode=mode).key
    else:
        raise LineInputError('name an action by label, agent action, node action, or (node, EventType[, class]).',
                             error_id='LINE:input:Argument')
    if key.index is None:
        return key.label(), True
    return key.label(), False


def act_value(composition, table, *args, mode=None) -> float:
    """Throughput of one action (or the sum over an open index family)."""
    label, family = resolve_labels(composition, *args, mode=mode)
    rows = table['Action'].astype(str)
    if family:
        mask = (rows == label) | rows.str.startswith(label + '[')
    else:
        mask = rows == label
    if not mask.any():
        raise LineInputError(f'no action {label!r} in this composition; see getActTable().',
                             error_id='LINE:input:Argument')
    return float(table.loc[mask, 'Throughput'].sum())
