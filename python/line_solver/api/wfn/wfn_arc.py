"""
WFNArc - An arc in a Workflow Net.

Native-Python twin of matlab/src/api/wfn/WFNArc.m. An arc joins a place to a
transition or a transition to a place, with a positive integer weight.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

from typing import TYPE_CHECKING, Union

from line_solver.api.io.errors import LineInputError

if TYPE_CHECKING:
    from .workflow_net import WorkflowNet
    from .wfn_place import WFNPlace
    from .wfn_transition import WFNTransition


class WFNArc:
    """
    A directed arc of a Workflow Net.

    Attributes:
        source: Source node (WFNPlace or WFNTransition)
        target: Target node (WFNPlace or WFNTransition)
        weight: Arc weight (multiplicity)
        workflow_net: Parent WorkflowNet
    """

    def __init__(self, workflow_net: 'WorkflowNet',
                 source: Union['WFNPlace', 'WFNTransition'],
                 target: Union['WFNPlace', 'WFNTransition'],
                 weight: int = 1):
        if workflow_net is None or source is None or target is None:
            raise LineInputError('WorkflowNet, source, and target are required.', error_id='LINE:input:Argument')
        if weight <= 0:
            raise LineInputError('Arc weight must be positive.', error_id='LINE:input:Argument')
        self.workflow_net = workflow_net
        self.source = source
        self.target = target
        self.weight = weight

    def set_weight(self, weight: int) -> None:
        """Set the arc weight."""
        if weight <= 0:
            raise LineInputError('Arc weight must be positive.', error_id='LINE:input:Argument')
        self.weight = weight

    setWeight = set_weight

    def __repr__(self) -> str:
        return f"WFNArc('{self.source.name}' -> '{self.target.name}', weight={self.weight})"
