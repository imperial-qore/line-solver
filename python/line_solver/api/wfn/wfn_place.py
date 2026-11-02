"""
WFNPlace - A place in a Workflow Net.

Native-Python twin of matlab/src/api/wfn/WFNPlace.m.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

from typing import TYPE_CHECKING

from line_solver.api.io.errors import LineInputError

if TYPE_CHECKING:
    from .workflow_net import WorkflowNet


class WFNPlace:
    """
    A place in a Workflow Net, which holds the tokens that enable transitions.

    Attributes:
        name: Place name
        initial_marking: Initial token count (informational: the analyses
            always start from k tokens in the source place)
        index: 0-based position in the parent net's place list
        workflow_net: Parent WorkflowNet
        network_place: Corresponding Place of the Network it was read from, if any
    """

    def __init__(self, workflow_net: 'WorkflowNet', name: str, initial_marking: int = 0):
        if workflow_net is None or name is None:
            raise LineInputError('WorkflowNet and name are required.', error_id='LINE:input:Argument')
        self.workflow_net = workflow_net
        self.name = name
        self.initial_marking = initial_marking
        self.index = -1
        self.network_place = None

    def set_initial_marking(self, marking: int) -> None:
        """Set the initial marking."""
        if marking < 0:
            raise LineInputError('Initial marking cannot be negative.', error_id='LINE:input:Argument')
        self.initial_marking = marking

    setInitialMarking = set_initial_marking

    def __repr__(self) -> str:
        return f"WFNPlace(name='{self.name}', initial_marking={self.initial_marking})"
