"""
WFNTransition - A transition in a Workflow Net.

Native-Python twin of matlab/src/api/wfn/WFNTransition.m. A transition
consumes tokens from its input places and produces tokens in its output
places, either after a timed delay or immediately.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

from typing import TYPE_CHECKING, Optional

from line_solver.api.io.errors import LineInputError
from line_solver.distributions.base import Distribution
from line_solver.distributions.continuous import Exp
from line_solver.lang.nodes import TimingStrategy

if TYPE_CHECKING:
    from .workflow_net import WorkflowNet
    from .wfn_resource import WFNResource


class WFNTransition:
    """
    A transition of a Workflow Net.

    Attributes:
        name: Transition name
        distribution: Firing-time distribution (Immediate for immediate transitions)
        timing: TimingStrategy.TIMED or TimingStrategy.IMMEDIATE
        servers: Concurrent firings allowed (inf = no contention)
        priority: Firing priority of an immediate transition
        weight: Firing weight of an immediate transition
        index: 0-based position in the parent net's transition list
        workflow_net: Parent WorkflowNet
        resource: Assigned WFNResource, or None
        workflow_activity: Corresponding WorkflowActivity after toWorkflow, if any
        network_transition: Corresponding Transition of the Network it was read from, if any
    """

    def __init__(self, workflow_net: 'WorkflowNet', name: str, distribution=None,
                 timing: TimingStrategy = TimingStrategy.TIMED, servers=1,
                 priority: float = 1, weight: float = 1):
        if workflow_net is None or name is None:
            raise LineInputError('WorkflowNet and name are required.', error_id='LINE:input:Argument')
        self.workflow_net = workflow_net
        self.name = name
        self.distribution = distribution if distribution is not None else Exp(1)
        self.timing = timing
        self.servers = servers
        self.priority = priority
        self.weight = weight
        self.index = -1
        self.resource: Optional['WFNResource'] = None
        self.workflow_activity = None
        self.network_transition = None

    def set_distribution(self, distribution) -> None:
        """Set the firing-time distribution."""
        if not isinstance(distribution, Distribution):
            raise LineInputError('Distribution must be a LINE Distribution object.', error_id='LINE:input:Argument')
        self.distribution = distribution

    def set_timing(self, timing: TimingStrategy) -> None:
        """Set the timing strategy."""
        if timing not in (TimingStrategy.TIMED, TimingStrategy.IMMEDIATE):
            raise LineInputError('Timing must be TimingStrategy.TIMED or TimingStrategy.IMMEDIATE.',
                                 error_id='LINE:input:Argument')
        self.timing = timing

    def set_servers(self, servers) -> None:
        """Set the number of servers."""
        if servers < 1:
            raise LineInputError('Number of servers must be at least 1.', error_id='LINE:input:Argument')
        self.servers = servers

    def set_priority(self, priority: float) -> None:
        """Set the firing priority."""
        if priority <= 0:
            raise LineInputError('Priority must be positive.', error_id='LINE:input:Argument')
        self.priority = priority

    def set_weight(self, weight: float) -> None:
        """Set the firing weight."""
        if weight <= 0:
            raise LineInputError('Weight must be positive.', error_id='LINE:input:Argument')
        self.weight = weight

    def is_timed(self) -> bool:
        """True if the transition is timed."""
        return self.timing == TimingStrategy.TIMED

    def is_immediate(self) -> bool:
        """True if the transition is immediate."""
        return self.timing == TimingStrategy.IMMEDIATE

    setDistribution = set_distribution
    setTiming = set_timing
    setServers = set_servers
    setPriority = set_priority
    setWeight = set_weight
    isTimed = is_timed
    isImmediate = is_immediate

    def __repr__(self) -> str:
        timing_str = 'TIMED' if self.is_timed() else 'IMMEDIATE'
        return (f"WFNTransition(name='{self.name}', timing={timing_str}, "
                f"servers={self.servers}, priority={self.priority}, weight={self.weight})")
