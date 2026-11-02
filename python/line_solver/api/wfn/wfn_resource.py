"""
WFNResource - A shared resource in a Workflow Net.

Native-Python twin of matlab/src/api/wfn/WFNResource.m. A transition holding a
resource can fire only while one of the resource's servers is free.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

from line_solver.api.io.errors import LineInputError
from line_solver.constants import SchedStrategy


class WFNResource:
    """
    A shared resource of a Workflow Net.

    Attributes:
        name: Resource name
        servers: Number of servers
        scheduling: Scheduling strategy (honoured by toNetwork('forkjoin'))
    """

    def __init__(self, name: str, servers: int = 1, scheduling=SchedStrategy.FCFS):
        if name is None:
            raise LineInputError('Name is required.', error_id='LINE:input:Argument')
        if servers < 1:
            raise LineInputError('Number of servers must be at least 1.', error_id='LINE:input:Argument')
        self.name = name
        self.servers = servers
        self.scheduling = scheduling

    def set_name(self, name: str) -> None:
        """Set the resource name."""
        self.name = name

    def set_servers(self, servers: int) -> None:
        """Set the number of servers."""
        if servers < 1:
            raise LineInputError('Number of servers must be at least 1.', error_id='LINE:input:Argument')
        self.servers = servers

    def set_scheduling(self, scheduling) -> None:
        """Set the scheduling strategy."""
        self.scheduling = scheduling

    setName = set_name
    setServers = set_servers
    setScheduling = set_scheduling

    def __repr__(self) -> str:
        return f"WFNResource(name='{self.name}', servers={self.servers}, scheduling={self.scheduling})"
