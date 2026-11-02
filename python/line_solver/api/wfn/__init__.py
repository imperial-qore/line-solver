"""
Workflow Net (WF-net) analysis for LINE.

This module provides the WorkflowNet class for modeling and analyzing
workflow nets (van der Aalst, 1997) for performance analysis.

Workflow nets are Petri nets with a single source place, a single sink place,
and the property that every node is on a path from the source to the sink.

Key features:
    - Structural validation (single source, single sink, strong connectivity)
    - Soundness checking via reachability graph analysis
    - Cycle time computation (exact for exponential/PH timing)
    - Compilation to Network models for resource-constrained analysis
    - PNML import/export

References:
    W.M.P. van der Aalst, "Modeling Workflows with Petri Nets: A Survey", 1997.
    W.M.P. van der Aalst, "The Application of Petri Nets to Workflow Management", 1998.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

from .workflow_net import WorkflowNet, SoundnessReport, CycleTimeAnalysis, CaseMetrics
from .wfn_place import WFNPlace
from .wfn_transition import WFNTransition
from .wfn_arc import WFNArc
from .wfn_resource import WFNResource

__all__ = [
    'WorkflowNet',
    'WFNPlace',
    'WFNTransition',
    'WFNArc',
    'WFNResource',
    'SoundnessReport',
    'CycleTimeAnalysis',
    'CaseMetrics',
]
