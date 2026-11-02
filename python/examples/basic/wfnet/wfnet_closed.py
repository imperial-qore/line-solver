"""
A fixed number of concurrent cases

Three cases circulate through a serial net whose two tasks share one
clerk: as soon as a case completes, a new one starts. That is a closed
cyclic network with population 3, which exact MVA solves.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))

from line_solver import *


def wfnet_closed():
    wfn = WorkflowNet('closed')
    i = wfn.add_place('i'); p = wfn.add_place('p'); o = wfn.add_place('o')
    intake = wfn.add_transition('Intake', Exp(2))
    approval = wfn.add_transition('Approval', Exp(1))
    wfn.add_arc(i, intake); wfn.add_arc(intake, p)
    wfn.add_arc(p, approval); wfn.add_arc(approval, o)
    wfn.set_resource(intake, 'Clerk', 1)
    wfn.set_resource(approval, 'Clerk')
    wfn.set_closed_cases(3)
    return wfn


if __name__ == '__main__':
    wfn = wfnet_closed()
    is_sound, report = wfn.check_soundness(3)
    print('Soundness: %s' % WorkflowNet.format_report(report))
    assert is_sound

    model = wfn.to_network('forkjoin')
    metrics = wfn.get_case_metrics(SolverMVA(model))
    print('Fork-join network, MVA: throughput %.6f, cycle time %.6f' % (metrics.throughput, metrics.cycle_time))
    # A single FCFS server with total demand 1.5 is always busy with 3 cases
    assert abs(metrics.throughput - 1 / 1.5) < 1e-8
    assert abs(metrics.cycle_time - 3 * 1.5) < 1e-8

    model = wfn.to_network('spn')
    solver = SolverSSA(model, seed=23000, samples=2e5, verbose=False)
    metrics = wfn.get_case_metrics(solver)
    print('SPN, SSA: throughput %.4f, cycle time %.4f' % (metrics.throughput, metrics.cycle_time))
