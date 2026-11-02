"""
Tasks sharing a resource

Intake ~ Exp(4) and Approval ~ Exp(4) run in sequence and are both served by
one clerk. Cases arrive as a Poisson stream of rate 1, so the clerk is an
M/M/1 queue with two job classes and load 1*(1/4 + 1/4) = 0.5: each visit
takes 0.25/(1 - 0.5) = 0.5 on average and the mean cycle time is 1.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))

from line_solver import *


def wfnet_resource():
    wfn = WorkflowNet('clerk')
    i = wfn.add_place('i'); p = wfn.add_place('p'); o = wfn.add_place('o')
    intake = wfn.add_transition('Intake', Exp(4))
    approval = wfn.add_transition('Approval', Exp(4))
    wfn.add_arc(i, intake); wfn.add_arc(intake, p)
    wfn.add_arc(p, approval); wfn.add_arc(approval, o)
    wfn.set_resource(intake, 'Clerk', 1)
    wfn.set_resource(approval, 'Clerk')
    wfn.set_arrival_process('poisson', 1)
    return wfn


if __name__ == '__main__':
    wfn = wfnet_resource()
    loads = wfn.get_resource_loads()
    print(loads)
    assert abs(loads['Load'].iloc[0] - 0.5) < 1e-12

    # Fork-join target: the clerk is a Queue, the two tasks are two classes
    model = wfn.to_network('forkjoin')
    solver = SolverMVA(model)
    metrics = wfn.get_case_metrics(solver)
    print('Fork-join network, MVA: cycle time %.6f' % metrics.cycle_time)
    print(metrics.resources)
    assert abs(metrics.cycle_time - 1) < 1e-8

    # SPN target: the clerk is a place holding one token. A waiting Intake and a
    # waiting Approval take the free clerk with equal probability rather than
    # first come first served, so the cycle time differs from the FCFS queue.
    model = wfn.to_network('spn')
    solver = SolverSSA(model, seed=23000, samples=3e5, verbose=False)
    metrics = wfn.get_case_metrics(solver)
    print('SPN, SSA: cycle time %.4f, clerk utilisation %.4f'
          % (metrics.cycle_time, metrics.resources['Utilization'].iloc[0]))
