"""
AND and XOR blocks

split (AND) runs ReviewA ~ Exp(1) and ReviewB ~ Exp(2) in parallel; join
(AND) waits for both. A choice (XOR) then runs FastTrack ~ Exp(4) with
probability 3/4 or SlowTrack ~ Exp(0.5) with probability 1/4, set by the
weights of the immediate transitions toFast and toSlow.

Mean cycle time: E[max(A,B)] + 3/4 * 1/4 + 1/4 * 2, with
E[max(A,B)] = 1 + 1/2 - 1/3 for independent Exp(1), Exp(2).

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))

from line_solver import *


def wfnet_and_xor():
    wfn = WorkflowNet('and_xor')
    i = wfn.add_place('i')
    a = wfn.add_place('a'); b = wfn.add_place('b')
    a2 = wfn.add_place('a2'); b2 = wfn.add_place('b2')
    c = wfn.add_place('c')
    f = wfn.add_place('f'); s = wfn.add_place('s')
    o = wfn.add_place('o')
    split = wfn.add_transition('split', Immediate())
    review_a = wfn.add_transition('ReviewA', Exp(1))
    review_b = wfn.add_transition('ReviewB', Exp(2))
    join = wfn.add_transition('join', Immediate())
    to_fast = wfn.add_transition('toFast', Immediate(), priority=1, weight=3)
    to_slow = wfn.add_transition('toSlow', Immediate(), priority=1, weight=1)
    fast = wfn.add_transition('FastTrack', Exp(4))
    slow = wfn.add_transition('SlowTrack', Exp(0.5))
    wfn.add_arc(i, split); wfn.add_arc(split, a); wfn.add_arc(split, b)
    wfn.add_arc(a, review_a); wfn.add_arc(review_a, a2)
    wfn.add_arc(b, review_b); wfn.add_arc(review_b, b2)
    wfn.add_arc(a2, join); wfn.add_arc(b2, join); wfn.add_arc(join, c)
    wfn.add_arc(c, to_fast); wfn.add_arc(c, to_slow)
    wfn.add_arc(to_fast, f); wfn.add_arc(to_slow, s)
    wfn.add_arc(f, fast); wfn.add_arc(s, slow)
    wfn.add_arc(fast, o); wfn.add_arc(slow, o)
    return wfn


if __name__ == '__main__':
    wfn = wfnet_and_xor()
    exact = (1 + 1 / 2 - 1 / 3) + 3 / 4 * 1 / 4 + 1 / 4 * 2
    an = wfn.get_cycle_time_analysis()
    print('Exact single-case cycle time: %.6f (closed form %.6f)' % (an.mean, exact))
    assert abs(an.mean - exact) < 1e-10
    print(an.firings)

    assert wfn.is_block_structured()
    wf = wfn.to_workflow()
    print('Workflow.toPH mean: %.6f' % wf.getMean())

    # An open stream of cases. Every task is an infinite server, so the mean
    # cycle time does not depend on the arrival rate.
    wfn.set_arrival_process('poisson', 0.2)
    model = wfn.to_network('forkjoin')
    solver = SolverMVA(model)
    metrics = wfn.get_case_metrics(solver)
    print('Fork-join network, MVA: cycle time %.6f, WIP %.6f' % (metrics.cycle_time, metrics.wip))
    print(metrics.tasks)
