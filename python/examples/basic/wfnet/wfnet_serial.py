"""
Serial workflow net

i -> Task1 -> p1 -> Task2 -> p2 -> Task3 -> o

One case without contention takes Task1 + Task2 + Task3, so its cycle time
is hypoexponential with mean 1/1 + 1/0.5 + 1.5 = 4.5. get_cycle_time
returns that law exactly, and to_workflow gives a Workflow with the same one.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))

from line_solver import *


def wfnet_serial():
    wfn = WorkflowNet('serial')
    i = wfn.add_place('i')
    p1 = wfn.add_place('p1')
    p2 = wfn.add_place('p2')
    o = wfn.add_place('o')
    t1 = wfn.add_transition('Task1', Exp(1.0))
    t2 = wfn.add_transition('Task2', Exp(0.5))
    t3 = wfn.add_transition('Task3', Erlang.fit_mean_and_order(1.5, 3))
    wfn.add_arc(i, t1); wfn.add_arc(t1, p1)
    wfn.add_arc(p1, t2); wfn.add_arc(t2, p2)
    wfn.add_arc(p2, t3); wfn.add_arc(t3, o)
    return wfn


if __name__ == '__main__':
    wfn = wfnet_serial()
    is_sound, report = wfn.check_soundness()
    print('Soundness: %s' % WorkflowNet.format_report(report))
    assert is_sound

    an = wfn.get_cycle_time_analysis()
    print('Cycle time: mean %.4f, SCV %.4f, median %.4f, 95th percentile %.4f'
          % (an.mean, an.scv, an.percentile(0.5), an.percentile(0.95)))
    assert abs(an.mean - 4.5) < 1e-10
    assert abs(an.variance - (1 + 4 + 1.5 ** 2 / 3)) < 1e-10
    print(an.place_time)

    wf = wfn.to_workflow()
    assert abs(wf.getMean() - an.mean) < 1e-8
