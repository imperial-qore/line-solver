"""
A sound net that is not block-structured

split starts A and B in parallel. A enables both C and D; B enables only D,
so D waits for A and B while C waits only for A. join waits for C and D.
This "N" dependency is not a nesting of series, AND, XOR and loop blocks,
so to_workflow and to_network('forkjoin') refuse it, but the net is sound:
get_cycle_time analyses it exactly and to_network('spn') simulates it.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))

from line_solver import *


def wfnet_nonsp_sound():
    wfn = WorkflowNet('nonsp')
    i = wfn.add_place('i')
    pa = wfn.add_place('pa'); pb = wfn.add_place('pb')
    ac = wfn.add_place('ac'); ad = wfn.add_place('ad'); bd = wfn.add_place('bd')
    pc = wfn.add_place('pc'); pd = wfn.add_place('pd')
    o = wfn.add_place('o')
    split = wfn.add_transition('split', Immediate())
    A = wfn.add_transition('A', Exp(1))
    B = wfn.add_transition('B', Exp(1))
    C = wfn.add_transition('C', Exp(1))
    D = wfn.add_transition('D', Exp(1))
    join = wfn.add_transition('join', Immediate())
    wfn.add_arc(i, split); wfn.add_arc(split, pa); wfn.add_arc(split, pb)
    wfn.add_arc(pa, A); wfn.add_arc(A, ac); wfn.add_arc(A, ad)
    wfn.add_arc(pb, B); wfn.add_arc(B, bd)
    wfn.add_arc(ac, C); wfn.add_arc(C, pc)
    wfn.add_arc(ad, D); wfn.add_arc(bd, D); wfn.add_arc(D, pd)
    wfn.add_arc(pc, join); wfn.add_arc(pd, join); wfn.add_arc(join, o)
    return wfn


if __name__ == '__main__':
    wfn = wfnet_nonsp_sound()
    assert wfn.check_soundness()[0]
    assert not wfn.is_block_structured()
    try:
        wfn.to_workflow()
        raise AssertionError('to_workflow should refuse a net that is not block-structured')
    except LineUnsupportedError as err:
        assert err.identifier == 'LINE:unsupported:Structure'
        print('to_workflow refused: %s' % err)

    an = wfn.get_cycle_time_analysis()
    # E[max(A + C, max(A,B) + D)] = 23/8 for four independent Exp(1)
    print('Exact cycle time: %.6f (%d tangible states)' % (an.mean, an.num_states))
    assert abs(an.mean - 23 / 8) < 1e-10

    # One case at a time through the SPN, simulated: k/X by Little's law
    wfn.set_closed_cases(1)
    model = wfn.to_network('spn')
    solver = SolverSSA(model, seed=23000, samples=2e5, verbose=False)
    metrics = wfn.get_case_metrics(solver)
    print('SPN, SSA: cycle time %.4f' % metrics.cycle_time)
