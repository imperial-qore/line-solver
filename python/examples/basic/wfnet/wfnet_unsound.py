"""
Unsound workflow nets

check_soundness explores the reachability graph from one token in i and
reports why a net is not sound, with a witness marking for each defect.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))

from line_solver import *


def and_then_xor():
    # AND-split followed by an XOR-join: the second branch puts a second token
    # in o, so the case does not complete properly.
    wfn = WorkflowNet('and_then_xor')
    i = wfn.add_place('i'); a = wfn.add_place('a'); b = wfn.add_place('b'); o = wfn.add_place('o')
    s = wfn.add_transition('split', Exp(1))
    x = wfn.add_transition('X', Exp(1))
    y = wfn.add_transition('Y', Exp(2))
    wfn.add_arc(i, s); wfn.add_arc(s, a); wfn.add_arc(s, b)
    wfn.add_arc(a, x); wfn.add_arc(b, y); wfn.add_arc(x, o); wfn.add_arc(y, o)
    return wfn


def xor_then_and():
    # XOR-split followed by an AND-join: only one branch runs, so the join
    # never fires and the case deadlocks.
    wfn = WorkflowNet('xor_then_and')
    i = wfn.add_place('i'); a = wfn.add_place('a'); b = wfn.add_place('b'); o = wfn.add_place('o')
    x = wfn.add_transition('X', Exp(1))
    y = wfn.add_transition('Y', Exp(2))
    j = wfn.add_transition('join', Exp(1))
    wfn.add_arc(i, x); wfn.add_arc(i, y); wfn.add_arc(x, a); wfn.add_arc(y, b)
    wfn.add_arc(a, j); wfn.add_arc(b, j); wfn.add_arc(j, o)
    return wfn


def unbounded():
    # A task that puts a token back in its own input and one more downstream
    # makes the net unbounded.
    wfn = WorkflowNet('unbounded')
    i = wfn.add_place('i'); p = wfn.add_place('p'); q = wfn.add_place('q'); o = wfn.add_place('o')
    t0 = wfn.add_transition('start', Exp(1))
    t1 = wfn.add_transition('spawn', Exp(1))
    t2 = wfn.add_transition('finish', Exp(1))
    t3 = wfn.add_transition('collect', Exp(1))
    wfn.add_arc(i, t0); wfn.add_arc(t0, p)
    wfn.add_arc(p, t1); wfn.add_arc(t1, p); wfn.add_arc(t1, q)
    wfn.add_arc(p, t2); wfn.add_arc(t2, o)
    wfn.add_arc(q, t3); wfn.add_arc(t3, o)
    return wfn


if __name__ == '__main__':
    wfn = and_then_xor()
    is_sound, report = wfn.check_soundness()
    print('%s: %s' % (wfn.name, WorkflowNet.format_report(report)))
    assert not is_sound and len(report.improper_completion) > 0
    try:
        wfn.get_cycle_time()
        raise AssertionError('get_cycle_time should refuse an unsound net')
    except LineUnsupportedError as err:
        assert err.identifier == 'LINE:unsupported:Structure'

    wfn = xor_then_and()
    is_sound, report = wfn.check_soundness()
    print('%s: %s' % (wfn.name, WorkflowNet.format_report(report)))
    assert not is_sound and len(report.deadlocks) == 2
    assert report.dead_transitions == ['join']

    wfn = unbounded()
    is_sound, report = wfn.check_soundness()
    print('%s: %s' % (wfn.name, WorkflowNet.format_report(report)))
    assert not is_sound and report.unbounded
