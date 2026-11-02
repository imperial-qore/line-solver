"""
PNML round trip

save_pnml writes the net as a PNML document with its timing; from_pnml reads
it back into a WorkflowNet, finding the source and sink from the arcs.

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))

from line_solver import *

import tempfile


def wfnet_pnml():
    wfn = WorkflowNet('pnml_demo')
    i = wfn.add_place('i'); a = wfn.add_place('a'); b = wfn.add_place('b')
    a2 = wfn.add_place('a2'); b2 = wfn.add_place('b2'); o = wfn.add_place('o')
    split = wfn.add_transition('split', Exp(10))
    x = wfn.add_transition('X', Exp(1))
    y = wfn.add_transition('Y', Exp(2))
    join = wfn.add_transition('join', Exp(10))
    wfn.add_arc(i, split); wfn.add_arc(split, a); wfn.add_arc(split, b)
    wfn.add_arc(a, x); wfn.add_arc(x, a2); wfn.add_arc(b, y); wfn.add_arc(y, b2)
    wfn.add_arc(a2, join); wfn.add_arc(b2, join); wfn.add_arc(join, o)
    return wfn


if __name__ == '__main__':
    wfn = wfnet_pnml()
    with tempfile.TemporaryDirectory() as tmp:
        fname = os.path.join(tmp, 'pnml_demo.pnml')
        wfn.save_pnml(fname)
        wfn2 = WorkflowNet.from_pnml(fname)

    print('Places: %d -> %d, transitions: %d -> %d, source %s, sink %s'
          % (len(wfn.places), len(wfn2.places), len(wfn.transitions), len(wfn2.transitions),
             wfn2.source_place.name, wfn2.sink_place.name))
    assert wfn2.source_place.name == 'i' and wfn2.sink_place.name == 'o'
    # 0.1 + E[max(Exp(1), Exp(2))] + 0.1
    assert abs(wfn.get_cycle_time().get_mean() - (0.2 + 1 + 1 / 2 - 1 / 3)) < 1e-10
    assert abs(wfn2.get_cycle_time().get_mean() - wfn.get_cycle_time().get_mean()) < 1e-10
