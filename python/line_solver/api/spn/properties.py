"""
Structural and behavioural property analysis of a stochastic Petri net in one
call: invariants, siphons and traps, the LP structural checks and net classes,
the reachability-graph verdicts, and the liveness conclusions that the net
class and Commoner's property license.

STRUCTURAL LIVENESS. With STP = every minimal siphon contains a marked trap
(spn_siphons 'commoner'), the classical results for ORDINARY nets give
    structdeadlockfree = 1   if the net is ordinary and STP holds
    structlive         = 1   if the net is asymmetric choice and STP holds
                       = 0   if the net is extended free choice and STP fails
and -1 (undetermined) otherwise. They are reported only when 'ignored' is
empty (no inhibitor arcs, immediate precedence or priorities); otherwise both
are -1 and the reachability verdicts in 'reach' are the ones to read.

References: T. Murata, Proc. IEEE 77(4) (1989) 541-580, Secs. VI and VII;
B.R. Haverkort, Performance of Computer Communication Systems, Wiley, 1998,
Sec. 14.2.

See also: spn_sinvariants, spn_tinvariants, spn_siphons, spn_traps,
spn_structprops, spn_reachprops.
"""

# Copyright (c) 2012-2026, Imperial College London
# All rights reserved.

from typing import Dict, Optional, Sequence

from ._net import _build, _initmarking
from .reachprops import spn_reachprops
from .siphons import spn_siphons
from .sinvariants import spn_sinvariants
from .structprops import spn_structprops
from .tinvariants import spn_tinvariants
from .traps import spn_traps


def spn_properties(sn, init: Optional[Sequence[float]] = None,
                   maxstates: Optional[int] = None) -> Dict[str, object]:
    """All the properties of a net.

    Returns
    -------
    dict with 'm0', 'ignored', 'sinv', 'tinv', 'siphons', 'traps', 'struct',
    'reach', 'commoner', 'structdeadlockfree' and 'structlive'.
    """
    net = _build(sn, 'spn_properties')
    m0 = _initmarking(sn, net, init, 'spn_properties')
    pr = {'m0': m0, 'ignored': list(net.ignored)}
    pr['sinv'] = spn_sinvariants(sn, m0)
    pr['tinv'] = spn_tinvariants(sn)
    pr['siphons'] = spn_siphons(sn, m0)
    pr['traps'] = spn_traps(sn, m0)
    pr['struct'] = spn_structprops(sn)
    pr['reach'] = spn_reachprops(sn, m0, maxstates)
    pr['commoner'] = pr['siphons']['commoner']
    pr['structdeadlockfree'] = -1
    pr['structlive'] = -1
    if not net.ignored:
        sp = pr['struct']
        if sp['ordinary'] and pr['commoner']:
            pr['structdeadlockfree'] = 1
        if sp['asymmetric'] and pr['commoner']:
            pr['structlive'] = 1
        elif sp['efc'] and not pr['commoner']:
            pr['structlive'] = 0
    return pr
