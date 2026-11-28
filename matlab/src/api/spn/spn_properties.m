function pr = spn_properties(sn, init, maxstates)
% PR = SPN_PROPERTIES(SN)
% PR = SPN_PROPERTIES(SN, INIT)
% PR = SPN_PROPERTIES(SN, INIT, MAXSTATES)
% Structural and behavioural property analysis of a stochastic Petri net in
% one call: invariants, siphons and traps, the LP structural checks and net
% classes, the reachability-graph verdicts, and the liveness conclusions that
% the net class and Commoner's property license.
%
% STRUCTURAL LIVENESS. With STP = every minimal siphon contains a marked trap
% (SPN_SIPHONS.commoner), the classical results for ORDINARY nets give
%   structdeadlockfree = 1   if the net is ordinary and STP holds
%   structlive         = 1   if the net is asymmetric choice and STP holds
%                      = 0   if the net is extended free choice and STP fails
% and -1 (undetermined) otherwise. They are theorems about the untimed P/T net
% and are reported only when that net is the GSPN, i.e. IGNORED is empty (no
% inhibitor arcs, no immediate precedence, no priorities); otherwise both are
% -1 and the reachability verdicts in REACH are the ones to read.
%
% -- Input
% SN        : a NetworkStruct of a closed model holding Places and Transitions
% INIT      : initial tokens per place level, as in SPN_SIPHONS
% MAXSTATES : maximum number of stored markings (default 100000)
% -- Output
% PR : struct with fields m0, ignored, sinv (SPN_SINVARIANTS), tinv
%      (SPN_TINVARIANTS), siphons (SPN_SIPHONS), traps (SPN_TRAPS), struct
%      (SPN_STRUCTPROPS), reach (SPN_REACHPROPS), commoner,
%      structdeadlockfree and structlive
%
% -- Reference
% T. Murata, "Petri nets: properties, analysis and applications", Proc. IEEE
% 77(4) (1989) 541-580, Secs. VI and VII.
% B.R. Haverkort, "Performance of Computer Communication Systems: A
% Model-Based Approach", Wiley, 1998, Sec. 14.2.
%
% See also SPN_SINVARIANTS, SPN_TINVARIANTS, SPN_SIPHONS, SPN_TRAPS,
% SPN_STRUCTPROPS, SPN_REACHPROPS.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 2, init = []; end
if nargin < 3, maxstates = []; end
net = spn_net(sn, mfilename);
m0 = spn_initmarking(sn, net, init, mfilename);
pr = struct();
pr.m0 = m0;
pr.ignored = net.ignored;
pr.sinv = spn_sinvariants(sn, m0);
pr.tinv = spn_tinvariants(sn);
pr.siphons = spn_siphons(sn, m0);
pr.traps = spn_traps(sn, m0);
pr.struct = spn_structprops(sn);
pr.reach = spn_reachprops(sn, m0, maxstates);
pr.commoner = pr.siphons.commoner;
pr.structdeadlockfree = -1;
pr.structlive = -1;
if isempty(net.ignored)
    sp = pr.struct;
    if sp.ordinary && pr.commoner
        pr.structdeadlockfree = 1;
    end
    if sp.asymmetric && pr.commoner
        pr.structlive = 1;
    elseif sp.efc && ~pr.commoner
        pr.structlive = 0;
    end
end
end
