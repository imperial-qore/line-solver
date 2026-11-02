function tf = ln_has_quorum_tail(lqn)
% LN_HAS_QUORUM_TAIL True when some AND-join fires on a quorum below its branch count.
%
% TF = LN_HAS_QUORUM_TAIL(LQN) A quorum join replies after k of its n branches, but the
% n-k stragglers still run on the task's thread, which therefore stays busy after the
% reply exactly as in a second phase. SolverLN charges that tail through its phase-2
% machinery, so the flag decides whether that machinery is switched on.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

tf = false;
if ~isfield(lqn, 'actquorum') || isempty(lqn.actquorum)
    return
end
for aidx = reshape(find(lqn.actquorum > 0), 1, [])
    if full(lqn.actquorum(aidx)) < numel(fj_branch_members(lqn, aidx))
        tf = true;
        return
    end
end
end
