function tf = ctmc_spn_breaks_conservation(sn)
% TF = CTMC_SPN_BREAKS_CONSERVATION(SN)
%
% True when a closed Petri net has a mode that changes the token count of a
% chain.
%
% The population lattice of ctmc_ssg holds only the states whose closed chains
% sum to their populations. A Transition mode whose firing emits a different
% number of tokens of a chain than it consumes (a fork transition, 1 in and 2
% out) leaves that set at its first firing: on a fork-join net every successor
% of the initial marking fell outside it, the initial state was absorbing and
% every throughput came out 0. Such a net needs the reachability generator,
% exactly as fork-join does. The check is restricted to models whose classes
% are all closed, since the reachability generator has no cutoff for an open
% class.
%
% Parameters:
%   sn - NetworkStruct
%
% Returns:
%   tf - logical, true when some Transition mode is not chain-conservative
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

tf = false;
if isempty(sn.njobs) || any(~isfinite(sn.njobs))
    return
end
R = sn.nclasses;
for ind = find(sn.nodetype(:)' == NodeType.Transition)
    param = sn.nodeparam{ind};
    if isempty(param) || ~isfield(param, 'enabling') || ~isfield(param, 'firing')
        continue
    end
    for m = 1:min(numel(param.enabling), numel(param.firing))
        if isempty(param.enabling{m}) || isempty(param.firing{m})
            continue
        end
        d = sum(reshape(param.firing{m}, [], R), 1) - sum(reshape(param.enabling{m}, [], R), 1);
        if any(abs(sn.chains * d(:)) > 0)
            tf = true;
            return
        end
    end
end
end
