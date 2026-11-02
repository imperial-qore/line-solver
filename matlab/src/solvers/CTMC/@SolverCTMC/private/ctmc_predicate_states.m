function idx = ctmc_predicate_states(self, fn, n, name)
% IDX = CTMC_PREDICATE_STATES(SELF, FN, N, NAME)
%
% Row indices of the states of an N-state CTMC on which the predicate FN holds.
% FN takes the RewardState view of a state, the one setReward functions take,
% and returns a logical scalar. The rows are those of getStateSpaceAggr, which
% indexes the same states as getGenerator.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

sn = self.getStruct;
spaceAggr = self.getStateSpaceAggr();
if size(spaceAggr,1) ~= n
    line_error('LINE:input:Argument', mfilename, sprintf(['The aggregated state space has %d rows where the ' ...
        'generator has %d, so the predicate for set %s cannot be resolved state by state.'], size(spaceAggr,1), n, name));
end
nodeToStationMap = configureDictionary('int32', 'int32');
classToIndexMap = configureDictionary('int32', 'int32');
for ind = 1:sn.nnodes
    if sn.isstation(ind)
        nodeToStationMap(int32(ind)) = sn.nodeToStation(ind);
    end
end
for r = 1:sn.nclasses
    classToIndexMap(int32(r)) = r;
end
hit = false(1, n);
for s = 1:n
    v = fn(RewardState(spaceAggr(s,:), sn, nodeToStationMap, classToIndexMap));
    if ~(isscalar(v) && (islogical(v) || isnumeric(v)))
        line_error('LINE:input:Argument', mfilename, sprintf('The predicate for set %s must return a logical scalar.', name));
    end
    hit(s) = logical(v);
end
idx = find(hit);
end
