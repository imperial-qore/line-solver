function tranSysState = sampleSysAggr(self, numEvents, markActivePassive)
% TRANSYSSTATE = SAMPLESYSAGGR(NUMEVENTS, MARKACTIVEPASSIVE)
%
% Exact system sample path as per-class job counts, from a single LDES run, in
% the result shape of SolverSSA.sampleSysAggr: .state{isf} is the (N x R)
% count matrix of the isf-th stateful node. Available at every stateful node.
% NUMEVENTS is a ROW count (default options.samples); the solver's previous
% result is left untouched. See sampleSys() for the other fields.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if GlobalConstants.DummyMode
    tranSysState = NaN;
    return
end
if nargin < 2
    numEvents = [];
end
if nargin < 3
    markActivePassive = false;
end

res = self.runSamplePathJson(numEvents);

tranSysState = struct();
tranSysState.handle = self.model.getStatefulNodes';
tranSysState.t = res.t;
tranSysState.state = res.aggr;
tranSysState.event = res.event;
if markActivePassive
    tranSysState.event = ldesSampleActivePassive(res.event, res.eventStep, numel(res.t));
end
tranSysState.isaggregate = true;
end
