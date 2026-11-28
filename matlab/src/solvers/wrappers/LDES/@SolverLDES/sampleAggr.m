function stationStateAggr = sampleAggr(self, node, numEvents, markActivePassive)
% STATIONSTATEAGGR = SAMPLEAGGR(NODE, NUMEVENTS, MARKACTIVEPASSIVE)
%
% Exact sample path of one stateful node as per-class job counts, from a single
% LDES run, in the result shape of SolverSSA.sampleAggr. Unlike sample(), this
% is available at every stateful node, including those whose detailed rows the
% engine refuses. NUMEVENTS is a ROW count (default options.samples); the
% solver's previous result is left untouched. See sample() for the fields;
% .state is (N x R) and .isaggregate is true.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if GlobalConstants.DummyMode
    stationStateAggr = NaN;
    return
end
if nargin < 2
    line_error('LINE:input:Argument', mfilename, 'sampleAggr requires to specify a station.');
end
if nargin < 3
    numEvents = [];
end
if nargin < 4
    markActivePassive = false;
end

res = self.runSamplePathJson(numEvents);
isf = ldesSampleStateful(res, node);

stationStateAggr = struct();
stationStateAggr.handle = node;
stationStateAggr.t = res.t;
stationStateAggr.state = res.aggr{isf};
sel = res.eventNode == res.statefulNodes(isf);
stationStateAggr.event = res.event(sel);
if markActivePassive
    stationStateAggr.event = ldesSampleActivePassive(stationStateAggr.event, res.eventStep(sel), numel(res.t));
end
stationStateAggr.isaggregate = true;
end
