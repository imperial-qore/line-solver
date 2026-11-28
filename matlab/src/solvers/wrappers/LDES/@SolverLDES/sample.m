function sampleNodeState = sample(self, node, numEvents, markActivePassive)
% SAMPLENODESTATE = SAMPLE(NODE, NUMEVENTS, MARKACTIVEPASSIVE)
%
% Exact sample path of one stateful node from a single LDES run, in the result
% shape of SolverSSA.sample, so the two are interchangeable.
%
% NUMEVENTS is a ROW count (default options.samples): the run stops once that
% many rows are recorded. It is one unaveraged replication with no warmup
% removal, and the solver's previous result is left untouched. The binned
% transient series is a different thing and stays in getTranAvg.
%
% Returns a struct with fields:
%   .handle      - the node passed in
%   .t           - (N x 1) step epochs; row k is the state occupied until t(k)
%   .state       - (N x W) LINE State rows of the node (State.fromMarginal
%                  layout; phases follow the LDES phase map)
%   .event       - cell of the node's Event objects, each with .t, .job (NaN
%                  when unknown) and .phase (NaN when not applicable); with
%                  MARKACTIVEPASSIVE, one struct per row but the last with
%                  fields active, passive, start, preempt, as in SolverSSA
%   .isaggregate - false
%
% A node whose detailed rows the engine cannot encode (see the contract in
% runSamplePathJson) raises LINE:unsupported:SamplePath; sampleAggr still works.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if GlobalConstants.DummyMode
    sampleNodeState = NaN;
    return
end
if nargin < 3
    numEvents = [];
end
if nargin < 4
    markActivePassive = false;
end

res = self.runSamplePathJson(numEvents);
isf = ldesSampleStateful(res, node);
if ~isempty(res.refusals{isf})
    line_error('LINE:unsupported:SamplePath', mfilename, ...
        sprintf(['SolverLDES: detailed sample-path rows are not available at node ''%s'' (%s); ' ...
        'sampleAggr and sampleSysAggr still apply.'], ...
        self.model.nodes{res.statefulNodes(isf)}.name, res.refusals{isf}));
end

sampleNodeState = struct();
sampleNodeState.handle = node;
sampleNodeState.t = res.t;
sampleNodeState.state = res.state{isf};
sel = res.eventNode == res.statefulNodes(isf);
sampleNodeState.event = res.event(sel);
if markActivePassive
    sampleNodeState.event = ldesSampleActivePassive(sampleNodeState.event, res.eventStep(sel), numel(res.t));
end
sampleNodeState.isaggregate = false;
end
