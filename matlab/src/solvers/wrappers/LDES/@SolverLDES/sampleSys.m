function tranSysState = sampleSys(self, numEvents, markActivePassive)
% TRANSYSSTATE = SAMPLESYS(NUMEVENTS, MARKACTIVEPASSIVE)
%
% Exact system sample path from a single LDES run, in the result shape of
% SolverSSA.sampleSys: one LINE State matrix per stateful node, all sharing the
% step epochs, and every event of the run. NUMEVENTS is a ROW count (default
% options.samples); the solver's previous result is left untouched.
%
% Returns a struct with fields:
%   .handle      - column of stateful-node handles
%   .t           - (N x 1) step epochs
%   .state       - 1 x nstateful cell; {isf} is (N x W_isf) State rows
%   .event       - cell of Event objects (see sample)
%   .isaggregate - false
%
% Raises LINE:unsupported:SamplePath when any stateful node's detailed rows are
% refused by the engine; sampleSysAggr still works then.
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
refused = find(~cellfun(@isempty, res.refusals));
if ~isempty(refused)
    names = cell(1, numel(refused));
    for k = 1:numel(refused)
        names{k} = sprintf('''%s'' (%s)', self.model.nodes{res.statefulNodes(refused(k))}.name, ...
            res.refusals{refused(k)});
    end
    line_error('LINE:unsupported:SamplePath', mfilename, ...
        sprintf(['SolverLDES: detailed sample-path rows are not available at %s; ' ...
        'sampleSysAggr still applies.'], strjoin(names, ', ')));
end

tranSysState = struct();
tranSysState.handle = self.model.getStatefulNodes';
tranSysState.t = res.t;
tranSysState.state = res.state;
tranSysState.event = res.event;
if markActivePassive
    tranSysState.event = ldesSampleActivePassive(res.event, res.eventStep, numel(res.t));
end
tranSysState.isaggregate = false;
end
