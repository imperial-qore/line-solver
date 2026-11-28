function [QN,UN,RN,TN,AN,WN] = getAvgLayered(self)
% [QN,UN,RN,TN,AN,WN] = GETAVGLAYERED()
%
% Per-LQN-element average metrics of a LayeredNetwork, read off the layered
% ldes-result that runAnalyzer parsed into self.result.LN (the JSON route,
% 2026-11-14). Each output is an lsn.nidx x 1 column over the LQN element
% index, the layout the in-process route (JLINE.arrayListToResults) returned.
%
% The masking is the one the JAR's SolverLDES.getLNAvgTable applies, so the
% rows read the same whichever client asked:
%   QN  NaN at a processor
%   UN  per-server fraction: the busy servers the engine accumulates divided by
%       the reachable multiplicity of the host (lsn_host_reach_mult) when it
%       exceeds 1; an infinite-server host answers 1 and keeps busy servers
%   RN  NaN at a processor and at a task
%   TN  NaN at a processor
%   AN  NaN everywhere (the engine reports no LQN arrival rate)
%   WN  as reported
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if isempty(self.result) || ~isfield(self.result, 'LN') || isempty(self.result.LN)
    runAnalyzer(self);
end
LN = self.result.LN;
lsn = self.model.getStruct();
n = lsn.nidx;

QN = lnRow(LN.QLN, n, NaN);
UN = lnRow(LN.ULN, n, 0);
RN = lnRow(LN.RLN, n, NaN);
TN = lnRow(LN.TLN, n, NaN);
WN = lnRow(LN.WLN, n, NaN);
AN = NaN(n, 1);
for i = 1:n
    kind = lsn.type(i);
    isProc = kind == LayeredNetworkElement.PROCESSOR;
    isTask = kind == LayeredNetworkElement.TASK;
    if isProc
        QN(i) = NaN;
        TN(i) = NaN;
    end
    if isProc || isTask
        RN(i) = NaN;
    end
    m = lsn_host_reach_mult(lsn, i);
    if m > 1
        UN(i) = UN(i) / m;
    end
end
end

function v = lnRow(x, n, fill)
% the engine vector as an n x 1 column; an absent metric reads as FILL, as
% the JAR table reads a null matrix
if isempty(x)
    v = fill * ones(n, 1);
else
    v = x(:);
    if numel(v) < n
        v(end+1:n) = fill;
    end
end
end
