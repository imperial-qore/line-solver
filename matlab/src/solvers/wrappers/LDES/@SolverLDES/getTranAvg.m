function [QNt, UNt, TNt] = getTranAvg(self, varargin)
% [QNT, UNT, TNT] = GETTRANAVG()
%
% Transient average metrics. A Network takes NetworkSolver.getTranAvg (station x
% class cells). A LAYEREDNETWORK (2026-12-14) is simulated by ldes.jar over
% [0, options.timespan(2)] from the engine's initial state (empty system, every
% reference user thinking), and each output is an lsn.nidx x 1 cell indexed by
% the LQN element (the index of getAvgLayered), holding a struct with fields
% t, metric, handle (the element name) and isaggregate, or NaN where
% getAvgLayered reports NaN (QLen and Tput of a processor). Util is the
% per-server fraction of getAvgLayered. With options.replications R >= 2 every
% point is the mean over R independent paths, and self.result.LN.Tran keeps the
% raw series and their half-widths (QLNtCI, ULNtCI, TLNtCI).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if ~isa(self.model, 'LayeredNetwork')
    [QNt, UNt, TNt] = getTranAvg@NetworkSolver(self, varargin{:});
    return
end

options = self.getOptions;
lsn = self.model.getStruct();
if ~isfield(options, 'timespan') || numel(options.timespan) < 2 || ~isfinite(options.timespan(2))
    % The JAR's default (SolverLDES.defaultLayeredHorizon): 30 times the largest
    % mean think time, host demand, activity think time or interarrival time.
    maxMean = 0;
    for fld = {'think', 'hostdem', 'actthink', 'arrival'}
        if ~isfield(lsn, fld{1}) && ~isprop(lsn, fld{1}), continue; end
        c = lsn.(fld{1});
        if ~iscell(c), continue; end
        for i = 1:numel(c)
            try
                mv = c{i}.getMean();
            catch
                continue
            end
            if isfinite(mv) && mv > maxMean, maxMean = mv; end
        end
    end
    if maxMean <= 0, maxMean = 1; end
    options.timespan = [0, 30 * maxMean];
    line_warning(mfilename, ['Timespan of transient analysis unspecified, setting the timespan ' ...
        'option to [0, %g]. Use SolverLDES(model,''timespan'',[0,T]) to customize.\n'], options.timespan(2));
end
runAnalyzer(self, options);
LN = self.result.LN;
if ~isfield(LN, 'Tran') || isempty(LN.Tran) || isempty(LN.Tran.QLNt)
    line_error('LINE:external:LDES', mfilename, ['The LDES engine returned no layered transient ' ...
        'block; ldes.jar older than 2026-12-14 does not simulate a LayeredNetwork over a timespan.']);
end
Tran = LN.Tran;
n = lsn.nidx;
QNt = cell(n, 1);
UNt = cell(n, 1);
TNt = cell(n, 1);
for i = 1:n
    isProc = lsn.type(i) == LayeredNetworkElement.PROCESSOR;
    m = lsn_host_reach_mult(lsn, i);
    u = Tran.ULNt(:, i);
    if m > 1
        u = u / m;
    end
    UNt{i} = tranVal(lsn.names{i}, Tran.t, u);
    if isProc
        QNt{i} = NaN;
        TNt{i} = NaN;
    else
        QNt{i} = tranVal(lsn.names{i}, Tran.t, Tran.QLNt(:, i));
        TNt{i} = tranVal(lsn.names{i}, Tran.t, Tran.TLNt(:, i));
    end
end
end

function v = tranVal(name, t, x)
v = struct();
v.handle = name;
v.t = t(:);
v.metric = x(:);
v.isaggregate = true;
end
