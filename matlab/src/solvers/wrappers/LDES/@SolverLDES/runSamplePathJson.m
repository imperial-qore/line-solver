function res = runSamplePathJson(self, numEvents)
% RES = RUNSAMPLEPATHJSON(NUMEVENTS)
%
% Run the model ONCE with the LDES engine's exact sample-path export
% (--sample-path NUMEVENTS) and return the parsed `samplePath` block. Fully
% JSON-mediated, as runTransientJson: linemodel_save -> engine subprocess ->
% result.json. The run is one unaveraged replication with no warmup removal and
% no convergence stop; the engine itself enforces that and stops when NUMEVENTS
% rows have been recorded (stoppingReason 'sample_path').
%
% self.result is NOT touched: the solver's previous steady-state result stays
% valid, since a run cut at NUMEVENTS rows is not a steady-state estimate.
%
% NUMEVENTS is a ROW count; a missing or non-positive value takes
% options.samples.
%
% RES has fields, all indexes 1-based (the wire is 0-based):
%   .t             - (N x 1) row epochs; row k is the state OCCUPIED UNTIL t(k)
%                    and the events of step k happen at t(k), as in SolverSSA
%   .statefulNodes - (1 x nsf) node index of each stateful node, stateful order
%   .state         - 1 x nsf cell; {isf} is the (N x W) matrix of LINE State
%                    rows of that node, or [] where the engine refused them
%   .aggr          - 1 x nsf cell; {isf} is the (N x R) per-class job counts
%   .refusals      - 1 x nsf cell; '' or the reason the detailed rows are refused
%   .event         - 1 x E cell of Event objects (t, job, phase filled in; job
%                    NaN when unknown, phase NaN when not applicable)
%   .eventNode     - (1 x E) node index of each event, to filter by node
%   .eventStep     - (1 x E) row index of each event
%   .phases        - (M x R) phases LDES reports per (station, class)
%   .unboundScripts, .simTime, .engine
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

% SolverLDES.getStruct runs the named uncapped-PAS refusal before anything else.
sn = self.getStruct(); %#ok<NASGU>
if isa(self.model, 'LayeredNetwork')
    line_error('LINE:unsupported:SamplePath', mfilename, ...
        'SolverLDES: the exact sample path is not available for LayeredNetwork models.');
end

options = self.getOptions;
if nargin < 2 || isempty(numEvents) || numEvents <= 0
    numEvents = options.samples;
end
numEvents = round(numEvents);
if ~isfinite(numEvents) || numEvents < 1
    line_error('LINE:input:Argument', mfilename, 'The number of sample-path rows must be a positive integer.');
end

% A sample path is one realisation, never an average of replications: drop any
% replication count or parallel method so solveCli emits no --replications.
if isfield(options, 'config') && isstruct(options.config)
    options.config.replications = 1;
    options.config.nreplicas = 1;
end
if isfield(options, 'replications')
    options.replications = 1;
end
if isfield(options, 'method') && ischar(options.method) && any(strcmpi(options.method, {'para','parallel'}))
    options.method = 'default';
end

[data, engine] = self.solveCli(options, {'--sample-path', sprintf('%d', numEvents)});
if ~isstruct(data) || ~isfield(data, 'samplePath') || isempty(data.samplePath)
    line_error('LINE:external:LDES', mfilename, ...
        'SolverLDES: the LDES engine returned no samplePath block for a --sample-path run.');
end
sp = data.samplePath;

res = struct();
res.engine = engine;
res.t = unInf(double(sp.t(:)));
N = numel(res.t);

res.statefulNodes = reshape(double(sp.statefulNodes), 1, []) + 1;
nsf = numel(res.statefulNodes);

res.refusals = repmat({''}, 1, nsf);
if isfield(sp, 'refusals') && iscell(sp.refusals)
    for isf = 1:min(nsf, numel(sp.refusals))
        if ischar(sp.refusals{isf}) || isstring(sp.refusals{isf})
            res.refusals{isf} = char(sp.refusals{isf});
        end
    end
end

res.state = cell(1, nsf);
res.aggr = cell(1, nsf);
for isf = 1:nsf
    res.aggr{isf} = unInf(nodeBlock(sp.aggr, isf, nsf, N));
    if isempty(res.refusals{isf})
        res.state{isf} = unInf(nodeBlock(sp.state, isf, nsf, N));
    end
end

res.phases = [];
if isfield(sp, 'phases') && ~isempty(sp.phases)
    res.phases = ldesJson2mat(sp.phases, [], []);
end
res.unboundScripts = 0;
if isfield(sp, 'unboundScripts') && ~isempty(sp.unboundScripts)
    res.unboundScripts = double(sp.unboundScripts);
end
res.simTime = NaN;
if isfield(sp, 'simTime') && ~isempty(sp.simTime)
    res.simTime = unInf(double(sp.simTime));
end

% events: E x 7 rows [step, t, type, node, class, jobId, phase]
E = ldesJson2mat(sp.events, [], []);
if ~isempty(E) && size(E, 2) ~= 7
    E = reshape(E, [], 7);
end
nE = size(E, 1);
res.event = cell(1, nE);
res.eventNode = zeros(1, nE);
res.eventStep = zeros(1, nE);
for e = 1:nE
    step = E(e, 1) + 1;
    type = E(e, 3);
    node = E(e, 4) + 1;
    jobclass = E(e, 5) + 1;
    if E(e, 5) < 0
        jobclass = NaN;
    end
    job = E(e, 6);
    if job < 0
        job = NaN; % -1 on the wire: the job's identity is not known
    end
    phase = E(e, 7);
    if phase <= 0
        phase = NaN; % 0 on the wire: no phase applies to this event
    end
    % Wire codes are MATLAB's EventType values (ARV 1, DEP 2, PHASE 3,
    % START 15, PREEMPT 16, DROP 17); nothing else may appear.
    if ~any(type == [EventType.ARV, EventType.DEP, EventType.PHASE, ...
            EventType.START, EventType.PREEMPT, EventType.DROP])
        line_error('LINE:internal:SamplePath', mfilename, ...
            sprintf('SolverLDES: unknown sample-path event code %d.', type));
    end
    res.event{e} = Event(type, node, jobclass, NaN, [], E(e, 2), job, phase);
    res.eventNode(e) = node;
    res.eventStep(e) = step;
end
end

function m = nodeBlock(x, isf, nsf, N)
% M = NODEBLOCK(X, ISF, NSF, N)
% Rows of stateful node ISF out of a jsondecode'd per-node list of N x W
% matrices: a cell (ragged widths or a null entry) or a numeric NSF x N x W
% array (jsondecode stacks equally sized matrices along a new first dimension).
if iscell(x)
    xi = x{isf};
    if isempty(xi)
        m = [];
        return;
    end
    if iscell(xi)
        m = ldesJson2mat(xi, [], []);
    else
        m = double(xi);
        if isvector(m) && N == 1
            m = reshape(m, 1, []);
        end
    end
    return;
end
x = double(x);
if nsf == 1 && ndims(x) == 2 && size(x, 1) == N
    m = x; % a single stateful node decoded without the leading dimension
    return;
end
m = reshape(x(isf, :, :), N, []);
end

function x = unInf(x)
% X = UNINF(X)
% The engine writes +-Inf as +-1e999 (parsed as Inf); documents written before
% 2026-11-17 carry +-1e308, so map those sentinels back too.
if isempty(x)
    return;
end
big = abs(x) >= 1e308;
x(big) = sign(x(big)) * Inf;
end
