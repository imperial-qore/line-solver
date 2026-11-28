function [PercRT, PercTable] = getPerctRespT(self, percentiles, jobclass, method)
% [PERCRT, PERCTABLE] = GETPERCTRESPT(SELF, PERCENTILES, JOBCLASS, METHOD)
%
% Steady-state response time percentiles measured by the LDES simulation, each
% with a confidence interval from the sim API's fixed-sample-size quantile
% procedures.
%
% Parameters:
%   percentiles - fractions in (0,1) or percentages (any value > 1 means
%                 percent); default [10 25 50 75 90 95 99]
%   jobclass    - (optional) class name, index or JobClass object
%   method      - (optional) [] or 'default' picks the procedure matching the
%                 run: 'fquest' (sim_fquest) for a single run, 'firquest'
%                 (sim_firquest) when options.replications >= 2. Naming the
%                 procedure that does not match the replication count is an
%                 error. 'forktail' is the analytical fork-join tail of the
%                 base NetworkSolver method.
%
% Returns:
%   PercRT - struct array, one entry per (station, class) with recorded
%            response times (pairs with none, e.g. a Source, are skipped):
%            .station, .class  - node and class names
%            .percentiles      - fractions in (0,1)
%            .values           - point estimates
%            .lower, .upper    - confidence limits
%            .halfwidth        - halfwidth of the interval
%            .heuristic        - true per percentile when the procedure's tests
%                                failed and its fallback interval was used
%            .level            - confidence level
%            .method           - 'fquest' or 'firquest'
%            .samples          - observations used (per replication after
%                                trimming to the shortest, times R)
%   PercTable - Table with columns Station, JobClass, Percentile,
%               ResponseTime, Lower, Upper, Heuristic
%
% The confidence level is options.confint when it enables intervals
% (Solver.parseConfInt), 0.95 otherwise.
%
% The series handed to the procedures are the engine's per-job response times
% in departure order (--respt-samples), warmup INCLUDED: FQUEST and FIRQUEST
% delete the warmup themselves, so no MSER cut is applied and nothing is
% sorted. A single run uses the "respTimeSamples" block; R >= 2 replications
% use the per-replication "respTimeSamplesRep" block, each replication cut at
% its tail to the shortest length since FIRQUEST needs equal lengths.
%
% A pair too short for the procedure keeps its empirical point estimates with
% NaN limits, and a warning names it; see private/ldesQuantileCI.m.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 2 || isempty(percentiles)
    percentiles = [10, 25, 50, 75, 90, 95, 99];
end
if nargin < 3
    jobclass = [];
end
if nargin < 4 || isempty(method)
    method = 'default';
end
method = lower(char(method));

% The analytical fork-join tail is topology-driven, not simulator-specific.
if strcmp(method, 'forktail')
    [PercRT, PercTable] = getPerctRespT@NetworkSolver(self, percentiles, jobclass, method);
    return
end

% A LayeredNetwork has no (station, class) grid of departure-ordered series:
% its response time laws are per entry (getCdfRespT redirects it to the
% ensemble backend, getCdfRespTLN), and those carry no sample path a quantile
% procedure could batch.
if isa(self.model, 'LayeredNetwork')
    line_error('LINE:unsupported:Analysis', mfilename, ['getPerctRespT with confidence intervals needs per-station ' ...
        'response time sample paths, which a LayeredNetwork does not have. Use getCdfRespT for the per-entry ' ...
        'response time distributions.']);
end

percentiles = percentiles(:)';
if any(percentiles > 1)
    percentiles = percentiles / 100;
end
if any(~isfinite(percentiles)) || any(percentiles <= 0) || any(percentiles >= 1)
    line_error('LINE:input:Argument', mfilename, 'Percentiles must lie in (0,1), or in (0,100) as percentages.');
end

options = self.getOptions;
R = ldesReplications(options);
switch method
    case 'default'
        if R >= 2
            method = 'firquest';
        else
            method = 'fquest';
        end
    case 'fquest'
        if R >= 2
            line_error('LINE:input:Method', mfilename, ['Method ''fquest'' is the single-run procedure, but this solve ' ...
                'runs %d replications; use ''firquest'' or the default.'], R);
        end
    case 'firquest'
        if R < 2
            line_error('LINE:input:Method', mfilename, ['Method ''firquest'' needs at least 2 independent ' ...
                'replications, but this solve runs %d; set options.replications >= 2, or use ''fquest'' or the default.'], R);
        end
    otherwise
        line_error('LINE:input:Method', mfilename, ['Unknown percentile method ''%s'' for SolverLDES; use ''default'', ' ...
            '''fquest'' (1 replication), ''firquest'' (>= 2 replications) or ''forktail''.'], method);
end

[confEnabled, level] = Solver.parseConfInt(options.confint);
if ~confEnabled
    level = 0.95;
end
alpha = 1 - level;

sn = self.getStruct;
classes = resolveClasses(sn, jobclass);

PercRT = struct([]);
if GlobalConstants.DummyMode
    PercTable = buildTable(PercRT);
    return
end

data = self.solveCli(options, {'--respt-samples'});
[pooled, perRep] = ldesResptSamples(data, sn.nstations, sn.nclasses);
if isempty(pooled) && isempty(perRep)
    line_error('LINE:unsupported:Analysis', mfilename, ['The LDES run returned no response time samples, so no ' ...
        'percentile can be estimated. Increase options.samples, or use getPerctRespT(...,''forktail'') ' ...
        'for the analytical fork-join tail.']);
end
if R >= 2
    if numel(perRep) ~= R
        line_error('LINE:external:LDES', mfilename, ['The LDES engine ran %d replications but returned %d ' ...
            'per-replication response time series (respTimeSamplesRep); FIRQUEST needs one per replication. ' ...
            'The engine binary predates the block: rebuild common/ldes.jar.'], R, numel(perRep));
    end
end

idx = 0;
for r = classes(:)'
    for ist = 1:sn.nstations
        if R >= 2
            series = cell(1, R);
            for k = 1:R
                series{k} = perRep{k}{ist, r};
            end
            if all(cellfun(@isempty, series))
                continue    % e.g. the Source station, which has no response time
            end
        else
            if ist > size(pooled, 1) || r > size(pooled, 2) || isempty(pooled{ist, r})
                continue
            end
            series = pooled{ist, r};
        end
        est = ldesQuantileCI(series, percentiles, alpha, method);
        stationName = sn.nodenames{sn.stationToNode(ist)};
        if est.tooShort
            if R >= 2
                nobs = sum(cellfun(@numel, series));
            else
                nobs = numel(series);
            end
            line_warning(mfilename, ['Station %s, class %s: %d response time samples are too few for %s, ' ...
                'reporting the empirical percentiles without confidence limits.\n'], ...
                stationName, sn.classnames{r}, nobs, upper(method));
        end
        idx = idx + 1;
        PercRT(idx).station = stationName; %#ok<AGROW>
        PercRT(idx).class = sn.classnames{r};
        PercRT(idx).percentiles = percentiles;
        PercRT(idx).values = est.values;
        PercRT(idx).lower = est.lower;
        PercRT(idx).upper = est.upper;
        PercRT(idx).halfwidth = est.halfwidth;
        PercRT(idx).heuristic = est.heuristic;
        PercRT(idx).level = level;
        PercRT(idx).method = method;
        PercRT(idx).samples = est.samples;
    end
end

% Only once the procedure has run, so citations() names the paper behind the
% interval actually returned (fquest -> lolo.ea23, firquest -> lolo.ea25).
self.lastPerctMethod = method;

if isempty(PercRT)
    line_warning(mfilename, 'The LDES run recorded no response time for the requested class(es).\n');
end
if nargout > 1
    PercTable = buildTable(PercRT);
end
end

function classes = resolveClasses(sn, jobclass)
% CLASSES = RESOLVECLASSES(SN, JOBCLASS)
% Class indexes requested by the caller, by name, index or JobClass object.
if isempty(jobclass)
    classes = 1:sn.nclasses;
elseif ischar(jobclass) || isstring(jobclass)
    classes = find(strcmp(sn.classnames, char(jobclass)));
    if isempty(classes)
        line_error('LINE:input:Argument', mfilename, 'Job class "%s" not found in model.', char(jobclass));
    end
elseif isobject(jobclass) && isprop(jobclass, 'index')
    classes = jobclass.index;
else
    classes = jobclass;
end
end

function PercTable = buildTable(PercRT)
% PERCTABLE = BUILDTABLE(PERCRT)
% One row per (station, class, percentile).
Station = {};
JobClass = {};
Percentile = [];
ResponseTime = [];
Lower = [];
Upper = [];
Heuristic = false(0, 1);
for i = 1:numel(PercRT)
    for p = 1:numel(PercRT(i).percentiles)
        Station{end+1,1} = PercRT(i).station; %#ok<AGROW>
        JobClass{end+1,1} = PercRT(i).class; %#ok<AGROW>
        Percentile(end+1,1) = PercRT(i).percentiles(p); %#ok<AGROW>
        ResponseTime(end+1,1) = PercRT(i).values(p); %#ok<AGROW>
        Lower(end+1,1) = PercRT(i).lower(p); %#ok<AGROW>
        Upper(end+1,1) = PercRT(i).upper(p); %#ok<AGROW>
        Heuristic(end+1,1) = PercRT(i).heuristic(p); %#ok<AGROW>
    end
end
Station = label(Station);
JobClass = label(JobClass);
PercTable = Table(Station, JobClass, Percentile, ResponseTime, Lower, Upper, Heuristic);
end
