function e = ldesQuantileCI(series, percentiles, alpha, method)
% E = LDESQUANTILECI(SERIES, PERCENTILES, ALPHA, METHOD)
%
% Steady-state quantile point estimates and confidence intervals of one
% (station, class) response time series, by the sim API's fixed-sample-size
% procedures.
%
% METHOD 'fquest': SERIES is a vector, the departure-ordered samples of one run,
% handed to sim_fquest.
% METHOD 'firquest': SERIES is a cell of R >= 2 vectors, one per replication,
% each in departure order. sim_firquest needs equal lengths, so every
% replication is cut to the shortest one by dropping its TAIL: the replications
% stay independent and the start of each, where the procedure detects the
% warmup, is untouched.
%
% The series are used raw, warmup included and unsorted: both procedures
% delete the warmup themselves (the first batch after the von Neumann growth
% loop), so an MSER cut here would remove it twice.
%
% PERCENTILES are fractions in (0,1); ALPHA = 1 - confidence level.
%
% E has fields values, lower, upper, halfwidth, heuristic (1 x numel(p) each),
% samples (observations used: the series length, or the trimmed length times R)
% and tooShort. When the procedure rejects the series as too short for its
% batching (its "too short" / "too few" / "at least ... needed" input errors),
% tooShort is true, values is the empirical quantile of ALL the samples by the
% sim API's own order-statistic estimator x_(ceil(n*p)), and lower/upper/
% halfwidth are NaN: an interval the procedure cannot justify is not faked.
% Any other error propagates.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

np = numel(percentiles);
e = struct('values', nan(1, np), 'lower', nan(1, np), 'upper', nan(1, np), ...
    'halfwidth', nan(1, np), 'heuristic', false(1, np), 'samples', 0, ...
    'tooShort', false);

switch method
    case 'fquest'
        Y = double(series(:));
        e.samples = numel(Y);
        allSamples = Y;
    case 'firquest'
        R = numel(series);
        lens = cellfun(@numel, series);
        n = min(lens);
        Y = zeros(n, R);
        for r = 1:R
            col = double(series{r}(:));
            Y(:, r) = col(1:n);
        end
        e.samples = n * R;
        allSamples = cell2mat(cellfun(@(v) double(v(:)), series(:), 'UniformOutput', false));
    otherwise
        line_error('LINE:internal:Argument', mfilename, 'Unknown quantile procedure ''%s''.', method);
end

for k = 1:np
    p = percentiles(k);
    try
        if strcmp(method, 'fquest')
            res = sim_fquest(Y, p, alpha);
        else
            res = sim_firquest(Y, p, alpha);
        end
    catch ME
        if ~isTooShort(ME)
            rethrow(ME);
        end
        e.tooShort = true;
        break
    end
    e.values(k) = res.estimate;
    e.lower(k) = res.lower;
    e.upper(k) = res.upper;
    e.halfwidth(k) = res.halfwidth;
    e.heuristic(k) = logical(res.heuristic);
end

if e.tooShort
    % The procedure rejects on length, not on p, so one rejection holds for
    % every percentile: report the point estimates alone, for all of them.
    x = sort(allSamples);
    nx = numel(x);
    e.values = nan(1, np);
    if nx > 0
        for k = 1:np
            e.values(k) = x(max(1, ceil(nx * percentiles(k))));
        end
    end
    e.lower = nan(1, np);
    e.upper = nan(1, np);
    e.halfwidth = nan(1, np);
    e.heuristic = false(1, np);
end
end

function tf = isTooShort(ME)
% TF = ISTOOSHORT(ME)
% The sample-size rejections of sim_fquest / sim_firquest. They are raised with
% the legacy line_error(caller, msg) form, so only the message identifies them.
msg = ME.message;
tf = ~isempty(regexp(msg, 'too short|too few|at least \d+ are needed', 'once'));
end
