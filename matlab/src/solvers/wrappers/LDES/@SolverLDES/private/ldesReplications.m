function reps = ldesReplications(options)
% REPS = LDESREPLICATIONS(OPTIONS)
%
% Number of independent replications an LDES solve with OPTIONS runs, i.e. the
% value solveCli passes as --replications (1 means a single run, no flag).
%
% Read from options.replications or options.config.replications. METHOD
% 'para'/'parallel' is a replication count, not a separate engine: it takes the
% count the caller supplied and 8 (options.nreplicas / config.nreplicas) when
% there is none, the default solver_ssa_analyzer_parallel.m uses. solveCli and
% getPerctRespT both read it here, so the procedure chosen for the percentile
% interval (FQUEST vs FIRQUEST) always matches the run the engine actually did.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

reps = opt(options, 'replications', 1);
if isfield(options, 'method') && ischar(options.method) ...
        && any(strcmpi(options.method, {'para','parallel'})) && ~(isnumeric(reps) && isscalar(reps) && reps > 1)
    reps = opt(options, 'nreplicas', 8);
end
if isnumeric(reps) && isscalar(reps) && reps > 1
    reps = round(reps);
else
    reps = 1;
end
end

function v = opt(options, name, default)
% V = OPT(OPTIONS, NAME, DEFAULT)
% Flat field first, then options.config, as solveCli's ldesOpt.
v = default;
if isfield(options, name) && ~isempty(options.(name))
    v = options.(name);
elseif isfield(options, 'config') && isstruct(options.config) ...
        && isfield(options.config, name) && ~isempty(options.config.(name))
    v = options.config.(name);
end
end
