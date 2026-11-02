function wf = ssa_warmupfrac(sn, options)
% WF = SSA_WARMUPFRAC(SN, OPTIONS)
%
% @brief Effective warmup (initial-transient) discard fraction of an SSA run
% @param sn Network structure
% @param options Solver options; options.config.warmupfrac may be unset ([])
% @return wf Fraction of the requested samples (firings) whose tallies are discarded
%
% An explicit options.config.warmupfrac is honoured as given, 0 included. When
% it is unset the rule is the same in all four codebases: a STEADY-STATE run
% (infinite options.timespan end) of a model with at least one OPEN class drops
% the first 20% of its samples, the LDES default, and any other run drops none.
% An open model starts EMPTY, far from its stationary load, so on a heavily
% loaded queue the first stretch of the path holds fewer jobs than the
% stationary mean and biases QN low. A closed model starts at a feasible state of its fixed
% population and the transient is short against the run, so it keeps every
% sample. A transient run (finite timespan) and a sample path keep every
% sample, since the initial transient is what they are asked for.
wf = [];
if isfield(options, 'config') && isstruct(options.config) && isfield(options.config, 'warmupfrac')
    wf = options.config.warmupfrac;
end
if ~isempty(wf)
    wf = max(0.0, min(0.99, wf));
    return
end
steady = ~isfield(options, 'timespan') || isempty(options.timespan) || isinf(options.timespan(end));
if steady && any(isinf(sn.njobs))
    wf = 0.2;
else
    wf = 0.0;
end
end
