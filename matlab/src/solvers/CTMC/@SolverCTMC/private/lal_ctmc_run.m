function lal_ctmc_run(self, options)
% LAL_CTMC_RUN(SELF, OPTIONS) SolverCTMC analysis of a LAL Composition.
%
% 'default'/'exact' enumerate the reachable CTMC explicitly (lal_ctmc_solve)
% with max_states = options.ctmc_max_states; 'default' falls back to MDD
% aggregation when that raises LINE:unsupported:StateSpace and MDD supports
% the model. 'mdd' runs lal_mdd_solve with max_states =
% min(ctmc_max_states, 1e5). Both tables carry the provenance struct in
% Properties.UserData (with time = 'discrete' for a MarkovChain part). The
% rewards declared with Composition.setReward are evaluated on the
% stationary law and kept in lal.rewards.
comp = self.model;
method = lower(char(options.method));
[ok, reason] = lal_ctmc_supports(comp, method);
if ~ok
    line_error('LINE:unsupported:Method', mfilename, '%s', reason);
end
if ~lal_native_lang(options, SolverCTMC.defaultOptions())
    line_error('LINE:unsupported:Language', mfilename, 'LAL compositions require lang=''matlab'' for SolverCTMC.');
end
if isfinite(options.timespan(end)) || ~isempty(options.init_sol) ...
        || ~isequaln(options.config, SolverCTMC.defaultOptions().config)
    line_error('LINE:unsupported:Option', mfilename, ['LAL SolverCTMC does not support timespan, init_sol or config options; ', ...
        'use the composition initial distribution and getTranProbSys(t).']);
end
sig = lal_ctmc_signature(self, options);
snapshot = sig.model;
truncated = sig.truncated;
fallbackReason = [];
if ~strcmp(method, 'mdd')
    try
        solved = lal_ctmc_solve(comp, 'maxStates', options.ctmc_max_states, 'snapshot', snapshot);
    catch err
        if ~strcmp(method, 'default') || ~strcmp(err.identifier, 'LINE:unsupported:StateSpace') ...
                || ~lal_ctmc_supports(comp, 'mdd')
            rethrow(err);
        end
        fallbackReason = err.message;
        method = 'mdd';
    end
end
if strcmp(method, 'mdd')
    [stateTable, info] = lal_mdd_solve(snapshot, 'maxStates', min(options.ctmc_max_states, 100000));
    exact = logical(info.noAggregation) && ~truncated;
    approximation = [];
    if ~exact, approximation = 'MDD level aggregation'; end
    stateTable.Properties.UserData = struct('method', 'mdd', 'exact', exact, 'truncated', truncated, ...
        'approximation', approximation, 'fallback_reason', fallbackReason);
    lal = struct('method', 'mdd', 'exact', exact, 'truncated', truncated, ...
        'stateTable', stateTable, 'actionTable', [], 'pi', [], 'infGen', [], 'space', [], ...
        'eventFilt', [], 'eventLabels', [], 'initialDistribution', [], 'mdd', info, ...
        'rewards', [], 'discrete', false);
else
    compiled = solved.compiled;
    prov = struct('method', 'ctmc', 'exact', ~truncated, 'truncated', truncated, 'fallback_reason', []);
    if solved.discrete
        prov.time = 'discrete';   % a MarkovChain part: throughputs are per-step frequencies
    end
    solved.stateTable.Properties.UserData = prov;
    solved.actionTable.Properties.UserData = prov;
    lal = struct('method', 'ctmc', 'exact', ~truncated, 'truncated', truncated, ...
        'stateTable', solved.stateTable, 'actionTable', solved.actionTable, ...
        'pi', solved.probabilities, 'infGen', full(compiled.generator), 'space', {compiled.states}, ...
        'eventFilt', {cellfun(@full, compiled.events, 'UniformOutput', false)}, ...
        'eventLabels', {reshape(compiled.eventLabels, 1, [])}, ...
        'initialDistribution', reshape(compiled.initialDistribution, 1, []), 'mdd', [], ...
        'rewards', solved.rewards, 'discrete', solved.discrete);
end
self.result = struct('solver', self.getName(), 'lal', lal);
self.result.lalSignature = sig;
end
