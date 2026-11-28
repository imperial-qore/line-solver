function diagnostics = getMAMDiagnostics(self, varargin)
% DIAGNOSTICS = GETMAMDIAGNOSTICS(SELF, 'compare_ctmc', TF, 'max_states', N)
% Diagnostics of the LAL MAM analysis: method, exactness, truncation,
% residual and its kind, fallback reason, traffic fit, approximation,
% convergence and the lowering-specific notes. With 'compare_ctmc' true a
% finite composition is also compared with the exact finite CTMC limited
% to 'max_states' reachable states (default 1000), in field
% ctmc_comparison.
if ~isa(self.model, 'Composition')
    line_error('LINE:unsupported:Model', mfilename, 'MAM composition diagnostics require a LAL composition.');
end
p = inputParser;
p.addParameter('compare_ctmc', false);
p.addParameter('max_states', 1000);
p.parse(varargin{:});
res = lal_mam_ensure(self);
diagnostics = struct('method', res.method, 'exact', res.exact, 'truncated', res.truncated, ...
    'residual', res.residual, ...
    'residual_kind', lal_mam_field(res, 'residual_kind', 'stationary_balance'), ...
    'fallback_reason', res.fallback_reason, 'traffic', res.traffic, ...
    'approximation', lal_mam_field(res, 'approximation', []), ...
    'converged', lal_mam_field(res, 'converged', []), ...
    'phase_dependent_routing', {lal_mam_field(res, 'phase_dependent_routing', {})}, ...
    'correlated_service_reset', {lal_mam_field(res, 'correlated_service_reset', {})}, ...
    'unavailable_clock_phases', {lal_mam_field(res, 'unavailable_clock_phases', {})}, ...
    'unavailable_busy_probabilities', {lal_mam_field(res, 'unavailable_busy_probabilities', {})}, ...
    'native_time_scale', lal_mam_field(res, 'native_time_scale', []), ...
    'native_time_scales', lal_mam_field(res, 'native_time_scales', []), ...
    'poissonised_visit_excess', lal_mam_field(res, 'poissonised_visit_excess', struct()), ...
    'native_internal_fitting', lal_mam_field(res, 'native_internal_fitting', []));
if logical(p.Results.compare_ctmc)
    snapshot = self.result.lalSignature.model;
    if any(arrayfun(@(a) logical(a.unbounded_queue), snapshot.agents))
        line_error('LINE:unsupported:Model', mfilename, 'CTMC comparison requires a finite composition.');
    end
    reference = lal_ctmc_solve(self.model, 'maxStates', p.Results.max_states, 'snapshot', snapshot);
    mamStates = res.state_table(:, {'Agent', 'State', 'Probability'});
    mamStates.Properties.VariableNames{'Probability'} = 'Probability_mam';
    refStates = reference.stateTable(:, {'Agent', 'State', 'Probability'});
    refStates.Properties.VariableNames{'Probability'} = 'Probability_ctmc';
    states = innerjoin(mamStates, refStates, 'Keys', {'Agent', 'State'});
    mamActions = res.action_table(:, {'Action', 'Throughput'});
    mamActions.Properties.VariableNames{'Throughput'} = 'Throughput_mam';
    refActions = reference.actionTable(:, {'Action', 'Throughput'});
    refActions.Properties.VariableNames{'Throughput'} = 'Throughput_ctmc';
    actions = innerjoin(mamActions, refActions, 'Keys', 'Action');
    states.AbsoluteError = abs(states.Probability_mam - states.Probability_ctmc);
    actions.AbsoluteError = abs(actions.Throughput_mam - actions.Throughput_ctmc);
    diagnostics.ctmc_comparison = struct('states', states, 'actions', actions, ...
        'max_state_error', max([states.AbsoluteError(~isnan(states.AbsoluteError)); -Inf]), ...
        'max_action_error', max([actions.AbsoluteError(~isnan(actions.AbsoluteError)); -Inf]), ...
        'compared_state_rows', sum(~isnan(states.AbsoluteError)), ...
        'unavailable_state_rows', sum(isnan(states.AbsoluteError)), ...
        'compared_action_rows', sum(~isnan(actions.AbsoluteError)), ...
        'unavailable_action_rows', sum(isnan(actions.AbsoluteError)), ...
        'reference_states', numel(reference.probabilities));
    if isinf(diagnostics.ctmc_comparison.max_state_error), diagnostics.ctmc_comparison.max_state_error = NaN; end
    if isinf(diagnostics.ctmc_comparison.max_action_error), diagnostics.ctmc_comparison.max_action_error = NaN; end
end
end

function v = lal_mam_field(s, name, default)
if isfield(s, name)
    v = s.(name);
else
    v = default;
end
end
