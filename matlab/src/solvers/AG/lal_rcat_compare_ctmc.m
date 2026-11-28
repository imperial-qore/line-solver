function cmp = lal_rcat_compare_ctmc(comp, snapshot, result, maxStates)
% CMP = LAL_RCAT_COMPARE_CTMC(COMP, SNAPSHOT, RESULT, MAXSTATES)
%
% Numerically compare the product of the agent marginals (or of the group
% distributions of a grouped result) with the exact finite CTMC (port of
% lal_rcat.compare_with_ctmc). The errors max_probability_error,
% total_variation and generator_residual compare the product CONDITIONED on
% the reachable states. Conditioning can hide product mass on states the
% CTMC never reaches, so that mass is reported as unreachable_product_mass,
% and unconditioned_total_variation compares the raw product, counting the
% unreachable mass as error. MAXSTATES is [] (no limit) or a positive
% integer.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if ~isempty(maxStates) && ~(isscalar(maxStates) && isnumeric(maxStates) && maxStates == round(maxStates) && maxStates > 0)
    line_error('LINE:input:Argument', mfilename, 'max_states must be None or a positive integer');
end
exact = lal_ctmc_solve(comp, 'maxStates', maxStates, 'snapshot', snapshot);
names = {snapshot.agents.name};
S = size(exact.states, 1);
product = ones(S, 1);
groups = [];
if isfield(result.diagnostics, 'group_distributions')
    groups = result.diagnostics.group_distributions;
end
approx = result.stateTable;
if ~isempty(groups)
    for g = 1:numel(groups)
        [~, positions] = ismember(groups(g).agents, names);
        keys = cellfun(@(row) strjoin(row, char(0)), groups(g).states, 'UniformOutput', false);
        for s = 1:S
            hit = find(strcmp(keys, strjoin(exact.states(s, positions), char(0))), 1);
            if isempty(hit)
                product(s) = 0;
            else
                product(s) = product(s) * groups(g).probabilities(hit);
            end
        end
    end
else
    for s = 1:S
        for a = 1:numel(names)
            row = strcmp(approx.Agent, names{a}) & strcmp(approx.State, exact.states{s, a});
            product(s) = product(s) * approx.Probability(find(row, 1));
        end
    end
end
p = reshape(exact.probabilities, [], 1);
mass = sum(product);
if ~isfinite(mass)
    line_error('LINE:input:Argument', mfilename, 'The product of agent marginals is not finite on the reachable states');
end
% The marginals (or group distributions) each sum to one, so the product has
% unit mass over the full product space; what is missing here sits on
% unreachable states.
unreachable = max(0, 1 - mass);
unconditionedTV = (sum(abs(product - p)) + unreachable) / 2;
if mass <= 0
    line_error('LINE:input:Argument', mfilename, 'The product of agent marginals has no mass on the reachable states');
end
product = product / mass;
difference = product - p;
q = full(exact.compiled.generator);
ex = exact.stateTable;
marginalError = 0;
for r = 1:height(approx)
    hit = find(strcmp(ex.Agent, approx.Agent{r}) & strcmp(ex.State, approx.State{r}), 1);
    if ~isempty(hit) % labels on one side only are skipped, as pandas max does
        marginalError = max(marginalError, abs(approx.Probability(r) - ex.Probability(hit)));
    end
end
actionError = 0;
ea = exact.actionTable;
aa = result.actionTable;
for r = 1:height(ea)
    hit = find(strcmp(aa.Action, ea.Action{r}), 1);
    if ~isempty(hit)
        actionError = max(actionError, abs(aa.Throughput(hit) - ea.Throughput(r)));
    end
end
cmp = struct('states', S, 'reachable_product_mass', mass, ...
    'unreachable_product_mass', unreachable, ...
    'unconditioned_total_variation', unconditionedTV, ...
    'max_probability_error', max(abs(difference)), ...
    'max_marginal_error', marginalError, ...
    'max_action_throughput_error', actionError, ...
    'total_variation', sum(abs(difference)) / 2, ...
    'generator_residual', norm(product' * q, 1), ...
    'numerical_comparison_only', true);
end
