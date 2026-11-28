function [result, ok, reason] = lal_rcat_certify_result(original, result, tol)
% [RESULT, OK, REASON] = LAL_RCAT_CERTIFY_RESULT(SNAPSHOT, RESULT, TOL)
%
% Replace an approximate RCAT solution (lal_rcat_solve) with an exactly
% verified one when lal_certificate succeeds (port of
% lal_rcat.certify_result). On success RESULT carries the certified rates,
% marginals and throughputs, rcatResidual 0, exact true and method 'rcat'.
% On failure RESULT is returned unchanged and REASON names the obstacle.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
ok = false;
if ~result.converged
    reason = 'The reversed-rate fixed point did not converge.';
    return
end
[snapshot, ~, reason] = lal_rcat_lower_minimum(original);
if isempty(snapshot)
    return
end
[proof, reason] = lal_certificate(snapshot, result.reversedRates, tol);
if isempty(proof)
    return
end
agents = snapshot.agents;
rates = proof.rates;
marginals = proof.marginals;
result.reversedRates = cellfun(@double, rates);
probs = [];
for k = 1:numel(marginals)
    probs = [probs; reshape(cellfun(@double, marginals{k}), [], 1)]; %#ok<AGROW>
end
result.stateTable.Probability = probs;
[renFrom, renTo] = lal_ag_renames(result.diagnostics.transformations);
keys = {}; vals = [];
for k = 1:numel(agents)
    t = agents(k).transitions;
    for lab = lal_ag_active_labels(agents(k))
        v = lal_rational(0);
        for q = 1:numel(t)
            if strcmp(t(q).role, 'active') && strcmp(t(q).action, lab{1})
                v = v + marginals{k}{find(strcmp(agents(k).states, t(q).source), 1)} * ...
                    lal_rational.fromDouble(t(q).value);
            end
        end
        key = [agents(k).name '.' lab{1}];
        r = find(strcmp(renFrom, key), 1);
        if ~isempty(r), key = renTo{r}; end
        hit = find(strcmp(keys, key), 1);
        if isempty(hit)
            keys{end+1} = key; %#ok<AGROW>
            vals(end+1) = double(v); %#ok<AGROW>
        else
            vals(hit) = double(v);
        end
    end
end
labels = result.actionTable.Action;
tput = zeros(numel(labels), 1);
for e = 1:numel(labels)
    tput(e) = vals(strcmp(keys, labels{e}));
end
result.actionTable.Throughput = tput;
result.rcatResidual = 0;
result.exact = true;
result.method = 'rcat';
result.diagnostics.product_form_certified = true;
result.diagnostics.certificate_reason = [];
result.diagnostics.certificate_type = 'exact rational local balance';
result.diagnostics.irreducibility_proof = proof.irreducibility;
result.diagnostics.certificate_rates = cellfun(@char, rates, 'UniformOutput', false);
for s = 1:min(numel(result.diagnostics.actions), numel(rates))
    a = result.diagnostics.actions{s};
    a.effective_rate = double(rates{s});
    a.reversed_rates_by_state = repmat(double(rates{s}), size(a.reversed_rates_by_state));
    a.reversed_rate_residual = 0;
    result.diagnostics.actions{s} = a;
end
prov = result.stateTable.Properties.UserData;
prov.method = 'rcat';
prov.exact = true;
prov.product_form_certified = true;
prov.rcat_residual = 0;
result.stateTable.Properties.UserData = prov;
result.actionTable.Properties.UserData = prov;
ok = true;
reason = '';
end
