function result = lal_ctmc_solve(comp, varargin)
% RESULT = LAL_CTMC_SOLVE(COMP, 'maxStates', N, 'maxDenseBytes', B, 'snapshot', MODEL)
%
% Exact finite CTMC analysis of a LAL Composition (MATLAB port of
% line_solver.lal.ctmc.solve_composition). This explicitly enumerated method
% is not an RCAT or product-form solution. The reachable state space is
% decomposed into closed classes, weighted by the absorption probabilities
% from the initial distribution.
%
% RESULT fields: states, probabilities (1xS), stateTable (Agent, State,
% Probability), actionTable (Action, Throughput), compiled, method ('ctmc').
% A resource limit raises LINE:unsupported:StateSpace ('LAL CTMC: ...').
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
o = lal_nv(varargin, {'maxstates','maxdensebytes','snapshot'}, {});
maxStates = lal_getfield(o, 'maxstates', []);
maxBytes = lal_getfield(o, 'maxdensebytes', 256 * 1024 * 1024);
snapshot = lal_getfield(o, 'snapshot', []);
if isempty(snapshot)
    snapshot = comp.getModel();
end
try
    compiled = lal_compile_model(snapshot, 'reachable_only', true, 'max_states', maxStates, ...
        'max_dense_bytes', maxBytes);
catch err
    if strcmp(err.identifier, 'LINE:unsupported:StateSpace')
        error('LINE:unsupported:StateSpace', 'LAL CTMC: %s.', err.message);
    end
    rethrow(err);
end
q = full(compiled.generator);
S = size(q, 1);
% States reachable from the support of the initial distribution
seen = false(1, S);
pending = find(compiled.initialDistribution > 0);
seen(pending) = true;
k = 1;
while k <= numel(pending)
    i = pending(k);
    nxt = find(q(i, :) > 0);
    nxt = nxt(~seen(nxt));
    seen(nxt) = true;
    pending = [pending, nxt]; %#ok<AGROW>
    k = k + 1;
end
reachable = find(seen);
qr = q(reachable, reachable);
G = qr; G(1:size(G,1)+1:end) = 0;
labels = conncomp(digraph(G > 0), 'Type', 'strong');
closed = {};
for c = unique(labels)
    members = find(labels == c);
    others = find(labels ~= c);
    if ~any(any(G(members, others) > 0))
        closed{end+1} = members; %#ok<AGROW>
    end
end
recurrent = unique([closed{:}]);
transient = setdiff(1:numel(reachable), recurrent);
w0 = compiled.initialDistribution(reachable);
weights = zeros(1, numel(closed));
for c = 1:numel(closed)
    members = closed{c};
    weights(c) = sum(w0(members));
    if ~isempty(transient)
        flow = sum(qr(transient, members), 2);
        absorption = (-qr(transient, transient)) \ flow;
        weights(c) = weights(c) + w0(transient) * absorption;
    end
end
probs = zeros(1, S);
for c = 1:numel(closed)
    rec = reachable(closed{c});
    if numel(rec) == 1
        probs(rec) = weights(c);
    else
        pic = ctmc_solve(q(rec, rec));
        probs(rec) = weights(c) * reshape(pic, 1, []);
    end
end
result = lal_result_tables(snapshot, compiled, probs, 'ctmc');
result.compiled = compiled;
end
