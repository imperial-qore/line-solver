function [J, rhs, vars, equilibria] = getJacobian(self, options)
% [J, RHS, VARS, EQUILIBRIA] = GETJACOBIAN(OPTIONS)
%
% Jacobian of the mean-field ODE right-hand side, d f_i / d x_j, as a cell
% matrix of expression strings, computed exactly by the computer algebra
% backend (see SAGE.m).
%
% The Jacobian is what tells a fixed point apart from a limit cycle and gives
% the local convergence rate of the fluid approximation, neither of which a
% numerical integration reports. EQUILIBRIA, returned only when asked for as a
% fourth output, are the nonnegative solutions of f(x) = 0 together with the
% population of every closed chain (and the mass at every Source), which the
% drift conserves but f(x) = 0 alone cannot see; they can be empty when the
% system is beyond what the backend solves in closed form, which is a
% limitation of the solve and not an assertion that none exist.
%
% Only smooth drifts have a Jacobian: see getSymbolicDrift, which refuses the
% min-scaled methods by name rather than returning a one-sided derivative.
%
% @param self The SolverFLD instance
% @param options Solver options (optional, defaults to the solver's own)
% @return J Cell matrix of expressions, J{i,j} = d f_i / d x_j
% @return rhs The drift itself, one expression per state variable
% @return vars The state variable names
% @return equilibria Struct array of solutions of f(x) = 0 (optional)
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.


[served, J, rhs, vars, equilibria] = LineBackend.serve(self, 'fldGetJacobian', nargout >= 4);
if served
    return
end

if nargin < 2 || isempty(options)
    options = self.getOptions();
end
[rhs, vars, sys] = self.getSymbolicDrift(options);
% Each closed chain's population (and each Source's mass) is conserved by the
% drift but invisible to f(x) = 0: without these equations a closed model's
% equilibria are a continuum, which the backend returns as a free-parameter
% family or, on p-norm radicals, never finishes solving.
constraints = {};
if nargout >= 4
    constraints = conservationConstraints(sys, self.getStruct(), vars);
end

backend = 'auto';
if isfield(options, 'config') && isfield(options.config, 'symbolic')
    backend = options.config.symbolic;
end
url = SAGE.resolve(backend);
if isempty(url)
    url = SAGE.require();
end

want = {'jacobian'};
if nargout >= 4
    want{end+1} = 'equilibria';
end
timeout = 300;
if isfield(options, 'config') && isfield(options.config, 'symbolic_timeout')
    timeout = options.config.symbolic_timeout;
end
[J, ~, equilibria] = SAGE.fluidODEs(rhs, vars, want, url, timeout, constraints, 'nonnegative');
end

function cons = conservationConstraints(sys, sn, vars)
% Linear invariants of the exported drift, as expressions g(x) = 0: the jobs
% of every closed chain over its non-Source states, and the mass at each
% (Source, class) -- zero in the W form, one in the J form, where the Source's
% phases carry a unit mass (as python symodes.conservation_constraints).
sv = sys.stateStation(:); sc = sys.stateClass(:); sp = sys.statePhase(:);
isSource = sn.sched(sv) == SchedStrategy.EXT;
isSource = isSource(:);
cons = {};
for c = 1:size(sn.chains, 1)
    classes = find(sn.chains(c, :));
    if isempty(classes) || ~all(isfinite(sn.njobs(classes)))
        continue
    end
    states = find(~isSource & ismember(sc, classes))';
    if ~isempty(states)
        cons{end+1} = sprintf('%s - %s', strjoin(vars(states), ' + '), num2char(sum(sn.njobs(classes)))); %#ok<AGROW>
    end
end
srcMass = double(strcmp(sys.form, 'J'));
keys = unique([sv(isSource), sc(isSource)], 'rows');
for g = 1:size(keys, 1)
    states = find(isSource & sv == keys(g,1) & sc == keys(g,2))';
    cons{end+1} = sprintf('%s - %s', strjoin(vars(states), ' + '), num2char(srcMass*sum(sp(states) == 1))); %#ok<AGROW>
end
end

function s = num2char(v)
% Decimal text the symbolic backend reads as an exact rational.
if v == round(v) && abs(v) < 1e15
    s = sprintf('%d', round(v));
else
    s = sprintf('%.17g', v);
end
end
