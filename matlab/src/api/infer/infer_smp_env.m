function env = infer_smp_env(fit, models, varargin)
% ENV = INFER_SMP_ENV(FIT, MODELS, ...)
%
% The Environment of a semi-Markov fit returned by INFER_SMP, with MODELS{e}
% the Network of stage e (E networks with the same stateful nodes). An
% 'intensity' fit becomes competing arcs (addTransition), each the fitted
% latent clock of its transition; a 'sojourn' fit becomes kernel arcs
% (addKernelTransition) with the fitted embedded probability and conditional
% sojourn law. Either is solved by SolverENV method 'smp'.
%
% OPTIONS (name/value):
%   'name'   environment name (default 'SMPFit')
%   'names'  1 x E cell of stage names (default 'S1'..'SE')
%   'types'  1 x E cell of stage types (default 'stage'), e.g. 'UP'/'DOWN' for
%            Environment.getReliabilityTable
%   'z'      a covariate vector (p x 1) at which to evaluate the
%            proportional-hazards factors (default 0, the baseline). Only
%            'exp' and 'weibull' arcs stay in their family under a factor, so
%            a 'gamma' or 'lognormal' arc with a covariate effect is refused
%            for z ~= 0.
%
% See also INFER_SMP, ENVIRONMENT, SOLVERENV.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

E = fit.nstates;
opt = struct('name', 'SMPFit', 'names', {{}}, 'types', {{}}, 'z', []);
for k = 1:2:numel(varargin)
    name = lower(char(varargin{k}));
    if ~isfield(opt, name) || k + 1 > numel(varargin)
        line_error(mfilename, sprintf('unknown or valueless option %s', char(varargin{k})));
    end
    opt.(name) = varargin{k+1};
end
if ~iscell(models) || numel(models) ~= E
    line_error(mfilename, sprintf('MODELS must be a cell of %d networks, one per state.', E));
end
names = opt.names;
if isempty(names)
    names = arrayfun(@(e) sprintf('S%d', e), 1:E, 'UniformOutput', false);
end
types = opt.types;
if isempty(types)
    types = repmat({'stage'}, 1, E);
end
if numel(names) ~= E || numel(types) ~= E
    line_error(mfilename, sprintf('''names'' and ''types'' must have %d entries.', E));
end
z = opt.z(:);
if isempty(z)
    z = zeros(fit.ncov, 1);
end
if numel(z) ~= fit.ncov
    line_error(mfilename, sprintf('''z'' must have %d entries, one per covariate.', fit.ncov));
end
env = Environment(opt.name, E);
for e = 1:E
    env.addStage(names{e}, types{e}, models{e});
end
for a = 1:numel(fit.arcs)
    arc = fit.arcs(a);
    d = infer_smp_family(arc.family, 'dist', arc.theta, arc.beta(:).' * z);
    if strcmp(fit.approach, 'sojourn')
        env.addKernelTransition(names{arc.from}, names{arc.to}, arc.prob, d);
    else
        env.addTransition(names{arc.from}, names{arc.to}, d);
    end
end
end
