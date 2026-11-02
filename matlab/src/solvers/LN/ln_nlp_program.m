function [P, cfg, res, x] = ln_nlp_program(self)
% [P, CFG, RES, X] = LN_NLP_PROGRAM(SELF)
%
% Build the QD-AMVA nonlinear program of SolverLN SELF's model (LQN_EXPORT_NLP)
% and root it, under the settings read off SELF.options.config:
%
%   lld          struct or containers.Map {station name: expression in n}
%   nlp_alpha    softmin sharpness (20)
%   nlp_fork     'refuse' (default) or 'exp', how an AND-fork block is treated
%   nlp_warm     warm sweeps at the bottom of the Newton ladder (0); a floor,
%                not a cap, since solve() escalates on its own
%   nlp_maxiter  budget of the fallback descent (3000). iter_max bounds the
%                layered FIXED POINT, which this program does not run
%
% Shared by method='nlp' (SOLVER_LN_NLP_ANALYZER) and warmstart='nlp'
% (LN_NLP_WARM_START), so the two can never root different programs. X is the
% solution clipped to the bounds, RES the solve() record.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

cfg = struct('lld', [], 'alpha', 20.0, 'fork', 'refuse', 'warm', 0, 'maxiter', 3000);
c = struct();
if isstruct(self.options) && isfield(self.options, 'config') && isstruct(self.options.config)
    c = self.options.config;
end
if isfield(c, 'lld') && ~isempty(c.lld)
    if ~(isstruct(c.lld) || isa(c.lld, 'containers.Map'))
        line_error('LINE:unsupported:NlpExport', mfilename, ['options.config.lld must be a struct ' ...
            'or containers.Map of {station name: expression in n}, got %s'], class(c.lld));
    end
    cfg.lld = c.lld;
end
if isfield(c, 'nlp_alpha') && ~isempty(c.nlp_alpha)
    cfg.alpha = double(c.nlp_alpha);
end
if isfield(c, 'nlp_fork') && ~isempty(c.nlp_fork)
    cfg.fork = c.nlp_fork;
end
if isfield(c, 'nlp_warm') && ~isempty(c.nlp_warm)
    cfg.warm = floor(double(c.nlp_warm));
end
if isfield(c, 'nlp_maxiter') && ~isempty(c.nlp_maxiter)
    cfg.maxiter = floor(double(c.nlp_maxiter));
end

name = '';
if ~isempty(self.model)
    name = char(self.model.getName());
end
P = lqn_export_nlp(self.lqn, 'lld', cfg.lld, 'alpha', cfg.alpha, 'fork', cfg.fork, 'name', name);
line_debug('LN nlp: %d variables, %d equalities, %d inequalities, %d residuals', ...
    P.NVAR, size(P.AEQ, 1), size(P.AUB, 1), P.NRES);
res = P.solve(cfg.warm, cfg.maxiter);
x = max(res.x(:), 0);
end
