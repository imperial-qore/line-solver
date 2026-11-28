function sig = lal_ctmc_signature(self, options)
% SIG = LAL_CTMC_SIGNATURE(SELF, OPTIONS) cache key of a LAL SolverCTMC run:
% the current model record (so agent mutations are seen), the truncation flag
% and the options the analysis reads.
if nargin < 2, options = self.getOptions(); end
sig = struct('model', self.model.getModel(), ...
    'truncated', isequal(self.model.source_truncated, true), ...
    'method', lower(char(options.method)), 'maxstates', options.ctmc_max_states, ...
    'timespan', options.timespan, 'init_sol', options.init_sol, 'config', options.config);
end
