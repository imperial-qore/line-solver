function sig = lal_ssa_signature(self, options)
% SIG = LAL_SSA_SIGNATURE(SELF, OPTIONS) cache key of a LAL SolverSSA run:
% the current model record (so agent mutations are seen), the truncation flag
% and the options.
if nargin < 2, options = self.getOptions(); end
sig = struct('model', self.model.getModel(), ...
    'truncated', isequal(self.model.source_truncated, true), 'options', options);
end
