function lal_ssa_refuse_path(self)
% LAL_SSA_REFUSE_PATH(SELF) refuse the sample-path getters on a LAL
% Composition, whose SSA reports only time-averaged state and action tables
% (the state-probability getters refuse in LAL_SSA_REFUSE_STATES).
if isa(self.model, 'Composition')
    line_error('LINE:unsupported:Analysis', mfilename, 'LAL SSA sample paths are not yet exposed.');
end
end
