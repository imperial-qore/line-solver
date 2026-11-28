function comp = lal_mam_composition(self)
% COMP = LAL_MAM_COMPOSITION(SELF) the composition the user gave SolverMAM:
% the original one when its embedded network was lowered (lal_mam_lower),
% since action lookups resolve node actions against the embedded model.
comp = self.model;
if ~isempty(self.lalOriginal_)
    comp = self.lalOriginal_;
end
end
