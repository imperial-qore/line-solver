function lal = lal_mam_ensure(self)
% LAL = LAL_MAM_ENSURE(SELF) the cached LAL MAM result, rerun when the model
% record, truncation flag or options changed since the last run.
sig = lal_mam_signature(self);
if isempty(self.result) || ~isstruct(self.result) || ~isfield(self.result, 'lal') ...
        || ~lal_signature_equal(self.result.lalSignature, sig)
    self.runAnalyzer();
end
lal = self.result.lal;
end
