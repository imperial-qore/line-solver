function lal = lal_ctmc_ensure(self)
% LAL = LAL_CTMC_ENSURE(SELF) the cached LAL analysis, rerun when the model
% record, truncation flag or options changed since the last run.
sig = lal_ctmc_signature(self);
if isempty(self.result) || ~isstruct(self.result) || ~isfield(self.result, 'lal') ...
        || ~lal_signature_equal(self.result.lalSignature, sig)
    self.runAnalyzer();
end
lal = self.result.lal;
end
