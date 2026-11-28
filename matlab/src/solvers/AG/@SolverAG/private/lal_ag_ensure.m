function lal = lal_ag_ensure(self)
% LAL = LAL_AG_ENSURE(SELF) the cached LAL analysis, rerun when the model
% record, truncation flag or options changed since the last run.
sig = lal_ag_signature(self);
if isempty(self.result) || ~isstruct(self.result) || ~isfield(self.result, 'lal') ...
        || ~lal_signature_equal(self.result.lalSignature, sig)
    self.runAnalyzer();
end
lal = self.result.lal;
end
