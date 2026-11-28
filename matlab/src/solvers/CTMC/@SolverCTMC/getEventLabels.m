function labels = getEventLabels(self)
% LABELS = GETEVENTLABELS(SELF)
% LAL action names ('Agent.action') in the same order as the event filters
% returned by getGenerator.
if ~isa(self.model, 'Composition')
    line_error('LINE:unsupported:Model', mfilename, 'getEventLabels requires a LAL composition.');
end
lal = lal_ctmc_ensure(self);
if strcmp(lal.method, 'mdd')
    line_error('LINE:unsupported:Metric', mfilename, 'LAL MDD does not expose event filters.');
end
labels = lal.eventLabels;
end
