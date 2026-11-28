function [infGen, eventFilt, ev] = getGenerator(self, options)
% [INFGEN, EVENTFILT] = GETGENERATOR()

% [infGen, eventFilt] = getGenerator(self)
% returns the infinitesimal generator of the CTMC and the
% associated filtration for each event

if nargin>1 && islogical(options)
    line_warning(mfilename,'getGenerator(boolean) is now deprecated - remove the boolean argument.\n');
    options = self.getOptions;
elseif nargin<2
    options = self.getOptions;
end

if isa(self.model, 'Composition')
    % LAL composition: the explicit generator, one event filter per action
    % (in getEventLabels order) and the action labels.
    lal = lal_ctmc_ensure(self);
    if strcmp(lal.method, 'mdd')
        line_error('LINE:unsupported:Metric', mfilename, 'MDD aggregation does not construct a joint generator.');
    end
    infGen = lal.infGen;
    eventFilt = lal.eventFilt;
    ev = lal.eventLabels;
    return
end

if self.isChainSolver()
    % Chain mode: the generator is the user-supplied one (P-I for a DTMC).
    % There is no event filtration, since transitions carry no event labels.
    if isempty(self.result) || ~isfield(self.result,'infGen')
        self.runAnalyzer(options);
    end
    infGen = self.result.infGen;
    eventFilt = {};
    ev = {};
    return
end

[served, infGen, eventFilt, ev] = LineBackend.serve(self, 'ctmcGetGenerator');
if served
    return
end

sn = self.getStruct;

% Note: hide_immediate now selectively preserves Cache immediate transitions
% in solver_ctmc.m, so we no longer need to disable it entirely for Cache nodes

% A fork-join model is generated on its tag-augmented copy, as runAnalyzer does.
% Without the augmentation the population lattice yields an empty local space
% for the Join, and the generator below came back 0x0 with no error raised: a
% caller then reads a vacuous chain as if it were the model. See BUGS.md BUG-88.
[sn, options] = self.fjAugment(sn, options);

if isempty(self.result) || ~isfield(self.result,'infGen')
    %line_warning(mfilename,'The model has not been cached. Running SolverCTMC state space generator.');
    [InfGen,StateSpace,StateSpaceAggr,EventFiltration,~,~,sn,AuxFiltration] = solver_ctmc(sn, options);
    if isempty(InfGen)
        line_error('LINE:unsupported:Structure', mfilename, ['SolverCTMC generated an EMPTY infinitesimal generator for this model. ' ...
            'A 0x0 generator is a solver limitation, not a valid chain: every caller that loops over its ' ...
            'states would silently do nothing.']);
    end
    self.result.infGen = InfGen;
    self.result.space = StateSpace;
    self.result.spaceAggr = StateSpaceAggr;
    self.result.nodeSpace = sn.space;
    self.result.eventFilt = EventFiltration;
    % The derived filtrations are cached in their OWN field: eventFilt is
    % paired one-to-one with sn.sync (the count is asserted by callers) and
    % is summed as D1 in sample.m, so a START that rides on an existing arc
    % must not join it. See getEventFiltration.
    self.result.auxFilt = AuxFiltration;
end
infGen = self.result.infGen;
eventFilt = self.result.eventFilt;
ev = sn.sync;
end
