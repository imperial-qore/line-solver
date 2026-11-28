function [stateSpace,localStateSpace] = getStateSpace(self, options)
% [STATESPACE, LOCALSTATESPACE] = GETSTATESPACE()
% 
% STATESPACE: MODEL STATE SPACE
% LOCALSTATESPACE: MARGINAL STATE SPACE LOCAL TO EACH NODE

if nargin<2
    options = self.getOptions;
end

if isa(self.model, 'Composition')
    % LAL composition: joint states as a cellstr (one column per agent), and
    % the per-agent columns as the local spaces.
    lal = lal_ctmc_ensure(self);
    if strcmp(lal.method, 'mdd')
        line_error('LINE:unsupported:Metric', mfilename, 'MDD aggregation does not return the joint state space.');
    end
    stateSpace = lal.space;
    localStateSpace = arrayfun(@(i) stateSpace(:, i), 1:size(stateSpace, 2), 'UniformOutput', false);
    return
end

if self.isChainSolver()
    % Chain mode: the state space is the one attached to the chain, or the
    % state indices when the user supplied none. There are no local spaces.
    if isempty(self.result) || ~isfield(self.result,'space')
        self.runAnalyzer(options);
    end
    stateSpace = self.result.space;
    localStateSpace = {stateSpace};
    return
end

[served, stateSpace, localStateSpace] = LineBackend.serve(self, 'ctmcGetStateSpace', nargout);
if served
    return
end

sn = self.getStruct;

% A fork-join model is enumerated on its tag-augmented copy, as runAnalyzer
% does: the population lattice below cannot represent a fork firing and would
% return an empty space. The local spaces then belong to the augmented chain,
% which carries one extra stateful node (the Fork). See BUGS.md BUG-88.
[~, ~, isFJ] = self.fjAugment(sn, options);

if isFJ
    % Take the chain from getGenerator rather than enumerating here: the
    % fork-occupied and join-firable states are vanishing and are removed by
    % the stochastic complement in solver_ctmc, so enumerating separately would
    % return a state space with MORE rows than the generator it is meant to
    % label. One producer, one pairing.
    if isempty(self.result) || ~isfield(self.result,'space')
        self.getGenerator(options);
    end
elseif isempty(self.result) || ~isfield(self.result,'space')
    sn = solver_ctmc_pools(sn); % server pools enumerate in the layout solver_ctmc builds the generator on
    [SS,~,qnc] = State.spaceGenerator(sn, options.cutoff, options);
    sn.space = qnc.space;
    if isempty(SS)
        line_error('LINE:unsupported:Structure', mfilename, ['SolverCTMC generated an EMPTY state space for this model, so there is no ' ...
            'chain to return. This is a solver limitation, not an empty model: check that every stateful ' ...
            'node admits a local state (a Join outside a fork-join augmentation does not).']);
    end
%     if options.verbose
%         line_printf('\nCTMC state space size: %d states. ',size(SS,1));
%     end
    self.result.space = SS;
    self.result.nodeSpace = qnc.space;
end

stateSpace = self.result.space;

shift = 1;
localStateSpace = cell(1,length(self.result.nodeSpace));
for i=1:length(self.result.nodeSpace)
    localStateSpace{i} = self.result.space(:,shift:(shift+size(self.result.nodeSpace{i},2)-1));
    shift = shift + size(self.result.nodeSpace{i},2);
end
end