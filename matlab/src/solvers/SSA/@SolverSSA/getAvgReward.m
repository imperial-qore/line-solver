function [R, names] = getAvgReward(self)
% [R, NAMES] = GETAVGREWARD(SELF) estimates of the rewards of a LAL composition
%
% R holds the time averages, over the simulated occupation, of the rewards
% declared with Composition.setReward (functions of an LALStateView); NAMES
% their names. For a Network use the reward analysis of SolverCTMC.
if ~isa(self.model, 'Composition')
    line_error('LINE:unsupported:Metric', mfilename, ['SolverSSA.getAvgReward evaluates LAL composition ' ...
        'rewards; for a Network use the reward of the CTMC solver.']);
end
lal = lal_ssa_ensure(self);
R = lal.rewards.values;
names = lal.rewards.names;
end
