function [names, values] = lal_reward_values(snapshot, S, probs)
% [NAMES, VALUES] = LAL_REWARD_VALUES(SNAPSHOT, S, PROBS) expectation of each declared reward
%
% MATLAB port of line_solver.lal.ctmc.reward_values. Each reward declared
% with Composition.setReward (snapshot.rewards) is evaluated on the
% LALStateView of every joint state (row of S) of nonzero probability and
% averaged with PROBS. NAMES is a column cellstr, VALUES a column vector.
rewards = lal_getfield(snapshot, 'rewards', struct('name', {}, 'fn', {}));
names = reshape({rewards.name}, [], 1);
values = zeros(numel(rewards), 1);
if isempty(rewards)
    names = cell(0, 1);
    return
end
agentNames = {snapshot.agents.name};
index = containers.Map(agentNames, num2cell(1:numel(agentNames)));
probs = reshape(double(probs), [], 1);
for r = 1:numel(rewards)
    total = 0;
    for s = 1:size(S, 1)
        if probs(s) ~= 0
            total = total + probs(s) * double(rewards(r).fn(LALStateView(index, S(s, :), snapshot)));
        end
    end
    values(r) = total;
end
end
