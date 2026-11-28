function [QN,UN,RN,TN,AN,WN] = getAvgLayered(self)
% [QN,UN,RN,TN,AN,WN] = GETAVGLAYERED()
%
% Per-LQN-element average metrics of a LayeredNetwork model, the branch getAvg
% takes for one (getAvg itself is sealed). A solver that accepts a
% LayeredNetwork overrides this: SolverLDES reads its layered ldes-result,
% SolverLQNS its own ensemble. Reaching this default means the solver has no
% layered backend, so it refuses by name.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

line_error('LINE:unsupported:Structure', mfilename, sprintf(['%s has no LayeredNetwork backend, ' ...
    'so it cannot report per-element averages. Use SolverLN, SolverLQNS or SolverLDES.'], self.name));
end
