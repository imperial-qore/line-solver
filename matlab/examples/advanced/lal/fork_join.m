function model = fork_join(delayRate, branch1Rate, branch2Rate)
% MODEL = FORK_JOIN(DELAYRATE, BRANCH1RATE, BRANCH2RATE)
%
% One closed job forks into two exponential branches and joins again. The
% coordinator combines the delay and join state, so the last branch
% completion returns the job to the delay without an immediate transition.
% Exactly one job exists in this example. Defaults are 1, 2 and 3.
%
% Example:
%   solver = SolverAG(fork_join());
%   disp(solver.getAvgTable()); disp(solver.getActTable());
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 1, delayRate = 1; end
if nargin < 2, branch1Rate = 2; end
if nargin < 3, branch2Rate = 3; end
coordinator = Agent('Coordinator', 'states', {'delay', 'both', 'wait1', 'wait2'}, 'initial', 'delay');
coordinator.active('delay', 'fork', 'rate', delayRate, 'target', 'both');
coordinator.passive('both', 'done1', 'target', 'wait2');
coordinator.passive('wait1', 'done1', 'target', 'delay');
coordinator.passive('both', 'done2', 'target', 'wait1');
coordinator.passive('wait2', 'done2', 'target', 'delay');

branch1 = Agent('Branch1', 'states', {'idle', 'busy'}, 'initial', 'idle');
branch1.passive('idle', 'start', 'target', 'busy');
branch1.active('busy', 'finish', 'rate', branch1Rate, 'target', 'idle');
branch2 = Agent('Branch2', 'states', {'idle', 'busy'}, 'initial', 'idle');
branch2.passive('idle', 'start', 'target', 'busy');
branch2.active('busy', 'finish', 'rate', branch2Rate, 'target', 'idle');

model = Composition(coordinator, branch1, branch2);
model.synchronize(coordinator.action('fork'), branch1.action('start'), branch2.action('start'));
model.synchronize(branch1.action('finish'), coordinator.action('done1'));
model.synchronize(branch2.action('finish'), coordinator.action('done2'));
end
