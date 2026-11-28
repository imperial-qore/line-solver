function model = atomic_transfer(rate)
% MODEL = ATOMIC_TRANSFER(RATE)
%
% Two input agents and two output agents change in one timed event of the
% given RATE (default 2).
%
% Example:
%   result = SolverAG(atomic_transfer()).getAGResult();
%   disp(result.stateTable); disp(result.actionTable);
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 1, rate = 2; end
first = Agent('First', 'states', {'full', 'empty'}, 'initial', 'full');
first.active('full', 'move', 'rate', rate, 'target', 'empty');
second = Agent('Second', 'states', {'full', 'empty'}, 'initial', 'full');
second.passive('full', 'take', 'target', 'empty');
left = Agent('Left', 'states', {'empty', 'full'}, 'initial', 'empty');
left.passive('empty', 'put', 'target', 'full');
right = Agent('Right', 'states', {'empty', 'full'}, 'initial', 'empty');
right.passive('empty', 'put', 'target', 'full');
model = Composition(first, second, left, right);
model.synchronize(first.action('move'), second.action('take'), ...
    left.action('put'), right.action('put'));
end
