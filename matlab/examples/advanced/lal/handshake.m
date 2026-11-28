% HANDSHAKE A producer sends work to a server, which releases it after service.
%
% Parses handshake.lal, compiles the joint chain and solves its reachable
% two-state class. The throughput is pi(ready,idle) * lambda = 1.2.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
lalFile = fullfile(fileparts(mfilename('fullpath')), 'handshake.lal');
model = Composition.fromFile(lalFile);
compiled = model.getStruct();
% The full product has unreachable states; solve the reachable class.
reachable = compiled.initial;
k = 1;
while k <= numel(reachable)
    nxt = find(compiled.generator(reachable(k), :) > 0);
    reachable = [reachable, setdiff(nxt, reachable, 'stable')]; %#ok<AGROW>
    k = k + 1;
end
Q = full(compiled.generator(reachable, reachable));
piReach = ctmc_solve(Q);
fprintf('Reachable states:\n');
disp(compiled.states(reachable, :));
fprintf('Generator:\n'); disp(Q);
fprintf('Stationary probabilities: %s\n', mat2str(piReach, 6));
fprintf('Throughput: %g\n', piReach(1) * 2.0);
