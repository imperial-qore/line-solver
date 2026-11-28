% MIXED_NETWORK A LINE Network embedded in a LAL composition with hand agents.
%
% Every node of an embedded Network is an agent whose actions are keyed by
% LINE's EventType, (node, EventType, class), and shown as 'Node.EVENT[class]'.
% The example
%   1. embeds a closed network alone and checks that the node action
%      throughputs are SolverCTMC's own station throughputs;
%   2. gates the server departures with a hand agent that is sometimes shut
%      (the hand passive joins every departure event and blocks it while
%      disabled);
%   3. feeds an open queue, whose Source arrival is Disabled, from a hand MAP
%      source declared action by action (the hand action injects an arrival);
%   4. adds an immediate branch to a hand agent, whose vanishing state is
%      eliminated by the solver.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

%% 1. a closed network, embedded alone
net = Network('closed');
delay = Delay(net, 'Think');
queue = Queue(net, 'Server', SchedStrategy.FCFS);
jobs = ClosedClass(net, 'Jobs', 3, delay);
delay.setService(jobs, Exp(1.0));
queue.setService(jobs, Exp(2.0));
net.link(Network.serialRouting(delay, queue));
ref = SolverCTMC(net).getAvgTput();
comp = Composition(net);
comp.setReward('QServer', @(v) v.jobs('closed', 'Server'));
lal = SolverCTMC(comp);
disp(lal.getActTable());
fprintf('Server DEP throughput: LAL %.10f, SolverCTMC %.10f\n', ...
    lal.getAvgAct(queue, EventType.DEP, jobs), ref(2, 1));
[R, names] = lal.getAvgReward();
fprintf('%s = %.10f\n', names{1}, R(1));

%% 2. a hand gate on the server departures
gate = Agent('Gate', 'states', {'open', 'shut'}, 'initial', 'open');
gate.passive('open', 'pass', 'target', 'open');
gate.active('open', 'close', 'rate', 1.0, 'target', 'shut');
gate.active('shut', 'reopen', 'rate', 1.0, 'target', 'open');
gated = Composition(net, gate);
gated.synchronize(gated.action(queue, EventType.DEP, jobs), gate.action('pass'));
fprintf('Gated Server DEP throughput: %.10f\n', SolverCTMC(gated).getAvgAct(queue, EventType.DEP, jobs));

%% 3. an open queue fed by a hand MAP source
D0 = [-3.0 1.0; 0.5 -2.5];
D1 = [1.5 0.5; 1.0 1.0];
onet = Network('net');
src = Source(onet, 'Src');
oq = Queue(onet, 'Q', SchedStrategy.FCFS);
sink = Sink(onet, 'Snk');
ojobs = OpenClass(onet, 'Jobs');
src.setArrival(ojobs, Disabled.getInstance());
oq.setService(ojobs, Exp(4.0));
onet.link(Network.serialRouting(src, oq, sink));
map = Agent('Src2', 'states', {'p0', 'p1'}, 'initial', 'p0');
phases = {'p0', 'p1'};
for i = 1:2
    for j = 1:2
        if i ~= j && D0(i, j) > 0
            map.active(phases{i}, 'phase', 'rate', D0(i, j), 'target', phases{j});
        end
        if D1(i, j) > 0
            map.active(phases{i}, 'arr', 'rate', D1(i, j), 'target', phases{j});
        end
    end
end
mixed = Composition(map).add(onet, 'cutoff', 5);
mixed.synchronize(map.action('arr'), mixed.action(oq, EventType.ARV, ojobs));
solver = SolverCTMC(mixed);
fprintf('Q departures %.10f, injected arrivals %.10f\n', ...
    solver.getAvgAct(oq, EventType.DEP, ojobs), solver.getAvgAct(map.action('arr')));

%% 4. an immediate branch
agent = Agent('A', 'states', {'work', 'choose', 'a', 'b'}, 'initial', 'work');
agent.active('work', 'done', 'rate', 2.0, 'target', 'choose');
agent.immediate('choose', 'left', 'weight', 1.0, 'target', 'a');
agent.immediate('choose', 'right', 'weight', 3.0, 'target', 'b');
agent.active('a', 'back', 'rate', 1.0, 'target', 'work');
agent.active('b', 'back2', 'rate', 3.0, 'target', 'work');
branch = SolverCTMC(Composition(agent));
fprintf('A.done throughput %.10f (closed form %.10f)\n', branch.getAvgAct('A.done'), ...
    1 / (0.5 + 0.25 + 0.75 / 3));
