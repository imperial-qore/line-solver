% AG_SOLVER_COMPARISON Compare LAL AG methods with CTMC and seeded SSA.
%
% Three compositions are solved by SolverCTMC, SolverAG and the serial and
% NRM variants of SolverSSA: a certified active-passive model (AG 'rcat'),
% a blocking handshake (AG 'meanfield') and a minimum-rate synchronization
% with phase changes (AG 'meanfield').
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
cases = {'Certified active-passive', @certifiedModel, 'rcat';
         'Blocking handshake', @blockingModel, 'meanfield';
         'Minimum with phase changes', @minimumModel, 'meanfield'};
for c = 1:size(cases, 1)
    model = cases{c, 2}();
    solvers = {SolverCTMC(model), SolverAG(model, 'method', cases{c, 3}, 'tol', 1e-10), ...
        SolverSSA(model, 'method', 'serial', 'events', 30000, 'seed', 42, 'config.warmupfrac', .1), ...
        SolverSSA(model, 'method', 'nrm', 'events', 30000, 'seed', 42, 'config.warmupfrac', .1)};
    names = {'CTMC', 'AG', 'SSA_serial', 'SSA_NRM'};
    states = solvers{1}.getAvgTable();
    states = states(:, {'Agent', 'State'});
    actions = solvers{1}.getActTable();
    actions = actions(:, {'Action'});
    for s = 1:numel(solvers)
        st = solvers{s}.getAvgTable();
        states.(names{s}) = st.Probability;
        at = solvers{s}.getActTable();
        actions.(names{s}) = at.Throughput;
    end
    ag = solvers{2}.getAGResult();
    fprintf('\n%s (AG %s, exact=%d)\n', cases{c, 1}, ag.method, ag.exact);
    fprintf('Agent-state probabilities:\n'); disp(states);
    fprintf('Action throughputs:\n'); disp(actions);
end

function model = certifiedModel()
a = Agent('A', 'states', {'a', 'b'}, 'initial', 'a');
a.active('a', 'local', 'rate', 1, 'target', 'b').active('b', 'local', 'rate', 1, 'target', 'a');
a.active('a', 'send', 'rate', 2, 'target', 'b').active('b', 'send', 'rate', 2, 'target', 'a');
b = Agent('B', 'states', {'x', 'y'}, 'initial', 'x');
b.active('x', 'local', 'rate', 3, 'target', 'y').active('y', 'local', 'rate', 3, 'target', 'x');
b.passive('x', 'receive', 'target', 'y').passive('y', 'receive', 'target', 'x');
model = Composition(a, b).synchronize(a.action('send'), b.action('receive'));
end

function model = blockingModel()
producer = Agent('Producer', 'states', {'ready', 'waiting'}, 'initial', 'ready');
producer.active('ready', 'send', 'rate', 2, 'target', 'waiting');
producer.passive('waiting', 'done', 'target', 'ready');
server = Agent('Server', 'states', {'idle', 'busy'}, 'initial', 'idle');
server.passive('idle', 'receive', 'target', 'busy');
server.active('busy', 'complete', 'rate', 3, 'target', 'idle');
model = Composition(producer, server);
model.synchronize(producer.action('send'), server.action('receive'));
model.synchronize(server.action('complete'), producer.action('done'));
end

function model = minimumModel()
a = mmapAgent('A', [-4 1; 2 -6], [0 3; 4 0]);
b = mmapAgent('B', [-4 2; 1 -4], [0 2; 3 0]);
model = Composition(a, b).synchronizeMin(a.action('mark'), b.action('mark'));
end

function agent = mmapAgent(name, d0, mark)
% Two-phase MMAP agent declared action by action: _phase for the
% off-diagonal of D0 and one marked action.
agent = Agent(name, 'states', {'phase_0', 'phase_1'}, 'initial', 'phase_0');
for i = 1:2
    for j = 1:2
        if i ~= j && d0(i, j) > 0
            agent.active(sprintf('phase_%d', i - 1), '_phase', 'rate', d0(i, j), 'target', sprintf('phase_%d', j - 1));
        end
    end
end
for i = 1:2
    for j = 1:2
        if mark(i, j) > 0
            agent.active(sprintf('phase_%d', i - 1), 'mark', 'rate', mark(i, j), 'target', sprintf('phase_%d', j - 1));
        end
    end
end
end
