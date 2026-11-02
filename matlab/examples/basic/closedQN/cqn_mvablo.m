clear node jobclass;
% Closed cyclic network with Blocking-After-Service (BAS) finite buffers,
% solved by MVABLO (Akyildiz, IEEE TSE 14(4), 1988) and by the exact CTMC.
% Three FCFS queues with rates 1, 2, 3 and capacities 12, 10, 14 hold 27 jobs:
% the model of Sec. V of the paper. MVABLO counts a blocked job at the station
% holding it, the CTMC at the full destination, so their QLen columns follow
% different conventions; Tput is comparable directly.
model = Network('cqn_mvablo');

node{1} = Queue(model, 'Queue1', SchedStrategy.FCFS);
node{2} = Queue(model, 'Queue2', SchedStrategy.FCFS);
node{3} = Queue(model, 'Queue3', SchedStrategy.FCFS);

jobclass{1} = ClosedClass(model, 'Class1', 27, node{1}, 0);

rates = [1 2 3];
caps = [12 10 14];
for i = 1:3
    node{i}.setService(jobclass{1}, Exp(rates(i)));
    node{i}.setCapacity(caps(i));
    node{i}.setDropRule(jobclass{1}, DropStrategy.BAS);
end

model.link(Network.serialRouting(node{1}, node{2}, node{3}));

solver = MVA(model, 'mvablo');
fprintf('SOLVER: MVA (method=mvablo)\n');
disp(solver.getAvgTable());

solver = CTMC(model);
fprintf('SOLVER: CTMC\n');
disp(solver.getAvgTable());
