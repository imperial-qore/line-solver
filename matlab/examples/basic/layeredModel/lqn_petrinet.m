clear P T E A solver AvgTable

% A layered queueing network solved WITHOUT layer decomposition, through its
% Petri net image. LQN2PN translates the whole LQN into one generalised
% stochastic Petri net (Places and Transitions): a reference task is a closed
% class of tokens circulating through a think place, a finite thread pool or
% processor is a class of free/busy tokens, and a synchronous call moves the
% caller's token to the callee's request place and back at the reply. The net
% is then solved exactly by SolverCTMC, here on its REACHABLE state space (a
% lattice over the places would be far larger than the net ever visits), and
% compared with SolverLN.
%
% LQN2PN releases the caller's processor while it waits for a synchronous
% reply, as lqns does; on this model the two agree to the third digit.

model = LayeredNetwork('lqnPetriNet');
%%
P{1} = Processor(model, 'P1', 1, SchedStrategy.FCFS);
P{2} = Processor(model, 'P2', 1, SchedStrategy.FCFS);
%%
T{1} = Task(model, 'T1', 3, SchedStrategy.REF).on(P{1}).setThinkTime(Exp.fitMean(10));
T{2} = Task(model, 'T2', 1, SchedStrategy.FCFS).on(P{2});
%%
E{1} = Entry(model, 'E1').on(T{1});
E{2} = Entry(model, 'E2').on(T{2});
%%
A{1} = Activity(model, 'AS1', Exp.fitMean(1.6)).on(T{1}).boundTo(E{1});
A{2} = Activity(model, 'AS2', Immediate()).on(T{1}).synchCall(E{2}, 1);
A{3} = Activity(model, 'AS3', Exp.fitMean(5)).on(T{2}).boundTo(E{2});
A{4} = Activity(model, 'AS4', Exp.fitMean(1)).on(T{2}).repliesTo(E{2});
T{1}.addPrecedence(ActivityPrecedence.Serial(A{1}, A{2}));
T{2}.addPrecedence(ActivityPrecedence.Serial(A{3}, A{4}));

%% Petri net image of the whole LQN
[pn, map] = LQN2PN(model);
fprintf(1, 'Petri net with %d nodes and %d classes.\n', pn.getNumberOfNodes, pn.getNumberOfClasses);

%% Exact solution of the net on its reachable state space
% The memory gate of SolverCTMC sizes the lattice over all places, which is
% far larger than the reachable set, so it is overridden with force.
options = CTMC.defaultOptions;
options.config.state_space_gen = 'reachable';
options.force = true;
options.verbose = 0;
solver{1} = CTMC(pn, options);
AvgTable{1} = solver{1}.getAvgTable;
% MAP names the place holding the reference task's thinking customers.
think = map.tasks(strcmp({map.tasks.name}, 'T1')).think;
X_pn = AvgTable{1}.Tput(strcmp(string(AvgTable{1}.Station), think{1}));
fprintf(1, 'Reference task throughput (Petri net, CTMC): %.6f\n', X_pn);

%% Layered decomposition, for comparison
lnoptions = LN.defaultOptions;
lnoptions.verbose = 0;
solver{2} = LN(model, lnoptions);
AvgTable{2} = solver{2}.getAvgTable;
X_ln = AvgTable{2}.Tput(strcmp(string(AvgTable{2}.Node), 'T1'));
fprintf(1, 'Reference task throughput (LN):               %.6f\n', X_ln);
