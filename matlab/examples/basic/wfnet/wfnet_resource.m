%% Tasks sharing a resource
% Intake ~ Exp(4) and Approval ~ Exp(4) run in sequence and are both served by
% one clerk. Cases arrive as a Poisson stream of rate 1, so the clerk is an
% M/M/1 queue with two job classes and load 1*(1/4 + 1/4) = 0.5: each visit
% takes 0.25/(1 - 0.5) = 0.5 on average and the mean cycle time is 1.

clear wfn loads model solver metrics;
wfn = WorkflowNet('clerk');
i = wfn.addPlace('i'); p = wfn.addPlace('p'); o = wfn.addPlace('o');
intake   = wfn.addTransition('Intake', Exp(4));
approval = wfn.addTransition('Approval', Exp(4));
wfn.addArc(i, intake); wfn.addArc(intake, p);
wfn.addArc(p, approval); wfn.addArc(approval, o);
wfn.setResource(intake, 'Clerk', 1);
wfn.setResource(approval, 'Clerk');
wfn.setArrivalProcess('poisson', 1);

loads = wfn.getResourceLoads();
disp(loads);
assert(abs(loads.Load(1) - 0.5) < 1e-12);

% Fork-join target: the clerk is a Queue, the two tasks are two classes
model = wfn.toNetwork('forkjoin');
solver = SolverMVA(model);
metrics = wfn.getCaseMetrics(solver);
fprintf('Fork-join network, MVA: cycle time %.6f\n', metrics.cycleTime);
disp(metrics.resources);
assert(abs(metrics.cycleTime - 1) < 1e-8);

% SPN target: the clerk is a place holding one token. A waiting Intake and a
% waiting Approval take the free clerk with equal probability rather than
% first come first served, so the cycle time differs from the FCFS queue.
model = wfn.toNetwork('spn');
solver = SolverSSA(model, 'seed', 23000, 'samples', 3e5, 'verbose', 0);
metrics = wfn.getCaseMetrics(solver);
fprintf('SPN, SSA: cycle time %.4f, clerk utilisation %.4f\n', metrics.cycleTime, metrics.resources.Utilization(1));
