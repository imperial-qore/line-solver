%% A fixed number of concurrent cases
% Three cases circulate through a serial net whose two tasks share one
% clerk: as soon as a case completes, a new one starts. That is a closed
% cyclic network with population 3, which exact MVA solves.

clear wfn model solver metrics;
wfn = WorkflowNet('closed');
i = wfn.addPlace('i'); p = wfn.addPlace('p'); o = wfn.addPlace('o');
intake   = wfn.addTransition('Intake', Exp(2));
approval = wfn.addTransition('Approval', Exp(1));
wfn.addArc(i, intake); wfn.addArc(intake, p);
wfn.addArc(p, approval); wfn.addArc(approval, o);
wfn.setResource(intake, 'Clerk', 1);
wfn.setResource(approval, 'Clerk');
wfn.setClosedCases(3);

[isSound, report] = wfn.checkSoundness(3);
fprintf('Soundness: %s\n', WorkflowNet.formatReport(report));
assert(isSound);

model = wfn.toNetwork('forkjoin');
metrics = wfn.getCaseMetrics(SolverMVA(model));
fprintf('Fork-join network, MVA: throughput %.6f, cycle time %.6f\n', metrics.throughput, metrics.cycleTime);
% A single FCFS server with total demand 1.5 is always busy with 3 cases
assert(abs(metrics.throughput - 1/1.5) < 1e-8);
assert(abs(metrics.cycleTime - 3 * 1.5) < 1e-8);

model = wfn.toNetwork('spn');
solver = SolverSSA(model, 'seed', 23000, 'samples', 2e5, 'verbose', 0);
metrics = wfn.getCaseMetrics(solver);
fprintf('SPN, SSA: throughput %.4f, cycle time %.4f\n', metrics.throughput, metrics.cycleTime);
