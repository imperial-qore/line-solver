%% AND and XOR blocks
% split (AND) runs ReviewA ~ Exp(1) and ReviewB ~ Exp(2) in parallel; join
% (AND) waits for both. A choice (XOR) then runs FastTrack ~ Exp(4) with
% probability 3/4 or SlowTrack ~ Exp(0.5) with probability 1/4, set by the
% weights of the immediate transitions toFast and toSlow.
%
% Mean cycle time: E[max(A,B)] + 3/4 * 1/4 + 1/4 * 2, with
% E[max(A,B)] = 1 + 1/2 - 1/3 for independent Exp(1), Exp(2).

clear wfn an wf model solver metrics;
wfn = WorkflowNet('and_xor');
i  = wfn.addPlace('i');
a  = wfn.addPlace('a');   b  = wfn.addPlace('b');
a2 = wfn.addPlace('a2');  b2 = wfn.addPlace('b2');
c  = wfn.addPlace('c');
f  = wfn.addPlace('f');   s  = wfn.addPlace('s');
o  = wfn.addPlace('o');
split   = wfn.addTransition('split', Immediate());
reviewA = wfn.addTransition('ReviewA', Exp(1));
reviewB = wfn.addTransition('ReviewB', Exp(2));
join    = wfn.addTransition('join', Immediate());
toFast  = wfn.addTransition('toFast', Immediate(), [], [], 1, 3);
toSlow  = wfn.addTransition('toSlow', Immediate(), [], [], 1, 1);
fast    = wfn.addTransition('FastTrack', Exp(4));
slow    = wfn.addTransition('SlowTrack', Exp(0.5));
wfn.addArc(i, split); wfn.addArc(split, a); wfn.addArc(split, b);
wfn.addArc(a, reviewA); wfn.addArc(reviewA, a2);
wfn.addArc(b, reviewB); wfn.addArc(reviewB, b2);
wfn.addArc(a2, join); wfn.addArc(b2, join); wfn.addArc(join, c);
wfn.addArc(c, toFast); wfn.addArc(c, toSlow);
wfn.addArc(toFast, f); wfn.addArc(toSlow, s);
wfn.addArc(f, fast); wfn.addArc(s, slow);
wfn.addArc(fast, o); wfn.addArc(slow, o);

exact = (1 + 1/2 - 1/3) + 3/4 * 1/4 + 1/4 * 2;
an = wfn.getCycleTimeAnalysis();
fprintf('Exact single-case cycle time: %.6f (closed form %.6f)\n', an.mean, exact);
assert(abs(an.mean - exact) < 1e-10);
disp(an.firings);

assert(wfn.isBlockStructured());
wf = wfn.toWorkflow();
fprintf('Workflow.toPH mean: %.6f\n', wf.toPH().getMean());

% An open stream of cases. Every task is an infinite server, so the mean
% cycle time does not depend on the arrival rate.
wfn.setArrivalProcess('poisson', 0.2);
model = wfn.toNetwork('forkjoin');
solver = SolverMVA(model);
metrics = wfn.getCaseMetrics(solver);
fprintf('Fork-join network, MVA: cycle time %.6f, WIP %.6f\n', metrics.cycleTime, metrics.wip);
disp(metrics.tasks);
