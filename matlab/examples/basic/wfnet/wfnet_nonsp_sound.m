%% A sound net that is not block-structured
% split starts A and B in parallel. A enables both C and D; B enables only D,
% so D waits for A and B while C waits only for A. join waits for C and D.
% This "N" dependency is not a nesting of series, AND, XOR and loop blocks,
% so toWorkflow and toNetwork('forkjoin') refuse it, but the net is sound:
% getCycleTime analyses it exactly and toNetwork('spn') simulates it.

clear wfn an model solver metrics;
wfn = WorkflowNet('nonsp');
i  = wfn.addPlace('i');
pa = wfn.addPlace('pa');  pb = wfn.addPlace('pb');
ac = wfn.addPlace('ac');  ad = wfn.addPlace('ad');  bd = wfn.addPlace('bd');
pc = wfn.addPlace('pc');  pd = wfn.addPlace('pd');
o  = wfn.addPlace('o');
split = wfn.addTransition('split', Immediate());
A = wfn.addTransition('A', Exp(1));
B = wfn.addTransition('B', Exp(1));
C = wfn.addTransition('C', Exp(1));
D = wfn.addTransition('D', Exp(1));
join = wfn.addTransition('join', Immediate());
wfn.addArc(i, split); wfn.addArc(split, pa); wfn.addArc(split, pb);
wfn.addArc(pa, A); wfn.addArc(A, ac); wfn.addArc(A, ad);
wfn.addArc(pb, B); wfn.addArc(B, bd);
wfn.addArc(ac, C); wfn.addArc(C, pc);
wfn.addArc(ad, D); wfn.addArc(bd, D); wfn.addArc(D, pd);
wfn.addArc(pc, join); wfn.addArc(pd, join); wfn.addArc(join, o);

assert(wfn.checkSoundness());
assert(~wfn.isBlockStructured());
try
    wfn.toWorkflow();
    error('toWorkflow should refuse a net that is not block-structured');
catch err
    assert(strcmp(err.identifier, 'LINE:unsupported:Structure'));
    fprintf('toWorkflow refused: %s\n', err.message);
end

an = wfn.getCycleTimeAnalysis();
% E[max(A + C, max(A,B) + D)] = 23/8 for four independent Exp(1)
fprintf('Exact cycle time: %.6f (%d tangible states)\n', an.mean, an.numStates);
assert(abs(an.mean - 23/8) < 1e-10);

% One case at a time through the SPN, simulated: k/X by Little's law
wfn.setClosedCases(1);
model = wfn.toNetwork('spn');
solver = SolverSSA(model, 'seed', 23000, 'samples', 2e5, 'verbose', 0);
metrics = wfn.getCaseMetrics(solver);
fprintf('SPN, SSA: cycle time %.4f\n', metrics.cycleTime);
