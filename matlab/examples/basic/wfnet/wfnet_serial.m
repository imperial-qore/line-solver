%% Serial workflow net
% i -> Task1 -> p1 -> Task2 -> p2 -> Task3 -> o
%
% One case without contention takes Task1 + Task2 + Task3, so its cycle time
% is hypoexponential with mean 1/1 + 1/0.5 + 1/(2/3) = 4.5. getCycleTime
% returns that law exactly, and toWorkflow gives a Workflow with the same one.

clear wfn an wf;
wfn = WorkflowNet('serial');
i  = wfn.addPlace('i');
p1 = wfn.addPlace('p1');
p2 = wfn.addPlace('p2');
o  = wfn.addPlace('o');
t1 = wfn.addTransition('Task1', Exp(1.0));
t2 = wfn.addTransition('Task2', Exp(0.5));
t3 = wfn.addTransition('Task3', Erlang.fitMeanAndOrder(1.5, 3));
wfn.addArc(i, t1);  wfn.addArc(t1, p1);
wfn.addArc(p1, t2); wfn.addArc(t2, p2);
wfn.addArc(p2, t3); wfn.addArc(t3, o);

[isSound, report] = wfn.checkSoundness();
fprintf('Soundness: %s\n', WorkflowNet.formatReport(report));
assert(isSound);

an = wfn.getCycleTimeAnalysis();
fprintf('Cycle time: mean %.4f, SCV %.4f, median %.4f, 95th percentile %.4f\n', ...
    an.mean, an.scv, an.percentile(0.5), an.percentile(0.95));
assert(abs(an.mean - 4.5) < 1e-10);
assert(abs(an.variance - (1 + 4 + 1.5^2/3)) < 1e-10);
disp(an.placeTime);

wf = wfn.toWorkflow();
assert(abs(wf.toPH().getMean() - an.mean) < 1e-8);
