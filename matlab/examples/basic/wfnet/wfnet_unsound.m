%% Unsound workflow nets
% checkSoundness explores the reachability graph from one token in i and
% reports why a net is not sound, with a witness marking for each defect.

clear wfn report;

% 1. AND-split followed by an XOR-join: the second branch puts a second token
%    in o, so the case does not complete properly.
wfn = WorkflowNet('and_then_xor');
i = wfn.addPlace('i'); a = wfn.addPlace('a'); b = wfn.addPlace('b'); o = wfn.addPlace('o');
s = wfn.addTransition('split', Exp(1));
x = wfn.addTransition('X', Exp(1));
y = wfn.addTransition('Y', Exp(2));
wfn.addArc(i, s); wfn.addArc(s, a); wfn.addArc(s, b);
wfn.addArc(a, x); wfn.addArc(b, y); wfn.addArc(x, o); wfn.addArc(y, o);
[isSound, report] = wfn.checkSoundness();
fprintf('%s: %s\n', wfn.name, WorkflowNet.formatReport(report));
assert(~isSound && ~isempty(report.improperCompletion));
try
    wfn.getCycleTime();
    error('getCycleTime should refuse an unsound net');
catch err
    assert(strcmp(err.identifier, 'LINE:unsupported:Structure'));
end

% 2. XOR-split followed by an AND-join: only one branch runs, so the join
%    never fires and the case deadlocks.
wfn = WorkflowNet('xor_then_and');
i = wfn.addPlace('i'); a = wfn.addPlace('a'); b = wfn.addPlace('b'); o = wfn.addPlace('o');
x = wfn.addTransition('X', Exp(1));
y = wfn.addTransition('Y', Exp(2));
j = wfn.addTransition('join', Exp(1));
wfn.addArc(i, x); wfn.addArc(i, y); wfn.addArc(x, a); wfn.addArc(y, b);
wfn.addArc(a, j); wfn.addArc(b, j); wfn.addArc(j, o);
[isSound, report] = wfn.checkSoundness();
fprintf('%s: %s\n', wfn.name, WorkflowNet.formatReport(report));
assert(~isSound && numel(report.deadlocks) == 2);
assert(isequal(report.deadTransitions, {'join'}));

% 3. A task that puts a token back in its own input and one more downstream
%    makes the net unbounded.
wfn = WorkflowNet('unbounded');
i = wfn.addPlace('i'); p = wfn.addPlace('p'); q = wfn.addPlace('q'); o = wfn.addPlace('o');
t0 = wfn.addTransition('start', Exp(1));
t1 = wfn.addTransition('spawn', Exp(1));
t2 = wfn.addTransition('finish', Exp(1));
t3 = wfn.addTransition('collect', Exp(1));
wfn.addArc(i, t0); wfn.addArc(t0, p);
wfn.addArc(p, t1); wfn.addArc(t1, p); wfn.addArc(t1, q);
wfn.addArc(p, t2); wfn.addArc(t2, o);
wfn.addArc(q, t3); wfn.addArc(t3, o);
[isSound, report] = wfn.checkSoundness();
fprintf('%s: %s\n', wfn.name, WorkflowNet.formatReport(report));
assert(~isSound && report.unbounded);
