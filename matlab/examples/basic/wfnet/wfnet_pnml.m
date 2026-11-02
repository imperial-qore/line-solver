%% PNML round trip
% savePNML writes the net as a PNML document with its timing; fromPNML reads
% it back into a WorkflowNet, finding the source and sink from the arcs.

clear wfn wfn2 fname;
wfn = WorkflowNet('pnml_demo');
i = wfn.addPlace('i'); a = wfn.addPlace('a'); b = wfn.addPlace('b');
a2 = wfn.addPlace('a2'); b2 = wfn.addPlace('b2'); o = wfn.addPlace('o');
split = wfn.addTransition('split', Exp(10));
x = wfn.addTransition('X', Exp(1));
y = wfn.addTransition('Y', Exp(2));
join = wfn.addTransition('join', Exp(10));
wfn.addArc(i, split); wfn.addArc(split, a); wfn.addArc(split, b);
wfn.addArc(a, x); wfn.addArc(x, a2); wfn.addArc(b, y); wfn.addArc(y, b2);
wfn.addArc(a2, join); wfn.addArc(b2, join); wfn.addArc(join, o);

fname = [tempname, '.pnml'];
wfn.savePNML(fname);
wfn2 = WorkflowNet.fromPNML(fname);
delete(fname);

fprintf('Places: %d -> %d, transitions: %d -> %d, source %s, sink %s\n', ...
    numel(wfn.places), numel(wfn2.places), numel(wfn.transitions), numel(wfn2.transitions), ...
    wfn2.sourcePlace.name, wfn2.sinkPlace.name);
assert(strcmp(wfn2.sourcePlace.name, 'i') && strcmp(wfn2.sinkPlace.name, 'o'));
% 0.1 + E[max(Exp(1), Exp(2))] + 0.1
assert(abs(wfn.getCycleTime().getMean() - (0.2 + 1 + 1/2 - 1/3)) < 1e-10);
assert(abs(wfn2.getCycleTime().getMean() - wfn.getCycleTime().getMean()) < 1e-10);
