% test_wfnet_pnml - PNML round trip of a WorkflowNet.
% The example builds no solver{}/AvgTable{} cells, so there is no .mat baseline: as in
% test_cdf_respt_*.m its named results are checked directly. The example also asserts its own
% closed forms, so an error raised while it runs fails this test as well.
% Expected: the net read back has the 6 places and 4 transitions written, and its cycle time
% is 0.1 + E[max(Exp(1),Exp(2))] + 0.1 (closed form stated in the example).
evalc('wfnet_pnml');
exampleName = 'wfnet_pnml';
exFailures = {};
exFailures = exCheck(exFailures, exampleName, 'places', numel(wfn2.places), 6, 0, 0);
exFailures = exCheck(exFailures, exampleName, 'transitions', numel(wfn2.transitions), 4, 0, 0);
exFailures = exCheck(exFailures, exampleName, 'source/sink', ...
    double(strcmp(wfn2.sourcePlace.name, 'i') && strcmp(wfn2.sinkPlace.name, 'o')), 1, 0, 0);
exFailures = exCheck(exFailures, exampleName, 'cycle time', wfn2.getCycleTime().getMean(), 0.2 + 1 + 1/2 - 1/3, 1e-10, 0);
lineTestAssertChecks(exampleName, exFailures);

function failures = exCheck(failures, exampleName, label, actual, expected, absTol, relTol)
% Record a mismatch beyond max(absTol, relTol*|expected|) elementwise; the caller fails at the end.
ok = numel(actual) == numel(expected);
if ok
    ok = all(abs(actual(:) - expected(:)) <= max(absTol, relTol*abs(expected(:))));
end
if ~ok
    msg = sprintf('%s changed on %s.', exampleName, label);
    failures{end+1} = msg;
    fprintf('Assertion failed in %s.\n%s\nNew: %s\nOld: %s\n', exampleName, msg, mat2str(actual, 15), mat2str(expected, 15));
end
end
