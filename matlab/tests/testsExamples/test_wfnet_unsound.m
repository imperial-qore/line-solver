% test_wfnet_unsound - soundness diagnostics on three unsound WorkflowNets.
% The example builds no solver{}/AvgTable{} cells, so there is no .mat baseline: as in
% test_cdf_respt_*.m its named results are checked directly. The example also asserts its own
% closed forms, so an error raised while it runs fails this test as well.
% The example asserts the first two reports itself (improper completion; two deadlocks with the
% dead transition join). Expected for the third, the unbounded net (MATLAB regression recorded
% on 2026-10-26, and the witness the example describes): verdict unsound, flagged unbounded,
% witness marking [p:1, q:1] over places i, p, q, o.
evalc('wfnet_unsound');
exampleName = 'wfnet_unsound';
exFailures = {};
exFailures = exCheck(exFailures, exampleName, 'verdict', double(strcmp(report.verdict, 'unsound')), 1, 0, 0);
exFailures = exCheck(exFailures, exampleName, 'unbounded', double(report.unbounded), 1, 0, 0);
exFailures = exCheck(exFailures, exampleName, 'unbounded witness', report.unboundedWitness, [0 1 1 0], 0, 0);
exFailures = exCheck(exFailures, exampleName, 'deadlocks', numel(report.deadlocks), 0, 0, 0);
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
