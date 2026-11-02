% test_wfnet_and_xor - WorkflowNet AND/XOR blocks: exact cycle time, Workflow PH, fork-join MVA.
% The example builds no solver{}/AvgTable{} cells, so there is no .mat baseline: as in
% test_cdf_respt_*.m its named results are checked directly. The example also asserts its own
% closed forms, so an error raised while it runs fails this test as well.
% Expected: exact = E[max(Exp(1),Exp(2))] + 3/4*1/4 + 1/4*2 (closed form stated in the example);
% task response times are the task means 1, 1/2, 1/4, 2 (infinite servers); the MVA cycle time
% and the Workflow.toPH mean are MATLAB regression values recorded on 2026-10-26.
evalc('wfnet_and_xor');
exampleName = 'wfnet_and_xor';
exFailures = {};
exact_ = (1 + 1/2 - 1/3) + 3/4 * 1/4 + 1/4 * 2;
exFailures = exCheck(exFailures, exampleName, 'cycle time (exact)', an.mean, exact_, 1e-10, 0);
exFailures = exCheck(exFailures, exampleName, 'toPH mean', wf.toPH().getMean(), exact_, 1e-6, 0);
exFailures = exCheck(exFailures, exampleName, 'MVA cycle time', metrics.cycleTime, exact_, 1e-4, 0);
% Little's law on the open stream of rate 0.2
exFailures = exCheck(exFailures, exampleName, 'WIP = 0.2*cycle time', metrics.wip, 0.2*metrics.cycleTime, 1e-10, 0);
exFailures = exCheck(exFailures, exampleName, 'task RespT', metrics.tasks.RespT(:), [1; 0.5; 0.25; 2], 0, 1e-4);
if ~lineTestSmokeMode()
    exFailures = exCheck(exFailures, exampleName, 'MVA cycle time (regression)', metrics.cycleTime, 1.85416233539733, 0, 1e-8);
end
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
