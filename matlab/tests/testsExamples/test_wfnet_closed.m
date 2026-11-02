% test_wfnet_closed - WorkflowNet with 3 closed cases sharing one clerk.
% The example builds no solver{}/AvgTable{} cells, so there is no .mat baseline: as in
% test_cdf_respt_*.m its named results are checked directly. The example also asserts its own
% closed forms, so an error raised while it runs fails this test as well.
% Expected: one FCFS clerk with demand 1.5 per case and 3 cases is always busy, so X = 1/1.5
% and the cycle time is 3*1.5 (closed form stated in the example; the SPN/SSA estimate is held
% to them within 2%); WIP is the population 3; the soundness report (sound, 10 states) and the
% SSA values (seed 23000, 2e5 samples) are MATLAB regression values recorded on 2026-10-26.
evalc('wfnet_closed');
exampleName = 'wfnet_closed';
exFailures = {};
exFailures = exCheck(exFailures, exampleName, 'soundness verdict', double(strcmp(report.verdict, 'sound')), 1, 0, 0);
exFailures = exCheck(exFailures, exampleName, 'state space size', report.stateSpaceSize, 10, 0, 0);
exFailures = exCheck(exFailures, exampleName, 'SSA throughput', metrics.throughput, 1/1.5, 0, 0.02);
exFailures = exCheck(exFailures, exampleName, 'SSA cycle time', metrics.cycleTime, 3*1.5, 0, 0.02);
exFailures = exCheck(exFailures, exampleName, 'WIP', metrics.wip, 3, 1e-8, 0);
if ~lineTestSmokeMode()
    exFailures = exCheck(exFailures, exampleName, 'SSA throughput (regression)', metrics.throughput, 0.666326571904806, 0, 1e-2);
    exFailures = exCheck(exFailures, exampleName, 'SSA cycle time (regression)', metrics.cycleTime, 4.50229681134281, 0, 1e-2);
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
