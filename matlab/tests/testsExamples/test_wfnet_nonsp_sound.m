% test_wfnet_nonsp_sound - sound but not block-structured WorkflowNet (the N dependency).
% The example builds no solver{}/AvgTable{} cells, so there is no .mat baseline: as in
% test_cdf_respt_*.m its named results are checked directly. The example also asserts its own
% closed forms, so an error raised while it runs fails this test as well.
% Expected: E[max(A + C, max(A,B) + D)] = 23/8 for four independent Exp(1) (closed form stated
% in the example) on 7 tangible states; the SPN/SSA cycle time (seed 23000, 2e5 samples) is held
% to 23/8 within 2% and to its MATLAB regression value recorded on 2026-10-26.
evalc('wfnet_nonsp_sound');
exampleName = 'wfnet_nonsp_sound';
exFailures = {};
exFailures = exCheck(exFailures, exampleName, 'exact cycle time', an.mean, 23/8, 1e-10, 0);
exFailures = exCheck(exFailures, exampleName, 'tangible states', an.numStates, 7, 0, 0);
exFailures = exCheck(exFailures, exampleName, 'SSA cycle time', metrics.cycleTime, 23/8, 0, 0.02);
% one case at a time: X = 1/cycle time by Little's law
exFailures = exCheck(exFailures, exampleName, 'SSA throughput', metrics.throughput, 1/metrics.cycleTime, 0, 0.02);
if ~lineTestSmokeMode()
    exFailures = exCheck(exFailures, exampleName, 'SSA cycle time (regression)', metrics.cycleTime, 2.87762909653962, 0, 1e-2);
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
