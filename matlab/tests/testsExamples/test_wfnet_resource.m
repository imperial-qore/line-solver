% test_wfnet_resource - two tasks sharing one clerk, open Poisson stream of rate 1.
% The example builds no solver{}/AvgTable{} cells, so there is no .mat baseline: as in
% test_cdf_respt_*.m its named results are checked directly. The example also asserts its own
% closed forms, so an error raised while it runs fails this test as well.
% Expected: the clerk load is 1*(1/4 + 1/4) = 0.5 (closed form stated in the example), so its
% SPN/SSA utilisation must be 0.5 within 2%; the SSA cycle time (seed 23000, 3e5 samples; random
% rather than FCFS service order, so not the M/M/1 value 1) is a MATLAB regression value
% recorded on 2026-10-26.
evalc('wfnet_resource');
exampleName = 'wfnet_resource';
exFailures = {};
exFailures = exCheck(exFailures, exampleName, 'clerk load', loads.Load(1), 0.5, 1e-12, 0);
exFailures = exCheck(exFailures, exampleName, 'clerk utilisation', metrics.resources.Utilization(1), 0.5, 0, 0.02);
if ~lineTestSmokeMode()
    exFailures = exCheck(exFailures, exampleName, 'SSA cycle time (regression)', metrics.cycleTime, 0.951898409225325, 0, 1e-2);
    exFailures = exCheck(exFailures, exampleName, 'SSA utilisation (regression)', metrics.resources.Utilization(1), 0.497616568054801, 0, 1e-2);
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
