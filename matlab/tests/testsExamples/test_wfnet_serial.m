% test_wfnet_serial - serial WorkflowNet, hypoexponential cycle time.
% The example builds no solver{}/AvgTable{} cells, so there is no .mat baseline: as in
% test_cdf_respt_*.m its named results are checked directly. The example also asserts its own
% closed forms, so an error raised while it runs fails this test as well.
% Expected: mean 1 + 2 + 1.5 = 4.5 and variance 1 + 4 + 1.5^2/3 = 5.75 (closed forms stated in
% the example), SCV = 5.75/4.5^2; median and 95th percentile of that phase-type law are MATLAB
% regression values recorded on 2026-10-26.
evalc('wfnet_serial');
exampleName = 'wfnet_serial';
exFailures = {};
exFailures = exCheck(exFailures, exampleName, 'mean', an.mean, 4.5, 1e-10, 0);
exFailures = exCheck(exFailures, exampleName, 'variance', an.variance, 5.75, 1e-10, 0);
exFailures = exCheck(exFailures, exampleName, 'scv', an.scv, 5.75/4.5^2, 1e-10, 0);
exFailures = exCheck(exFailures, exampleName, 'toWorkflow PH mean', wf.toPH().getMean(), 4.5, 1e-8, 0);
exFailures = exCheck(exFailures, exampleName, 'median', an.percentile(0.5), 4.02090278192134, 0, 1e-6);
exFailures = exCheck(exFailures, exampleName, '95th percentile', an.percentile(0.95), 9.06731216833714, 0, 1e-6);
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
