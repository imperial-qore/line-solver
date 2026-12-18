function perfopt_profile_script(scriptName, outFile)
% PERFOPT_PROFILE_SCRIPT Profile one example or test script and write its
% hottest functions and lines to OUTFILE.
warning off;
setappdata(0, 'PERFOPT_script', scriptName);
setappdata(0, 'PERFOPT_out', outFile);
profile off; profile clear; profile on;
PERFOPT_t = tic;
try
    evalc(getappdata(0, 'PERFOPT_script'));
catch PERFOPT_me
    fprintf('PERFOPT PROFILE ERROR %s\n', PERFOPT_me.message);
end
profile off;
fprintf('PERFOPT PROFILE %s %.1fs\n', getappdata(0, 'PERFOPT_script'), toc(PERFOPT_t));
stats = profile('info');
outFile = getappdata(0, 'PERFOPT_out');
save([outFile '.mat'], 'stats', '-v7.3');
profile_lines([outFile '.mat'], outFile, 30, 14);
end
