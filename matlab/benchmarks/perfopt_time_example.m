function perfopt_time_example(exampleName, doProfile, outFile)
% PERFOPT_TIME_EXAMPLE Wall-clock time of each solver of an example script,
% measured without the profiler, then optionally a profiled second pass whose
% top self-time functions are written to OUTFILE.
if nargin < 2, doProfile = false; end
warning off;
evalc(exampleName);
for PERFOPT_s = 1:length(solver) %#ok<USENS>
    solver{PERFOPT_s}.reset();
    PERFOPT_t = tic;
    evalc('solver{PERFOPT_s}.getAvgTable();');
    fprintf('PERFOPT TIME %-12s %8.2fs\n', solver{PERFOPT_s}.getName(), toc(PERFOPT_t));
end
if doProfile
    profile off; profile clear; profile on;
    for PERFOPT_s = 1:length(solver)
        solver{PERFOPT_s}.reset();
        evalc('solver{PERFOPT_s}.getAvgTable();');
    end
    profile off;
    stats = profile('info');
    save([outFile '.mat'], 'stats', '-v7.3');
    profile_lines([outFile '.mat'], outFile, 25, 12);
end
end
