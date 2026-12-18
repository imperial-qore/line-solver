function profile_examples(outputDir, suite)
% Profile the in-tree example suite and dump a flat per-function table.
if nargin < 2, suite = 'allTestsExamplesRunner'; end
if ~isfolder(outputDir), mkdir(outputDir); end
warning off;
profile off; profile clear;
profile on;
t0 = tic;
res = runtests(suite, 'Verbosity', 1, 'UseParallel', false);
wall = toc(t0);
profile off;
stats = profile('info');
ft = stats.FunctionTable;
fid = fopen(fullfile(outputDir, [suite '-functions.tsv']), 'w');
fprintf(fid, 'self\ttotal\tcalls\ttype\tname\tfile\n');
for i = 1:numel(ft)
    ch = ft(i).Children;
    if isempty(ch), ct = 0; else, ct = sum([ch.TotalTime]); end
    fprintf(fid, '%.6f\t%.6f\t%d\t%s\t%s\t%s\n', ft(i).TotalTime - ct, ft(i).TotalTime, ...
        ft(i).NumCalls, ft(i).Type, ft(i).FunctionName, ft(i).FileName);
end
fclose(fid);
fid = fopen(fullfile(outputDir, [suite '-tests.tsv']), 'w');
fprintf(fid, 'duration\tpassed\tname\n');
for i = 1:numel(res)
    fprintf(fid, '%.3f\t%d\t%s\n', res(i).Duration, res(i).Passed, res(i).Name);
end
fclose(fid);
save(fullfile(outputDir, [suite '-profile.mat']), 'stats', 'res', 'wall', '-v7.3');
fprintf('PROFILE DONE wall=%.1f s, %d tests, %d failed\n', wall, numel(res), nnz([res.Failed]));
end
