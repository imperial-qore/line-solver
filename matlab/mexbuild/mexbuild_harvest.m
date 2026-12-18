function summary = mexbuild_harvest(root, outRoot, suites)
% MEXBUILD_HARVEST  Record the argument types candidates receive in the suites.
%   summary = mexbuild_harvest(root, outRoot, suites) copies the matlab/ tree at
%   root to <outRoot>/harvest/matlab, inserts a mexbuild_record call at the top
%   of every candidate's primary function (see mexbuild_candidates), runs the
%   suites from the copy and saves <outRoot>/harvest/types.mat with variables
%   records, candidates, skipped and meta.
%
%   suites is "examples" (default: allTestsExamples and allTestsGettingStarted
%   from this repo) or "full" (line-test.git allTests, which includes both; the
%   checkout is $LINE_TEST_DIR or ../line-test.git). Suite failures are logged
%   to <outRoot>/harvest/harvest.log and do not stop the harvest. Work done in
%   parallel pool workers is not recorded.
%
%   The recording call goes on the same physical line as the first statement
%   (mexbuild_instrument), so line numbers in errors and stack traces match the
%   original files. The copy must never be put on a normal MATLAB path: every candidate in it
%   records its inputs.

if nargin < 3 || isempty(suites), suites = "examples"; end
suites = validatestring(suites, ["examples", "full"]);
repoRoot = fileparts(root);
harvestDir = fullfile(outRoot, 'harvest');
copy = fullfile(harvestDir, 'matlab');
typesFile = fullfile(harvestDir, 'types.mat');
logFile = fullfile(harvestDir, 'harvest.log');
if ~isfolder(harvestDir)
    [ok, msg] = mkdir(harvestDir);
    if ~ok, error('LINE:mexbuild:Harvest', '%s', msg); end
end

[candidates, skipped] = mexbuild_candidates(root);
fprintf('mexbuild: %d candidates, %d files skipped\n', height(candidates), height(skipped));

% Fresh copy of the tree. lineStart adds ../common, so give the copy one.
if isfolder(copy)
    [ok, msg] = rmdir(copy, 's');
    if ~ok, error('LINE:mexbuild:Harvest', 'cannot clear %s: %s', copy, msg); end
end
[ok, msg] = copyfile(root, copy);
if ~ok, error('LINE:mexbuild:Harvest', 'cannot copy the tree: %s', msg); end
for junk = {'logs'}
    if isfolder(fullfile(copy, junk{1})), rmdir(fullfile(copy, junk{1}), 's'); end
end
[rc, out] = system(sprintf('ln -sfn "%s" "%s"', fullfile(repoRoot, 'common'), fullfile(harvestDir, 'common')));
if rc ~= 0, error('LINE:mexbuild:Harvest', 'cannot link common/: %s', out); end

instrumented = false(height(candidates), 1);
for k = 1:height(candidates)
    instrumented(k) = mexbuild_instrument(fullfile(copy, char(candidates.Source(k))), k);
end
candidates.Instrumented = instrumented;
fprintf('mexbuild: instrumented %d functions in %s\n', nnz(instrumented), copy);

switch suites
    case "examples"
        commands = {'allTestsExamples', 'allTestsGettingStarted'};
    case "full"
        testDir = getenv('LINE_TEST_DIR');
        if isempty(testDir), testDir = fullfile(fileparts(repoRoot), 'line-test.git'); end
        if ~isfolder(fullfile(testDir, 'test'))
            error('LINE:mexbuild:Harvest', 'suites="full" needs a line-test.git checkout; none at %s.', testDir);
        end
        commands = {'allTests'};
end

% Run from inside the copy with nothing else of LINE on the path, so every
% LINE function resolves to its instrumented version.
previousPath = path;
previousDir = pwd;
restore = onCleanup(@() leave(previousPath, previousDir));
% Take the original tree off the path rather than calling restoredefaultpath,
% which shells out to a Perl script needing File::Find, absent from the
% container image, and would also drop unrelated entries such as line-test.
entries = strsplit(path, pathsep);
original = entries(startsWith(entries, [root filesep]) | strcmp(entries, root));
if ~isempty(original), rmpath(original{:}); end
cd(copy);
addpath(fullfile(copy, 'mexbuild'));
mexbuild_record('init', height(candidates), typesFile);
log = fopen(logFile, 'a');
fprintf(log, '%s harvest start: %d instrumented, suites=%s\n', char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')), nnz(instrumented), suites);
evalin('base', 'lineStart');
if suites == "full"
    addpath(genpath(fullfile(testDir, 'test')));
end
status = strings(numel(commands), 1);
for c = 1:numel(commands)
    t = tic;
    try
        evalin('base', commands{c});
        status(c) = "ok";
    catch cause
        status(c) = "error: " + string(cause.message);
    end
    fprintf(log, '%s %s %s (%.0fs)\n', char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')), commands{c}, status(c), toc(t));
    mexbuild_record('save');
end

records = mexbuild_record('get');
meta = struct('release', version('-release'), 'date', char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')), ...
    'suites', suites, 'commands', {commands}, 'status', status);
called = ~cellfun('isempty', records);
fprintf(log, '%s harvest end: %d of %d instrumented functions called\n', ...
    char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')), nnz(called), nnz(instrumented));
fclose(log);
save(typesFile, 'records', 'candidates', 'skipped', 'meta', '-v7.3');
rmappdata(groot, 'LINE_MEXBUILD_RECS');
rmappdata(groot, 'LINE_MEXBUILD_FILE');
summary = struct('candidates', height(candidates), 'instrumented', nnz(instrumented), ...
    'called', nnz(called), 'typesFile', typesFile, 'status', status);
fprintf('mexbuild: %d of %d instrumented functions were called; types in %s\n', ...
    nnz(called), nnz(instrumented), typesFile);
end

function leave(previousPath, previousDir)
cd(previousDir);
path(previousPath);
end
