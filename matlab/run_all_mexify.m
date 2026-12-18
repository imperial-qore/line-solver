function report = run_all_mexify(action, selection, varargin)
% RUN_ALL_MEXIFY  Inventory or build LINE's MATLAB Coder entry points.
%   run_all_mexify builds every configured target.
%   run_all_mexify('list') lists the configured entry points without using Coder.
%   files = run_all_mexify('inventory') lists sources with and without recipes.
%   run_all_mexify('build','pfqn') builds a family. Use 'pfqn_mva' for one
%   function, or 'src/api' for a subtree. A third argument selects the output
%   directory. Files are always named <function>_mex.<mexext>.
%   A build continues after target failures. With an output, inspect the
%   Status and Detail columns. Without an output, a failed 'build' raises a
%   batch error.
%
%   Building every possible MEX:
%   run_all_mexify('harvest') runs the example and getting-started suites
%     from an instrumented copy of the tree and records the argument types
%     every plain function under src/api, util and lib receives
%     (build/matlab-mex/<release>/harvest/types.mat).
%   run_all_mexify('recipes') turns those types into generated recipes,
%     build/matlab-mex/<release>/recipes/mexify_auto_<area>.m, for every
%     called function without a hand-written recipe.
%   run_all_mexify('all') harvests when no types.mat exists, writes the
%     recipes, then builds every hand and generated target, compares each
%     generated MEX with its .m on the first harvested input, and writes
%     report.csv beside the binaries. It never stops at a failed target.
%
%   Options, as name-value pairs after the optional output directory:
%     'Source'    'all' (default), 'hand' or 'auto': which recipes to build
%     'Force'     rebuild binaries that are newer than their source and recipe
%     'Reharvest' with 'all', harvest again even when types.mat exists
%     'Suites'    'examples' (default) or 'full' (line-test.git allTests)
%     'Parity'    compare generated MEX with the .m (default true)
%   Hand recipes always win: no recipe is generated for their functions.
%   Nothing in LINE calls the binaries; add the output directory to the
%   path to use them.

if nargin < 1, action = 'build'; end
if nargin < 2, selection = ''; end
action = validatestring(action, {'list','inventory','build','harvest','recipes','all'});
root = fileparts(mfilename('fullpath'));
outRoot = fullfile(fileparts(root), 'build', 'matlab-mex', version('-release'));
opts = parseOptions(varargin, fullfile(outRoot, mexext));
outputDir = opts.OutputDir;
recipesDir = fullfile(outRoot, 'recipes');
typesFile = fullfile(outRoot, 'harvest', 'types.mat');
previousPath = path;
restorePath = onCleanup(@() path(previousPath));
addpath(fullfile(root, 'mexbuild'));

if strcmp(action, 'harvest')
    report = mexbuild_harvest(root, outRoot, opts.Suites);
    if nargout == 0, clear report; end
    return
end

% Only scan shipped implementation trees. A Coder workspace can contain
% copies of sources and whole generated MATLAB packages of its own.
roots = {'src','util','lib'};
catalog = table('Size', [0 6], 'VariableTypes', repmat({'string'},1,6), ...
    'VariableNames', {'Area','Function','Recipe','Setup','Config','Args'});
sources = strings(0,1);
for k = 1:numel(roots)
    files = dir(fullfile(root, roots{k}, '**', '*.m'));
    for j = 1:numel(files)
        relative = string(strrep(fullfile(files(j).folder, files(j).name), filesep, '/'));
        relative = extractAfter(relative, strlength(string(root)) + 1);
        if contains("/" + relative, "/codegen/"), continue; end
        if ~isempty(regexp(files(j).name, '^mexify(_\w+)?\.m$', 'once'))
            recipe = readRecipe(root, relative);
            catalog = [catalog; recipe]; %#ok<AGROW>
        else
            sources(end+1,1) = relative; %#ok<AGROW>
        end
    end
end
if numel(unique(catalog.Function)) ~= height(catalog)
    error('LINE:mexify:DuplicateTarget', 'Multiple active recipes produce the same MEX name.');
end
catalog.Source = repmat("hand", height(catalog), 1);

if strcmp(action, 'all') && (opts.Reharvest || ~isfile(typesFile))
    mexbuild_harvest(root, outRoot, opts.Suites);
end
if any(strcmp(action, {'recipes', 'all'}))
    if ~isfile(typesFile)
        error('LINE:mexify:NoHarvest', 'No harvested types at %s; run run_all_mexify(''harvest'') first.', typesFile);
    end
    summary = mexbuild_recipes(typesFile, recipesDir, catalog.Function);
    if strcmp(action, 'recipes')
        report = summary;
        if nargout == 0, clear report; end
        return
    end
end

% Generated recipes live outside the tree; a hand recipe for the same
% function takes precedence (mexbuild_recipes already leaves those out).
generated = dir(fullfile(recipesDir, 'mexify_auto_*.m'));
for j = 1:numel(generated)
    relative = "../" + strjoin({'build', 'matlab-mex', version('-release'), 'recipes', generated(j).name}, '/');
    recipe = readRecipe(root, relative);
    recipe = recipe(~ismember(recipe.Function, catalog.Function), :);
    recipe.Source = repmat("auto", height(recipe), 1);
    catalog = [catalog; recipe]; %#ok<AGROW>
end
catalog = sortrows(catalog, {'Area','Function'});
if numel(unique(catalog.Function)) ~= height(catalog)
    error('LINE:mexify:DuplicateTarget', 'Multiple active recipes produce the same MEX name.');
end
if opts.Source ~= "all"
    catalog = catalog(catalog.Source == opts.Source, :);
end

if strcmp(action,'inventory')
    sources = sort(sources);
    [areas,names] = fileparts(sources);
    report = table(replace(areas,"\","/"),names,sources, 'VariableNames', {'Area','Function','Source'});
    report.Configured = ismember(sources, catalog.Area + "/" + catalog.Function + ".m");
    report = selectRows(report, selection);
    if nargout == 0
        [area,~,group] = unique(report.Area);
        if ~isempty(group)
            counts = accumarray(group,1);
            configured = accumarray(group,double(report.Configured));
            disp(table(area,counts,configured,counts-configured, ...
                'VariableNames', {'Area','Sources','Configured','Unconfigured'}));
        end
        clear report
    end
    return
end

targets = selectRows(catalog, selection);
report = targets(:, {'Area','Function','Source','Recipe'});
if strcmp(action,'list')
    if nargout == 0, disp(report); clear report; end
    return
end
if isempty(targets)
    error('LINE:mexify:NoTargets', 'No active MEX targets matched "%s".', selection);
end
if exist('codegen','file') == 0 || ~license('test','MATLAB_Coder')
    error('LINE:mexify:CoderUnavailable','Building requires MATLAB Coder and a configured MEX compiler.');
end
% Without a C compiler every target would fail the same way; say so once.
% The line-matlab-deps image carries gcc for this (2026-12-05).
if isempty(mex.getCompilerConfigurations('C','Selected'))
    evalc('mex -setup C');
    if isempty(mex.getCompilerConfigurations('C','Selected'))
        error('LINE:mexify:CoderUnavailable', ['No C compiler is configured for MEX ' ...
            '(mex -setup C found none). In the docker MATLAB, rebuild the image with ' ...
            'matlab/build_matlab_image.sh.']);
    end
end

[ok,msg] = mkdir(outputDir);
if ~ok, error('LINE:mexify:OutputDirectory','%s',msg); end
[ok,attributes] = fileattrib(outputDir); %#ok<FILEATTRIB> % Also supports R2023b.
if ~ok, error('LINE:mexify:OutputDirectory','Cannot resolve %s.',outputDir); end
outputDir = attributes.Name;

% Make dependencies available in a fresh MATLAB session. Recipes are run
% in private workspaces; lineStart would also initialize Java and globals.
projectPath = {root};
for k = 1:numel(roots)
    folders = strsplit(genpath(fullfile(root,roots{k})), pathsep);
    folders = folders(~cellfun('isempty',folders));
    folders(contains(strcat(filesep,folders,filesep),[filesep 'codegen' filesep])) = [];
    projectPath = [projectPath, folders]; %#ok<AGROW>
end
addpath(projectPath{:}, '-begin');

% The output directory goes first so that parity calls reach the binaries
% just built rather than any older copy elsewhere on the path.
addpath(outputDir, '-begin');
samples = loadSamples(fullfile(recipesDir, 'samples.mat'));
csvFile = fullfile(outputDir, 'report.csv');

report.Status = strings(height(targets),1);
report.Parity = strings(height(targets),1);
report.Detail = strings(height(targets),1);
for k = 1:height(targets)
    name = targets.Function(k);
    fprintf('[%d/%d] %s\n', k, height(targets), name);
    started = tic;
    source = fullfile(root, char(targets.Area(k)), char(name + ".m"));
    binary = fullfile(outputDir, char(name + "_mex." + mexext));
    if ~opts.Force && isUpToDate(binary, source, fullfile(root, char(targets.Recipe(k))))
        report.Status(k) = "uptodate";
        report.Detail(k) = binary;
    else
        try
            report.Detail(k) = buildTarget(root, targets(k,:), outputDir);
            report.Status(k) = "built";
        catch cause
            report.Status(k) = "failed";
            report.Detail(k) = oneLine(string(cause.identifier) + " " + string(cause.message));
            fprintf(2,'  FAILED %s\n', report.Detail(k));
        end
    end
    if opts.Parity && targets.Source(k) == "auto" && report.Status(k) ~= "failed"
        report.Parity(k) = parityCheck(name, samples, source, binary);
        fprintf('  parity: %s\n', report.Parity(k));
    end
    appendCsv(csvFile, report(k,:), toc(started));
end
failed = report.Status == "failed";
fprintf('Built %d of %d targets in %s\n', sum(~failed), height(report), outputDir);
if strcmp(action, 'all')
    printSummary(report);
end
if any(failed) && nargout == 0 && strcmp(action, 'build')
    error('LINE:mexify:BuildFailed','%d MEX builds failed. See the diagnostics above.',sum(failed));
end
if nargout == 0, clear report; end
end

function opts = parseOptions(args, defaultOutput)
% Optional output directory, then name-value options.
opts = struct('OutputDir', defaultOutput, 'Source', "all", 'Force', false, ...
    'Reharvest', false, 'Suites', "examples", 'Parity', true);
if mod(numel(args), 2) == 1
    opts.OutputDir = char(args{1});
    args = args(2:end);
end
for k = 1:2:numel(args)
    key = validatestring(args{k}, {'Source','Force','Reharvest','Suites','Parity'});
    value = args{k+1};
    switch key
        case 'Source', opts.Source = string(validatestring(value, {'all','hand','auto'}));
        case 'Suites', opts.Suites = string(validatestring(value, {'examples','full'}));
        otherwise, opts.(key) = logical(value);
    end
end
end

function ok = isUpToDate(binary, source, recipe)
% A binary newer than both its entry-point source and its recipe file.
ok = false;
b = dir(binary);
if isempty(b), return; end
newest = 0;
for f = {source, recipe}
    d = dir(f{1});
    if ~isempty(d), newest = max(newest, d.datenum); end
end
ok = b.datenum > newest;
end

function samples = loadSamples(file)
% Map from generated function name to its first harvested argument set.
samples = containers.Map('KeyType', 'char', 'ValueType', 'any');
if ~isfile(file), return; end
data = load(file, 'sampleNames', 'sampleArgs');
for k = 1:numel(data.sampleNames)
    samples(char(data.sampleNames(k))) = data.sampleArgs{k};
end
end

function result = parityCheck(name, samples, source, binary)
% Run the .m and the MEX on the harvested input and compare every output.
name = char(name);
if ~isKey(samples, name) || isempty(samples(name))
    result = "nosample";
    return
end
if ~isempty(regexp(fileread(source), '\<(rand|randn|randi|randperm|randsample|rng)\>', 'once'))
    result = "random";
    return
end
mexName = [name '_mex'];
rehash;
if ~strcmp(which(mexName), binary)
    result = "error: " + mexName + " resolves to " + string(which(mexName));
    return
end
args = samples(name);
n = nargout(name);
if n < 0, n = abs(n) - 1; end
expected = cell(1, n);
actual = cell(1, n);
try
    [expected{:}] = feval(name, args{:});
catch cause
    result = "error: .m failed on the sample: " + oneLine(cause.message);
    return
end
try
    [actual{:}] = feval(mexName, args{:});
catch cause
    result = "mismatch: MEX failed: " + oneLine(cause.message);
    return
end
for i = 1:n
    if ~sameValue(expected{i}, actual{i})
        result = "mismatch: output " + i;
        return
    end
end
result = "match";
end

function same = sameValue(a, b)
% Equal class and size, same NaN and Inf positions, finite values within a
% relative 1e-10.
same = strcmp(class(a), class(b)) && isequal(size(a), size(b));
if ~same, return; end
if isnumeric(a) || islogical(a)
    a = full(double(a)); b = full(double(b));
    na = isnan(a); ia = isinf(a);
    same = isequal(na, isnan(b)) && isequal(ia, isinf(b)) && isequal(a(ia), b(ia));
    fin = ~na & ~ia;
    same = same && all(abs(a(fin) - b(fin)) <= 1e-10 * max(1, abs(a(fin))));
elseif isstruct(a)
    same = isequal(sort(fieldnames(a)), sort(fieldnames(b)));
    names = fieldnames(a);
    for e = 1:numel(a)
        for f = 1:numel(names)
            if ~same, return; end
            same = sameValue(a(e).(names{f}), b(e).(names{f}));
        end
    end
elseif iscell(a)
    for e = 1:numel(a)
        if ~same, return; end
        same = sameValue(a{e}, b{e});
    end
else
    same = isequaln(a, b);
end
end

function appendCsv(file, row, seconds)
% One line per target, written as it finishes so a killed run keeps its
% record. Text is flattened to one line so the CSV stays one row per target.
out = table(string(char(datetime('now','Format','yyyy-MM-dd HH:mm:ss'))), row.Source, row.Area, row.Function, ...
    row.Status, oneLine(row.Parity), round(seconds, 1), oneLine(row.Detail), ...
    'VariableNames', {'Time','Source','Area','Function','Status','Parity','Seconds','Detail'});
if isfile(file)
    writetable(out, file, 'WriteMode', 'append', 'WriteVariableNames', false);
else
    writetable(out, file);
end
end

function s = oneLine(s)
s = regexprep(string(s), '\s*[\r\n]+\s*', ' | ');
if strlength(s) > 400, s = extractBefore(s, 401) + "..."; end
end

function printSummary(report)
% Per-area counts and the most common failure causes.
[area, ~, group] = unique(report.Area);
if isempty(group), return; end
ok = report.Status ~= "failed";
counts = @(mask) accumarray(group, double(mask), [numel(area) 1]);
disp(table(area, counts(true(size(ok))), counts(ok), counts(~ok), ...
    counts(report.Parity == "match"), counts(startsWith(report.Parity, "mismatch")), ...
    'VariableNames', {'Area','Targets','Built','Failed','Match','Mismatch'}));
fprintf('Total: %d targets, %d built or up to date, %d failed; parity %d match, %d mismatch, %d random, %d without sample\n', ...
    height(report), nnz(ok), nnz(~ok), nnz(report.Parity == "match"), ...
    nnz(startsWith(report.Parity, "mismatch")), nnz(report.Parity == "random"), ...
    nnz(report.Parity == "nosample"));
causes = extractBefore(report.Detail(~ok) + " ", min(strlength(report.Detail(~ok)) + 1, 81));
if ~isempty(causes)
    [cause, ~, g] = unique(causes);
    n = accumarray(g, 1);
    [n, order] = sort(n, 'descend');
    top = min(15, numel(n));
    fprintf('Most common failure causes:\n');
    for k = 1:top
        fprintf('  %4d  %s\n', n(k), cause(order(k)));
    end
end
end

function selected = selectRows(input, selection)
selection = string(selection);
if ~isscalar(selection) || ismissing(selection)
    error('LINE:mexify:Selection','Specify one function, family or relative subtree.');
end
selection = replace(selection, "\", "/");
if selection == ""
    selected = input;
else
    match = input.Function == selection | input.Area == selection | ...
        endsWith(input.Area, "/" + selection) | startsWith(input.Area, selection + "/");
    selected = input(match,:);
end
end

function targets = readRecipe(root, relative)
% Read flat Coder recipe scripts. Retain the setup preceding each call:
% util/mexify.m reassigns ARGS between entries. Disabled calls, including
% calls inside nested MATLAB block comments, never enter the catalog.
lines = splitlines(string(fileread(fullfile(root,relative))));
rows = strings(0,6);
area = string(fileparts(relative));
area = replace(area,"\","/");
setup = strings(0,1);
depth = 0;
i = 0;
while i < numel(lines)
    i = i+1;
    line = strtrim(lines(i));
    if line == "%{", depth = depth+1; continue; end
    if line == "%}", depth = depth-1; continue; end
    % Generated recipes live outside the tree and name their source area.
    header = regexp(char(line), '^%\s*mexify-area:\s*(\S+)\s*$', 'tokens', 'once');
    if depth == 0 && ~isempty(header)
        area = string(header{1});
        continue
    end
    if depth > 0 || line == "" || startsWith(line,"%"), continue; end
    if isempty(regexp(line,'^codegen(?:\s|\(|$)','once'))
        setup(end+1,1) = lines(i); %#ok<AGROW>
        continue
    end

    % Join MATLAB continuations and retain the actual -args expression.
    start = i;
    while ~isempty(regexp(line,'\.\.\.[^\n]*$','once')) && i < numel(lines)
        i = i+1;
        line = regexprep(line,'\.\.\.[^\n]*$','') + " " + strtrim(lines(i));
    end
    tokens = regexp(char(line), ...
        '^codegen\s+-config\s+(\w+)\s+(\w+)\s+-args\s+(.+?)\s*(?:%.*)?$', ...
        'tokens','once');
    if isempty(tokens)
        error('LINE:mexify:RecipeSyntax','Unsupported codegen command at %s line %d.',relative,start);
    end
    rows(end+1,:) = [area,string(tokens{2}),relative, ...
        join(setup,newline),string(tokens{1}),string(tokens{3})]; %#ok<AGROW>
end
targets = array2table(rows,'VariableNames',{'Area','Function','Recipe','Setup','Config','Args'});
end

function binary = buildTarget(root, target, outputDir)
work = tempname(outputDir);
[ok,msg] = mkdir(work);
if ~ok, error('LINE:mexify:Workspace','%s',msg); end
previousDir = pwd;
previousPath = path;
restore = onCleanup(@() leaveWorkspace(previousDir,previousPath,work));
cd(work);
sourceDir = fullfile(root,char(target.Area));
addpath(sourceDir,'-begin');
name = char(target.Function);
source = fullfile(sourceDir,[name '.m']);
if ~isfile(source)
    error('LINE:mexify:MissingSource','Missing recipe entry point %s.',source);
end
[config,args] = recipeInputs(target.Setup,target.Config,target.Args);
codegenReport = []; %#ok<NASGU> assigned by codegen's -reportinfo
try
    codegen('-config',config,name,'-args',args,'-reportinfo','codegenReport');
catch failure
    % Coder throws emlc:compilationError with an EMPTY message; the cause is
    % only in the report, so the report table would otherwise group every
    % failure under one blank reason.
    throw(codegenFailure(failure, codegenReport));
end
filename = [name '_mex.' mexext];
binary = fullfile(outputDir,filename);
% An older binary elsewhere on the path cannot satisfy this check.
if ~isfile(fullfile(work,filename))
    error('LINE:mexify:MissingBinary','Coder did not produce %s.',filename);
end
[ok,msg] = movefile(fullfile(work,filename),binary,'f');
if ~ok, error('LINE:mexify:Publish','%s',msg); end
end

function cause = codegenFailure(failure, report)
% The first Coder error of a failed codegen call, as an MException carrying
% Coder's own identifier. A C build error says only "C compiler produced
% errors", so the first compiler or linker diagnostic from the build log is
% appended to it.
if ~isa(report, 'coder.ReportInfo')
    cause = failure;
    return
end
messages = report.Messages;
errors = messages(strcmp({messages.Type}, 'Error'));
if isempty(errors)
    cause = failure;
    return
end
id = errors(1).Identifier;
text = string(errors(1).Text);
if strcmp(id, 'Coder:FE:TargetBuildError')
    for log = report.BuildLogs(:).'
        lines = splitlines(string(log.Text));
        hit = lines(~cellfun(@isempty, regexp(cellstr(lines), '(error:|/ld: |undefined reference)', 'once')));
        if ~isempty(hit)
            text = text + " " + strtrim(hit(1));
            break
        end
    end
end
cause = MException(id, '%s', text);
end

function [configuration,inputTypes] = recipeInputs(setup, config, args)
% Construct the operand expression first. The setup script can then use
% common names such as "args" or "config" for its own local variables.
mexifyExpression = char("{" + config + "," + args + "}");
eval(char(setup));
operands = eval(mexifyExpression);
configuration = operands{1};
inputTypes = operands{2};
end

function leaveWorkspace(previousDir,previousPath,work)
cd(previousDir);
path(previousPath);
rmdir(work,'s');
end
