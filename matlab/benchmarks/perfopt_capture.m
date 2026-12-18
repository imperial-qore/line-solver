function perfopt_capture(outFile, pattern)
% PERFOPT_CAPTURE Run the in-tree example and getting-started tests and record
% every plain-data workspace variable each leaves behind, for a bit-for-bit
% comparison with PERFOPT_COMPARE. PATTERN is an optional regexp on test names.
if nargin < 2, pattern = ''; end
warning off;
here = fileparts(which('allTestsExamplesRunner'));
names = [runnerTests(fullfile(here, 'allTestsExamplesRunner.m')), ...
    runnerTests(fullfile(here, 'allTestsGettingStartedRunner.m'))];
if ~isempty(pattern)
    names = names(~cellfun('isempty', regexp(names, pattern, 'once')));
end
cap = struct('name', {}, 'data', {}, 'error', {}, 'duration', {});
for i = 1:numel(names)
    setappdata(0, 'PERFOPT_name', names{i});
    close all force;
    [data, err, dur] = runOne();
    cap(end+1) = struct('name', names{i}, 'data', data, 'error', err, 'duration', dur); %#ok<AGROW>
    fprintf('PERFOPT %3d/%d %-45s %8.2fs %s\n', i, numel(names), names{i}, dur, err);
    save(outFile, 'cap', '-v7.3');
end
fprintf('PERFOPT CAPTURE DONE %d tests, %d errors, %.1fs\n', numel(cap), ...
    nnz(~cellfun('isempty', {cap.error})), sum([cap.duration]));
end

function names = runnerTests(file)
txt = regexp(fileread(file), '\n', 'split');
names = {};
for i = 1:numel(txt)
    l = strtrim(txt{i});
    if isempty(l) || l(1) == '%', continue; end
    tok = regexp(l, '^clearvars;\s*(test_\w+);', 'tokens', 'once');
    if isempty(tok)
        tok = regexp(l, '^testName\s*=\s*''(test_\w+)''', 'tokens', 'once');
    end
    if ~isempty(tok), names{end+1} = tok{1}; end %#ok<AGROW>
end
end

function [PERFOPT_data, PERFOPT_err, PERFOPT_dur] = runOne()
% The test script runs in THIS workspace; examples call clear, so nothing the
% harness needs is kept in a variable across the evalc.
setappdata(0, 'PERFOPT_err', '');
setappdata(0, 'PERFOPT_tic', tic);
try
    evalc(getappdata(0, 'PERFOPT_name'));
catch PERFOPT_me
    setappdata(0, 'PERFOPT_err', [PERFOPT_me.identifier ': ' PERFOPT_me.message]);
end
PERFOPT_dur = toc(getappdata(0, 'PERFOPT_tic'));
PERFOPT_err = regexprep(getappdata(0, 'PERFOPT_err'), '\s+', ' ');
clear PERFOPT_me
PERFOPT_w = whos;
PERFOPT_data = struct();
for PERFOPT_i = 1:numel(PERFOPT_w)
    if strncmp(PERFOPT_w(PERFOPT_i).name, 'PERFOPT_', 8), continue; end
    PERFOPT_data.(PERFOPT_w(PERFOPT_i).name) = canon(eval(PERFOPT_w(PERFOPT_i).name), 0);
end
end

function v = canon(x, depth)
% Reduce a value to plain data; objects and handles are replaced by a marker.
if depth > 12
    v = '<depth>';
elseif isnumeric(x) || islogical(x) || ischar(x)
    v = x;
elseif isstring(x)
    v = cellstr(x);
elseif iscategorical(x)
    v = cellstr(x);
elseif istable(x)
    v = struct('PERFOPT_table', true, 'names', {x.Properties.VariableNames}, 'cols', {cell(1, width(x))});
    for j = 1:width(x)
        v.cols{j} = canon(x.(j), depth+1);
    end
elseif iscell(x)
    v = cell(size(x));
    for j = 1:numel(x)
        v{j} = canon(x{j}, depth+1);
    end
elseif isstruct(x)
    f = fieldnames(x);
    v = cell(numel(x), numel(f)+1);
    for k = 1:numel(x)
        for j = 1:numel(f)
            v{k,j} = canon(x(k).(f{j}), depth+1);
        end
        v{k,end} = f;
    end
else
    v = ['<' class(x) '>'];
end
end
