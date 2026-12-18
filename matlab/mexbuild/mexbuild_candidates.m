function [candidates, skipped] = mexbuild_candidates(root)
% MEXBUILD_CANDIDATES  Plain functions under src/api, util and lib.
%   [candidates, skipped] = mexbuild_candidates(root) scans the matlab/ tree at
%   root and returns two tables with variables Area, Function, Source (path
%   relative to root), plus Inputs/Varargin/InsertAt for candidates and Reason
%   for skipped files.
%
%   Entry points under @class, +package and private/ folders are left out
%   (Coder can compile them only through a public caller), as are recipe
%   scripts (mexify*.m) and Coder workspaces (codegen/). Files that are
%   classdef, scripts, or have no instrumentable body are reported in
%   skipped with the reason.

roots = {'src/api', 'util', 'lib'};
rows = {};
skip = {};
for r = 1:numel(roots)
    files = dir(fullfile(root, roots{r}, '**', '*.m'));
    for j = 1:numel(files)
        full = fullfile(files(j).folder, files(j).name);
        relative = string(strrep(full, filesep, '/'));
        relative = extractAfter(relative, strlength(string(strrep(root, filesep, '/'))) + 1);
        area = string(fileparts(relative));
        [~, name] = fileparts(files(j).name);
        name = string(name);
        segments = split(area, "/");
        if contains("/" + relative, "/codegen/") || startsWith(name, "mexify")
            continue
        end
        if any(startsWith(segments, ["@", "+"])) || any(segments == "private")
            skip(end+1, :) = {area, name, relative, "class, package or private folder"}; %#ok<AGROW>
            continue
        end
        info = mexbuild_parse(full);
        if info.Reason ~= ""
            skip(end+1, :) = {area, name, relative, info.Reason}; %#ok<AGROW>
            continue
        end
        rows(end+1, :) = {area, name, relative, string(strjoin(cellstr(info.Inputs), ',')), ...
            info.Varargin, info.InsertAt}; %#ok<AGROW>
    end
end
names = {'Area', 'Function', 'Source', 'Inputs', 'Varargin', 'InsertAt'};
if isempty(rows)
    candidates = table(strings(0,1), strings(0,1), strings(0,1), strings(0,1), ...
        false(0,1), zeros(0,1), 'VariableNames', names);
else
    candidates = cell2table(rows, 'VariableNames', names);
end
candidates.Inputs = string(candidates.Inputs);
candidates.Inputs(ismissing(candidates.Inputs)) = "";
candidates = sortrows(candidates, {'Area', 'Function'});
names = {'Area', 'Function', 'Source', 'Reason'};
if isempty(skip)
    skipped = table(strings(0,1), strings(0,1), strings(0,1), strings(0,1), ...
        'VariableNames', names);
else
    skipped = cell2table(skip, 'VariableNames', names);
end
end
