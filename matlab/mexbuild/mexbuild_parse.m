function info = mexbuild_parse(file)
% MEXBUILD_PARSE  Locate the primary function signature of a MATLAB file.
%   info = mexbuild_parse(file) returns a struct with fields
%     Kind       "function", "classdef", "script" or "empty"
%     Name       entry-point name (the file name, which MATLAB dispatches on)
%     Inputs     string row of declared input names ("~" kept, "varargin" kept)
%     Varargin   true when the last declared input is varargin
%     Lines      the file split into lines
%     InsertAt   index of the first executable line of the primary body, after
%                the signature, its continuations and any arguments blocks;
%                0 when the primary body is empty
%     Reason     why the file cannot be instrumented ("" when it can)
%   Used by mexbuild_candidates (what is a candidate) and mexbuild_harvest
%   (where to put the recording call). Nothing here runs the file.

[~, name] = fileparts(file);
text = fileread(file);
lines = splitlines(string(text));
info = struct('Kind', "empty", 'Name', string(name), 'Inputs', strings(1,0), ...
    'Varargin', false, 'Lines', lines, 'InsertAt', 0, 'Reason', "");

i = nextCode(lines, 1);
if i == 0
    info.Reason = "no code";
    return
end
first = strtrim(lines(i));
if ~isempty(regexp(first, '^classdef\>', 'once'))
    info.Kind = "classdef"; info.Reason = "classdef file";
    return
end
if isempty(regexp(first, '^function\>', 'once'))
    info.Kind = "script"; info.Reason = "script (no function)";
    return
end
info.Kind = "function";

% Join the signature's continuation lines. Text after "..." is a comment.
signature = codePart(lines(i));
last = i;
while ~isempty(regexp(signature, '\.\.\.', 'once')) && last < numel(lines)
    signature = extractBefore(signature, "...") + " " + codePart(lines(last+1));
    last = last + 1;
end
% Two steps on purpose: MATLAB's regexp returns no token at all for a capture
% group nested inside an optional group, so the input list cannot be captured
% by the same pattern that makes it optional.
head = regexp(char(signature), ...
    '^\s*function\s*(?:(?:\[[^\]]*\]|[\w~]+)\s*=\s*)?[\w.]+\s*', 'match', 'once');
if isempty(head)
    info.Reason = "unparsed signature";
    return
end
rest = extractAfter(signature, strlength(string(head)));
list = "";
if startsWith(rest, "(")
    tokens = regexp(char(rest), '^\(([^)]*)\)', 'tokens', 'once');
    if isempty(tokens)
        info.Reason = "unparsed signature";
        return
    end
    list = string(tokens{1});
end
inputs = strtrim(split(list, ","));
inputs = inputs(inputs ~= "").';
info.Inputs = inputs;
info.Varargin = ~isempty(inputs) && inputs(end) == "varargin";
if any(inputs(1:end-info.Varargin) == "varargin")
    info.Reason = "varargin not last";
    return
end

% Skip help text and any arguments blocks: the recording call must come
% after them, since arguments blocks have to open the body.
k = nextCode(lines, last+1);
while k > 0 && ~isempty(regexp(strtrim(lines(k)), '^arguments\>', 'once'))
    k = k + 1;
    while k <= numel(lines) && isempty(regexp(codePart(lines(k)), '^\s*end\s*;?\s*$', 'once'))
        k = k + 1;
    end
    if k > numel(lines)
        info.Reason = "unterminated arguments block";
        return
    end
    k = nextCode(lines, k+1);
end
if k == 0
    info.Reason = "empty body";
    return
end
body = strtrim(lines(k));
if ~isempty(regexp(body, '^(function|end)\>', 'once'))
    info.Reason = "empty body";
    return
end
info.InsertAt = k;
end

function k = nextCode(lines, k)
% Index of the next line holding code, skipping blank lines, comments and
% block comments; 0 at end of file.
depth = 0;
while k <= numel(lines)
    t = strtrim(lines(k));
    if t == "%{"
        depth = depth + 1;
    elseif t == "%}"
        depth = max(depth - 1, 0);
    elseif depth == 0 && t ~= "" && ~startsWith(t, "%")
        return
    end
    k = k + 1;
end
k = 0;
end

function s = codePart(line)
% A line with any trailing comment removed. Signatures and "end" lines hold
% no quoted text, so the first "%" starts the comment.
s = line;
p = strfind(s, "%");
if ~isempty(p)
    s = extractBefore(s, p(1));
end
end
