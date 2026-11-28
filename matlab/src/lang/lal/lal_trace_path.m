function p = lal_trace_path(name)
% P = LAL_TRACE_PATH(NAME) resolve a replayer trace path
%
% As given when it exists, else relative to the LINE repository root, since
% the tutorial files name traces relative to the root.
p = name;
if ~lal_isabsolute(p) && ~isfile(p)
    root = fileparts(fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))));
    alt = fullfile(root, p);
    if isfile(alt)
        p = alt;
    end
end
if isfile(p) && ~lal_isabsolute(p)
    p = fullfile(pwd, p);
end
end

function tf = lal_isabsolute(p)
tf = ~isempty(p) && (p(1) == '/' || p(1) == '\' || (numel(p) > 1 && p(2) == ':'));
end
