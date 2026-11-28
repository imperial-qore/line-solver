function laws = lal_object_laws(obj, prefix)
% LAWS = LAL_OBJECT_LAWS(OBJ, PREFIX) every distribution an object holds
%
% MATLAB port of line_solver.lal.markov.object_laws. LAWS is an Nx2 cell
% {path, distribution} collecting every Distribution held in the properties
% of OBJ (all of them, read through struct(OBJ)), descending into cells,
% structs, containers.Map values and node sections (Section objects), at
% most five levels deep. Model objects (nodes, classes, networks, LQN
% elements) are not descended into: each is walked from its own entry, so
% that back-references do not loop.
laws = cell(0, 2);
ws = warning('off', 'MATLAB:structOnObject');
restore = onCleanup(@() warning(ws));
try
    s = struct(obj);
catch
    s = struct();
    p = properties(obj);
    for k = 1:numel(p)
        try
            s.(p{k}) = obj.(p{k});
        catch
        end
    end
end
f = fieldnames(s);
for k = 1:numel(f)
    laws = walk(s.(f{k}), [prefix '.' f{k}], laws, 0);
end
end

function laws = walk(value, path, laws, depth)
if depth > 5
    return
end
if isa(value, 'Distribution')
    for k = 1:numel(value)
        laws(end+1, :) = {path, value(k)}; %#ok<AGROW>
    end
    return
end
if iscell(value)
    for k = 1:numel(value)
        laws = walk(value{k}, sprintf('%s[%d]', path, k), laws, depth + 1);
    end
elseif isstruct(value)
    f = fieldnames(value);
    for i = 1:numel(value)
        for k = 1:numel(f)
            laws = walk(value(i).(f{k}), sprintf('%s[%s]', path, f{k}), laws, depth + 1);
        end
    end
elseif isa(value, 'containers.Map')
    keys = value.keys();
    for k = 1:numel(keys)
        laws = walk(value(keys{k}), sprintf('%s[%s]', path, char(string(keys{k}))), laws, depth + 1);
    end
elseif isa(value, 'Section')
    ws = warning('off', 'MATLAB:structOnObject');
    restore = onCleanup(@() warning(ws));
    for i = 1:numel(value)
        try
            s = struct(value(i));
        catch
            continue
        end
        f = fieldnames(s);
        for k = 1:numel(f)
            laws = walk(s.(f{k}), [path '.' f{k}], laws, depth + 1);
        end
    end
    clear restore
end
end
