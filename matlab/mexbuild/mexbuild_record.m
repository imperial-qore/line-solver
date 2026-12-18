function out = mexbuild_record(idx, args, file)
% MEXBUILD_RECORD  Record the argument types a harvested function receives.
%   mexbuild_record(idx, args) is the call mexbuild_harvest inserts at the top
%   of candidate number idx in the instrumented copy; args holds its inputs
%   (varargin expanded). It merges a type descriptor per argument position
%   (class, min/max size, complex, sparse, struct fields, cell element) and
%   keeps the first small argument set at the largest arity seen, for the
%   parity check after the build.
%
%   Control calls:
%     mexbuild_record('init', n, file)  start recording n candidates, saving to file
%     recs = mexbuild_record('get')     the records so far (cell, one per candidate)
%     mexbuild_record('save')           write the records to the file now
%
%   State lives in persistent variables for speed and is mirrored to the
%   root object's appdata whenever it changes, because the suites call
%   "clear all"/"clear functions" which would wipe the persistent copy.
%   A function whose descriptors have not changed for STALE calls is no
%   longer inspected, so hot helpers cost one counter increment per call.

persistent recs stale lastSave
STALE = 2000;
SAVE_EVERY = 600; % seconds

if ischar(idx)
    switch idx
        case 'init'
            recs = cell(args, 1);
            stale = zeros(args, 1);
            setappdata(groot, 'LINE_MEXBUILD_RECS', recs);
            setappdata(groot, 'LINE_MEXBUILD_FILE', file);
            lastSave = tic;
        case 'get'
            restore();
            out = recs;
        case 'save'
            restore();
            saveRecs();
        otherwise
            error('LINE:mexbuild:Control', 'Unknown control call "%s".', idx);
    end
    return
end

if isempty(stale)
    restore();
    if isempty(stale), return; end % recording was never initialised
end
if stale(idx) > STALE
    return
end

r = recs{idx};
changed = false;
if isempty(r)
    r = struct('arity', 0, 'args', {{}}, 'sample', {[]}, 'events', 0);
    changed = true;
end
n = numel(args);
if n > r.arity
    r.args(end+1:n) = {[]};
    r.arity = n;
    r.sample = [];
    changed = true;
end
total = 0;
supported = true;
for i = 1:n
    d = describe(args{i}, 0);
    total = total + d.numel;
    supported = supported && d.unsupported == "";
    [merged, ch] = mergeDesc(r.args{i}, d);
    if ch
        r.args{i} = merged;
        changed = true;
    end
end
if n == r.arity && isempty(r.sample) && supported && total <= 1e4
    r.sample = args;
    changed = true;
end

if changed
    r.events = r.events + 1;
    recs{idx} = r;
    stale(idx) = 0;
    setappdata(groot, 'LINE_MEXBUILD_RECS', recs);
    if isempty(lastSave) || toc(lastSave) > SAVE_EVERY
        saveRecs();
        lastSave = tic;
    end
else
    stale(idx) = stale(idx) + 1;
end

    function restore()
        if isappdata(groot, 'LINE_MEXBUILD_RECS')
            recs = getappdata(groot, 'LINE_MEXBUILD_RECS');
            if numel(stale) ~= numel(recs)
                stale = zeros(numel(recs), 1);
            end
        end
    end

    function saveRecs()
        target = '';
        if isappdata(groot, 'LINE_MEXBUILD_FILE')
            target = getappdata(groot, 'LINE_MEXBUILD_FILE');
        end
        if isempty(target) || isempty(recs), return; end
        records = recs;
        save(target, 'records', '-v7.3');
    end
end

function d = describe(x, depth)
% One argument's type descriptor. Sizes are kept as min and max per
% dimension so that merging several calls tells fixed from varying dims.
sz = size(x);
d = struct('class', string(class(x)), 'smin', sz, 'smax', sz, ...
    'complex', false, 'sparse', false, 'fields', [], 'elem', [], ...
    'numel', numel(x), 'unsupported', "");
if isnumeric(x)
    d.complex = ~isreal(x);
    d.sparse = issparse(x);
elseif islogical(x)
    d.sparse = issparse(x);
elseif ischar(x)
    % nothing more to record
elseif isstring(x)
    if ~isscalar(x), d.unsupported = "string array"; end
elseif isstruct(x)
    if depth >= 4
        d.unsupported = "struct nested deeper than 4";
        return
    end
    names = fieldnames(x);
    f = struct();
    total = 0;
    for k = 1:numel(names)
        fd = [];
        for e = 1:min(numel(x), 20)
            [fd, ~] = mergeDesc(fd, describe(x(e).(names{k}), depth+1));
        end
        if isempty(fd) % empty struct array: no values to look at
            fd = describe([], depth+1);
        end
        f.(names{k}) = fd;
        total = total + fd.numel * max(numel(x), 1);
        if d.unsupported == "" && fd.unsupported ~= ""
            d.unsupported = "field " + names{k} + ": " + fd.unsupported;
        end
    end
    d.fields = f;
    d.numel = total;
elseif iscell(x)
    if depth >= 4
        d.unsupported = "cell nested deeper than 4";
        return
    end
    ed = [];
    total = 0;
    for e = 1:min(numel(x), 50)
        one = describe(x{e}, depth+1);
        total = total + one.numel;
        [ed, ~] = mergeDesc(ed, one);
    end
    d.elem = ed;
    d.numel = total * max(numel(x), 1) / max(min(numel(x), 50), 1);
    if isempty(ed)
        d.unsupported = "always-empty cell";
    elseif ed.unsupported ~= ""
        d.unsupported = "cell element: " + ed.unsupported;
    end
elseif isa(x, 'function_handle')
    d.unsupported = "function handle";
else
    d.unsupported = "class " + class(x);
end
end

function [a, changed] = mergeDesc(a, b)
% Merge descriptor b into a; changed is true when a grew.
if isempty(a)
    a = b;
    changed = true;
    return
end
if isempty(b)
    changed = false;
    return
end
old = a;
if a.class ~= b.class
    numericLike = @(c) any(c == ["double","single","logical","int8","uint8", ...
        "int16","uint16","int32","uint32","int64","uint64"]);
    if numericLike(a.class) && numericLike(b.class)
        a.class = "double";
    elseif a.unsupported == ""
        a.unsupported = "class varies (" + a.class + "/" + b.class + ")";
    end
end
n = max(numel(a.smin), numel(b.smin));
a.smin = min(pad(a.smin, n), pad(b.smin, n));
a.smax = max(pad(a.smax, n), pad(b.smax, n));
a.complex = a.complex || b.complex;
a.sparse = a.sparse || b.sparse;
a.numel = max(a.numel, b.numel);
if a.unsupported == "" && b.unsupported ~= ""
    a.unsupported = b.unsupported;
end
if isstruct(a.fields) || isstruct(b.fields)
    if ~isstruct(a.fields) || ~isstruct(b.fields)
        if a.unsupported == "", a.unsupported = "struct fields vary"; end
    else
        fa = fieldnames(a.fields);
        fb = fieldnames(b.fields);
        if ~isequal(sort(fa), sort(fb))
            if a.unsupported == "", a.unsupported = "struct fields vary"; end
        else
            for k = 1:numel(fa)
                [a.fields.(fa{k}), ~] = mergeDesc(a.fields.(fa{k}), b.fields.(fa{k}));
            end
        end
    end
end
if ~isempty(a.elem) || ~isempty(b.elem)
    [a.elem, ~] = mergeDesc(a.elem, b.elem);
    if a.unsupported == "always-empty cell" && ~isempty(a.elem)
        a.unsupported = "";
    end
end
changed = ~isequaln(a, old);
end

function v = pad(v, n)
v(end+1:n) = 1;
end
