function nchanged = perfopt_compare(baseFile, newFile, base2File)
% PERFOPT_COMPARE Bit-for-bit comparison of two PERFOPT_CAPTURE files. With a
% third file (a second run of the SAME code as BASEFILE), every leaf that
% differs between the two baselines is treated as not reproducible and
% excluded, and reported as such.
A = load(baseFile); A = A.cap;
B = load(newFile); B = B.cap;
mask = {};
if nargin >= 3 && ~isempty(base2File)
    C = load(base2File); C = C.cap;
    [mask, mdet] = diffCaps(A, C);
    fprintf('NOT REPRODUCIBLE between the two baselines: %d leaves\n', numel(mask));
    for i = 1:numel(mask), fprintf('  ~ %s %s\n', mask{i}, mdet{i}); end
end
[d, det] = diffCaps(A, B);
keep = ~ismember(d, mask);
changed = d(keep); det = det(keep);
fprintf('CHANGED versus baseline: %d leaves (%d compared tests)\n', numel(changed), numel(intersect({A.name}, {B.name})));
for i = 1:numel(changed), fprintf('  ! %s %s\n', changed{i}, det{i}); end
[~, ia, ib] = intersect({A.name}, {B.name}, 'stable');
ta = [A(ia).duration]; tb = [B(ib).duration];
fprintf('TIME base %.1fs new %.1fs speedup %.2fx\n', sum(ta), sum(tb), sum(ta)/sum(tb));
[~, o] = sort(ta - tb, 'descend');
for k = o(1:min(30, numel(o)))
    fprintf('  %-45s %8.2f -> %8.2f  (%.2fx)\n', A(ia(k)).name, ta(k), tb(k), ta(k)/tb(k));
end
fprintf('SLOWER (largest regressions):\n');
for k = o(end:-1:max(1, numel(o)-9))
    if tb(k) > ta(k)
        fprintf('  %-45s %8.2f -> %8.2f  (%.2fx)\n', A(ia(k)).name, ta(k), tb(k), ta(k)/tb(k));
    end
end
nchanged = numel(changed);
end

function [d, det] = diffCaps(A, B)
d = {}; det = {};
[~, ia, ib] = intersect({A.name}, {B.name}, 'stable');
for k = 1:numel(ia)
    a = A(ia(k)); b = B(ib(k));
    if ~strcmp(a.error, b.error)
        d{end+1} = [a.name ':<error>']; %#ok<AGROW>
        det{end+1} = sprintf('"%s" vs "%s"', a.error, b.error); %#ok<AGROW>
    end
    [dk, detk] = diffVal(a.data, b.data, a.name);
    d = [d, dk]; det = [det, detk]; %#ok<AGROW>
end
end

function [d, det] = diffVal(a, b, path)
d = {}; det = {};
if ischar(a) && ischar(b)
    a = normText(a); b = normText(b);
end
if isequaln(a, b) && strcmp(class(a), class(b))
    return
end
if isstruct(a) && isstruct(b) && isscalar(a) && isscalar(b)
    f = union(fieldnames(a), fieldnames(b));
    for j = 1:numel(f)
        if ~isfield(a, f{j}) || ~isfield(b, f{j})
            d{end+1} = [path '.' f{j}]; det{end+1} = '<missing on one side>'; %#ok<AGROW>
        else
            [dj, detj] = diffVal(a.(f{j}), b.(f{j}), [path '.' f{j}]);
            d = [d, dj]; det = [det, detj]; %#ok<AGROW>
        end
    end
elseif iscell(a) && iscell(b) && isequal(size(a), size(b))
    for j = 1:numel(a)
        [dj, detj] = diffVal(a{j}, b{j}, sprintf('%s{%d}', path, j));
        d = [d, dj]; det = [det, detj]; %#ok<AGROW>
    end
elseif isnumeric(a) && isnumeric(b) && isequal(size(a), size(b))
    d{1} = path;
    det{1} = sprintf('[maxabs %.3g]', max(abs(double(a(:)) - double(b(:))), [], 'omitnan'));
else
    d{1} = path;
    det{1} = sprintf('[%s %s vs %s %s]', class(a), mat2str(size(a)), class(b), mat2str(size(b)));
end
end

function t = normText(t)
% Drop what legitimately differs between two checkouts and two runs: the tree
% root, wall-clock timings and temporary file names.
if size(t, 1) ~= 1, return; end
t = regexprep(t, '/scratch/bitbucket/gcasale/perfopt-base|/scratch/gcasale/code/worktrees/perfopt', '<ROOT>');
t = regexprep(t, 'completed in [0-9.eE+-]+s', 'completed in <T>s');
t = regexprep(t, 'tmp_tp[0-9a-f_]+', '<TMP>');
end
