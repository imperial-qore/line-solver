function perfopt_chardiff(baseFile, newFile, varName)
% PERFOPT_CHARDIFF Print the differing stretch of every char variable VARNAME
% that differs between two PERFOPT_CAPTURE files.
A = load(baseFile); A = A.cap;
B = load(newFile); B = B.cap;
[~, ia, ib] = intersect({A.name}, {B.name}, 'stable');
for k = 1:numel(ia)
    a = A(ia(k)).data; b = B(ib(k)).data;
    if ~isfield(a, varName) || ~isfield(b, varName), continue; end
    x = a.(varName); y = b.(varName);
    if ~ischar(x) || ~ischar(y) || isequal(x, y), continue; end
    if numel(x) ~= numel(y)
        fprintf('%s: lengths %d vs %d\n', A(ia(k)).name, numel(x), numel(y));
        continue
    end
    idx = find(x ~= y);
    lo = max(1, idx(1) - 60); hi = min(numel(x), idx(end) + 20);
    fprintf('%s: %d chars differ in [%d,%d]\n  A: %s\n  B: %s\n', A(ia(k)).name, ...
        numel(idx), idx(1), idx(end), regexprep(x(lo:hi), '\s+', ' '), regexprep(y(lo:hi), '\s+', ' '));
end
end
