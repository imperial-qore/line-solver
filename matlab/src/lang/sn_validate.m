function violations = sn_validate(sn, mode)
% VIOLATIONS = SN_VALIDATE(SN) check a NetworkStruct against its contract.
% VIOLATIONS = SN_VALIDATE(SN, 'error') raise on the first violation instead.
%
% The contract is sn_contract: every field a NetworkStruct may carry, whether
% getStruct always produces it ('required'), produces it only for models that
% use the feature ('optional'), or only a solver's own derived copy carries it
% ('derived'), with the classes and shapes its value may take. Shapes are
% written in the struct's own dimensions: M stations, K classes, N nodes,
% S stateful nodes, C chains, R regions, and products such as SK.
%
% Four kinds of violation are reported, one string each:
%   - a required field is missing;
%   - a field is not in the contract at all (a misspelled sn.nstation, or a
%     new field that was not declared);
%   - a value has a class the contract does not admit;
%   - a non-empty value has a size none of the field's shapes admits.
%
% getStruct calls this after every struct (re)build when the session asks for
% it, i.e. at VerboseLevel.DEBUG or with LINE_VALIDATE_SN=1 in the
% environment, and reports what it finds as warnings. The tests call it with
% 'error' on every example model.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 2
    mode = 'list';
end
violations = {};
contract = sn_contract();
names = {contract.name};
fields = fieldnames(sn);

dims = struct('M', sn.nstations, 'K', sn.nclasses, 'N', sn.nnodes, ...
    'S', sn_dim(sn, 'nstateful', NaN), 'C', sn.nchains, 'R', sn_dim(sn, 'nregions', 0));

for k = 1:numel(contract)
    if strcmp(contract(k).group, 'required') && ~isfield(sn, contract(k).name)
        violations{end+1} = sprintf('required field sn.%s is missing', contract(k).name); %#ok<AGROW>
    end
end
for f = 1:numel(fields)
    name = fields{f};
    k = find(strcmp(names, name), 1);
    if isempty(k)
        violations{end+1} = sprintf(['sn.%s is not in sn_contract: misspelled, or a new field ' ...
            'that was never declared'], name); %#ok<AGROW>
        continue
    end
    v = sn.(name);
    cls = class(v);
    if ~isempty(contract(k).classes) && ~any(strcmp(cls, contract(k).classes))
        violations{end+1} = sprintf('sn.%s is a %s, but the contract admits %s', ...
            name, cls, strjoin(contract(k).classes, ' or ')); %#ok<AGROW>
        continue
    end
    if isempty(v) || isempty(contract(k).shapes)
        continue
    end
    if ~shape_admits(size(v), contract(k).shapes, dims)
        violations{end+1} = sprintf('sn.%s is %s, but the contract admits %s', ...
            name, mat2str(size(v)), strjoin(contract(k).shapes, ' or ')); %#ok<AGROW>
    end
end

if strcmp(mode, 'error') && ~isempty(violations)
    line_error('LINE:internal:Contract', mfilename, sprintf('NetworkStruct violates its contract:\n  %s', ...
        strjoin(violations, sprintf('\n  '))));
end
end

function d = sn_dim(sn, field, absent)
if isfield(sn, field) && ~isempty(sn.(field))
    d = sn.(field);
else
    d = absent;
end
end

function ok = shape_admits(sz, shapes, dims)
% true when SZ matches one of SHAPES, tokens such as 'MxK', '1xSK', 'N+Rx1',
% '3K+1', or '*' for any extent.
ok = false;
if numel(sz) ~= 2
    ok = any(strcmp(shapes, 'nd'));
    return
end
for s = 1:numel(shapes)
    parts = strsplit(shapes{s}, 'x');
    if numel(parts) ~= 2
        continue
    end
    if extent_admits(parts{1}, sz(1), dims) && extent_admits(parts{2}, sz(2), dims)
        ok = true;
        return
    end
end
end

function ok = extent_admits(tok, n, dims)
% '*' admits any extent; otherwise a sum of terms, each an optional integer
% coefficient times a product of dimension letters: '1', 'M', 'SK', 'N+R', '3K+1'.
if strcmp(tok, '*')
    ok = true;
    return
end
v = 0;
terms = strsplit(tok, '+');
for t = 1:numel(terms)
    term = terms{t};
    coef = regexp(term, '^\d+', 'match', 'once');
    if isempty(coef)
        f = 1;
    else
        f = str2double(coef);
        term = term(numel(coef)+1:end);
    end
    for c = term
        f = f * dims.(c);
    end
    v = v + f;
end
ok = (v == n);
end
