function d = lal_markovian_distribution(dist, args, numeric)
% D = LAL_MARKOVIAN_DISTRIBUTION(DIST, ARGS, NUMERIC) one Markovian law from a declaration
%
% MATLAB port of line_solver.lal.network.markovian_distribution, shared by
% the declarative network subset (lal_build_network): 'exp RATE',
% 'erlang RATE PHASES', 'erlang_mean_order MEAN PHASES',
% 'hyperexp P RATE1 RATE2', 'ph ALPHA T', 'aph ALPHA T',
% 'coxian RATES PROBS', 'map D0 D1', 'mmpp2 L0 L1 S0 S1',
% 'mmap D0 D1 D11 ... D1K', 'bmap D0 D1 ... DB', 'mph ALPHA S EXITS',
% 'immediate now' and 'disabled'. Vectors and matrices are written as JSON
% ('[[-2,1],[0,-3]]'); EXITS is one row per mark. NUMERIC parses a scalar
% word (default lal_number). D is [] when DIST/ARGS match no form.
if nargin < 3, numeric = @(t) lal_number(t); end
n = numel(args);
d = [];
switch dist
    case 'exp'
        if n == 1, d = Exp(numeric(args{1})); end
    case 'erlang'
        if n == 2, d = Erlang(numeric(args{1}), lal_number(args{2}, true)); end
    case 'erlang_mean_order'
        if n == 2, d = Erlang.fitMeanAndOrder(numeric(args{1}), lal_number(args{2}, true)); end
    case 'hyperexp'
        if n == 3, d = HyperExp(numeric(args{1}), numeric(args{2}), numeric(args{3})); end
    case 'ph'
        if n == 2, d = PH(row(args{1}), mat(args{2})); end
    case 'aph'
        if n == 2, d = APH(row(args{1}), mat(args{2})); end
    case 'coxian'
        if n == 2, d = Coxian(row(args{1}), row(args{2})); end
    case 'map'
        if n == 2, d = MAP(mat(args{1}), mat(args{2})); end
    case 'mmpp2'
        if n == 4, d = MMPP2(numeric(args{1}), numeric(args{2}), numeric(args{3}), numeric(args{4})); end
    case 'mmap'
        if n >= 3, d = MarkedMAP(cellfun(@mat, args, 'UniformOutput', false), n - 2); end
    case 'bmap'
        if n >= 2, d = BMAP(cellfun(@mat, args, 'UniformOutput', false)); end
    case 'mph'
        if n == 3
            exits = mat(args{3});
            d = MPH(row(args{1}), mat(args{2}), arrayfun(@(k) reshape(exits(k, :), [], 1), ...
                1:size(exits, 1), 'UniformOutput', false));
        end
    case 'immediate'
        if n == 1 && strcmp(args{1}, 'now'), d = Immediate(); end
    case 'disabled'
        if n == 0, d = Disabled(); end
end
end

function m = mat(token)
% A vector or matrix argument written as JSON, e.g. [[-2,1],[0,-3]].
try
    m = jsondecode(token);
catch
    error('LINE:input:Model', 'expected a JSON vector or matrix, got ''%s''', token);
end
if ~isnumeric(m)
    error('LINE:input:Model', 'expected a JSON vector or matrix, got ''%s''', token);
end
m = double(m);
end

function r = row(token)
r = reshape(mat(token), 1, []);
end
