%{ @file ldqbd_censor.m
 %  @brief Stationary distribution of connected LDQBDs by successive censoring
 %
 %  @author QORE Lab, Imperial College London (Algorithm by Baer et al.)
%}

%{
 % @brief Stationary distribution of connected LDQBDs by successive censoring
 %
 % @details
 % Implements the successive censoring algorithm of Baer, Al Hanbali,
 % Boucherie and van Ommeren (2022) for a finite continuous-time Markov
 % chain whose state space is split into S sets, each of which is a
 % level-dependent QBD (LDQBD) when observed on its own. Set s has levels
 % 1..L_s and level l of set s has phases{s}(l) phases. States are ordered
 % lexicographically by (set, level, phase), which is also the ordering of
 % the rows and columns of Q and of the returned vector pi.
 %
 % Transitions between different sets are arbitrary. The algorithm
 % eliminates (censors out) sets 1, 2, ..., S-1 in turn:
 %
 %   Q^{k+1}_{ij} = Q^k_{ij} + Q^k_{ik} (-Q^k_{kk})^{-1} Q^k_{kj},  i,j > k
 %
 % then solves the remaining LDQBD Q^S with a level-reduction (Gaver)
 % recursion, and expands back:
 %
 %   pi_k = ( sum_{i>k} pi_i Q^k_{ik} ) (-Q^k_{kk})^{-1}
 %
 % It is applicable exactly when every diagonal block Q^k_{kk}, after the
 % earlier sets have been censored out, is still block tridiagonal by level
 % (the paper's Algorithm 2 checks this from transition types; here it is
 % checked directly on Q^k_{kk}, whose update has no cancellation since it
 % is a sum of nonnegative terms). If it is not, the function raises
 % LINE:unsupported:Structure naming the set that lost the structure; the
 % order of the sets matters (Remark 2 of the paper), so a different
 % ordering of the sets may succeed.
 %
 % The inverses (-Q^k_{kk})^{-1} are never formed: each transient LDQBD is
 % factored once by block-tridiagonal LU (block Thomas algorithm, no
 % pivoting needed since every Schur complement is a nonsingular M-matrix)
 % and the factorisation is reused for the censoring and expansion steps.
 % Only the columns of Q^k_{k,B} and rows of Q^k_{B,k} that carry nonzero
 % transitions enter the update.
 %
 % @par Syntax:
 % @code
 % pi = ldqbd_censor(Q, phases)
 % [pi, pi_cell] = ldqbd_censor(Q, phases, options)
 % @endcode
 %
 % @par Parameters:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>Q<td>Infinitesimal generator (dense or sparse), ordered by
 %              (set, level, phase)
 % <tr><td>phases<td>Cell array of S vectors; phases{s}(l) is the number of
 %              phases of level l of set s (positive integers)
 % <tr><td>options<td>Optional struct with field tol (default 1e-10): the
 %              relative tolerance on the generator row sums
 % </table>
 %
 % @par Returns:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>pi<td>Row vector, stationary distribution in the ordering of Q
 % <tr><td>pi_cell<td>Cell array, pi_cell{s}{l} is the row vector of the
 %              stationary probabilities of level l of set s
 % </table>
 %
 % @par Reference:
 % N. Baer, A. Al Hanbali, R. J. Boucherie, J. C. W. van Ommeren, "A
 % successive censoring algorithm for a system of connected LDQBD-processes",
 % Annals of Operations Research 310:389-410, 2022.
 %
 % @see ldqbd, ldqbd_pi
%}
function [pi, pi_cell] = ldqbd_censor(Q, phases, options)
if nargin < 3 || isempty(options)
    options = struct();
end
tol = 1e-10;
if isfield(options, 'tol')
    tol = options.tol;
end

% validate the input
if ~iscell(phases) || isempty(phases)
    line_error('LINE:input:Argument', mfilename, 'phases must be a non-empty cell array with one vector of phase counts per set.');
end
S = numel(phases);
nset = zeros(1, S);
for s = 1:S
    P = phases{s}(:)';
    if isempty(P) || any(P < 1) || any(P ~= round(P))
        line_error('LINE:input:Argument', mfilename, sprintf('phases{%d} must be a non-empty vector of positive integers.', s));
    end
    phases{s} = P;
    nset(s) = sum(P);
end
n = sum(nset);
if size(Q, 1) ~= size(Q, 2)
    line_error('LINE:input:Argument', mfilename, 'Q must be square.');
end
if size(Q, 1) ~= n
    line_error('LINE:input:Argument', mfilename, sprintf('Q has order %d but the phase counts add up to %d.', size(Q, 1), n));
end
Q = sparse(Q);
scale = max(1, full(max(abs(diag(Q)))));
if full(max(abs(sum(Q, 2)))) > tol * scale
    line_error('LINE:input:Argument', mfilename, 'the rows of Q must sum to zero.');
end
Qoff = Q - diag(diag(Q));
if any(nonzeros(Qoff) < 0)
    line_error('LINE:input:Argument', mfilename, 'the off-diagonal entries of Q must be nonnegative.');
end

% successive censoring of sets 1..S-1
fac = cell(1, S);
QBk = cell(1, S);
Qr = Q; % generator of sets k..S censored on them
for k = 1:S-1
    nk = nset(k);
    Ik = 1:nk;
    B = (nk+1):size(Qr, 1);
    ldqbd_censor_check(Qr(Ik, Ik), phases{k}, k);
    fac{k} = ldqbd_censor_factor(-Qr(Ik, Ik), phases{k}, k, false);
    QkB = Qr(Ik, B);
    QBk{k} = Qr(B, Ik);
    Qn = Qr(B, B);
    cols = find(any(QkB, 1));
    rows = find(any(QBk{k}, 2));
    if ~isempty(cols) && ~isempty(rows)
        X = ldqbd_censor_colsolve(fac{k}, full(QkB(:, cols)));
        Qn(rows, cols) = Qn(rows, cols) + QBk{k}(rows, :) * X;
    end
    Qr = Qn;
end

% intermediate step: the last set is an LDQBD, solved by level reduction
ldqbd_censor_check(Qr, phases{S}, S);
f = ldqbd_censor_factor(-Qr, phases{S}, S, true);
L = numel(phases{S});
A = f.S{L};
A(:, 1) = 1;
e1 = zeros(1, phases{S}(L));
e1(1) = 1;
x = zeros(1, nset(S));
x(f.ix{L}) = e1 / A;
for l = L-1:-1:1
    x(f.ix{l}) = -x(f.ix{l+1}) * f.G{l+1};
end

% expansion back through sets S-1..1
pB = x;
for k = S-1:-1:1
    y = full(pB * QBk{k});
    pB = [ldqbd_censor_rowsolve(fac{k}, y), pB]; %#ok<AGROW>
end
pi = pB / sum(pB);

if nargout > 1
    pi_cell = cell(1, S);
    off = 0;
    for s = 1:S
        pi_cell{s} = cell(1, numel(phases{s}));
        for l = 1:numel(phases{s})
            pi_cell{s}{l} = pi(off + (1:phases{s}(l)));
            off = off + phases{s}(l);
        end
    end
end
end

function lev = ldqbd_censor_levels(P)
% level index of each state of a set with level sizes P
lev = repelem(1:numel(P), P);
end

function ldqbd_censor_check(Qkk, P, k)
% raise if Qkk is not block tridiagonal by level
lev = ldqbd_censor_levels(P);
[r, c] = find(Qkk);
bad = find(abs(lev(r) - lev(c)) > 1, 1);
if ~isempty(bad)
    line_error('LINE:unsupported:Structure', mfilename, sprintf(['set %d is not block tridiagonal by level after censoring out the sets before it ' ...
        '(transition from level %d to level %d); successive censoring does not apply in this set order.'], k, lev(r(bad)), lev(c(bad))));
end
end

function f = ldqbd_censor_factor(M, P, k, lastSingular)
% block-tridiagonal LU of M = -Q_kk: M = Lw * Up, Lw unit lower with G{l}
% on the subdiagonal, Up upper with S{l} on the diagonal and U{l} above it
L = numel(P);
off = [0, cumsum(P)];
f.ix = cell(1, L);
for l = 1:L
    f.ix{l} = off(l) + (1:P(l));
end
f.S = cell(1, L);
f.G = cell(1, L);
f.U = cell(1, L);
for l = 1:L
    D = full(M(f.ix{l}, f.ix{l}));
    if l > 1
        W = full(M(f.ix{l}, f.ix{l-1}));
        f.G{l} = W / f.S{l-1};
        D = D - f.G{l} * f.U{l-1};
    end
    if l < L
        f.U{l} = full(M(f.ix{l}, f.ix{l+1}));
    end
    f.S{l} = D;
    if (l < L || ~lastSingular) && rcond(D) < eps
        line_error('LINE:numerical:Singular', mfilename, sprintf(['the Schur complement of level %d of set %d is singular; ' ...
            'the chain may be reducible.'], l, k));
    end
end
end

function X = ldqbd_censor_colsolve(f, Y)
% X = M \ Y with M factored by ldqbd_censor_factor
L = numel(f.ix);
X = zeros(size(Y));
Z = cell(1, L);
Z{1} = Y(f.ix{1}, :);
for l = 2:L
    Z{l} = Y(f.ix{l}, :) - f.G{l} * Z{l-1};
end
X(f.ix{L}, :) = f.S{L} \ Z{L};
for l = L-1:-1:1
    X(f.ix{l}, :) = f.S{l} \ (Z{l} - f.U{l} * X(f.ix{l+1}, :));
end
end

function x = ldqbd_censor_rowsolve(f, y)
% x = y / M with M factored by ldqbd_censor_factor
L = numel(f.ix);
x = zeros(size(y));
w = cell(1, L);
w{1} = y(f.ix{1}) / f.S{1};
for l = 2:L
    w{l} = (y(f.ix{l}) - w{l-1} * f.U{l-1}) / f.S{l};
end
x(f.ix{L}) = w{L};
for l = L-1:-1:1
    x(f.ix{l}) = w{l} - x(f.ix{l+1}) * f.G{l+1};
end
end
