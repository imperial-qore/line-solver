function [F, f, out] = ctmc_passage_taboo(Q, pi0, target, taboo, tset, options)
% [F, f, OUT] = CTMC_PASSAGE_TABOO(Q, PI0, TARGET, TABOO, TSET, OPTIONS)
%
% First passage into the TARGET state set B under a TABOO state set C: the
% passage is completed by entering B and is lost for good by entering C first.
% F is the DEFECTIVE distribution
%
%     F(t) = Pr{ B is entered by time t, and C is not entered before B }
%          = atom + alpha (-S)^{-1} (I - exp(St)) s_B
%
% on the grid TSET, and f its density alpha exp(St) s_B. F tends to the reach
% probability OUT.reachprob < 1 rather than to one. In temporal-logic terms this
% is the time-bounded until Pr{ not C  U<=t  B }.
%
% The chain is cut into four parts: B and C, made absorbing; the states N that
% can reach neither, also absorbing, since they can only hold the passage up
% forever; and the transient states K, on which S = Q(K,K) is nonsingular by
% construction. A state in both B and C counts as B: entering it completes the
% passage.
%
% The ultimate probabilities come from the exit-probability matrix of the
% stochastic complement onto B, C and N (CTMC_STOCHCOMP, output X), so they
% are one linear solve and need no time grid.
%
% PI0 may be empty, in which case the conditional stationary law on the
% complement of B is used, as in CTMC_PASSAGE_PH. TSET may be empty, in which
% case only OUT is computed. An Inf entry of TSET returns OUT.reachprob and a
% negative one returns zero. TARGET and TABOO are 1-based here and 0-based in
% the Java, Python and C++ twins.
%
% OPTIONS.method is 'expm' (default) or 'lt' as in CTMC_PASSAGE_TIME, and
% OPTIONS.lti_method selects the inverter of 'lt'.
%
% OUT carries .atom (mass of PI0 already in B, i.e. F(0)), .reachprob and
% .tabooprob (probability of entering B, resp. C, first), .pB and .pC (the same
% per starting state, n x 1), .alpha, .S, .sB, .sC, .keep (the rows of S as
% state indices), .target, .taboo and .method.
%
% With an empty TABOO, F equals the CDF of CTMC_PASSAGE_TIME.
%
% Reference: C. Baier, B. Haverkort, H. Hermanns, J.-P. Katoen, "Model-checking
% algorithms for continuous-time Markov chains", IEEE TSE 29(6), 2003.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 5
    tset = [];
end
if nargin < 6 || isempty(options)
    options = struct();
end
if ~isfield(options,'method') || isempty(options.method)
    options.method = 'expm';
end
if ~isfield(options,'lti_method') || isempty(options.lti_method)
    options.lti_method = 'euler';
end

n = size(Q,1);
if size(Q,2) ~= n
    line_error(mfilename, 'The generator must be square.');
end
target = unique(reshape(target, 1, []));
taboo = unique(reshape(taboo, 1, []));
if isempty(target)
    line_error(mfilename, 'The target state set is empty: a first passage time into no state is undefined.');
end
if any(target < 1) || any(target > n) || any(taboo < 1) || any(taboo > n)
    line_error(mfilename, 'A target or taboo state index is outside the state space.');
end
if max(abs(sum(Q,2))) > 1e-8 * max(1, max(abs(Q(:))))
    line_error(mfilename, 'Q is not an infinitesimal generator: its rows do not sum to zero. Pass it through ctmc_makeinfgen first.');
end
taboo = setdiff(taboo, target);

isB = false(1,n); isB(target) = true;
isC = false(1,n); isC(taboo) = true;

if isempty(pi0)
    p = reshape(ctmc_solve(Q), 1, []);
    p(isB) = 0;
    if sum(p) <= 0
        line_error(mfilename, 'The stationary law puts no mass outside the target set, so there is no passage to time.');
    end
    pi0 = p / sum(p);
else
    pi0 = reshape(pi0, 1, []);
    if numel(pi0) ~= n
        line_error(mfilename, 'PI0 must be a distribution over the state space, one entry per state.');
    end
end

% States that reach B without crossing C, and states that reach B or C at all.
toB = local_backward(Q, isB, isB | isC);
toBC = local_backward(Q, isB | isC, isB | isC);
isN = ~toBC;
isK = ~(isB | isC | isN);
keep = find(isK);
absorb = [find(isB), find(isC), find(isN)];
nB = nnz(isB);
nC = nnz(isC);

Qabs = Q;
Qabs(~isK, :) = 0;
[~, ~, ~, ~, S, ~, X] = ctmc_stochcomp(Qabs, absorb);
pB = double(isB(:));
pC = double(isC(:));
if ~isempty(keep)
    pBK = sum(X(:, 1:nB), 2);
    pBK(~toB(keep)) = 0;
    pB(keep) = pBK;
    pC(keep) = sum(X(:, nB+(1:nC)), 2);
end

alpha = pi0(keep);
sB = full(sum(Q(keep, isB), 2));
sC = full(sum(Q(keep, isC), 2));
atom = sum(pi0(isB));

out = struct('atom', atom, 'reachprob', pi0 * pB, 'tabooprob', pi0 * pC, ...
    'pB', pB, 'pC', pC, 'alpha', alpha, 'S', S, 'sB', sB, 'sC', sC, ...
    'keep', keep, 'target', target, 'taboo', taboo, 'method', options.method);

tset = reshape(tset, 1, []);
F = zeros(size(tset));
f = zeros(size(tset));
if isempty(tset)
    return
end

isInf = isinf(tset) & tset > 0;
isPos = isfinite(tset) & tset >= 0;
F(isInf) = out.reachprob;
tf = tset(isPos);
Ff = atom * ones(size(tf));
ff = zeros(size(tf));
nK = numel(keep);
if nK > 0 && ~isempty(tf)
    switch lower(options.method)
        case 'expm'
            % One absorbing column for B appended to S: its mass at time t is
            % the probability of having entered B by t without leaving K
            % elsewhere first.
            G = [full(S), sB; zeros(1, nK+1)];
            v0 = [alpha, 0];
            dt = diff(tf);
            uniform = numel(tf) > 2 && dt(1) > 0 && all(abs(dt - dt(1)) < 1e-12 * max(1,abs(dt(1))));
            if uniform
                E = expm(G * dt(1));
                v = v0 * expm(G * tf(1));
                for i = 1:numel(tf)
                    if i > 1
                        v = v * E;
                    end
                    Ff(i) = atom + v(end);
                    ff(i) = v(1:nK) * sB;
                end
            else
                for i = 1:numel(tf)
                    v = v0 * expm(G * tf(i));
                    Ff(i) = atom + v(end);
                    ff(i) = v(1:nK) * sB;
                end
            end
        case 'lt'
            Lfun = @(s) local_lst(alpha, S, sB, atom, s);
            Ff = laplace_invert_cdf(Lfun, tf, options.lti_method);
            ff = laplace_invert_pdf(@(s) Lfun(s) - atom, tf, options.lti_method);
        otherwise
            line_error(mfilename, sprintf('Unknown passage-time method: %s. Supported: expm, lt.', options.method));
    end
end
F(isPos) = Ff;
f(isPos) = ff;
F = min(max(F, 0), 1);
f = max(f, 0);
end

function seen = local_backward(Q, from, stop)
% States with a path into FROM that enters no STOP state before its last step.
% A STOP state is absorbing for the passage, so it is never a predecessor.
n = size(Q,1);
adj = (Q ~= 0);
adj(1:n+1:end) = false;
seen = from;
frontier = find(from);
while ~isempty(frontier)
    pred = find(any(adj(:, frontier), 2))';
    pred = pred(~seen(pred) & ~stop(pred));
    seen(pred) = true;
    frontier = pred;
end
end

function L = local_lst(alpha, S, sB, atom, s)
I = speye(size(S,1));
L = alpha * ((s*I - S) \ sB) + atom;
end
