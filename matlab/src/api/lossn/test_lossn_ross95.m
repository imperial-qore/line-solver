function test_lossn_ross95()
% TEST_LOSSN_ROSS95 Validate the multirate link, asymptotic, per-link and
% revenue-sensitivity functions of the lossn API against the worked examples
% of K. W. Ross, "Multiservice Loss Models for Broadband Telecommunication
% Networks", Springer, 1995, and against exact references.

fprintf('=== test_lossn_ross95 ===\n');
npass = 0; nfail = 0;

% ---------------------------------------------------------------
% T1: Ross Table 2.2, Kaufman-Roberts and the critical-loading
% approximation. b = [1 6 24], rho_k = C/(3 b_k), so alpha = 0.
% The approximate value 1.88 printed for C=10, b=24 exceeds 1 and is
% returned capped at 1.
% ---------------------------------------------------------------
b = [1 6 24];
Cs = [10 100 1000];
exact = [0.073 0.467 1.000; 0.022 0.135 0.544; 0.008 0.046 0.183];
approx = [0.078 0.471 1.000; 0.025 0.149 0.596; 0.008 0.047 0.188];
fprintf('\n[T1] Ross Table 2.2\n');
for i = 1:3
    rho = Cs(i) ./ (3 * b);
    [q, B, QLen] = lossn_kr(rho, b, Cs(i));
    [Ba, alpha, sigma] = lossn_kr_asy(rho, b, Cs(i));
    fprintf('  C=%4d exact %.3f %.3f %.3f  approx %.3f %.3f %.3f\n', Cs(i), B, Ba);
    [npass,nfail] = check(npass, nfail, max(abs(B - exact(i,:))) < 5e-4 + 1e-12, ...
        sprintf('T1 C=%d exact blocking matches table', Cs(i)));
    [npass,nfail] = check(npass, nfail, max(abs(Ba - approx(i,:))) < 5e-4 + 1e-12, ...
        sprintf('T1 C=%d approximate blocking matches table', Cs(i)));
    [npass,nfail] = check(npass, nfail, abs(alpha) < 1e-12 && abs(sigma^2 - 31/3) < 1e-12, ...
        sprintf('T1 C=%d alpha=0, sigma^2=31/3', Cs(i)));
    [npass,nfail] = check(npass, nfail, abs(sum(q) - 1) < 1e-12 && numel(q) == Cs(i) + 1 ...
        && max(abs(QLen - rho .* (1 - B))) < 1e-12, sprintf('T1 C=%d q normalized, QLen', Cs(i)));
end

% ---------------------------------------------------------------
% T2: single class reduces to Erlang B; zero-size and oversize classes
% ---------------------------------------------------------------
[~, B] = lossn_kr([8 2 1], [1 0 11], 10);
eb = erlangB_ref(8, 10);
fprintf('\n[T2] Erlang B %.12f  KR %.12f\n', eb, B(1));
[npass,nfail] = check(npass, nfail, abs(B(1) - eb) < 1e-12, 'T2 unit class equals Erlang B');
[npass,nfail] = check(npass, nfail, B(2) == 0 && B(3) == 1, 'T2 b=0 never and b>C always blocked');

% ---------------------------------------------------------------
% T3: dimensioning returns the smallest feasible capacity
% ---------------------------------------------------------------
rho = 1000 ./ (3 * b);
target = [0.01 0.05 0.2];
[Cd, Bd] = lossn_kr_dim(rho, b, target);
[~, Bprev] = lossn_kr(rho, b, Cd - 1);
[~, Bat] = lossn_kr(rho, b, Cd);
fprintf('\n[T3] dimensioning C=%d B=%s\n', Cd, mat2str(Bd, 4));
[npass,nfail] = check(npass, nfail, all(Bd <= target) && any(Bprev > target), 'T3 C is the smallest feasible');
[npass,nfail] = check(npass, nfail, max(abs(Bd - Bat)) < 1e-12, 'T3 B equals the recursion at C');
[Cd1] = lossn_kr_dim(8, 1, eb);
[npass,nfail] = check(npass, nfail, Cd1 == 10, 'T3 Erlang B inverse');

% ---------------------------------------------------------------
% T4: Kelly limit. Underloaded network: zero loss. Single link at
% load 1.5 C: loss -> 1/3. Scaled exact loss approaches the limit.
% ---------------------------------------------------------------
pairs = [1 2; 1 3; 1 4; 2 3; 2 4; 3 4];
A = zeros(4, 12);
for p = 1:6
    A(pairs(p,:), p) = 1;
    A(pairs(p,:), p + 6) = 5;
end
Cstar = [90; 100; 110; 120];
nustar = [15 * ones(1,6), 3 * ones(1,6)];
[QL, L, a] = lossn_asy(nustar, A, Cstar);
[npass,nfail] = check(npass, nfail, all(L == 0) && all(a == 0) && max(abs(QL - nustar)) == 0, ...
    'T4 underloaded star has zero limiting loss');
[~, L1, a1] = lossn_asy(15, 1, 10);
[npass,nfail] = check(npass, nfail, abs(L1 - 1/3) < 1e-12 && abs(a1 - 1/3) < 1e-12, 'T4 single link 1 - C/nu');
[QL3, L3, a3] = lossn_asy(3 * nustar, A, Cstar);
slack = A * QL3(:) - Cstar;
[npass,nfail] = check(npass, nfail, all(slack <= 1e-8) && all(abs(slack(a3 > 0)) < 1e-8), ...
    'T4 complementary slackness at 3x load');
[npass,nfail] = check(npass, nfail, max(abs(L3 - (1 - prod((1 - a3) .^ A, 1)))) < 1e-12, ...
    'T4 route loss from link blocking');
% Both links strictly overloaded (a = 1 - 1/sqrt(2) each, loss 1/2), so
% the exact loss of the N-scaled network converges at rate O(1/N)
nuS = [2 1]; AS = [1 2; 1 0]; CS = [2; 1];
[~, Llim] = lossn_asy(nuS, AS, CS);
[~, Lex60] = lossn_manjunath(60 * nuS, AS, 60 * CS);
[~, Lex120] = lossn_manjunath(120 * nuS, AS, 120 * CS);
fprintf('\n[T4] heavy traffic: Kelly %s exact N=60 %s N=120 %s\n', mat2str(Llim, 4), ...
    mat2str(Lex60, 4), mat2str(Lex120, 4));
[npass,nfail] = check(npass, nfail, max(abs(Llim - 0.5)) < 1e-12, 'T4 Kelly limit loss 1/2');
[npass,nfail] = check(npass, nfail, max(abs(Llim - Lex120)) < 0.01 && ...
    max(abs(Llim - Lex120)) < 0.6 * max(abs(Llim - Lex60)), 'T4 exact loss converges to the Kelly limit');
[~, Ld, ad] = lossn_asy([1 1], [1 0; 1 1], [0; 2]);
[npass,nfail] = check(npass, nfail, isequal(Ld, [1 0]) && ad(1) == 1, 'T4 zero-capacity link blocks its routes');

% ---------------------------------------------------------------
% T5: per-link blocking and occupancy
% ---------------------------------------------------------------
nu2 = [3 1.5]; A2 = [1 1; 1 2]; C2 = [4; 5];
[Ee, Oe, Le, Qe] = lossn_links(nu2, A2, C2, 'exact');
[Er, Or, Lr] = lossn_links(nu2, A2, C2, 'rec');
[~, Lm] = lossn_manjunath(nu2, A2, C2);
Gref = enum_G(nu2, A2, C2);
Eref = zeros(2, 2);
for j = 1:2
    for r = 1:2
        Cj = C2; Cj(j) = Cj(j) - A2(j, r);
        Eref(j, r) = 1 - enum_G(nu2, A2, Cj) / Gref;
    end
end
fprintf('\n[T5] link blocking exact %s  enumeration %s\n', mat2str(Ee, 6), mat2str(Eref, 6));
[npass,nfail] = check(npass, nfail, max(abs(Ee(:) - Eref(:))) < 1e-10, 'T5 exact E matches enumeration');
[npass,nfail] = check(npass, nfail, max(abs(Er(:) - Ee(:))) < 1e-10 && max(abs(Or - Oe)) < 1e-10 ...
    && max(abs(Lr - Le)) < 1e-10, 'T5 rec agrees with exact');
[npass,nfail] = check(npass, nfail, max(abs(Le - Lm)) < 1e-12 && max(abs(Oe - A2 * Qe(:))) < 1e-12, ...
    'T5 loss and occupancy consistent');
[npass,nfail] = check(npass, nfail, all(Le >= max(Ee, [], 1) - 1e-12), 'T5 route loss >= link blocking');
[E1, ~, L1l] = lossn_links(8, 1, 10, 'exact');
[npass,nfail] = check(npass, nfail, abs(E1 - eb) < 1e-12 && abs(L1l - eb) < 1e-12, 'T5 single link E = Erlang B');
[Ef, ~, Lf] = lossn_links(nu2, A2, C2, 'erlangfp');
[~, Lfp, Efp] = lossn_erlangfp(nu2, A2, C2);
[npass,nfail] = check(npass, nfail, isequal(Ef, Efp) && isequal(Lf, Lfp), 'T5 erlangfp E is the fixed point');
[Em, ~, Lmc] = lossn_links(nu2, A2, C2, 'mci', struct('samples', 2e5, 'seed', 1));
[npass,nfail] = check(npass, nfail, max(abs(Em(:) - Ee(:))) < 0.01 && max(abs(Lmc - Le)) < 0.01, ...
    'T5 mci E near exact');
[Ea] = lossn_links(nu2, A2, C2, 'asy');
[~, ~, aa] = lossn_asy(nu2, A2, C2);
[npass,nfail] = check(npass, nfail, max(abs(Ea(:) - reshape(1 - (1 - aa) .^ A2 .* (A2 > 0) - (A2 == 0), [], 1))) < 1e-12, ...
    'T5 asy E from link blocking');

% ---------------------------------------------------------------
% T6: revenue sensitivity, exact methods against central differences
% ---------------------------------------------------------------
w2 = [1 2];
[dW, c, W, clink] = lossn_revsens(nu2, A2, C2, w2, 'exact');
[dWr, cr, Wr, clinkr] = lossn_revsens(nu2, A2, C2, w2, 'rec');
h = 1e-5;
fd = zeros(1, 2);
for k = 1:2
    np = nu2; np(k) = np(k) + h;
    nm = nu2; nm(k) = nm(k) - h;
    fd(k) = (w2 * lossn_manjunath(np, A2, C2)' - w2 * lossn_manjunath(nm, A2, C2)') / (2 * h);
end
fprintf('\n[T6] dW exact %s  central differences %s\n', mat2str(dW, 10), mat2str(fd, 10));
[npass,nfail] = check(npass, nfail, max(abs(dW - fd)) < 1e-7, 'T6 exact dW matches finite differences');
[npass,nfail] = check(npass, nfail, max(abs([dWr - dW, cr - c, Wr - W, clinkr(:)' - clink(:)'])) < 1e-10, ...
    'T6 rec agrees with exact');
[npass,nfail] = check(npass, nfail, abs(W - w2 * Qe(:)) < 1e-12 && max(abs(dW - (1 - Le) .* (w2 - c))) < 1e-12, ...
    'T6 Theorem 5.11 identity');
[dWm, cm, Wm, clm, cim] = lossn_revsens(nu2, A2, C2, w2, 'mci', struct('samples', 4e5, 'seed', 3));
fprintf('  mci %s  CI %s\n', mat2str(dWm, 6), mat2str(cim.revsensCI, 6));
[npass,nfail] = check(npass, nfail, all(cim.revsensCI(:,1)' <= dW + 1e-3 & dW - 1e-3 <= cim.revsensCI(:,2)'), ...
    'T6 exact dW inside the mci interval');
[npass,nfail] = check(npass, nfail, abs(Wm - W) < 0.01 && max(abs(cm - c)) < 0.05 && max(abs(clm(:) - clink(:))) < 0.05, ...
    'T6 mci revenue and implied costs near exact');
[dWx, cx] = lossn_revsens([1 1], [1 3], 2, [1 1], 'exact');
[npass,nfail] = check(npass, nfail, dWx(2) == 0 && isnan(cx(2)), 'T6 a class that never fits has dW = 0');

% ---------------------------------------------------------------
% T7: Ross Table 5.1, approximate revenue sensitivities of the star
% network from the Erlang fixed point (eqs. 5.20-5.21). Narrowband
% classes reproduce the printed column to its two decimals; the
% wideband classes land within 0.03 of it.
% ---------------------------------------------------------------
wstar = [1.0 1.2 1.4 1.6 1.8 2.0 3.0 3.6 4.2 4.8 5.4 6.0];
book = [0.34 0.66 0.94 1.12 1.41 1.76 -0.29 0.64 1.51 2.00 3.02 4.44];
dWfp = lossn_revsens(nustar, A, Cstar, wstar, 'erlangfp');
fprintf('\n[T7] Ross Table 5.1 approximate\n  book %s\n  LINE %s\n', ...
    sprintf('%6.2f', book), sprintf('%6.2f', dWfp));
[npass,nfail] = check(npass, nfail, max(abs(dWfp(1:7) - book(1:7))) < 0.005 + 1e-12, 'T7 narrowband classes match');
[npass,nfail] = check(npass, nfail, max(abs(dWfp - book)) < 0.03, 'T7 all classes within 0.03');
[npass,nfail] = check(npass, nfail, dWfp(7) < 0, 'T7 negative sensitivity of the first wideband class');

fprintf('\n=== RESULT: %d passed, %d failed ===\n', npass, nfail);
if nfail > 0
    error('test_lossn_ross95: %d checks failed', nfail);
end
end

% ---------------------------------------------------------------
function [np, nf] = check(np, nf, cond, name)
if cond
    np = np + 1; fprintf('  PASS: %s\n', name);
else
    nf = nf + 1; fprintf('  FAIL: %s\n', name);
end
end

function B = erlangB_ref(rho, C)
B = 1;
for n = 1:C
    B = rho * B / (n + rho * B);
end
end

function G = enum_G(nu, A, C)
% Normalization constant by enumeration of the box {0..N_1} x ... x {0..N_R}
if any(C < 0)
    G = 0;
    return
end
R = numel(nu);
N = zeros(1, R);
for k = 1:R
    pos = A(:, k) > 0;
    N(k) = floor(min(C(pos) ./ A(pos, k)));
end
grids = cell(1, R);
for k = 1:R, grids{k} = 0:N(k); end
out = cell(1, R);
[out{1:R}] = ndgrid(grids{:});
S = zeros(numel(out{1}), R);
for k = 1:R, S(:, k) = out{k}(:); end
feas = all(S * A' <= C(:)', 2);
G = sum(exp(S(feas, :) * log(nu(:)) - sum(gammaln(S(feas, :) + 1), 2)));
end
