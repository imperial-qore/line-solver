function [Q, Qw, X, U, P0, stable] = qsys_fcfs_alis(lambda, mu, compat)
% [Q, QW, X, U, P0, STABLE] = QSYS_FCFS_ALIS(LAMBDA, MU, COMPAT)
%
% Exact steady-state means of an isolated FCFS parallel-server system with
% job-server compatibilities under Assign Longest Idle Server (ALIS): C job
% classes arrive as Poisson streams at rates LAMBDA, M servers serve at rates
% MU that depend on the server only (exponential, noncollaborative: one server
% per job), a class-c job may only be served by the servers m with
% COMPAT(c,m) true, a server that frees up takes the OLDEST waiting job it is
% compatible with, and an arriving job that finds compatible idle servers
% starts on the one that has been idle longest.
%
% PRODUCT FORM. With the partially aggregated state of Adan and Weiss
% (Gardner, Righter 2020, Thm 5.2): the idle servers s in the order they became
% idle, the busy servers b in the arrival order of the jobs they serve, and
% n_j the number of waiting jobs between the j-th and (j+1)-th job in service,
%
%   pi(s, b, n) = G * prod_j alpha_j^{n_j} / mu(b_1..b_j) * prod_j 1/lambda(C(s_1..s_j)),
%
% alpha_j = lambda(R(b_1..b_j)) / mu(b_1..b_j), where R(B) are the classes
% whose compatible servers all lie in B and C(S) the classes compatible with
% some server of S. Given (s, b) the n_j are independent geometric, and each
% job of segment j is class c in R(b_1..b_j) with probability
% lambda_c / lambda(R(b_1..b_j)), which gives the mean waiting counts QW.
%
% PER-CLASS MEANS. The classes of the jobs in service are not part of that
% state, so the in-service means come from the matching rates X(c,m), the
% rate at which class-c jobs start service at server m:
%   - a completion at b_j hands the server to the first waiting job it is
%     compatible with, which lies in a segment i >= j; scanning those segments
%     in order, segment i holds none with probability
%     (1 - alpha_i) / (1 - alpha_i q_i), q_i the probability that one of its
%     jobs is incompatible with b_j;
%   - an arrival of class c that finds compatible idle servers starts at the
%     first of them in s.
% Then E[in service, class c] = sum_m X(c,m) / mu_m and Q = QW plus that.
% sum_m X(c,m) = lambda_c is flow conservation and holds to rounding.
%
% The system is exact only IN ISOLATION: unlike the collaborative pool (an OI
% queue, see PFQN_OI_OPEN), the noncollaborative ALIS pool has no balance
% function independent of lambda, so it does not compose into a product-form
% network. Note also that this is the textbook ALIS of the literature, which
% orders individual SERVERS by idle time; it is NOT HeteroSchedPolicy.ALIS,
% which rotates a global order of server POOLS on assignment, so this function
% is not used by any solver route.
%
% Cost: one visit per ordered busy set and per ordered idle set, about
% e * M! of each, so M is limited to 9 servers with traffic.
%
% Parameters:
%   lambda - (1 x C) arrival rates (>= 0).
%   mu     - (1 x M) server rates (> 0).
%   compat - (C x M) logical compatibility matrix.
%   A class with lambda_c = 0 and a server no class with traffic can use are
%   left out (the server stays idle).
%
% Returns:
%   Q      - (1 x C) mean number of class-c jobs in the system.
%   Qw     - (1 x C) mean number of class-c jobs waiting (not in service).
%   X      - (C x M) matching rates: class-c service starts per unit time at
%            server m.
%   U      - (1 x M) probability that server m is busy.
%   P0     - probability that the system is empty.
%   stable - false when lambda(A) >= mu(S(A)) for some class subset A; then
%            Q, Qw are Inf and X, U, P0 are NaN.
%
% References:
%   Adan, Weiss (2014). A skill based parallel service system under FCFS-ALIS:
%   steady state, overloads, and abandonments. Stochastic Systems 4(1):250-299.
%   Gardner, Righter (2020). Product forms for FCFS queueing models with
%   arbitrary server-job compatibilities: an overview. Queueing Systems
%   96:3-51, Sec. 3.2 and 5.1.
%
% See also PFQN_OI_OPEN, SN_COMPAT_RATE.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

lambda = lambda(:)';
mu = mu(:)';
C = numel(lambda);
M = numel(mu);
compat = logical(compat);
if ~isequal(size(compat), [C, M])
    line_error(mfilename, sprintf('compat must be %d x %d (classes x servers).', C, M));
end
if any(~isfinite(lambda)) || any(lambda < 0)
    line_error(mfilename, 'lambda must be finite and nonnegative.');
end
if any(~isfinite(mu)) || any(mu <= 0)
    line_error(mfilename, 'mu must be finite and positive.');
end
Q = zeros(1, C);
Qw = zeros(1, C);
X = zeros(C, M);
U = zeros(1, M);
P0 = 1;
stable = true;
cls = find(lambda > 0);
if isempty(cls)
    return
end
if any(~any(compat(cls, :), 2))
    line_error(mfilename, 'every class with traffic needs at least one compatible server.');
end
srv = find(any(compat(cls, :), 1));
if numel(srv) > 9
    line_error(mfilename, sprintf('at most 9 servers with traffic are supported (got %d): the cost grows as M!.', numel(srv)));
end
lam = lambda(cls);
mus = mu(srv);
A = compat(cls, srv);         % reduced compatibility, Cr x Mr
Cr = numel(cls);
Mr = numel(srv);
nmask = 2^Mr;
% class c's server set and server m's class set as bit masks
% (no loop variable of this workspace may be reused by the nested DFS functions
% below: a nested function shares every variable its parent also names)
smask = zeros(1, Cr);
for cc = 1:Cr
    smask(cc) = sum(2.^(find(A(cc, :)) - 1));
end

% ---- busy orderings ---------------------------------------------------------
WB = zeros(nmask, 1);         % sum over orderings of the busy weight
WBq = zeros(nmask, Cr);       % ... times the mean waiting count per class
RBq = zeros(nmask, Cr * Mr);  % ... times the queue-start rate X(c,m)
WB(1) = 1;
seg = struct('R', {}, 'lr', {}, 'a', {});
busy_dfs(zeros(1, 0), 0, 1, seg);
if ~stable
    Q = Inf(1, C);
    Q(lambda <= 0) = 0;
    Qw = Q;
    X = NaN(C, M);
    U = NaN(1, M);
    P0 = NaN;
    return
end

% ---- idle orderings ---------------------------------------------------------
WI = zeros(nmask, 1);
RIa = zeros(nmask, Cr * Mr);  % ... times the arrival-start rate X(c,m)
WI(1) = 1;
idle_dfs(zeros(1, 0), 0, 1);

% ---- join the complementary halves -------------------------------------------
full = nmask - 1;
W = 0;
Wq = zeros(1, Cr);
Rm = zeros(1, Cr * Mr);
for bm = 0:full
    im = full - bm;
    if WB(bm+1) == 0 || WI(im+1) == 0
        continue
    end
    W = W + WB(bm+1) * WI(im+1);
    Wq = Wq + WBq(bm+1, :) * WI(im+1);
    Rm = Rm + RBq(bm+1, :) * WI(im+1) + WB(bm+1) * RIa(im+1, :);
end
Xr = reshape(Rm / W, Cr, Mr);
Qwr = Wq / W;
Qr = Qwr + sum(Xr ./ repmat(mus, Cr, 1), 2)';
Q(cls) = Qr;
Qw(cls) = Qwr;
X(cls, srv) = Xr;
U(srv) = sum(Xr, 1) ./ mus;
P0 = WI(full+1) / W;            % every server idle (busy part is the empty ordering)

    function busy_dfs(b, bmask, wb, seg)
        % visit the ordered busy set b (bit mask bmask, weight wb, segments seg)
        l = numel(b);
        if l > 0
            WB(bmask+1) = WB(bmask+1) + wb;
            qv = zeros(1, Cr);
            for j = 1:l
                if seg(j).lr > 0
                    qv(seg(j).R) = qv(seg(j).R) + lam(seg(j).R) / seg(j).lr * seg(j).a / (1 - seg(j).a);
                end
            end
            WBq(bmask+1, :) = WBq(bmask+1, :) + wb * qv;
            rv = zeros(Cr, Mr);
            for j = 1:l
                m = b(j);
                surv = 1;
                for i = j:l
                    if seg(i).lr <= 0
                        continue
                    end
                    comp = seg(i).R(A(seg(i).R, m));
                    if isempty(comp)
                        continue
                    end
                    lc = sum(lam(comp));
                    q = 1 - lc / seg(i).lr;
                    pnone = (1 - seg(i).a) / (1 - seg(i).a * q);
                    rv(comp, m) = rv(comp, m) + mus(m) * surv * (1 - pnone) * lam(comp)' / lc;
                    surv = surv * pnone;
                end
            end
            RBq(bmask+1, :) = RBq(bmask+1, :) + wb * rv(:)';
        end
        for m = 1:Mr
            bit = 2^(m-1);
            if bitand(bmask, bit)
                continue
            end
            nm = bmask + bit;
            Rj = find(bitand(smask, nm) == smask);      % classes needing only servers in b
            muj = sum(mus(bitand(nm, 2.^(0:Mr-1)) > 0));
            lr = sum(lam(Rj));
            a = lr / muj;
            if a >= 1 - 1e-14
                stable = false;
                return
            end
            s = seg;
            s(end+1).R = Rj; %#ok<AGROW>
            s(end).lr = lr;
            s(end).a = a;
            busy_dfs([b, m], nm, wb / (muj * (1 - a)), s);
            if ~stable
                return
            end
        end
    end

    function idle_dfs(s, smk, wi)
        % visit the ordered idle set s (bit mask smk, weight wi)
        if ~isempty(s)
            WI(smk+1) = WI(smk+1) + wi;
            rv = zeros(Cr, Mr);
            for c = 1:Cr
                k = find(A(c, s), 1);
                if ~isempty(k)
                    rv(c, s(k)) = lam(c);
                end
            end
            RIa(smk+1, :) = RIa(smk+1, :) + wi * rv(:)';
        end
        for m = 1:Mr
            bit = 2^(m-1);
            if bitand(smk, bit)
                continue
            end
            nm = smk + bit;
            cover = sum(lam(any(A(:, bitand(nm, 2.^(0:Mr-1)) > 0), 2)));
            idle_dfs([s, m], nm, wi / cover);
        end
    end
end
