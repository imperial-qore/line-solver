function result = qsys_mgck_sync(lambda, c, K, svc, variant, varargin)
% RESULT = QSYS_MGCK_SYNC(LAMBDA, C, K, SVC, VARIANT)
%
% Synchronous approximation of the M/G/c/K queue with dual bounds (German,
% EPEW 2025). The concurrent service clocks of the c servers are replaced by
% clocks that are synchronized, so that at most one non-Markovian activity is
% enabled at any time and the process is solved exactly by Markov renewal
% theory through its embedded Markov chain. Synchronizing is done so that every
% customer receives either its true service time or a shorter one (VARIANT =
% 'faster') or a longer one ('slower'), which brackets the M/G/c/K measures:
% the faster model gives a lower bound on the mean number in system, on the
% response time and on P(full), and an upper bound on P(idle) and the
% throughput; the slower model gives the opposite bounds. The argument is
% customer-wise and holds without losses; with blocking the bounds are
% observed, not proven.
%
%   LAMBDA  - Poisson arrival rate (> 0)
%   C       - number of identical FCFS servers (>= 1)
%   K       - system capacity, jobs in service included (K >= C)
%   SVC     - service time descriptor, as in QSYS_MAPG1K: struct with field
%             'type' among 'det' (field d), 'gamma' (alpha, theta), 'ph'
%             (alpha, T) and 'density' (pdf, optional tmax)
%   VARIANT - 'faster' or 'slower'
%
% RESULT = QSYS_MGCK_SYNC(..., 'nphases', N) with N >= 1 uses the synchronous
% phase expansion (deterministic service only): one server, the owner, keeps
% its exact service time, and the others count phases of length d/N on the
% owner's lattice, so that the faster/slower rounding applies to one phase
% only and the two bounds close in as N grows. N = 0 (default) is the
% approximation without state expansion.
% Optional 'tol' (default 1e-12) and 'nmax' (default 200000) control the
% uniformization series of the service law, see QSYS_SVCLAW_COEFFS.
%
% Model without expansion, state i = jobs in system. All jobs in service share
% one clock. 'faster': an arrival that finds a free server joins the running
% batch and completes with it. 'slower': such an arrival preempts the clock,
% so the whole batch restarts with it. On expiry min(i,c) jobs depart and the
% next min(i-c,c) start together. For C = 1 both variants are the exact
% M/G/1/K queue.
%
% Model with expansion, state (a, B, q): a = 1 when the owner is busy, B the
% multiset of phases completed by the other busy servers, q the waiting jobs.
% While the owner is busy, a tick of length d/N advances every phase and the
% owner completes after N ticks; a newcomer to another server starts at phase
% 0 ('faster', its first phase is partial) or -1 ('slower', it waits for the
% next tick). With the owner idle the ticks continue; an arrival takes the
% owner role and preempts the tick, the other phases being rounded up
% ('faster') or kept ('slower'). A job taking a server at a tick boundary
% starts exactly. An arrival to the empty system takes the owner role with
% probability 1/C, as server A in the reference for C = 2.
%
% Embedded chain (German 2000, cascaded embedding for the expansion):
%   P = I_E - diag^{-1}(Q_E) Q_E + Omega*Delta + Psi*Qbar
%   C = -diag^{-1}(Q_E) + Psi,   pi = u*C/(u*C*e),  u = u*P
% with Omega = I_G E[exp(Q_G S)], Psi = I_G E[int_0^S exp(Q_G t) dt], both
% evaluated by uniformization of Q_G at rate LAMBDA.
%
% Returns a struct with fields:
%   queueLengthDist  - 1 x (K+1), P(n jobs in system), n = 0..K
%   p0, pK           - P(idle), P(full)
%   meanQueueLength  - mean number in system
%   meanQueueLengthQ - mean number waiting
%   throughput       - LAMBDA*(1-pK)
%   lossProbability  - pK (PASTA)
%   meanSojournTime  - meanQueueLength/throughput (Little)
%   meanWaitingTime  - meanQueueLengthQ/throughput
%   utilization      - mean busy servers / C in the synchronized model
%   variant, nphases, stateSpaceSize, analyzer
%
% TEST (Table 1 of [1], lambda=0.5, d=1, K=10, faster w/o: P(idle)=0.643736, R=0.90418):
%  r=qsys_mgck_sync(0.5,2,10,struct('type','det','d',1),'faster'); [r.p0 r.meanSojournTime]
%
% The 'slower' expansion counts the jobs in phase -1 as in system. The
% reference notebooks leave those states out of the aggregation, which is why
% Table 1 of [1] reports R = 1.04482 at N = 10 for lambda = 0.5, where this
% function returns 1.05607 (both are upper bounds of the exact 1.0375).
%
% References:
% [1] R. German, On Synchronous Approximations of Non-Markovian Processes with
%     Dual Bounds, EPEW 2025. Code: github.com/cs7org/MD2K-SynchronousApproximation
% [2] R. German, Performance Analysis of Communication Systems with
%     Non-Markovian Stochastic Petri Nets, Wiley, 2000.
%
% See also QSYS_MAPG1K, QSYS_MMCK, QSYS_MAPDC, QSYS_SVCLAW_COEFFS.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

p = inputParser;
addParameter(p, 'nphases', 0);
addParameter(p, 'tol', 1e-12);
addParameter(p, 'nmax', 200000);
parse(p, varargin{:});
nph = p.Results.nphases;
tol = p.Results.tol;
nmaxCap = p.Results.nmax;

if ~isscalar(lambda) || ~isreal(lambda) || ~(lambda > 0)
    line_error(mfilename, 'lambda must be a positive real scalar');
end
if ~isscalar(c) || c < 1 || floor(c) ~= c
    line_error(mfilename, 'c must be a positive integer');
end
if ~isscalar(K) || K < c || floor(K) ~= K
    line_error(mfilename, 'K must be an integer >= c');
end
if ~isscalar(nph) || nph < 0 || floor(nph) ~= nph
    line_error(mfilename, 'nphases must be a non-negative integer');
end
variant = lower(variant);
if ~any(strcmp(variant, {'faster', 'slower'}))
    line_error(mfilename, sprintf('Unknown variant ''%s''; use ''faster'' or ''slower''.', variant));
end
if ~isstruct(svc) || ~isfield(svc, 'type')
    line_error(mfilename, 'Service descriptor must be a struct with a ''type'' field.');
end
faster = strcmp(variant, 'faster');

if nph == 0
    [pi, level] = i_plain(lambda, c, K, svc, faster, tol, nmaxCap);
else
    if ~strcmpi(svc.type, 'det')
        line_error('LINE:unsupported:Distribution', mfilename, ...
            'The synchronous phase expansion (nphases >= 1) requires a deterministic service time.');
    end
    [pi, level] = i_expanded(lambda, c, K, svc.d, nph, faster, tol, nmaxCap);
end

plevel = accumarray(level(:)+1, pi(:), [K+1, 1]).';
n = 0:K;
L = n*plevel(:);
Lq = max(n-c, 0)*plevel(:);
pK = plevel(K+1);
X = lambda*(1-pK);

result = struct();
result.queueLengthDist = plevel;
result.p0 = plevel(1);
result.pK = pK;
result.meanQueueLength = L;
result.meanQueueLengthQ = Lq;
result.throughput = X;
result.lossProbability = pK;
result.meanSojournTime = L/X;
result.meanWaitingTime = Lq/X;
result.utilization = (min(n, c)*plevel(:))/c;
result.variant = variant;
result.nphases = nph;
result.stateSpaceSize = numel(pi);
if nph == 0
    result.analyzer = sprintf('sync.%s:M/G/%d/%d', variant, c, K);
else
    result.analyzer = sprintf('sync.%s.n%d:M/D/%d/%d', variant, nph, c, K);
end
end

% -------------------------------------------------------------------------
function [pi, level] = i_plain(lambda, c, K, svc, faster, tol, nmaxCap)
% Synchronous approximation without state expansion; state i+1 <-> i jobs.
dim = K+1;
Q = zeros(dim); Qbar = zeros(dim); Delta = zeros(dim);
Q(1,1) = -lambda; Q(1,2) = lambda;
for i = 1:K
    if i < K
        Q(i+1,i+1) = -lambda;
        if ~faster && i < c
            Qbar(i+1,i+2) = lambda;   % joining a partial batch restarts its clock
        else
            Q(i+1,i+2) = lambda;
        end
    end
    Delta(i+1, max(i-c, 0)+1) = 1;
end
IE = zeros(dim); IE(1,1) = 1;
IG = eye(dim) - IE;
cn = qsys_svclaw_coeffs(svc, lambda, tol, nmaxCap);
[Om, Ps] = i_unif(IG*Q, cn, lambda);
Om = IG*Om; Ps = IG*Ps;
[pi] = i_emc(Q, IE, Om*Delta, Ps, Qbar);
level = 0:K;
end

% -------------------------------------------------------------------------
function [pi, level] = i_expanded(lambda, c, K, d, nph, faster, tol, nmaxCap)
% Synchronous phase expansion; states are [a, q, sorted B phases].
if faster; lo = 0; else; lo = -1; end
keys = containers.Map('KeyType', 'char', 'ValueType', 'double');
states = {};
i_add([0, 0]);
head = 1;
% transitions as triplets: Q, Qbar, DeltaBA (tick, owner busy), DeltaA
% (owner completion), DeltaB (tick, owner idle)
T = struct('Q', zeros(0,3), 'Qbar', zeros(0,3), 'DBA', zeros(0,3), ...
    'DA', zeros(0,3), 'DB', zeros(0,3));
inA = false(0,1); inB = false(0,1);
while head <= numel(states)
    s = states{head};
    a = s(1); q = s(2); B = s(3:end);
    tot = a + q + numel(B);
    if tot == 0
        T.Q(end+1,:) = [head, head, -lambda];
        T.Q(end+1,:) = [head, i_add([1, 0]), lambda/c];
        if c > 1
            T.Q(end+1,:) = [head, i_add([0, 0, 0]), lambda*(c-1)/c];
        end
        inA(head) = false; inB(head) = false;
    elseif a == 1
        inA(head) = true; inB(head) = false;
        if tot < K
            if 1 + numel(B) < c
                t = [1, 0, sort([B, lo])];
            else
                t = [1, q+1, B];
            end
            T.Q(end+1,:) = [head, head, -lambda];
            T.Q(end+1,:) = [head, i_add(t), lambda];
        end
        T.DBA(end+1,:) = [head, i_add(i_tick(1, q, B, nph)), 1];
        if q > 0
            t = [1, q-1, B];
        else
            t = [0, 0, B];
        end
        T.DA(end+1,:) = [head, i_add(t), 1];
    else
        inA(head) = false; inB(head) = true;
        if tot < K
            if faster
                Bn = B + 1;
                Bn = Bn(Bn < nph);    % a credited phase may complete the service
            else
                Bn = B;
            end
            T.Q(end+1,:) = [head, head, -lambda];
            T.Qbar(end+1,:) = [head, i_add([1, 0, Bn]), lambda];
        end
        T.DB(end+1,:) = [head, i_add(i_tick(0, q, B, nph)), 1];
    end
    head = head + 1;
end
dim = numel(states);
inA(end+1:dim) = false; inB(end+1:dim) = false;
Q = i_mat(T.Q, dim); Qbar = i_mat(T.Qbar, dim);
DBA = i_mat(T.DBA, dim); DA = i_mat(T.DA, dim); DB = i_mat(T.DB, dim);
IE = diag(double(~inA & ~inB)); IA = diag(double(inA)); IB = diag(double(inB));

theta = d/nph;
cn = qsys_svclaw_coeffs(struct('type', 'det', 'd', theta), lambda, tol, nmaxCap);
[eA, iA] = i_unif(IA*Q, cn, lambda);
OmTick = IA*eA*DBA;                  % one tick with the owner busy, phases advanced
PsiTick = IA*iA*IA;
PsiA = PsiTick;
W = OmTick;
for j = 1:nph-1
    PsiA = PsiA + W*PsiTick;
    W = W*OmTick;
end
OmA = W*DA;                          % owner service: N ticks then its completion
[eB, iB] = i_unif(IB*Q, cn, lambda);
OmB = IB*eB*DB;
PsiB = IB*iB*IB;
pi = i_emc(Q, IE, OmA + OmB, PsiA + PsiB, Qbar);
level = cellfun(@(s) s(1) + s(2) + numel(s) - 2, states);

    function id = i_add(s)
        k = sprintf('%d,', s);
        if isKey(keys, k)
            id = keys(k);
        else
            states{end+1} = s;
            id = numel(states);
            keys(k) = id;
        end
    end
end

% -------------------------------------------------------------------------
function s = i_tick(a, q, B, nph)
% Advance every non-owner phase by one tick; a completed job frees its server
% for a waiting one, which starts at phase 0 on the boundary.
B = B + 1;
done = sum(B >= nph);
B = B(B < nph);
start = min(done, q);
s = [a, q - start, sort([B, zeros(1, start)])];
end

% -------------------------------------------------------------------------
function M = i_mat(T, dim)
M = full(sparse(T(:,1), T(:,2), T(:,3), dim, dim));
end

% -------------------------------------------------------------------------
function [Om, Ps] = i_unif(QG, cn, theta)
% Om = E[exp(QG*S)], Ps = E[int_0^S exp(QG*t) dt] from c_n at rate theta,
% d_n = (1 - sum_{k<=n} c_k)/theta
dim = size(QG, 1);
P = eye(dim) + QG/theta;
tailc = flipud(cumsum(flipud(cn(:))));
dn = [tailc(2:end); 0]/theta;
Om = zeros(dim); Ps = zeros(dim); Pn = eye(dim);
for k = 1:numel(cn)
    Om = Om + cn(k)*Pn;
    Ps = Ps + dn(k)*Pn;
    if k < numel(cn)
        Pn = Pn*P;
    end
end
end

% -------------------------------------------------------------------------
function pi = i_emc(Q, IE, OmDelta, Psi, Qbar)
% Stationary law of the embedded chain at regenerations, converted to time.
dim = size(Q, 1);
QE = IE*Q;
dq = diag(QE);
dinv = zeros(dim, 1);
dinv(dq ~= 0) = 1./dq(dq ~= 0);
P = IE - diag(dinv)*QE + OmDelta + Psi*Qbar;
C = -diag(dinv) + Psi;
rowdev = max(abs(sum(P, 2) - 1));
if rowdev > 1e-8
    line_error('LINE:numerical:NonConvergence', mfilename, sprintf(['Embedded chain rows deviate from 1 by %.2e; ' ...
        'raise ''nmax''.'], rowdev));
end
A = (P - eye(dim)).';
A(dim, :) = (C*ones(dim, 1)).';
b = zeros(dim, 1); b(dim) = 1;
u = A\b;
pi = (u.'*C);
pi = pi/sum(pi);
end
