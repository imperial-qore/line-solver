function result = qsys_mmapgk1_lcfspr(MMAP, svc, varargin)
% QSYS_MMAPGK1_LCFSPR Matrix product-form solution of the MMAP[K]/G[K]/1
% LCFS-PR queue.
%
% RESULT = QSYS_MMAPGK1_LCFSPR(MMAP, SVC) analyzes a single-server queue with
% preemptive-resume last-come-first-served service, where:
%   MMAP - cell {D0, D1, D^(1), ..., D^(K)}: a marked Markovian arrival process
%          of order ma whose type-k arrivals carry the block D^(k)
%   SVC  - cell of K service laws, one per type, in any form QSYS_MMAPGK1
%          accepts: a LINE Distribution object, a cell {D0s, D1s} holding a
%          phase-type representation, or a struct with fields .lst (function
%          handle s -> E[exp(-s S)], admitting COMPLEX s) and .moments (raw
%          moments, at least the mean). The laws may be GENERAL.
%
% RESULT = QSYS_MMAPGK1_LCFSPR(..., 'nMax', N) also returns the distribution of
% the total and of each per-class number in system on 0..N.
% RESULT = QSYS_MMAPGK1_LCFSPR(..., 'wPoints', T) also evaluates the per-class
% sojourn time CDF at the times T by numerical transform inversion.
% RESULT = QSYS_MMAPGK1_LCFSPR(..., 'quadNodes', Q) sets the quadrature order
% for a service law with no closed-form matrix transform (default 120).
%
% THE METHOD, Takine (2002). With C = D0, D_k = D^(k) and F_k the service law
% of type k, let Q be the minimal solution of
%
%     Q = C + sum_k D_k F_k(Q),      F_k(Q) = int_0^inf exp(Qx) dF_k(x),
%
% the generator of the arrival phase with the busy periods excised (the same
% matrix as He's U in QSYS_MMAPGK1), and kappa its stationary vector. With
% beta_k = D_k e E[S_k], Takine's Theorem 1 gives the rate matrices
%
%     R_k = (beta_k kappa + D_k (I - F_k(Q))) (e kappa - Q)^-1,  R = sum_k R_k,
%
% and the joint distribution of the per-class numbers in system has the matrix
% product form y(n) = sum_k y(n - e_k) R_k, y(0) = (1 - rho) kappa. From it:
%
%     P(N = n)      = (1 - rho) kappa R^n e,
%     P(Y_k = m)    = (1 - rho) kappa (A_k R_k)^m A_k e,  A_k = (I - R + R_k)^-1,
%     E[Y_k]        = pi R_k (I - R)^-1 e,
%
% with pi the stationary vector of C + D. A type-k sojourn under LCFS-PR is
% the sub-busy period its own service generates, so its transform is
%
%     E[exp(-s W_k)] = pi D_k F_k(Q*(s)) e / lambda_k,
%     Q*(s) = C - sI + sum_j D_j F_j(Q*(s)),
%
% evaluated at complex s for the CDF by Euler inversion.
%
% Returns a struct with fields:
%   lambda                - per-type arrival rates (1 x K)
%   arrivalRate           - total arrival rate
%   utilization           - rho = sum_k lambda_k E[S_k]
%   Q                     - the matrix Q above (ma x ma)
%   kappa                 - stationary vector of Q (1 x ma)
%   Rk                    - cell of the K rate matrices R_k
%   R                     - sum of the R_k
%   classMeanQueueLength  - E[Y_k], per-type mean number in system (1 x K)
%   meanQueueLength       - E[N], total mean number in system
%   meanSojournTime       - E[W_k], per-type mean sojourn time (1 x K)
%   queueLengthDistr      - P(N = n), n = 0..nMax (1 x nMax+1), if requested
%   classQueueLengthDistr - P(Y_k = m), m = 0..nMax (K x nMax+1), if requested
%   respLST               - function handle s -> row vector of E[exp(-s W_k)]
%   respCDF               - (K x numel(wPoints)) per-type sojourn time CDF
%   respPoints            - the requested points
%   analyzer              - name of the analyzer used
%
% Reference:
%   T. Takine, "Matrix product-form solution for an LCFS-PR single-server queue
%   with multiple arrival streams governed by a Markov chain", Queueing Systems
%   42:131-151, 2002.
%
% See also qsys_mmapgk1

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

p = inputParser;
addParameter(p, 'nMax', []);
addParameter(p, 'wPoints', []);
addParameter(p, 'quadNodes', 120);
addParameter(p, 'tol', 1e-12);
parse(p, varargin{:});
nMax = p.Results.nMax;
wPoints = p.Results.wPoints(:).';
quadNodes = p.Results.quadNodes;
tol = p.Results.tol;

K = numel(MMAP) - 2;
if K < 1
    line_error(mfilename, 'The MMAP must carry at least one marked arrival block.');
end
if numel(svc) ~= K
    line_error(mfilename, 'One service law per marked type is required (%d given, %d types).', ...
        numel(svc), K);
end
D0 = full(MMAP{1});
ma = size(D0, 1);
e = ones(ma, 1);
I = eye(ma);
Dk = cell(1, K);
Dsum = D0;
for k = 1:K
    Dk{k} = full(MMAP{k + 2});
    Dsum = Dsum + Dk{k};
end

piArr = ctmc_solve(Dsum);
lambda = zeros(1, K);
meanS = zeros(1, K);
for k = 1:K
    lambda(k) = piArr * Dk{k} * e;
    meanS(k) = qsys_mmapgk1_mean(svc{k});
end
rho = sum(lambda .* meanS);
if rho >= 1 - eps
    line_error(mfilename, 'The load %g of the system is not below one.', rho);
end

% Q = C + sum_k D_k F_k(Q), iterated from C; the F_k(Q) are kept, as R_k needs
% them at the fixed point.
Q = D0;
FQ = cell(1, K);
for it = 1:10000
    Qnew = D0;
    for k = 1:K
        FQ{k} = qsys_mmapgk1_matlst(svc{k}, Q, quadNodes);
        Qnew = Qnew + Dk{k} * FQ{k};
    end
    if max(max(abs(Qnew - Q))) <= tol
        Q = Qnew;
        break;
    end
    Q = Qnew;
end
% Q e = 0 holds at the fixed point but only to the iteration tolerance in the
% iterate; restore it so that kappa and (e kappa - Q)^-1 are those of a proper
% generator.
Q = Q - diag(sum(Q, 2));
for k = 1:K
    FQ{k} = qsys_mmapgk1_matlst(svc{k}, Q, quadNodes);
end
kappa = ctmc_solve(Q);

% Rate matrices (Takine, Theorem 1)
Z = inv(e * kappa - Q);
Rk = cell(1, K);
R = zeros(ma);
for k = 1:K
    betak = Dk{k} * e * meanS(k);
    Rk{k} = (betak * kappa + Dk{k} * (I - FQ{k})) * Z;
    R = R + Rk{k};
end
IRinv = inv(I - R);

classQL = zeros(1, K);
for k = 1:K
    classQL(k) = piArr * Rk{k} * IRinv * e;
end
classQL = max(classQL, 0);
meanST = classQL ./ lambda;
meanST(lambda <= 0) = 0;

queueLengthDistr = [];
classQueueLengthDistr = [];
if ~isempty(nMax)
    y0 = (1 - rho) * kappa;
    queueLengthDistr = zeros(1, nMax + 1);
    v = y0;
    for n = 0:nMax
        queueLengthDistr(n + 1) = v * e;
        v = v * R;
    end
    classQueueLengthDistr = zeros(K, nMax + 1);
    for k = 1:K
        Ak = inv(I - R + Rk{k});
        Ake = Ak * e;
        ARk = Ak * Rk{k};
        v = y0;
        for m = 0:nMax
            classQueueLengthDistr(k, m + 1) = v * Ake;
            v = v * ARk;
        end
    end
    queueLengthDistr = max(queueLengthDistr, 0);
    classQueueLengthDistr = max(classQueueLengthDistr, 0);
end

respLST = @(s) qsys_mmapgk1_lcfspr_wlst(D0, Dk, svc, piArr, lambda, s, quadNodes, tol);

respCDF = [];
if ~isempty(wPoints)
    respCDF = zeros(K, numel(wPoints));
    for it = 1:numel(wPoints)
        for k = 1:K
            respCDF(k, it) = qsys_mmapgk1_invert(@(s) subsref_k(respLST(s), k), wPoints(it));
        end
    end
    respCDF = min(max(respCDF, 0), 1);
end

result = struct();
result.lambda = lambda;
result.arrivalRate = sum(lambda);
result.utilization = rho;
result.Q = Q;
result.kappa = kappa;
result.Rk = Rk;
result.R = R;
result.classMeanQueueLength = classQL;
result.meanQueueLength = sum(classQL);
result.meanSojournTime = meanST;
result.queueLengthDistr = queueLengthDistr;
result.classQueueLengthDistr = classQueueLengthDistr;
result.respLST = respLST;
result.respCDF = respCDF;
result.respPoints = wPoints;
result.analyzer = sprintf('LINE:MMAP[%d]/G[%d]/1-LCFSPR', K, K);
end

function v = subsref_k(row, k)
v = row(k);
end

function w = qsys_mmapgk1_lcfspr_wlst(D0, Dk, svc, piArr, lambda, s, quadNodes, tol)
% Per-type sojourn LST pi D_k F_k(Q*(s)) e / lambda_k, with Q*(s) the minimal
% solution of Q* = C - sI + sum_j D_j F_j(Q*). For Re(s) > 0 the iteration from
% C - sI converges as the real one does, the transform being a contraction of
% the busy-period matrix.
K = numel(Dk);
ma = size(D0, 1);
e = ones(ma, 1);
if abs(s) < 1e-14
    w = ones(1, K);
    return;
end
base = D0 - s * eye(ma);
Qs = base;
FQs = cell(1, K);
for it = 1:10000
    Qnew = base;
    for j = 1:K
        FQs{j} = qsys_mmapgk1_matlst(svc{j}, Qs, quadNodes);
        Qnew = Qnew + Dk{j} * FQs{j};
    end
    if max(max(abs(Qnew - Qs))) <= tol
        Qs = Qnew;
        break;
    end
    Qs = Qnew;
end
w = zeros(1, K);
for k = 1:K
    if lambda(k) > 0
        w(k) = (piArr * Dk{k} * qsys_mmapgk1_matlst(svc{k}, Qs, quadNodes) * e) / lambda(k);
    else
        w(k) = 1;
    end
end
end
