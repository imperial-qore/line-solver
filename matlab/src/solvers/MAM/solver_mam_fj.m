function [QN,UN,RN,TN,CN,XN,totiter,percResults] = solver_mam_fj(sn, options)
% [QN,UN,RN,TN,CN,XN,TOTITER,PERCRESULTS] = SOLVER_MAM_FJ(SN, OPTIONS)
%
% Analyze Fork-Join network using FJ_codes percentile approximation
%
% Parameters:
%   sn - Network structure from getStruct()
%   options - Solver options with FJ-specific fields:
%             - percentiles: percentile levels (default [0.90, 0.95, 0.99])
%             - fj_accuracy: C parameter for approximation (default 100)
%             - fj_tmode: 'NARE' or 'Sylvester' for T matrix computation (default 'NARE')
%
% Returns:
%   QN, UN, RN, TN, CN, XN - Standard LINE performance metrics matrices
%   totiter - Number of iterations (N/A for FJ, returns 0)
%   percResults - Percentile results structure with fields:
%                 .RT - cell array of percentile structs per class
%                 .K - number of parallel queues
%                 .method - 'qiu'
%
% Reference:
%   Z. Qiu, J.F. Pérez, and P. Harrison, "Beyond the Mean in Fork-Join Queues:
%   Efficient Approximation for Response-Time Tails", IFIP Performance 2015.
%   Copyright 2015 Imperial College London
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

% Validate FJ topology
[isHomogeneous, fjInfo] = fj_is_homogeneous(sn);

if ~isHomogeneous
    line_error('LINE:unsupported:Fork', mfilename, 'Network is not a valid Fork-Join topology for FJ_codes: %s', fjInfo.errorMsg);
end

% Extract FJ parameters
[arrival, service, K, fjInfo] = fj_extract_params(sn, fjInfo);

% Stability: every branch sees the whole arrival stream of the class, so
% lambda >= mu is an unstable branch queue. The closed forms below would
% report a negative QN and RN, and mainFJ stops on the same condition with an
% unclassified error, so refuse here where the class can still be named.
for r = 1:numel(arrival)
    if arrival{r}.lambda >= service{r}.mu
        line_error('LINE:numerical:Instability', mfilename, ...
            'Class %d offers each fork-join branch a load of at least one: arrival rate %.4f >= service rate %.4f (rho = lambda/mu must be < 1).', ...
            r, arrival{r}.lambda, service{r}.mu);
    end
end

% Get FJ-specific options from config
% Percentiles for the mean E[X] = integral_0^1 Q(p) dp of the fork-join
% response time: a 200-panel midpoint grid on (0,1) refined into the tail, the
% body integrated by trapezoid and the tail beyond the last level closed with
% the exponential tail the last two levels imply (see mam_fj_mean below).
pers_dense = [0.0025:0.005:0.9975, 0.999, 0.9995, 0.9999];
pers_stored = [0.50, 0.90, 0.95, 0.99]; % Percentiles stored for user retrieval

if isfield(options.config, 'fj_accuracy')
    Cs = options.config.fj_accuracy;
else
    Cs = 100; % Default accuracy parameter
end

if isfield(options.config, 'fj_tmode')
    T_Mode = options.config.fj_tmode;
else
    T_Mode = 'NARE'; % Default method for T matrix
end

% Initialize result matrices
M = sn.nstations;
R = sn.nclasses;
QN = zeros(M, R);
UN = zeros(M, R);
RN = zeros(M, R);
TN = zeros(M, R);
CN = zeros(M, R);
XN = zeros(M, R);

% Initialize percentile results
percResults = struct();
percResults.RT = cell(1, R);
percResults.K = K;
percResults.method = 'qiu';
percResults.percentiles = pers_stored;
percResults.accuracy = Cs;
percResults.tmode = T_Mode;

% Analyze each class independently
for r = 1:R
    % One FJ_codes call for the dense percentiles (mean calculation) and the
    % stored ones (user retrieval): mainFJ solves the 1- and 2-node models once
    % and evaluates each percentile independently, so splitting its output is
    % exactly what two separate calls returned, at half the cost
    nDense = numel(pers_dense);
    percentileRT_all = mainFJ(arrival{r}, service{r}, [pers_dense, pers_stored], K, Cs, T_Mode);
    percentileRT_dense = percentileRT_all;
    percentileRT_dense{1}.percentiles = percentileRT_all{1}.percentiles(1:nDense);
    percentileRT_dense{1}.RTp = percentileRT_all{1}.RTp(1:nDense);
    percentileRT_stored = percentileRT_all;
    percentileRT_stored{1}.percentiles = percentileRT_all{1}.percentiles(nDense+1:end);
    percentileRT_stored{1}.RTp = percentileRT_all{1}.RTp(nDense+1:end);

    % Store percentile results for this class (stored percentiles only)
    percResults.RT{r} = percentileRT_stored{1}; % mainFJ returns cell array, get first element

    % ===== Mean fork-join response time from the percentile function =====
    percentile_probs = percentileRT_dense{1}.percentiles / 100; % Convert to [0,1]
    percentile_values = percentileRT_dense{1}.RTp;
    mean_fj_rt = mam_fj_mean(percentile_probs(:), percentile_values(:));

    % ===== Compute average metrics from FJ_codes results =====

    % Get arrival rate and service rate
    lambda = arrival{r}.lambda;
    mu = service{r}.mu;

    % Get station indices for queues between fork and join
    queueIdx = fjInfo.queueIdx;
    forkIdx = fjInfo.forkIdx;
    joinIdx = fjInfo.joinIdx;
    sourceIdx = find(sn.nodetype == NodeType.Source, 1);
    sinkIdx = find(sn.nodetype == NodeType.Sink, 1);

    % Throughput: arrival rate (assuming stable system)
    throughput = lambda;

    % Each branch is a MAP/PH/1 (or MAP/MAP/1) queue fed by the whole arrival
    % stream of the class, solved exactly as a QBD on the processes the gate
    % admitted (the M/M/1 closed forms are exact only for Exp/Exp).
    arrivalMAP = sn.proc{sn.nodeToStation(sourceIdx)}{r};
    serviceMAP = sn.proc{sn.nodeToStation(queueIdx(1))}{r};
    branchQN = mam_fj_branch_qlen(arrivalMAP, serviceMAP);
    branchRN = branchQN / lambda;

    % Compute metrics for each queue
    for k = 1:K
        queueStat = sn.nodeToStation(queueIdx(k));

        % Each queue sees arrival rate lambda: utilization rho = lambda/mu
        UN(queueStat, r) = lambda / mu;
        TN(queueStat, r) = lambda;
        QN(queueStat, r) = branchQN;
        RN(queueStat, r) = branchRN;
    end

    % Fork node (no queueing)
    if ~isnan(sn.nodeToStation(forkIdx))
        forkStat = sn.nodeToStation(forkIdx);
        TN(forkStat, r) = throughput;
        UN(forkStat, r) = 0;
        QN(forkStat, r) = 0;
        RN(forkStat, r) = 0;
    end

    % Join node (synchronization delay captured in FJ analysis)
    if ~isnan(sn.nodeToStation(joinIdx))
        joinStat = sn.nodeToStation(joinIdx);
        TN(joinStat, r) = throughput;
        UN(joinStat, r) = 0;

        % Join contribution = total FJ RT minus mean individual queue RT
        % (FJ_codes returns fork-to-join total including sync delay)
        synchronization_delay = mean_fj_rt - branchRN;

        % Mean response time at Join: synchronization overhead only
        % This represents the additional delay due to waiting for the slowest of K parallel tasks
        RN(joinStat, r) = synchronization_delay;

        % Mean queue length at Join using Little's Law: L = lambda * W
        QN(joinStat, r) = throughput * synchronization_delay;
    end

    % Source node
    if ~isnan(sn.nodeToStation(sourceIdx))
        sourceStat = sn.nodeToStation(sourceIdx);
        TN(sourceStat, r) = throughput;
        UN(sourceStat, r) = 0;
        QN(sourceStat, r) = 0;
        RN(sourceStat, r) = 0;
    end

    % Sink node
    if ~isnan(sn.nodeToStation(sinkIdx))
        sinkStat = sn.nodeToStation(sinkIdx);
        TN(sinkStat, r) = throughput;
        UN(sinkStat, r) = 0;
        QN(sinkStat, r) = 0;
        RN(sinkStat, r) = 0;
    end
end

% No iterations for FJ_codes (it's an analytical/approximation method)
totiter = 0;

end

function m = mam_fj_mean(p, q)
% MAM_FJ_MEAN Mean of a response time from its percentile function Q(p).
% E[X] = integral_0^1 Q(p) dp. The body [0, p_n] is a trapezoid from Q(0) = 0;
% the tail (p_n, 1] is closed with the exponential tail the last two levels
% imply, Q(p) = q_n + log((1-p_n)/(1-p))/eta with
% eta = log((1-p_{n-1})/(1-p_n)) / (q_n - q_{n-1}), whose integral is
% (1-p_n)*(q_n + 1/eta). A phase-type response time has exactly such a tail,
% with eta its decay rate. It replaces the former closing point
% Q(1) = 1.1*q_n, which had no derivation behind it.
n = numel(p);
eta = log((1 - p(n-1)) / (1 - p(n))) / (q(n) - q(n-1));
if ~(isfinite(eta) && eta > 0)
    line_error('LINE:numerical:Degenerate', mfilename, sprintf(['The fork-join response-time ' ...
        'percentiles are not increasing in the tail (Q(%g) = %g, Q(%g) = %g), so no tail decay ' ...
        'rate can be read off them.'], p(n-1), q(n-1), p(n), q(n)));
end
m = trapz([0; p(:)], [0; q(:)]) + (1 - p(n)) * (q(n) + 1 / eta);
end

function QN = mam_fj_branch_qlen(MAPa, MAPs)
% MAM_FJ_BRANCH_QLEN Mean number in a MAP/MAP/1 queue, in closed form.
% The QBD with level blocks A1 = D1a (x) I, A0 = D0a (+) D0s, A_1 = I (x) D1s
% and the boundary block B0 = D0a (x) I has pi_n = pi_0 R^n, with pi_0 solving
% pi_0 (B0 + R A_1) = 0 and pi_0 (I-R)^-1 e = 1, so
% QN = pi_0 R (I-R)^-2 e. qbd_mapmap1 sums a truncated level vector instead
% (QBD_pi, MaxNumComp 1e2), which loses about 2e-9 at rho = 1/2 and broke the
% M/M/1 closed form Q = rho/(1-rho) that a branch must reproduce to 1e-10.
na = size(MAPa{1}, 1);
ns = size(MAPs{1}, 1);
A1 = kron(MAPa{2}, eye(ns));
A0 = krons(MAPa{1}, MAPs{1});
A_1 = kron(eye(na), MAPs{2});
B0 = kron(MAPa{1}, eye(ns));
[~, R] = QBD_CR(A_1, A0, A1);
d = size(R, 1);
IR = eye(d) - R;
e = ones(d, 1);
pi0 = [zeros(1, d), 1] / [B0 + R * A_1, IR \ e];
QN = pi0 * R * (IR \ (IR \ e));
end
