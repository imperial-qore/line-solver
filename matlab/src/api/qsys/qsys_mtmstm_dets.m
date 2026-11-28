function [Fc, info] = qsys_mtmstm_dets(mu, theta, s0, tk, dsk, nq, tau, policy, options)
% [FC, INFO] = QSYS_MTMSTM_DETS(MU, THETA, S0, TK, DSK, NQ, TAU, POLICY, OPTIONS)
%
% Waiting-time distribution of a customer who arrives at time 0 to the FCFS
% Mt/M/st+M queue (exponential service of rate MU, exponential patience of
% rate THETA, a staffing level that changes at known times) and finds all
% servers busy with NQ customers waiting ahead. This is DETS, the delay
% estimator under time-varying staffing of Konrad and Liu (WSC 2023).
%
% The tagged customer's position in the queue is a transient CTMC. Between two
% staffing changes it moves down at rate s*MU + q*THETA, and it is absorbed
% when the customer enters service. At a change it jumps by a matrix L(k), so
%   P(W > tau) = beta0 * prod_k exp(Q(k-1)(t_k - t_(k-1))) L(k) * exp(Q(K)(tau - t_K)) * e
% (Theorem 1). Customers behind the tagged one never overtake it, so the
% result holds for any arrival process (Gt) as well.
%
% POLICY says what happens to a busy server whose shift ends:
%   'pe'  preemptive: its customer goes back to the head of the queue
%   'ec'  exhaustive completion: it finishes its customer first and serves
%         nobody else
%   'eh'  exhaustive handoff: it keeps its customer until a staying server
%         frees up and takes the customer over, which needs a second state
%         variable, the number r of servers still waiting to leave
% A server joining under 'eh' first takes over a leaving server's customer.
% The three policies agree when the staffing only increases. PE and EH agree
% when MU = THETA.
%
% The change at TK(k) is applied at tau = TK(k) itself, so FC is the right-
% continuous P(W > tau). A server added at TK(k) can admit the tagged
% customer exactly at that time, so the distribution has an atom there. The
% paper's Theorem 1 applies only the changes strictly before tau, which gives
% the left limit P(W >= tau) at the change points and the same values
% everywhere else.
%
% Input:
%   MU     - service rate (> 0)
%   THETA  - abandonment rate of a waiting customer (>= 0)
%   S0     - number of servers at time 0 (integer >= 0)
%   TK     - staffing change times, strictly increasing and > 0, measured from
%            the tagged customer's arrival ([] for constant staffing, which is
%            the myopic predictor of the paper)
%   DSK    - net change at each TK (signed integers), or a K-by-2 matrix
%            [added, removed] when servers join and leave at the same time.
%            The two forms differ only under 'ec' (Remark 2): a joining
%            server takes a customer from the queue, and a leaving one only
%            lowers the service rate.
%   NQ     - customers waiting ahead of the tagged customer (integer >= 0);
%            the S0 servers are all busy
%   TAU    - vector of waiting-time targets (>= 0)
%   POLICY - 'pe', 'ec' or 'eh'
%   OPTIONS - struct with field
%     wait   'pwt' (default) for the potential waiting time, the time an
%            infinitely patient customer would wait, or 'awt' for the actual
%            waiting time min(W, patience) (Remark 1)
%
% Output:
%   FC   - column vector, P(W > tau) at each entry of TAU
%   INFO - struct with fields cdf (1 - FC), meanPWT = E[W], meanAWT =
%          E[min(W, A)], poa = THETA*meanAWT (probability of abandonment),
%          and s, the staffing level after each change. meanPWT is Inf when
%          the final staffing is 0 and THETA = 0.
%
% Example (decreasing staffing, mu = 3, theta = 1, as in Section 4.1):
%   Fc = qsys_mtmstm_dets(3, 1, 10, 0.1:0.1:0.5, -ones(1,5), 15, 0:0.05:2, 'eh');
%
% Reference: K. Konrad, Y. Liu, "Real-time estimations for the waiting-time
% distribution in time-varying queues", Proc. Winter Simulation Conference
% 2023, 315-326.
%
% See also QSYS_GTMTST_FLUID.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 9 || isempty(options)
    options = struct();
end
caller = mfilename;
wait = 'pwt';
fn = fieldnames(options);
for i = 1:numel(fn)
    switch lower(fn{i})
        case 'wait'
            wait = lower(char(options.(fn{i})));
        otherwise
            line_error('LINE:input:Option', caller, 'Unknown option ''%s''.', fn{i});
    end
end
if ~any(strcmp(wait, {'pwt', 'awt'}))
    line_error('LINE:input:Option', caller, 'options.wait must be ''pwt'' or ''awt''.');
end
policy = lower(char(policy));
if ~any(strcmp(policy, {'pe', 'ec', 'eh'}))
    line_error('LINE:input:Argument', caller, 'POLICY must be ''pe'', ''ec'' or ''eh''.');
end
isInt = @(v) isscalar(v) && isnumeric(v) && isfinite(v) && v == floor(v);
if ~isscalar(mu) || ~isfinite(mu) || ~(mu > 0)
    line_error('LINE:input:Argument', caller, 'MU must be a positive finite rate.');
end
if ~isscalar(theta) || ~isfinite(theta) || theta < 0
    line_error('LINE:input:Argument', caller, 'THETA must be a nonnegative finite rate.');
end
if ~isInt(s0) || s0 < 0
    line_error('LINE:input:Argument', caller, 'S0 must be a nonnegative integer.');
end
if ~isInt(nq) || nq < 0
    line_error('LINE:input:Argument', caller, 'NQ must be a nonnegative integer.');
end
tk = tk(:);
K = numel(tk);
if K > 0 && (any(~isfinite(tk)) || any(tk <= 0) || any(diff(tk) <= 0))
    line_error('LINE:input:Argument', caller, 'TK must be strictly increasing, finite and positive.');
end
if K == 0
    if ~isempty(dsk)
        line_error('LINE:input:Argument', caller, 'DSK must be empty when TK is.');
    end
    add = zeros(0, 1); rem = zeros(0, 1);
elseif isvector(dsk) && numel(dsk) == K
    d = dsk(:);
    add = max(d, 0); rem = max(-d, 0);
elseif isequal(size(dsk), [K 2])
    add = dsk(:, 1); rem = dsk(:, 2);
else
    line_error('LINE:input:Argument', caller, 'DSK must have one entry per change time, or be a K-by-2 [added, removed] matrix.');
end
if any(~isfinite([add; rem])) || any([add; rem] ~= floor([add; rem])) || any([add; rem] < 0)
    line_error('LINE:input:Argument', caller, 'The staffing changes must be integers.');
end
net = add - rem;
s = s0 + cumsum(net);
if any(s < 0)
    line_error('LINE:input:Argument', caller, 'The staffing level becomes negative.');
end
tau = tau(:);
if isempty(tau) || any(~isfinite(tau)) || any(tau < 0)
    line_error('LINE:input:Argument', caller, 'TAU must be a non-empty vector of finite nonnegative times.');
end

%% piecewise chains: piece k (0..K) runs on [t_k, t_(k+1)) with s_k servers
sk = [s0; s];
tb = [0; tk];
qbar = zeros(K + 1, 1); rbar = zeros(K + 1, 1);
qbar(1) = nq;
v = cell(K + 1, 1);
v{1} = zeros(1, nq + 1); v{1}(end) = 1;     % beta0: state (q = nq, r = 0)
Qp = cell(K + 1, 1); Qa = cell(K + 1, 1);
[Qp{1}, Qa{1}] = dets_generator(qbar(1), rbar(1), sk(1), mu, theta);
alive = true(K + 1, 1);                     % false once every state is absorbed
for k = 1:K
    if ~alive(k)
        alive(k + 1) = false;
        continue
    end
    % state at t_k^- under the PWT chain (the AWT chain is the PWT one killed
    % at rate theta, so it carries the factor exp(-theta t) and the same L)
    vend = v{k} * expm(Qp{k} * (tb(k + 1) - tb(k)));
    [vnew, qbar(k + 1), rbar(k + 1)] = dets_jump(vend, qbar(k), rbar(k), add(k), rem(k), policy);
    v{k + 1} = vnew;
    if qbar(k + 1) < 0
        alive(k + 1) = false;
    else
        [Qp{k + 1}, Qa{k + 1}] = dets_generator(qbar(k + 1), rbar(k + 1), sk(k + 1), mu, theta);
    end
end

%% CCDF at the targets
Fc = zeros(numel(tau), 1);
for i = 1:numel(tau)
    k = find(tb <= tau(i), 1, 'last');      % changes at t_k <= tau applied
    if ~alive(k)
        Fc(i) = 0;
        continue
    end
    if strcmp(wait, 'pwt')
        Fc(i) = sum(v{k} * expm(Qp{k} * (tau(i) - tb(k))));
    else
        Fc(i) = exp(-theta * tb(k)) * sum(v{k} * expm(Qa{k} * (tau(i) - tb(k))));
    end
end

%% means: integral of the CCDF, piece by piece, exactly
meanPWT = dets_mean(v, Qp, tb, alive, 0, sk(end), 0);
meanAWT = dets_mean(v, Qa, tb, alive, theta, sk(end), theta);

info = struct();
info.cdf = 1 - Fc;
info.meanPWT = meanPWT;
info.meanAWT = meanAWT;
info.poa = theta * meanAWT;
info.s = s;
end

function [Qp, Qa] = dets_generator(qbar, rbar, s, mu, theta)
% Transient generator over the states (q, r), q = 0..qbar, r = 0..rbar,
% index r*(qbar+1) + q + 1. Level r = 0 moves down in q at rate s*mu + q*theta
% and is absorbed from q = 0. A level r > 0 (servers due to leave under EH)
% drops to r - 1 at rate (s + r)*mu and moves down in q by abandonment only.
nq1 = qbar + 1;
n = nq1 * (rbar + 1);
I = zeros(2 * n, 1); J = I; V = I; D = zeros(n, 1);
m = 0;
for r = 0:rbar
    for q = 0:qbar
        i = r * nq1 + q + 1;
        if r == 0
            out = s * mu + q * theta;
            if q > 0
                m = m + 1; I(m) = i; J(m) = i - 1; V(m) = out;
            end
        else
            out = (s + r) * mu + q * theta;
            m = m + 1; I(m) = i; J(m) = i - nq1; V(m) = (s + r) * mu;
            if q > 0
                m = m + 1; I(m) = i; J(m) = i - 1; V(m) = q * theta;
            end
        end
        D(i) = -out;
    end
end
Qp = full(sparse(I(1:m), J(1:m), V(1:m), n, n)) + diag(D);
Qa = Qp - theta * eye(n);
end

function [vnew, qn, rn] = dets_jump(v, qbar, rbar, add, rem, policy)
% Apply the staffing change at t_k to the row vector V over (q, r).
net = add - rem;
nq1 = qbar + 1;
switch policy
    case 'pe'
        qn = qbar - net; rn = 0;
    case 'ec'
        qn = qbar - add; rn = 0;
    case 'eh'
        if net >= 0
            qn = qbar - max(net - rbar, 0);
            rn = max(rbar - net, 0);
        else
            qn = qbar; rn = rbar - net;
        end
end
if qn < 0
    vnew = zeros(1, 0);
    return
end
vnew = zeros(1, (qn + 1) * (rn + 1));
for r = 0:rbar
    for q = 0:qbar
        w = v(r * nq1 + q + 1);
        if w == 0, continue; end
        switch policy
            case 'pe'
                q2 = q - net; r2 = 0;
            case 'ec'
                q2 = q - add; r2 = 0;
            case 'eh'
                if net >= 0
                    q2 = q - max(net - r, 0); r2 = max(r - net, 0);
                else
                    q2 = q; r2 = r - net;
                end
        end
        if q2 >= 0                          % q2 < 0: the customer entered service
            j = r2 * (qn + 1) + q2 + 1;
            vnew(j) = vnew(j) + w;
        end
    end
end
end

function m = dets_mean(v, Qs, tb, alive, theta, sK, kill)
% Integral over [0, inf) of v_k exp(Q_k (x - t_k)) e exp(-theta t_k) on each
% piece. A finite piece uses the block exponential [Q e; 0 0], the last one
% (-Q)^{-1} e. The last chain has no way out, and the mean is infinite, when
% it has no server and no killing: a customer at the head of the queue then
% waits forever (an abandonment only moves the ones ahead of it).
K = numel(tb) - 1;
m = 0;
for k = 1:(K + 1)
    if ~alive(k), break; end
    Q = Qs{k};
    n = size(Q, 1);
    w = exp(-theta * tb(k)) * v{k};
    if ~any(w), continue; end
    if k <= K
        d = tb(k + 1) - tb(k);
        E = expm([Q, ones(n, 1); zeros(1, n + 1)] * d);
        m = m + w * E(1:n, n + 1);
    elseif sK == 0 && kill == 0
        m = Inf;
    else
        m = m + w * ((-Q) \ ones(n, 1));
    end
end
end
