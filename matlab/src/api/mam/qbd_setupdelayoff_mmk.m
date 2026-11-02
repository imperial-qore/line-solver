%{ @file qbd_setupdelayoff_mmk.m
 %  @brief Multi-server queue with setup and delayed-off servers
 %
 %  @author LINE Development Team
%}

%{
 % @brief Mean number present and throughput of an M/M/k with setup and delayed-off servers
 %
 % @details
 % The M/M/k/setup/delayedoff model of Gandhi, Harchol-Balter and Adan
 % (Performance Evaluation 67(11), 2010), solved exactly as a finite CTMC over
 % its REACHABLE states, under the admission rules of the LDES engine
 % (Solver_ssj_ln.admitWithSetup), which are what a SetupTask means:
 %
 % - an arrival takes an ACTIVE idle server if one exists, else one still
 %   counting down its delay-off (the countdown is cancelled and it pays
 %   nothing), else it queues and wakes ONE off server, if any is off;
 % - a server that completes takes the head of the queue, or starts its
 %   delay-off when the queue is empty, and powers off when that expires;
 % - a setup is never cancelled: a server finishing it takes the head of the
 %   queue, or stays ACTIVE and idle with no countdown when the queue is empty.
 %
 % A state is (queued, busy, active-idle, setup phase counts, delay-off phase
 % counts), the remaining servers being off. Both phases are taken in canonical
 % Coxian form, entered at phase 1 for every SCV; servers in a phase are
 % exchangeable, so an arrival that catches a delay-off server catches one in
 % phase j with probability proportional to the count there, which is exact
 % whenever the delay-off is exponential. With k = 1 the chain is the one
 % qbd_setupdelayoff_closed solves.
 %
 % With N finite the population is closed and ARV is the complementary delay
 % Z, so lambda(n) = (N-n)/Z. With N = Inf ARV is the Poisson rate and the
 % level is truncated where the probability of the top level falls below
 % GlobalConstants.Zero, doubling the truncation until it does; the queue must
 % then be stable, arv < k*mu.
 %
 % @par Syntax:
 % @code
 % [QN, XN] = qbd_setupdelayoff_mmk(k, N, arv, mu, alpharate, alphascv, betarate, betascv)
 % @endcode
 %
 % @par Parameters:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>k<td>Number of servers
 % <tr><td>N<td>Closed population, or Inf for an open queue
 % <tr><td>arv<td>Complementary delay Z when N is finite, arrival rate when it is not
 % <tr><td>mu<td>Service rate of one server
 % <tr><td>alpharate<td>Rate of the setup phase
 % <tr><td>alphascv<td>Squared coefficient of variation of the setup phase
 % <tr><td>betarate<td>Rate of the delay-off phase
 % <tr><td>betascv<td>Squared coefficient of variation of the delay-off phase
 % </table>
 %
 % @par Returns:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>QN<td>Mean number at the station: queued, waiting for a setup or in service
 % <tr><td>XN<td>Throughput of the station
 % </table>
%}
function [QN, XN] = qbd_setupdelayoff_mmk(k, N, arv, mu, alpharate, alphascv, betarate, betascv)

k = round(k);
if k <= 0 || mu <= 0
    line_error(mfilename, 'qbd_setupdelayoff_mmk needs k >= 1 servers and a positive service rate.');
end
if isfinite(N)
    N = round(N);
    if N <= 0
        QN = 0; XN = 0;
        return
    end
    Z = max(arv, GlobalConstants.FineTol);
    [QN, XN] = setupdelayoff_mmk_solve(k, N, @(n) (N-n)/Z, mu, alpharate, alphascv, betarate, betascv);
    return
end
lam = arv;
if lam <= 0
    QN = 0; XN = 0;
    return
end
if lam >= k*mu
    line_error('LINE:numerical:Instability', mfilename, sprintf('The open queue is unstable, arrival rate %g against capacity %g.', lam, k*mu));
end
nmax = 2*k + 32;
while true
    [QN, XN, ptop] = setupdelayoff_mmk_solve(k, nmax, @(n) lam, mu, alpharate, alphascv, betarate, betascv);
    if ptop < GlobalConstants.Zero
        return
    end
    nmax = 2*nmax;
end
end

function [QN, XN, ptop] = setupdelayoff_mmk_solve(k, nmax, lamfun, mu, alpharate, alphascv, betarate, betascv)
% Stationary (QN, XN, P(n = nmax)) of the chain with arrivals at rate
% LAMFUN(n) while n < NMAX jobs are present.
Ta = coxian_phase(alpharate, alphascv);
na = size(Ta,1);
ta = -sum(Ta,2);
Tb = coxian_phase(betarate, betascv);
nb = size(Tb,1);
tb = -sum(Tb,2);

% state = [q, b, a, s_1..s_na, d_1..d_nb]; off = k - b - a - sum(s) - sum(d).
% A state is keyed by its mixed-radix code, q in base nmax+1 and every server
% count in base k+1.
L = 3 + na + nb;
radix = [nmax+1, (k+1)*ones(1, L-1)];
weight = [1, cumprod(radix(1:end-1))];
code = @(st) st * weight';

init = zeros(1, L);
index = containers.Map('KeyType', 'double', 'ValueType', 'double');
index(code(init)) = 1;
states = init;
nst = 1;
rows = []; cols = []; vals = [];
head = 1;
while head <= nst
    st = states(head,:);
    [nxt, r] = succ(st);
    for t = 1:numel(r)
        c = code(nxt(t,:));
        if isKey(index, c)
            j = index(c);
        else
            nst = nst + 1;
            j = nst;
            index(c) = j;
            if nst > size(states,1)
                states(2*nst,:) = 0;
            end
            states(nst,:) = nxt(t,:);
        end
        rows(end+1) = head; %#ok<AGROW>
        cols(end+1) = j; %#ok<AGROW>
        vals(end+1) = r(t); %#ok<AGROW>
    end
    head = head + 1;
end
states = states(1:nst,:);
Q = sparse(rows, cols, vals, nst, nst);
Q = Q - spdiags(full(sum(Q,2)), 0, nst, nst);
% ones-row normalisation in place of the first balance equation
A = Q';
A(1,:) = 1;
rhs = zeros(nst,1);
rhs(1) = 1;
p = A \ rhs;
p = max(p, 0);
p = p / sum(p);
nvec = states(:,1) + states(:,2);
QN = p' * nvec;
XN = mu * (p' * states(:,2));
ptop = sum(p(nvec == nmax));

    function [nxt, r] = succ(st)
        q = st(1); b = st(2); a = st(3);
        s = st(4:3+na);
        d = st(4+na:end);
        off = k - b - a - sum(s) - sum(d);
        nxt = zeros(0, L);
        r = zeros(0, 1);
        n = q + b;
        if n < nmax
            lam = lamfun(n);
        else
            lam = 0;
        end
        if lam > 0
            if a > 0
                emit(st + unit(2) - unit(3), lam);
            elseif sum(d) > 0
                dt = sum(d);
                for j = 1:nb
                    if d(j) > 0
                        emit(st - unit(3+na+j) + unit(2), lam * d(j) / dt);
                    end
                end
            elseif off > 0
                emit(st + unit(1) + unit(4), lam);
            else
                emit(st + unit(1), lam);
            end
        end
        if b > 0
            if q > 0
                emit(st - unit(1), b * mu);
            else
                emit(st - unit(2) + unit(4+na), b * mu);
            end
        end
        for i = 1:na
            if s(i) > 0
                for i2 = 1:na
                    if i2 ~= i && Ta(i,i2) > 0
                        emit(st - unit(3+i) + unit(3+i2), s(i) * Ta(i,i2));
                    end
                end
                if ta(i) > 0
                    nx = st - unit(3+i);
                    if q > 0
                        nx = nx - unit(1) + unit(2);
                    else
                        nx = nx + unit(3);
                    end
                    emit(nx, s(i) * ta(i));
                end
            end
        end
        for j = 1:nb
            if d(j) > 0
                for j2 = 1:nb
                    if j2 ~= j && Tb(j,j2) > 0
                        emit(st - unit(3+na+j) + unit(3+na+j2), d(j) * Tb(j,j2));
                    end
                end
                if tb(j) > 0
                    emit(st - unit(3+na+j), d(j) * tb(j));
                end
            end
        end

        function emit(x, rate)
            nxt(end+1,:) = x;
            r(end+1,1) = rate;
        end
    end

    function u = unit(i)
        u = zeros(1, L);
        u(i) = 1;
    end
end

function p = coxian_phase(rate, scv)
% P = COXIAN_PHASE(RATE, SCV) - canonical PH sub-generator of a phase given its
% rate, entered at phase 1 for every SCV. Same helper as qbd_setupdelayoff.m.
if scv == 1.0
    proc = Exp(rate).getProcess;
else
    proc = Coxian.fitMeanAndSCV(1/rate, scv).getProcess;
end
p = proc{1};
end
