function [W, EX, EX2] = polling_qsys_table(arvMAPs,svcMAPs,switchMAPs,table,discipline)
% [W, EX, EX2] = polling_qsys_table(arvMAPs,svcMAPs,switchMAPs,table,discipline)
%
% Exact mean waiting time of a polling system with open Poisson arrivals and
% a general POLLING TABLE (Haverkort section 9.1.2): the server visits the
% queues in the order table(1), table(2), ..., table(M), table(1), ..., every
% queue appearing at least once and possibly several times. All queues are
% served exhaustively or all gated.
%
% table       row of queue indices, e.g. [1 2 1 3].
% discipline  'exhaustive' or 'gated' (or a PollingType id).
% switchMAPs  one entry PER TABLE POSITION: the switchover of the leg from
%             position m to position m+1 (the last one closing the cycle).
%
% Method (buffer occupancy, Eisenberg 1972): the first and second moments of
% the queue lengths at the polling instants obey an affine recursion over the
% table positions. At the polling instant of position m (queue q) the visit
% lasts the sum of X_q independent periods Y (a busy period of queue q under
% exhaustive service, a service time under gated), the other queues receive
% Poisson arrivals during it, and the switchover that follows adds Poisson
% arrivals at every queue. Composing the M steps gives a linear system of
% dimension n+n^2 whose solution is the cycle-stationary moment vector; it is
% then propagated to every position. The waiting time follows from the
% intervisit (exhaustive) or cycle (gated) moments E[I^2] = E[X(X-1)]/lambda^2
% pooled over the visits of the queue, by length biasing:
%
%   exhaustive  W_i = lambda_i b2_i/(2(1-rho_i)) + sum_m E[X_i(X_i-1)]_m / (2 lambda_i sum_m E[X_i]_m)
%   gated       W_i = (1+rho_i) sum_m E[X_i(X_i-1)]_m / (2 lambda_i sum_m E[X_i]_m)
%
% the sums running over the positions m of queue i. For table = 1:n this is
% the classical cyclic system (Takagi 1988, eqs. 15 and 21).
%
% EX(m,:) and EX2{m} return E[X] and E[X X'] at the polling instant of
% position m.
%
% Each entry of arvMAPs, svcMAPs and switchMAPs may also be a numeric moment
% vector instead of a MAP: lambda_i, [E[S_i] E[S_i^2]] and [E[R_i] Var[R_i]]
% respectively (see private/polling_moments.m). Arrivals must be Poisson
% (a MAP is reduced to its rate).
%
% Example:
% W=polling_qsys_table({0.2,0.1,0.1},{[1 2],[1 2],[1 2]},{[0.1 0.01],[0.1 0.01],[0.1 0.01],[0.1 0.01]},[1 2 1 3],'exhaustive')

n = length(arvMAPs);
table = table(:)';
M = numel(table);
if numel(switchMAPs) ~= M
    line_error('LINE:input:Argument', mfilename, 'polling_qsys_table needs one switchover per table position (%d).', M);
end
if any(table < 1) || any(table > n) || any(table ~= round(table)) || any(~ismember(1:n, table))
    line_error('LINE:input:Argument', mfilename, 'The polling table must list every queue 1..%d at least once.', n);
end
if ischar(discipline) || isstring(discipline)
    switch lower(char(discipline))
        case 'exhaustive'
            gated = false;
        case 'gated'
            gated = true;
        otherwise
            line_error('LINE:input:Argument', mfilename, 'The discipline must be ''exhaustive'' or ''gated''.');
    end
else
    switch PollingType.toId(discipline)
        case PollingType.EXHAUSTIVE
            gated = false;
        case PollingType.GATED
            gated = true;
        otherwise
            line_error('LINE:unsupported:SchedStrategy_POLLING', mfilename, 'polling_qsys_table is exact for exhaustive or gated service only.');
    end
end
% polling_moments reads one switchover per queue: reduce the per-position
% legs separately
[lambda,b,b2] = polling_moments(arvMAPs,svcMAPs,repmat({[0 0]},1,n));
s1 = zeros(1,M); s2 = zeros(1,M);
for m=1:M
    [~,~,~,s1(m),sv] = polling_moments(arvMAPs(1),svcMAPs(1),switchMAPs(m));
    s2(m) = sv + s1(m)^2;
end
if any(lambda <= 0)
    line_error('LINE:input:Argument', mfilename, 'polling_qsys_table needs a positive arrival rate at every queue.');
end
rho1 = lambda.*b;
if sum(rho1) >= 1
    line_error('LINE:numerical:Instability', mfilename, 'The polling system is unstable: rho >= 1.');
end
if all(s1 == 0)
    line_error('LINE:input:Argument', mfilename, 'polling_qsys_table needs a positive total switchover time per cycle.');
end
% visit period moments per queue
y1 = zeros(1,n); y2 = zeros(1,n);
for q=1:n
    if gated
        y1(q) = b(q); y2(q) = b2(q);
    else
        y1(q) = b(q)/(1-rho1(q)); y2(q) = b2(q)/(1-rho1(q))^3;
    end
end

N = n + n^2;
A = cell(1,M); c = cell(1,M);
for m=1:M
    c{m} = step(zeros(N,1), table(m), m);
    A{m} = zeros(N);
    for k=1:N
        e = zeros(N,1); e(k) = 1;
        A{m}(:,k) = step(e, table(m), m) - c{m};
    end
end
% cycle map from position 1 back to position 1
Acyc = eye(N); ccyc = zeros(N,1);
for m=1:M
    ccyc = A{m}*ccyc + c{m};
    Acyc = A{m}*Acyc;
end
z = cell(1,M);
z{1} = (eye(N) - Acyc) \ ccyc;
for m=1:M-1
    z{m+1} = A{m}*z{m} + c{m};
end
EX = zeros(M,n);
EX2 = cell(1,M);
for m=1:M
    EX(m,:) = z{m}(1:n)';
    S = reshape(z{m}(n+1:end), n, n);
    EX2{m} = (S + S')/2;
end
W = zeros(1,n);
for i=1:n
    P = find(table == i);
    num = 0; den = 0;
    for m = P
        num = num + EX2{m}(i,i) - EX(m,i);
        den = den + EX(m,i);
    end
    resid = num/(2*lambda(i)*den);
    if gated
        W(i) = (1+rho1(i))*resid;
    else
        W(i) = lambda(i)*b2(i)/(2*(1-rho1(i))) + resid;
    end
end

    function zo = step(zi, q, m)
        % visit of queue q at position m followed by the switchover leg m
        mu = zi(1:n);
        S = reshape(zi(n+1:end), n, n);
        lp = lambda(:);
        if ~gated
            lp(q) = 0;
        end
        D = eye(n); D(q,q) = 0;
        EV = y1(q)*mu(q);
        EV2 = mu(q)*(y2(q) - y1(q)^2) + S(q,q)*y1(q)^2;
        mu1 = D*mu + lp*y1(q)*mu(q);
        S1 = D*S*D' + D*S(:,q)*y1(q)*lp' + lp*y1(q)*S(q,:)*D' + (lp*lp')*EV2 + diag(lp)*EV;
        la = lambda(:);
        mu2 = mu1 + la*s1(m);
        S2 = S1 + mu1*la'*s1(m) + la*mu1'*s1(m) + (la*la')*s2(m) + diag(la)*s1(m);
        zo = [mu2; S2(:)];
    end
end
