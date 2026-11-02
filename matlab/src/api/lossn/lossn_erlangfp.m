%{ @file lossn_erlangfp.m
 %  @brief Erlang fixed point approximation for loss networks
 %
 %  @author LINE Development Team
%}

%{
 % @brief Computes performance metrics for loss networks using Erlang FP
 %
 % @details
 % Uses the Erlang fixed point (reduced-load) approximation to compute
 % performance metrics for loss networks. Calls on route r arrive according
 % to Poisson rate nu_r with unit mean service times. Link capacity
 % requirements are: sum_r A(j,r) n(j,r) <= C(j) for all links j. Each link
 % is solved in isolation by the Kaufman-Roberts recursion on the loads
 % thinned by the other links, so a route asking for A(j,r) > 1 units is
 % blocked when fewer than A(j,r) units are free; with unit requirements
 % this is Kelly's Erlang fixed point.
 %
 % @par Syntax:
 % @code
 % [QLen, Loss, E, niter] = lossn_erlangfp(nu, A, C)
 % @endcode
 %
 % @par Parameters:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>nu<td>Arrival rate of route (class) r (1xR vector)
 % <tr><td>A<td>Capacity requirement of link j for route r (JxR matrix)
 % <tr><td>C<td>Available capacity of link j (Jx1 vector)
 % </table>
 %
 % @par Returns:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>QLen<td>Mean queue-length for route r
 % <tr><td>Loss<td>Loss probability for route r
 % <tr><td>E<td>Blocking probability of route r on link j (JxR matrix)
 % <tr><td>niter<td>Number of iterations required for convergence
 % </table>
%}
function [QLen,Loss,E,niter] = lossn_erlangfp(nu,A,C)
% [QLen,Loss,E,niter] = LOSSN_ERLANGFP(nu,A,C)
% Erlang fixed point (reduced-load) approximation for loss networks
%
% Calls (i.e., jobs) on route (i.e., class) r arrive according to Poisson
% rate nu_r, r=1..R. Call service times on route r have unit mean.
%
% Link capacity requirements are:
%                        \sum_r A(j,r) n(j,r) <= C(j)
% for all links j=1..J, where n(j,r) counts the calls on route r on link j.
%
% Link j sees route r offered at nu_r thinned by the blocking of r on every
% OTHER link, and its occupancy distribution is the Kaufman-Roberts one
% (Kaufman 1981, Roberts 1981), so B(j,r) = P(more than C(j)-A(j,r) units
% busy). Unit requirements reduce this to Kelly's Erlang fixed point; the
% earlier form fed the multi-unit load to Erlang B, which counted a call of
% size a as a single unit and ran to the iteration cap 40% low.
%
% INPUT:
% nu  (1xR): arv. rate of route (class) r = 1..R
% A   (J,R): capacity requirement of link j for route r = 1..R
% C   (J,1): available capacity of link j
%
% OUTPUT:
% Q   (1xR): mean queue-length for route r = 1..R calls
% L   (1xR): loss probability for route r = 1..R calls
% E   (JxR): blocking probability of route r on link j
%
% NOTE: nu_r may be replaced by a utilization rho_r=nu_r/mu_r, where mu_r
% is the service rate for route r.

nu = nu(:)';
R = length(nu);
J = length(C);

% A fractional row is the same constraint scaled to integers: multiply row j
% by the least common denominator of A(j,:) and C(j), which leaves the
% admissible set unchanged and gives the recursion whole units to count
Aint = zeros(J,R);
Cint = zeros(J,1);
for j=1:J
    m = 1;
    for x = [A(j,:), C(j)]
        [~, d] = rat(x, 1e-12);
        m = lcm(m, d);
    end
    Aint(j,:) = round(m*A(j,:));
    Cint(j) = floor(m*C(j) + 1e-9);
end

fpopts = struct('iter_max', 10000, 'iter_tol', 1e-10);
fpopts.config.da_norm = @(d) max(abs(d(:)));
fpopts.config.da_nanstop = true;
[E, niter] = da_fpi(@rl_sweep, zeros(J,R), fpopts);

    function [Bnew, Bref] = rl_sweep(B, ~)
        Bnew = B;
        for j=1:J
            rho = nu;
            for r=1:R
                for i=1:J
                    if i ~= j && Aint(i,r) > 0
                        rho(r) = rho(r) * (1 - B(i,r));
                    end
                end
            end
            Bnew(j,:) = kaufman_roberts_blocking(rho, Aint(j,:), Cint(j));
        end
        Bref = B;
    end

QLen = nu .* prod(1 - E, 1);
Loss = 1 - prod(1 - E, 1);   % blocking probability = 1 - carried/offered
end

function b = kaufman_roberts_blocking(rho, a, c)
% Per-route blocking on one link of capacity c, routes asking a(r) units at
% offered load rho(r): n q(n) = sum_r a(r) rho(r) q(n-a(r))
R = length(rho);
q = zeros(1, c+1);
q(1) = 1;
for n = 1:c
    s = 0;
    for r = 1:R
        if a(r) > 0 && n - a(r) >= 0
            s = s + a(r) * rho(r) * q(n - a(r) + 1);
        end
    end
    q(n+1) = s / n;
    if q(n+1) > 1e250
        q = q / q(n+1);  % rescale; only the normalized distribution is used
    end
end
q = q / sum(q);
b = zeros(1, R);
for r = 1:R
    if a(r) > 0
        b(r) = sum(q(max(1, c - a(r) + 2):end));
    end
end
end
