%{ @file lossn_asy.m
 %  @brief Large-capacity (Kelly limit) approximation of loss networks
 %
 %  @author LINE Development Team
%}

%{
 % @brief Computes the fluid limit of a loss network by convex duality
 %
 % @details
 % Scales offered loads nu and capacities C together, nu -> N nu and
 % C -> N C, and returns the limit of the class loss probabilities as N
 % grows (Kelly 1986; Ross 1995, Theorem 5.13). In this limit link j blocks
 % independently with probability a_j, and the a_j solve the complementary
 % slackness conditions
 %
 %   sum_k A(j,k) nu_k prod_i (1-a_i)^A(i,k) = C_j  if a_j > 0,
 %                                           <= C_j  if a_j = 0,
 %
 % the route loss being 1 - prod_j (1-a_j)^A(j,k). With y_j = -log(1-a_j)
 % these are the optimality conditions of the strictly convex problem
 %
 %   minimize  sum_k nu_k exp(-sum_j A(j,k) y_j) + sum_j C_j y_j,  y >= 0,
 %
 % solved here by cyclic coordinate descent, each coordinate by Newton's
 % method on a concave increasing function. The result needs no summation
 % over states and costs O(J R) per sweep, so it scales to any capacity; it
 % reports zero loss on links that are underloaded at the fluid scale, so it
 % is accurate in heavy (overloaded) traffic and for large C. A and C need
 % not be integral.
 %
 % @par Syntax:
 % @code
 % [QLen, Loss, a, niter] = lossn_asy(nu, A, C)
 % @endcode
 %
 % @par Parameters:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>nu<td>Offered load of route (class) r (1xR)
 % <tr><td>A<td>Capacity requirement of link j for route r (JxR, nonnegative)
 % <tr><td>C<td>Capacity of link j (Jx1, nonnegative)
 % </table>
 %
 % @par Returns:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>QLen<td>Mean number of route-r calls in progress, nu_r (1-Loss_r) (1xR)
 % <tr><td>Loss<td>Limiting loss probability of route r (1xR)
 % <tr><td>a<td>Limiting blocking probability of link j (Jx1)
 % <tr><td>niter<td>Number of coordinate-descent sweeps
 % </table>
 %
 % @par Reference:
 % F. P. Kelly, "Blocking probabilities in large circuit-switched networks",
 % Adv. Appl. Probab. 18, 1986. F. P. Kelly, "Loss Networks", Ann. Appl.
 % Probab. 1(3), 1991. K. W. Ross, "Multiservice Loss Models for Broadband
 % Telecommunication Networks", Springer, 1995, Sec. 5.8.
%}
function [QLen, Loss, a, niter] = lossn_asy(nu, A, C)
nu = nu(:)';
C = C(:);
R = numel(nu);
J = numel(C);
if size(A, 1) ~= J || size(A, 2) ~= R
    line_error(mfilename, sprintf('A must be %dx%d (J x R).', J, R));
end
if any(nu < 0) || any(A(:) < 0) || any(C < 0)
    line_error(mfilename, 'nu, A and C must be nonnegative.');
end

tol = 1e-12;
maxsweeps = 10000;

% A link of zero capacity blocks every route through it with certainty;
% those routes carry nothing and drop out of the optimization
a = zeros(J, 1);
dead = (C <= 0) & any(A > 0, 2);
a(dead) = 1;
lost = any(A(dead, :) > 0, 1);
live = find(~dead);
nul = nu;
nul(lost) = 0;

y = zeros(J, 1);
s = zeros(1, R);             % s_k = sum_j A(j,k) y_j over live links
niter = 0;
for sweep = 1:maxsweeps
    niter = sweep;
    change = 0;
    for j = live(:)'
        users = find(A(j, :) > 0 & nul > 0);
        if isempty(users)
            continue
        end
        Aj = A(j, users);
        rest = s(users) - Aj * y(j);        % contribution of the other links
        base = nul(users) .* exp(-rest);
        % g(t) = C_j - sum_k A_jk base_k exp(-A_jk t) is concave increasing
        if C(j) - sum(Aj .* base) >= 0
            t = 0;
        else
            t = y(j);
            if C(j) - sum(Aj .* base .* exp(-Aj * t)) > 0
                t = 0;              % restart left of the root
            end
            for it = 1:100
                e = base .* exp(-Aj * t);
                g = C(j) - sum(Aj .* e);
                dg = sum(Aj.^2 .* e);
                step = -g / dg;
                t = t + step;
                if abs(step) <= 1e-14 * max(1, t)
                    break
                end
            end
        end
        anew = -expm1(-t);
        change = max(change, abs(anew + expm1(-y(j))));
        s(users) = rest + Aj * t;
        y(j) = t;
    end
    if change <= tol
        break
    end
end
a(live) = -expm1(-y(live));

Loss = zeros(1, R);
for k = 1:R
    if lost(k)
        Loss(k) = 1;
    else
        Loss(k) = -expm1(-A(live, k)' * y(live));
    end
end
QLen = nu .* (1 - Loss);
end
