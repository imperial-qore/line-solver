%{ @file lossn_kr.m
 %  @brief Kaufman-Roberts recursion for the multirate single-link loss system
 %
 %  @author LINE Development Team
%}

%{
 % @brief Exact occupancy distribution and per-class blocking of a stochastic knapsack
 %
 % @details
 % A single link of C bandwidth units is offered K classes of calls. Class k
 % arrives as a Poisson process with offered load rho_k (arrival rate times
 % mean holding time) and holds b_k units for the whole call; a call that
 % finds fewer than b_k free units is lost. The occupancy distribution
 % q(n) = P(n units busy), n = 0..C, satisfies the Kaufman-Roberts recursion
 %
 %      n q(n) = sum_k b_k rho_k q(n - b_k),   q(n) = 0 for n < 0,
 %
 % and a class-k call is blocked when more than C - b_k units are busy,
 %
 %      B_k = sum_{n = C-b_k+1}^{C} q(n).
 %
 % The result is insensitive to the holding-time distributions beyond their
 % means. A class with b_k = 0 is never blocked; a class with b_k > C always is.
 %
 % @par Syntax:
 % @code
 % [q, B, QLen] = lossn_kr(rho, b, C)
 % @endcode
 %
 % @par Parameters:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>rho<td>Offered load of class k (1xK, nonnegative)
 % <tr><td>b<td>Bandwidth units held by a class-k call (1xK, nonnegative integers)
 % <tr><td>C<td>Link capacity in bandwidth units (nonnegative integer)
 % </table>
 %
 % @par Returns:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>q<td>Occupancy distribution, q(n+1) = P(n units busy), n = 0..C (1x(C+1))
 % <tr><td>B<td>Blocking probability of class k (1xK)
 % <tr><td>QLen<td>Mean number of class-k calls in progress, rho_k (1 - B_k) (1xK)
 % </table>
 %
 % @par Reference:
 % J. S. Kaufman, "Blocking in a Shared Resource Environment", IEEE Trans.
 % Commun. 29(10), 1981. J. W. Roberts, "A Service System with Heterogeneous
 % User Requirements", 1981. K. W. Ross, "Multiservice Loss Models for
 % Broadband Telecommunication Networks", Springer, 1995, Sec. 2.2.
%}
function [q, B, QLen] = lossn_kr(rho, b, C)
rho = rho(:)';
b = b(:)';
K = numel(rho);
if numel(b) ~= K
    line_error(mfilename, sprintf('b has %d entries but rho has %d.', numel(b), K));
end
if any(rho < 0)
    line_error(mfilename, 'rho must be nonnegative.');
end
if any(b < 0) || any(abs(b - round(b)) > 1e-9)
    line_error(mfilename, 'b must contain nonnegative integers.');
end
if ~isscalar(C) || C < 0 || abs(C - round(C)) > 1e-9
    line_error(mfilename, 'C must be a nonnegative integer.');
end
b = round(b);
C = round(C);

q = zeros(1, C + 1);
q(1) = 1;
for n = 1:C
    s = 0;
    for k = 1:K
        if b(k) > 0 && n - b(k) >= 0
            s = s + b(k) * rho(k) * q(n - b(k) + 1);
        end
    end
    q(n + 1) = s / n;
    if q(n + 1) > 1e250
        q = q / q(n + 1);   % rescale; only the normalized distribution is used
    end
end
q = q / sum(q);

B = zeros(1, K);
for k = 1:K
    if b(k) > 0
        B(k) = min(1, sum(q(max(1, C - b(k) + 2):end)));
    end
end
QLen = rho .* (1 - B);
end
