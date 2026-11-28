%{ @file lossn_kr_asy.m
 %  @brief Critical-loading asymptotic blocking of the stochastic knapsack
 %
 %  @author LINE Development Team
%}

%{
 % @brief Normal approximation of multirate single-link blocking for large C
 %
 % @details
 % In the critically loaded regime, where C and the offered loads grow
 % together with sum_k b_k rho_k / C -> 1, the normalized occupancy of a
 % stochastic knapsack converges to a truncated multivariate normal law
 % (Kelly 1991; Ross 1995, Theorem 2.8) and blocking is asymptotically
 % proportional to the call size (Ross 1995, Corollary 2.7). For a knapsack
 % of fixed capacity C the resulting approximation is
 %
 %      alpha   = (C - sum_k b_k rho_k) / sqrt(C),
 %      sigma^2 = sum_k b_k^2 rho_k / C,
 %      delta   = phi(alpha/sigma) / (sigma Phi(alpha/sigma)),
 %      B_k     = b_k delta / sqrt(C),
 %
 % with phi and Phi the standard normal density and distribution function.
 % B_k is capped at 1. The approximation is accurate when |alpha| is small
 % (roughly below 1); far from critical loading use lossn_kr for
 % the exact values, or lossn_asy for the fluid (Kelly) limit.
 %
 % @par Syntax:
 % @code
 % [B, alpha, sigma, delta] = lossn_kr_asy(rho, b, C)
 % @endcode
 %
 % @par Parameters:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>rho<td>Offered load of class k (1xK, nonnegative)
 % <tr><td>b<td>Bandwidth units held by a class-k call (1xK, nonnegative)
 % <tr><td>C<td>Link capacity (positive)
 % </table>
 %
 % @par Returns:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>B<td>Approximate blocking probability of class k (1xK)
 % <tr><td>alpha<td>Normalized spare capacity (C - sum b rho)/sqrt(C)
 % <tr><td>sigma<td>Normalized occupancy standard deviation
 % <tr><td>delta<td>Blocking per unit of call size, times sqrt(C)
 % </table>
 %
 % @par Reference:
 % K. W. Ross, "Multiservice Loss Models for Broadband Telecommunication
 % Networks", Springer, 1995, Sec. 2.7. M. I. Reiman, "A critically loaded
 % multirate link with trunk reservation", Queueing Systems 9, 1991.
%}
function [B, alpha, sigma, delta] = lossn_kr_asy(rho, b, C)
rho = rho(:)';
b = b(:)';
K = numel(rho);
if numel(b) ~= K
    line_error(mfilename, sprintf('b has %d entries but rho has %d.', numel(b), K));
end
if any(rho < 0) || any(b < 0)
    line_error(mfilename, 'rho and b must be nonnegative.');
end
if ~isscalar(C) || C <= 0
    line_error(mfilename, 'C must be a positive scalar.');
end

alpha = (C - sum(b .* rho)) / sqrt(C);
sigma = sqrt(sum(b.^2 .* rho) / C);
if sigma == 0
    % no class asks for any bandwidth: nothing is ever blocked
    delta = 0;
    B = zeros(1, K);
    return
end
delta = normal_hazard(alpha / sigma) / sigma;
B = min(1, b * delta / sqrt(C));
end

function h = normal_hazard(x)
% phi(x)/Phi(x). For x far in the lower tail both factors underflow, so the
% ratio is taken from the asymptotic Mills-ratio series instead.
if x >= -35
    h = exp(-x^2/2) / sqrt(2*pi) / (0.5 * erfc(-x / sqrt(2)));
else
    h = -x / (1 - 1/x^2 + 3/x^4 - 15/x^6);
end
end
