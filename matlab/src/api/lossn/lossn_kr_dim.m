%{ @file lossn_kr_dim.m
 %  @brief Smallest link capacity meeting per-class blocking targets
 %
 %  @author LINE Development Team
%}

%{
 % @brief Dimensions a multirate link by the Kaufman-Roberts recursion
 %
 % @details
 % Returns the smallest integer capacity C such that every class of the
 % stochastic knapsack (see lossn_kr) has blocking B_k(C) no
 % larger than its target. The unnormalized Kaufman-Roberts terms
 %
 %      n q(n) = sum_k b_k rho_k q(n - b_k),   q(0) = 1,
 %
 % do not depend on C, so the search extends a single recursion one unit at
 % a time and evaluates B_k(C) = sum_{n>C-b_k} q(n) / sum_{n<=C} q(n) at each
 % step, at a total cost of O(C K). The search scans every C upwards rather
 % than bisecting because the blocking of a wide class need not decrease
 % monotonically in C (Ross 1995, Sec. 2.6).
 %
 % @par Syntax:
 % @code
 % [C, B] = lossn_kr_dim(rho, b, Btarget)
 % @endcode
 %
 % @par Parameters:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>rho<td>Offered load of class k (1xK, nonnegative)
 % <tr><td>b<td>Bandwidth units held by a class-k call (1xK, nonnegative integers)
 % <tr><td>Btarget<td>Blocking target, scalar or 1xK, each in (0,1]
 % </table>
 %
 % @par Returns:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>C<td>Smallest capacity with B_k(C) <= Btarget_k for all k
 % <tr><td>B<td>Blocking probabilities at that capacity (1xK)
 % </table>
%}
function [C, B] = lossn_kr_dim(rho, b, Btarget)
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
b = round(b);
if isscalar(Btarget)
    Btarget = Btarget * ones(1, K);
end
Btarget = Btarget(:)';
if numel(Btarget) ~= K
    line_error(mfilename, sprintf('Btarget has %d entries but rho has %d.', numel(Btarget), K));
end
if any(Btarget <= 0) || any(Btarget > 1)
    line_error(mfilename, 'Btarget must lie in (0,1].');
end

Cmax = 1e8;   % far beyond any knapsack the recursion can be asked to size
q = zeros(1, 1024);
q(1) = 1;
total = 1;
C = 0;
while true
    B = zeros(1, K);
    for k = 1:K
        if b(k) > 0
            B(k) = min(1, sum(q(max(1, C - b(k) + 2):C + 1)) / total);
        end
    end
    if all(B <= Btarget)
        return
    end
    if C >= Cmax
        line_error(mfilename, sprintf('No capacity up to %d meets the blocking targets.', Cmax));
    end
    C = C + 1;
    if C + 1 > numel(q)
        q(2 * numel(q)) = 0;
    end
    s = 0;
    for k = 1:K
        if b(k) > 0 && C - b(k) >= 0
            s = s + b(k) * rho(k) * q(C - b(k) + 1);
        end
    end
    q(C + 1) = s / C;
    total = total + q(C + 1);
    if q(C + 1) > 1e250
        scale = q(C + 1);
        q(1:C + 1) = q(1:C + 1) / scale;   % only ratios of the terms are used
        total = total / scale;
    end
end
end
