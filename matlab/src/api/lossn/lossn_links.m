%{ @file lossn_links.m
 %  @brief Per-link blocking and occupancy of a loss network
 %
 %  @author LINE Development Team
%}

%{
 % @brief Link-level performance measures of a product-form loss network
 %
 % @details
 % For a loss network with offered loads nu, requirement matrix A and
 % capacities C (A n <= C), returns for every link j and route r the
 % probability E(j,r) that link j alone lacks the A(j,r) free units a
 % route-r call needs, the mean occupancy of each link, and the route
 % losses. With the exact methods the link blocking is
 %
 %      E(j,r) = 1 - G(C - A(j,r) e_j) / G(C),
 %
 % where G is the product-form normalization constant and e_j the j-th unit
 % vector, computed from one extra constant per distinct (j, A(j,r)) pair.
 % A route-r call is lost when ANY of its links blocks, so Loss_r is at
 % least max_j E(j,r). The mean occupancy of link j is sum_r A(j,r) QLen_r.
 %
 % Supported methods:
 %   'exact'    (or 'manjunath', 'ms') Manjunath-style exact recursion
 %   'rec'      recursive decision diagram (Kirby-Wang style) normalization
 %   'erlangfp' Erlang fixed point; E is the per-link Kaufman-Roberts
 %              blocking on the reduced loads
 %   'asy'      Kelly limit; E(j,r) = 1 - (1-a_j)^A(j,r)
 %   'mci'      Monte Carlo summation; E from the same samples as Loss
 %
 % @par Syntax:
 % @code
 % [E, Occ, Loss, QLen] = lossn_links(nu, A, C)
 % [E, Occ, Loss, QLen] = lossn_links(nu, A, C, method)
 % [E, Occ, Loss, QLen] = lossn_links(nu, A, C, method, options)
 % @endcode
 %
 % @par Parameters:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>nu<td>Offered load of route r (1xR)
 % <tr><td>A<td>Capacity requirement of link j for route r (JxR)
 % <tr><td>C<td>Capacity of link j (Jx1)
 % <tr><td>method<td>'exact' (default), 'rec', 'erlangfp', 'asy' or 'mci'
 % <tr><td>options<td>lossn_mci options (samples, seed, alpha, gamma), used by 'mci'
 % </table>
 %
 % @par Returns:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>E<td>Blocking probability of route r on link j (JxR; 0 where A(j,r)=0)
 % <tr><td>Occ<td>Mean number of busy units on link j (Jx1)
 % <tr><td>Loss<td>Loss probability of route r (1xR)
 % <tr><td>QLen<td>Mean number of route-r calls in progress (1xR)
 % </table>
%}
function [E, Occ, Loss, QLen] = lossn_links(nu, A, C, method, options)
if nargin < 4 || isempty(method)
    method = 'exact';
end
if nargin < 5 || isempty(options)
    options = struct();
end
nu = nu(:)';
C = C(:);
R = numel(nu);
J = numel(C);
if size(A, 1) ~= J || size(A, 2) ~= R
    line_error(mfilename, sprintf('A must be %dx%d (J x R).', J, R));
end

switch lower(method)
    case {'exact', 'manjunath', 'ms', 'rec'}
        if strcmpi(method, 'rec')
            solve = @lossn_rec;
        else
            solve = @lossn_manjunath;
        end
        [QLen, Loss, lG] = solve(nu, A, C);
        E = zeros(J, R);
        for j = 1:J
            for a = unique(A(j, A(j, :) > 0))
                cols = A(j, :) == a;
                if C(j) - a < 0
                    E(j, cols) = 1;
                else
                    Cs = C;
                    Cs(j) = C(j) - a;
                    [~, ~, lGs] = solve(nu, A, Cs);
                    E(j, cols) = min(1, max(0, -expm1(lGs - lG)));
                end
            end
        end
    case 'erlangfp'
        [QLen, Loss, E] = lossn_erlangfp(nu, A, C);
    case 'asy'
        [QLen, Loss, alink] = lossn_asy(nu, A, C);
        E = zeros(J, R);
        for j = 1:J
            for r = 1:R
                if A(j, r) > 0
                    if alink(j) >= 1
                        E(j, r) = 1;
                    else
                        E(j, r) = -expm1(A(j, r) * log1p(-alink(j)));
                    end
                end
            end
        end
    case 'mci'
        [QLen, Loss, ~, ci] = lossn_mci(nu, A, C, options);
        E = ci.linkLossPoint;
    otherwise
        line_error(mfilename, sprintf(['Unknown method ''%s''; use exact, rec, ' ...
            'erlangfp, asy or mci.'], method));
end
Occ = A * QLen(:);
end
