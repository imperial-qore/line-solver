%{ @file lossn_revsens.m
 %  @brief Revenue sensitivities and implied costs of a loss network
 %
 %  @author LINE Development Team
%}

%{
 % @brief Derivative of the long-run revenue rate with respect to offered loads
 %
 % @details
 % A loss network with offered loads nu (unit mean holding times),
 % requirement matrix A and capacities C earns w_k per unit time for each
 % route-k call in progress, so its revenue rate is W = sum_k w_k QLen_k.
 % This function returns the sensitivity dW/dnu_k and the implied costs: the
 % expected revenue lost over the lifetime of an admitted route-k call
 % through the extra blocking it causes to later calls. They satisfy
 % (Ross 1995, Theorem 5.11)
 %
 %      dW/dnu_k = (1 - B_k) (w_k - c_k),   c_k = W(C) - W(C - A e_k),
 %
 % so admitting a route-k call raises revenue only if w_k exceeds c_k.
 % The link implied cost (shadow price) of route k on link j is
 % W(C) - W(C - A(j,k) e_j), the revenue lost when link j alone loses the
 % units of one route-k call.
 %
 % Supported methods:
 %   'exact' (or 'manjunath', 'ms'), 'rec'
 %            Theorem 5.11 with exact normalization constants
 %   'erlangfp'
 %            reduced-load approximation of the implied costs: the link
 %            costs c(j,k) solve Ross (1995) eq. 5.21,
 %              c(j,k) = sum_l D(j,l,k) eta(j,l) [w_l - sum_{i~=j} c(i,l)],
 %            with eta the Erlang fixed point reduced loads and D the change
 %            of the Kaufman-Roberts blocking of route l on link j when its
 %            capacity drops by A(j,k); then
 %              dW/dnu_k = prod_j (1 - E(j,k)) (w_k - sum_j c(j,k))
 %   'mci'    Monte Carlo summation: dW/dnu_l = Cov(X_l, r(X))/nu_l from the
 %            importance samples, with delta-method confidence intervals
 %
 % @par Syntax:
 % @code
 % [dW, c, W, clink, ci] = lossn_revsens(nu, A, C, w)
 % [dW, c, W, clink, ci] = lossn_revsens(nu, A, C, w, method)
 % [dW, c, W, clink, ci] = lossn_revsens(nu, A, C, w, method, options)
 % @endcode
 %
 % @par Parameters:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>nu<td>Offered load of route k (1xR)
 % <tr><td>A<td>Capacity requirement of link j for route k (JxR)
 % <tr><td>C<td>Capacity of link j (Jx1)
 % <tr><td>w<td>Revenue per unit time of a route-k call in progress (1xR)
 % <tr><td>method<td>'exact' (default), 'rec', 'erlangfp' or 'mci'
 % <tr><td>options<td>lossn_mci options (samples, seed, alpha, gamma), used by 'mci'
 % </table>
 %
 % @par Returns:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>dW<td>Revenue sensitivity dW/dnu_k (1xR)
 % <tr><td>c<td>Route implied cost c_k (1xR; NaN if a route-k call never fits)
 % <tr><td>W<td>Revenue rate sum_k w_k QLen_k
 % <tr><td>clink<td>Link implied cost of route k on link j (JxR; 0 where A(j,k)=0)
 % <tr><td>ci<td>'mci' only: struct with .revsens (1xR), .revsensCI (Rx2) and
 %              .level; empty for the other methods
 % </table>
 %
 % @par Reference:
 % K. W. Ross, "Multiservice Loss Models for Broadband Telecommunication
 % Networks", Springer, 1995, Sec. 5.7 and 6.3. F. P. Kelly, "Routing in
 % circuit-switched networks: optimization, shadow prices and
 % decentralization", Adv. Appl. Probab. 20, 1988.
%}
function [dW, c, W, clink, ci] = lossn_revsens(nu, A, C, w, method, options)
if nargin < 5 || isempty(method)
    method = 'exact';
end
if nargin < 6 || isempty(options)
    options = struct();
end
nu = nu(:)';
w = w(:)';
C = C(:);
R = numel(nu);
J = numel(C);
if size(A, 1) ~= J || size(A, 2) ~= R
    line_error(mfilename, sprintf('A must be %dx%d (J x R).', J, R));
end
if numel(w) ~= R
    line_error(mfilename, sprintf('w must have %d entries.', R));
end
ci = [];

switch lower(method)
    case {'exact', 'manjunath', 'ms', 'rec'}
        if strcmpi(method, 'rec')
            solve = @lossn_rec;
        else
            solve = @lossn_manjunath;
        end
        [QLen, Loss] = solve(nu, A, C);
        W = w * QLen(:);
        c = NaN(1, R);
        dW = zeros(1, R);
        for k = 1:R
            Ck = C - A(:, k);
            if any(Ck < 0)
                continue            % never admitted: B_k = 1 and dW_k = 0
            end
            if all(A(:, k) == 0)
                c(k) = 0;
            else
                Qk = solve(nu, A, Ck);
                c(k) = W - w * Qk(:);
            end
            dW(k) = (1 - Loss(k)) * (w(k) - c(k));
        end
        clink = zeros(J, R);
        for j = 1:J
            for a = unique(A(j, A(j, :) > 0))
                cols = A(j, :) == a;
                if C(j) - a < 0
                    clink(j, cols) = NaN;
                else
                    Cs = C;
                    Cs(j) = C(j) - a;
                    Qs = solve(nu, A, Cs);
                    clink(j, cols) = W - w * Qs(:);
                end
            end
        end
    case 'erlangfp'
        [dW, c, W, clink] = revsens_erlangfp(nu, A, C, w);
    case 'mci'
        options.revenue = w;
        [~, ~, ~, cim] = lossn_mci(nu, A, C, options);
        W = cim.revenue;
        dW = cim.revsens;
        c = cim.impliedCost;
        clink = cim.linkImpliedCost;
        ci = struct('revsens', cim.revsens, 'revsensCI', cim.revsensCI, 'level', cim.level);
    otherwise
        line_error(mfilename, sprintf(['Unknown method ''%s''; use exact, rec, ' ...
            'erlangfp or mci.'], method));
end
end

function [dW, c, W, clink] = revsens_erlangfp(nu, A, C, w)
R = numel(nu);
J = numel(C);
% Same integral rescaling of each link as lossn_erlangfp, so that the
% Kaufman-Roberts recursion counts whole units
Aint = zeros(J, R);
Cint = zeros(J, 1);
for j = 1:J
    m = 1;
    for x = [A(j,:), C(j)]
        [~, d] = rat(x, 1e-12);
        m = lcm(m, d);
    end
    Aint(j,:) = round(m * A(j,:));
    Cint(j) = floor(m * C(j) + 1e-9);
end
[QLen, ~, E] = lossn_erlangfp(nu, A, C);
W = w * QLen(:);

% Reduced load of route l on link j: thinned by every other link it uses
eta = zeros(J, R);
for j = 1:J
    for l = 1:R
        if Aint(j, l) > 0
            t = nu(l);
            for i = 1:J
                if i ~= j && Aint(i, l) > 0
                    t = t * (1 - E(i, l));
                end
            end
            eta(j, l) = t;
        end
    end
end

% Unknowns c(j,k) for every pair with Aint(j,k) > 0
[pj, pk] = find(Aint > 0);
P = numel(pj);
idx = zeros(J, R);
idx(sub2ind([J R], pj, pk)) = 1:P;
M = eye(P);
rhs = zeros(P, 1);
for j = 1:J
    users = find(Aint(j, :) > 0);
    [~, Q0] = lossn_kr(eta(j, :), Aint(j, :), Cint(j));
    for a = unique(Aint(j, users))
        if Cint(j) - a < 0
            Qa = ones(1, R);
        else
            [~, Qa] = lossn_kr(eta(j, :), Aint(j, :), Cint(j) - a);
        end
        D = Qa - Q0;                    % extra blocking of each route l
        for k = users(Aint(j, users) == a)
            p = idx(j, k);
            for l = users
                coef = D(l) * eta(j, l);
                rhs(p) = rhs(p) + coef * w(l);
                for i = 1:J
                    if i ~= j && Aint(i, l) > 0
                        M(p, idx(i, l)) = M(p, idx(i, l)) + coef;
                    end
                end
            end
        end
    end
end
cvec = M \ rhs;
clink = zeros(J, R);
clink(sub2ind([J R], pj, pk)) = cvec;
c = sum(clink, 1);
dW = prod(1 - E, 1) .* (w - c);
end
