%{ @file cache_xi_fp.m
 %  @brief Fixed-point iteration for computing cache performance metrics
 %
 %  @author LINE Development Team
%}

%{
 % @brief Computes cache performance metrics using fixed-point iteration
 %
 % @details
 % Uses fixed-point iteration to compute cache performance
 % metrics including Lagrange multipliers, miss probabilities, and hit
 % probabilities for given item popularity and cache capacity.
 %
 % @par Syntax:
 % @code
 % [xi, pi0, pij, it] = cache_xi_fp(gamma, m)
 % [xi, pi0, pij, it] = cache_xi_fp(gamma, m, xi)
 % @endcode
 %
 % @par Parameters:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>gamma<td>Item popularity probabilities
 % <tr><td>m<td>Cache capacity
 % <tr><td>xi<td>(Optional) Initial guess (1 x h) for the Lagrange multipliers;
 %     the iteration starts from the miss probabilities it implies,
 %     pi0 = 1 - sum_l pij, instead of pi0 = 1/(h+1). It does not move the
 %     fixed point. Empty means the default start.
 % </table>
 %
 % @par Returns:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>xi<td>Converged Lagrange multipliers
 % <tr><td>pi0<td>Miss probability per item
 % <tr><td>pij<td>Hit probability per item per list
 % <tr><td>it<td>Number of iterations
 % </table>
%}
function [xi,pi0,pij,it] = cache_xi_fp(gamma,m,xi)
[n,h]=size(gamma);
tol=1e-14;
pij=zeros(n,h);
if nargin<3 || isempty(xi)
    pi0=ones(1,n)/(h+1);
else
    % warm start: the state of the iteration is pi0 (xi is recomputed from it
    % first thing in every sweep), so the initial xi enters through the pi0 it
    % implies
    if numel(xi)~=h || any(~isfinite(xi(:))) || any(xi(:)<0)
        line_error('LINE:input:Argument',mfilename,'xi must be a finite, nonnegative vector with one entry per list.');
    end
    xi=xi(:)';
    pij = abs(gamma .* repmat(xi,n,1)) ./ abs(1+gamma*xi');
    pi0=max(tol,1-sum(pij,2)');
end
for it=1:1e4
    pi0_1=pi0;
    xi = m ./ (pi0_1*gamma);
    pij = abs(gamma .* repmat(xi,n,1)) ./ abs(1+gamma*xi');
    pi0=max(tol,1-sum(pij,2)');
    DELTA=norm(abs(1-pi0(:)./pi0_1(:)),1);
    if DELTA<tol
        xi(xi<0)=tol;
        return
    end
end
xi(xi<0)=tol;
end
