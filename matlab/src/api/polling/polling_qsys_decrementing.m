function W=polling_qsys_decrementing(arvMAPs,svcMAPs,switchMAPs)
% W=polling_qsys_decrementing(arvMAPs,svcMAPs,switchMAPs)
%
% Mean waiting time solution of a polling system with open
% (Poisson) arrivals and decrementing (semiexhaustive) service. The server
% serves a queue until the number of jobs present drops to one less than the
% number found at the polling instant.
%
% Pittel (1973); Takagi (1984). See Takagi, ACM Computing Surveys, Vol. 20,
% No. 1, March 1988, eq (28). No exact closed form for the individual E[W_i]
% is known for asymmetric decrementing systems. There an approximation is
% returned: E[W_i] = c*f_i with f_i = (1-rho_i)/(1-rho-lambda_i*(1-rho_i)*R),
% R the total switchover time, and c chosen so that the W satisfy the exact
% pseudo-conservation law (Takagi 1988, eq (10); see polling_pcl). The
% approximation is exact for symmetric systems; against the exact CTMC of
% two- and three-queue exponential systems its error was within about 15%.
%
% Each entry of arvMAPs, svcMAPs and switchMAPs may also be a numeric moment
% vector instead of a MAP: lambda_i, [E[S_i] E[S_i^2]] and [E[R_i] Var[R_i]]
% respectively (see private/polling_moments.m).
%
% Example:
% W=polling_qsys_decrementing({map_exponential(1/0.4),map_exponential(1/0.4)},{map_exponential(1),map_exponential(1)},{map_exponential(0.1),map_exponential(0.1)})

n = length(arvMAPs); % number of classes
[lambda,b,b2,r1,delta2] = polling_moments(arvMAPs,svcMAPs,switchMAPs);

% The exact result of Takagi (1984) requires a symmetric system.
tol = 1e-6;
symmetric = true;
for i=2:n
    if reldiff(lambda(i),lambda(1)) > tol || reldiff(b(i),b(1)) > tol || ...
            reldiff(b2(i),b2(1)) > tol || reldiff(r1(i),r1(1)) > tol || ...
            reldiff(delta2(i),delta2(1)) > tol
        symmetric = false;
        break
    end
end

if ~symmetric
    % PCL-scaled approximation; queue i is stable iff its f_i is finite
    % and positive (Takagi 1988, Sec. 3.3.3).
    rhoi = lambda.*b;
    rho = sum(rhoi);
    R = sum(r1);
    den = 1 - rho - lambda.*(1-rhoi)*R;
    if rho >= 1 || any(den <= 0)
        line_error('LINE:numerical:Instability', mfilename,'Decrementing polling system is unstable: rho + lambda_i*(1-rho_i)*R >= 1 for some queue.');
    end
    f = (1-rhoi)./den;
    [lhsw,rhs] = polling_pcl_terms(lambda,b,b2,r1,delta2,repmat('D',1,n));
    W = rhs/sum(lhsw.*f) * f;
    return
end

N = n;
lam = lambda(1);
b2s = b2(1);
r = r1(1);
d2 = delta2(1);
rho = N*lam*b(1);

denom = 2*(1 - rho - lam*r*(N - rho));
if denom <= 0
    line_error('LINE:numerical:Instability', mfilename,'Decrementing polling system is unstable: rho + lambda*r*(N-rho) >= 1.');
end

if r > 0
    residualSwitchover = d2/(2*r);
else
    residualSwitchover = 0;
end

Wval = residualSwitchover + ...
    (N*lam*b2s*(1 - lam*r) + (r + lam*d2)*(N - rho)) / denom;

W = Wval*ones(1,n);
end

function d=reldiff(a,b)
scale = max(abs(a),abs(b));
if scale < 1e-30
    d = 0;
else
    d = abs(a-b)/scale;
end
end
