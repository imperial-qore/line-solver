function W=polling_qsys_1limited(arvMAPs,svcMAPs,switchMAPs)
% W=polling_qsys_1limited(arvMAPs,svcMAPs,switchMAPs)
%
% Approximate mean waiting time solution of a polling system with open
% arrivals. All queues use 1-limited service.
%
% Unlike the exhaustive and gated formulas of this package, no exact
% closed form is available for 1-limited service, so the result below is
% an approximation and can deviate by more than 10% from the exact
% solution (SolverCTMC, which supports arbitrary K).
%
% O. J. Boxma and B. Meister. Waiting-time approximations for
% cyclic-service systems with switch-over times. SIGMETRICS
% /PERFORMANCE '86, page 254-262, New York, NY, USA, 1986.
%
% Each entry of arvMAPs, svcMAPs and switchMAPs may also be a numeric moment
% vector instead of a MAP: lambda_i, [E[S_i] E[S_i^2]] and [E[R_i] Var[R_i]]
% respectively (see private/polling_moments.m).
%
% Example:
% W=polling_qsys_1limited({map_exponential(1/0.6),map_exponential(1/0.2)},{map_exponential(1),map_exponential(1)},{map_exponential(1),map_exponential(1)})

n = length(arvMAPs); % number of classes
[lambda,b,b2,r1,delta2] = polling_moments(arvMAPs,svcMAPs,switchMAPs);
rho1 = lambda.*b;
rho=sum(rho1);
R=sum(r1);
% station time method Ferguson and Aminetzah 1985 as reported by Takagi
W=onelimited(n,rho,delta2,lambda,b2,rho1,R);
end

% The last term of the bracket is R/(2(1-rho)) * SUM_j rho_j(1+rho_j), the
% pseudo-conservation-law sum over ALL queues, not rho_i(1+rho_i) of queue i
% alone. With the sum the formula is exact for symmetric systems (Takagi 1988,
% 1-limited closed form); with rho_i alone it was 26% low on a 2-queue example.

function W=onelimited(n,rho,delta2,lambda,b2,rho1,R)
W = zeros(1,n);
for i=1:n
    % Queue i is stable while rho + lambda_i R < 1. Past the boundary the formula turns negative, but the wait diverges.
    if 1-rho-lambda(i)*R <= 0
        W(i)=Inf;
        continue
    end
    W(i)=(1-rho+rho1(i))/(1-rho-lambda(i)*R);
    W(i)=W(i)*(1-rho)/((1-rho)*rho+sum(rho1.^2));
    W(i)=W(i)*(rho/(2*(1-rho))*sum(lambda*b2(:))+rho*sum(delta2)/2/R + R/(2*(1-rho))*sum(rho1.*(1+rho1)));
    end
end
