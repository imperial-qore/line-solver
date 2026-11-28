function [lhsw,rhs] = polling_pcl_terms(lambda,b,b2,r1,delta2,code)
% [LHSW,RHS] = POLLING_PCL_TERMS(LAMBDA,B,B2,R1,DELTA2,CODE)
%
% Weights and right-hand side of the pseudo-conservation law
% SUM_i LHSW(i)*E[W_i] = RHS of a cyclic polling system with Poisson
% arrivals (Takagi 1988, eq (10)). CODE(i) is 'E','G','L' or 'D'.

rhoi = lambda.*b;
rho = sum(rhoi);
R = sum(r1);
D2 = sum(delta2);
lhsw = rhoi;
isL = code=='L';
isD = code=='D';
lhsw(isL) = rhoi(isL).*(1 - lambda(isL)*R/(1-rho));
lhsw(isD) = rhoi(isD).*(1 - lambda(isD).*(1-rhoi(isD))*R/(1-rho));
if R > 0
    resid = rho*D2/(2*R);
else
    resid = 0;
end
isGL = code=='G' | isL;
rhs = rho*sum(lambda.*b2)/(2*(1-rho)) + resid + ...
    R*(rho - sum(rhoi.^2))/(2*(1-rho)) + ...
    R/(1-rho)*sum(rhoi(isGL).^2) - ...
    R/(2*(1-rho))*sum(rhoi(isD).*lambda(isD).^2.*b2(isD));
end
