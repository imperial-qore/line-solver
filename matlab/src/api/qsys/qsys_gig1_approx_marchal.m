function [W,rhohat]=qsys_gig1_approx_marchal(lambda,mu,ca,cs)
% W=QSYS_GIG1_APPROX_MARCHAL(LAMBDA,MU,CA,CS)

rho=lambda/mu;
if rho >= 1 % saturated: no steady state, the mean response time is unbounded
    W = Inf; rhohat = 1;
    return
end
Wmm1 = rho/(1-rho);
W = Wmm1*(1+cs^2)/2/mu*(ca^2+rho^2*cs^2)/(1+rho^2*cs^2)+1/mu;
rhohat = W*lambda/(1+W*lambda); % so that M/M/1 formulas still hold
end
