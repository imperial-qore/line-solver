function [W,rhohat]=qsys_gig1_approx_kobayashi(lambda,mu,ca,cs)
% W=QSYS_GIG1_APPROX_KOBAYASHI(LAMBDA,MU,CA,CS)

rho=lambda/mu;
if rho >= 1 % saturated: no steady state, the mean response time is unbounded
    W = Inf; rhohat = 1;
    return
end
rhohat=exp(-2*(1-rho)/(rho*(ca^2+cs^2/rho)));
W=rhohat/(1-rhohat)/lambda;
end
