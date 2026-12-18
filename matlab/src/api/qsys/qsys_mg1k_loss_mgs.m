function [lossprob_mg1k,rho]=qsys_mg1k_loss_mgs(lambda,mu,mu_scv,K)
% J. MacGregor Smith - Optimal Design and Performance Modelling of M/G/1/K Queueing Systems
rho = lambda/mu;
if rho == 1
    % The closed form is 0/0 at rho=1. The two exponents differ by exactly
    % one, a2 = a1 + 1, so the ratio tends to 1/a2 evaluated at rho=1:
    % a2 = 2*(scv+K)/(1+scv). At scv=1 this is 1/(K+1), the M/M/1/K loss
    % probability under its uniform law at rho=1.
    lossprob_mg1k = (1+mu_scv)/(2*(mu_scv+K));
    return
end
s = sqrt(mu_scv);
sqrt_rho = sqrt(rho);
lossprob_mg1k_num = rho^((sqrt_rho*s^2-sqrt_rho+2*K)/(2+sqrt_rho*s^2-sqrt_rho))*(rho-1);
lossprob_mg1k_den = (rho^(2*(1+sqrt_rho*s^2-sqrt_rho+K)/(2+sqrt_rho*s^2-sqrt_rho))-1);
lossprob_mg1k = lossprob_mg1k_num  / lossprob_mg1k_den;
end
