function [lossprob_mm1k,rho]=qsys_mm1k_loss(lambda,mu,K)
% Niu-Cooper, Transform-Free Analysis of M/G/1/K and Related Queues, Mathematics of Operations Research
% Vol. 18, No. 2 (May, 1993), pp. 486-510 (25 pages)
% TEST:
% mu=3; lambda=2; K=5; [sigma,rho,lossprob]=qsys_mg1k_loss(lambda,@(t)mu.*exp(-mu.*t),K)
rho = lambda/mu;
if abs(rho-1) < GlobalConstants.FineTol
    % At rho = 1 the closed form is 0/0. The limit is the uniform law over
    % 0..K, so every state including the full one has probability 1/(K+1).
    % Return the limit, not NaN, as the JAR, C++ and python twins do.
    lossprob_mm1k = 1/(K+1);
else
    lossprob_mm1k = (1-rho)/(1-rho^(K+1))*rho^K;
end
end
