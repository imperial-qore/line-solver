%{
%{
 % @file pfqn_mmint2.m
 % @brief McKenna-Mitra integral form for repairman models using MATLAB integral.
%}
%}

%{
%{
 % @brief McKenna-Mitra integral form for repairman models using MATLAB integral.
 % @fn pfqn_mmint2(L, N, Z)
 % @param L Service demand vector.
 % @param N Population vector.
 % @param Z Think time vector.
 % @return G Normalizing constant.
 % @return lG Logarithm of normalizing constant.
%}
%}
function [G,lG]= pfqn_mmint2(L,N,Z)
% [G,LOGG] = PFQN_MMINT2(L,N,Z)

nnzClasses = find(N);
Lr = L(nnzClasses); Lr = Lr(:)';
Nr = N(nnzClasses); Nr = Nr(:)';
Zr = Z(nnzClasses); Zr = Zr(:)';
% repairmen integration over [0, Inf). The integrand exp(g(u)) with
% g(u) = -u + sum_r N_r log(Z_r + L_r u) is log-concave, so it is unimodal
% and its mass sits around the mode u*, which grows with sum(N). A fixed
% cutoff (the old 1-1e-12 quantile of the unit exponential, u = 27.6) drops
% that mass once the population is large. The cutoff is instead placed where
% g has fallen K below its peak: by concavity the dropped tail is then at most
% exp(-K)/(1-exp(-K)) of the integral, and K = order*log(10)+log(2) keeps it
% below 10^-order. The integrand is scaled by exp(-g(u*)) to avoid overflow.
order = 12;
g = @(u) -u + sum(Nr .* log(Zr + Lr .* u), 2);
dg = @(u) -1 + sum(Nr .* Lr ./ (Zr + Lr .* u), 2);
% mode: dg is decreasing; dg(sum(Nr)) <= 0
if isempty(Nr) || dg(0) <= 0
    ustar = 0;
else
    a = 0; b = sum(Nr);
    for it = 1:200
        c = (a + b) / 2;
        if dg(c) > 0, a = c; else, b = c; end
        if b - a <= 1e-14 * max(1, b), break; end
    end
    ustar = (a + b) / 2;
end
gstar = g(ustar);
K = order * log(10) + log(2);
uhi = max(ustar, 1);
while g(ustar + uhi) > gstar - K
    uhi = 2 * uhi;
end
a = ustar; b = ustar + uhi;
for it = 1:200
    c = (a + b) / 2;
    if g(c) > gstar - K, a = c; else, b = c; end
    if b - a <= 1e-12 * max(1, b), break; end
end
uhi = b;
f = @(u) exp(g(u(:)) - gstar)';
w = warning ;
warning off;
I = integral(f, 0, uhi, 'AbsTol', 10^-order, 'RelTol', 10^-order);
warning(w);
lG = gstar + log(I) - sum(factln(N));
G = exp(lG);
end
