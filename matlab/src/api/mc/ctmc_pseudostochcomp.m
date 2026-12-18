function [S,Q11,Q12,Q21,Q22,T]=ctmc_pseudostochcomp(Q,I)
% [S,Q11,Q12,Q21,Q22,T] = CTMC_PSEUDOSTOCHCOMP(Q,I)
%
% Pseudo stochastic complement of the generator Q on the kept states I. The
% exact complement (CTMC_STOCHCOMP) censors the excursions through the
% complement Ic and needs the inverse of Q22; the pseudo complement replaces
% that inverse by the rank-one return law
%
%   S = Q11 + Q12*1*y,   y = pi(Ic)*Q21 / sum(pi(Ic)*Q21),
%
% where pi is the stationary vector of Q, i.e. every excursion into Ic is
% assumed to re-enter I through the stationary re-entry distribution y,
% independently of where it left. T = Q12*1*y = S-Q11.
%
% I is 1-based here and 0-based in the Java and C++ twins; when omitted, the
% first ceil(n/2) states are kept.
%
% Twins: JAR jline.api.mc.Ctmc_pseudostochcomp.ctmc_pseudostochcomp,
% C++ line/api/mc/ctmc_pseudostochcomp.h.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin==1 || isempty(I)
    I=1:ceil(length(Q)/2);
end
isSelected = false(1, length(Q));
isSelected(I) = true;
Ic = find(~isSelected);
Q11 = Q(I,I);
Q12 = Q(I,Ic);
Q21 = Q(Ic,I);
Q22 = Q(Ic,Ic);
abar = ctmc_solve(Q);
abar = abar(:);
Y = abar(Ic)' * Q21;
T = (Q12*ones(size(Q12,2),1)) * (Y / sum(Y));
S = Q11 + T;
end
