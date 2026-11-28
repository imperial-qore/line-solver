%{
%{
 % @file pfqn_ibjb_bounds.m
 % @brief Dallery (1987) improved balanced job bounds for single-class closed
 %        networks of single-server stations and a delay station.
%}
%}

function [Xlo,Xhi] = pfqn_ibjb_bounds(L,N,Z)
%{
%{
 % @brief Dallery, "An Improved Balanced Job Bound Analysis of Closed
 %        Queueing Networks", Oper. Res. Lett. 6(2) (1987) 77-82. With
 %        R0 = sum L, Lb = max L, Lc = sum L.^2/R0 and Ld = sum L.^2/(R0+Z):
 %          Theorem 1 (Z = 0)  N/(R0+(N-1)Lb) <= X(N) <= N/(R0+(N-1)Lc)
 %          Theorem 2 (Z > 0)  N/(R0+Z+(N-1)Lb) <= X(N)
 %                             <= min(N/(R0+Z+(N-1)Ld), N/(R0+(N-1)Lc))
 %        The tight upper BJB (Lc >= La = R0/K, Property 3) improves on the
 %        simple upper BJB N/(R0+(N-1)La) of Zahorjan et al. The upper side is
 %        also capped by the bottleneck 1/Lb, the ABA bound the paper pairs it
 %        with (Sec. 3), since the tight upper BJB tends to 1/Lc >= 1/Lb.
 % @fn pfqn_ibjb_bounds(L, N, Z)
 % @param L Loadings (demands) of the single-server stations (M x 1).
 % @param N Population (scalar, >= 1).
 % @param Z Total loading of the delay station (default 0).
 % @return Xlo Lower throughput bound.
 % @return Xhi Upper throughput bound.
%}
%}
if nargin < 3 || isempty(Z), Z = 0; end
L = L(:);
L = L(L > 0);
if isempty(L)
    line_error('LINE:input:Invalid', mfilename, 'pfqn_ibjb_bounds needs at least one station with positive loading.');
end
Z = sum(Z(:));
if N < 1
    line_error('LINE:input:Invalid', mfilename, 'pfqn_ibjb_bounds needs N >= 1.');
end
R0 = sum(L);
Lb = max(L);
S2 = sum(L.^2);
Lc = S2 / R0;
Xlo = N / (R0 + Z + (N-1)*Lb);
Xhi = N / (R0 + (N-1)*Lc);
if Z > 0
    Ld = S2 / (R0 + Z);
    Xhi = min(Xhi, N / (R0 + Z + (N-1)*Ld));
end
Xhi = min(Xhi, 1/Lb);
end
