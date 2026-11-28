%{
%{
 % @file pfqn_kriz_bounds.m
 % @brief Kriz (1984) closed-form throughput bounds for single-class closed
 %        networks of single-server stations and delay servers.
%}
%}

function [Xlo,Xhi,info] = pfqn_kriz_bounds(L,N,Z,level)
%{
%{
 % @brief Kriz, "Throughput Bounds for Closed Queueing Networks", Perform.
 %        Eval. 4 (1984) 1-10. With loadings t_m (= L), T = sum t_m,
 %        r = Z + T, t' = max t_m and t'' = T/w (w stations):
 %          bottleneck (6)   X <= min(N/r, 1/t')
 %          Thm 5.1 (26a)    X >= 2N/(b1+sqrt(b1^2-4 a1 N)),
 %                           a1 = ((N-1)/N) Z t', b1 = r + (N-1) t'
 %          Thm 5.1 (26b)    X <= min(2N/(b2+sqrt(b2^2-4 a2 N)), 1/t'),
 %                           a2 = Z t'', b2 = r + (N-1) t''
 %          Thm 4.2 (21)     X <= N/(Z + (N-1-Z y(N-1) + B(N)) t'),
 %                           y(N-1) = min((N-1)/r, 1/t') as in Sec. 6
 %          Thm 5.2 (28)     X <= 2N/(b+sqrt(b^2-4 a N)),
 %                           a = Z t', b = Z + (N-1+B(N)) t'
 %          B(N) = w1 + w2 (t2/t')^N (eq. 22), w1 stations at t', w2 at the
 %          second largest loading t2.
 %        For level i >= 1 the Theorem-3.2 balanced hierarchy (eq. 16) is
 %        added: Y_0 = 0, Y_i(N) = N/(r + (N-1-Z Y_{i-1}(N-1)) t') below and
 %        Ybar_0 = min(N/r,1/t'), Ybar_i(N) = min(N/(r + (N-1-Z Ybar_{i-1}(N-1))
 %        t''), 1/t') above; levels above N are capped at N. Xlo is the larger
 %        of the valid lower bounds and Xhi the smallest valid upper bound.
 % @fn pfqn_kriz_bounds(L, N, Z, level)
 % @param L Loadings (demands) of the single-server stations (M x 1).
 % @param N Population (scalar, >= 1).
 % @param Z Total loading of the delay servers (default 0).
 % @param level Theorem-3.2 hierarchy level (default 0: closed forms only).
 % @return Xlo Lower throughput bound.
 % @return Xhi Upper throughput bound.
 % @return info Struct with every individual bound: Ys_lo, Ys_hi, Ye, Yes,
 %         Xab, Ylo_i, Yhi_i (NaN at level 0), level, B.
%}
%}
if nargin < 3 || isempty(Z), Z = 0; end
if nargin < 4 || isempty(level), level = 0; end
L = L(:);
L = L(L > 0);
if isempty(L)
    line_error('LINE:input:Invalid', mfilename, 'pfqn_kriz_bounds needs at least one station with positive loading.');
end
Z = sum(Z(:));
if N < 1
    line_error('LINE:input:Invalid', mfilename, 'pfqn_kriz_bounds needs N >= 1.');
end
level = max(0, round(level));
w = numel(L);
T = sum(L);
r = Z + T;
tp = max(L);        % t'
tpp = T / w;        % t''
ismax = abs(L - tp) <= 1e-12 * tp;
w1 = sum(ismax);
rest = L(~ismax);
if ~isempty(rest)
    t2 = max(rest);
    w2 = sum(abs(rest - t2) <= 1e-12 * t2);
    B = w1 + w2 * (t2/tp)^N;
else
    B = w1;
end

Xab = min(N/r, 1/tp);                                         % eq. (6)
a1 = ((N-1)/N) * Z * tp;
b1 = r + (N-1) * tp;
Ys_lo = 2*N / (b1 + sqrt(max(0, b1^2 - 4*a1*N)));            % eq. (26a)
a2 = Z * tpp;
b2 = r + (N-1) * tpp;
Ys_hi = min(2*N / (b2 + sqrt(max(0, b2^2 - 4*a2*N))), 1/tp); % eq. (26b)
y = min((N-1)/r, 1/tp);
Ye = N / (Z + (N - 1 - Z*y + B) * tp);                        % eq. (21)
a = Z * tp;
b = Z + (N - 1 + B) * tp;
Yes = 2*N / (b + sqrt(max(0, b^2 - 4*a*N)));                  % eq. (28)

Ylo_i = NaN;
Yhi_i = NaN;
lev = min(level, N);
if lev >= 1
    % Theorem 3.2: level lev at N, from level 0 at N-lev upwards.
    n0 = N - lev;
    Ylo_i = 0;
    if n0 > 0
        Yhi_i = min(n0/r, 1/tp);
    else
        Yhi_i = 0;
    end
    for j = 1:lev
        n = n0 + j;
        Ylo_i = n / (r + (n - 1 - Z*Ylo_i) * tp);
        Yhi_i = min(n / (r + (n - 1 - Z*Yhi_i) * tpp), 1/tp);
    end
end

Xlo = Ys_lo;
if ~isnan(Ylo_i)
    Xlo = max(Xlo, Ylo_i);
end
Xhi = min([Xab, Ys_hi, Ye, Yes]);
if ~isnan(Yhi_i)
    Xhi = min(Xhi, Yhi_i);
end
info = struct('Ys_lo',Ys_lo,'Ys_hi',Ys_hi,'Ye',Ye,'Yes',Yes,'Xab',Xab, ...
    'Ylo_i',Ylo_i,'Yhi_i',Yhi_i,'level',lev,'B',B);
end
