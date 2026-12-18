function [feas,obj,x,s] = mamap22_bilinear_repair(alpha,beta,gamma,d0,d1,n0,n1,n2,c,X,St,wx,ws,xlo,xhi)
% [FEAS,OBJ,X,S] = MAMAP22_BILINEAR_REPAIR(ALPHA,BETA,GAMMA,D0,D1,N0,N1,N2,C,X,ST,WX,WS,XLO,XHI)
%
% Global optimum of the hybrid-space repair of the MAMAP(2,2) moment-plus-
% sigma inverse (mamap22_fit_fs_multiclass, mamap22_fit_bs_multiclass):
%
%   min  wx*(x/X - 1)^2 + ws*(s/St - 1)^2
%   s.t. q*(d1*x + d0) == n2*x^2 + n1*x + n0 + c*s
%        0 <= alpha(i) + beta(i)*x + gamma(i)*q <= 1   (i = 1,2)
%        0 <= q <= 1,  0 <= s <= 1,  xlo <= x <= xhi
%
% x is the moment (F1 or B1), q the free marking probability, s = S11.
% The program is nonconvex (the equality is bilinear); it used to be handed
% to YALMIP bmibnb. It is solved EXACTLY here: for a fixed x the equality
% makes s affine in q, so the inner problem is a convex quadratic in q over
% an interval, minimized by the unconstrained minimizer (s = St) clamped to
% that interval. The interval ends are ratios P(x)/Q(x) with deg P <= 2,
% deg Q <= 1, so the outer function of x is piecewise smooth with pieces
% delimited by the real roots of P_i*Q_j - P_j*Q_i (degree <= 3). Where q
% sits at an affine bound the objective is a quartic in x (stationary points:
% roots of a cubic); elsewhere it is wx*(x/X-1)^2 plus a constant, minimized
% at X. The global minimum is thus attained at one of finitely many
% candidates, all of which are enumerated and evaluated.
%
% The same algorithm is implemented in the JAR (Mamap22_fit_multiclass),
% C++ and native Python (mamap22._bilinear_repair).

tiny = 1e-14;
ftol = 1e-10;
D = [d0, d1];
N = [n0, n1, n2];

% rational functions of x that q is compared against: {P, Q}
funcs = {{0, 1}, {1, 1}};
affine = [0 0; 1 0];            % q = a + b*x for the box ends
for i = 1:2
    if abs(gamma(i)) > tiny
        for k = [0, 1]
            a = (k - alpha(i)) / gamma(i);
            b = -beta(i) / gamma(i);
            funcs{end+1} = {[a, b], 1}; %#ok<AGROW>
            affine(end+1,:) = [a, b]; %#ok<AGROW>
        end
    end
end
for k = [0, 1, St]
    funcs{end+1} = {[n0 + c*k, n1, n2], D}; %#ok<AGROW>
end

cand = [X, xlo];
if isfinite(xhi)
    cand(end+1) = xhi;
end
if abs(d1) > tiny
    cand(end+1) = -d0/d1;
end
for i = 1:2
    if abs(beta(i)) > tiny
        cand = [cand, -alpha(i)/beta(i), (1-alpha(i))/beta(i)]; %#ok<AGROW>
    end
end
for k = [0, 1]
    cand = [cand, real_roots([n0 + c*k, n1, n2])]; %#ok<AGROW>
end
for i = 1:numel(funcs)
    for j = i+1:numel(funcs)
        Pi = funcs{i}{1}; Qi = funcs{i}{2};
        Pj = funcs{j}{1}; Qj = funcs{j}{2};
        cand = [cand, real_roots(polysub(polymul(Pi,Qj), polymul(Pj,Qi)))]; %#ok<AGROW>
    end
end
if abs(c) <= tiny
    for i = 1:2
        for k = [0, 1]
            % alpha + beta*x + gamma*N/D = k  <=>  (alpha - k + beta*x)*D + gamma*N = 0
            cand = [cand, real_roots(polysub(polymul([alpha(i)-k, beta(i)], D), -gamma(i)*N))]; %#ok<AGROW>
        end
    end
else
    A = ws / St^2;
    Bw = wx / X^2;
    for r = 1:size(affine,1)
        a = affine(r,1); b = affine(r,2);
        s2 = (b*d1 - n2) / c;
        s1 = (a*d1 + b*d0 - n1) / c;
        s0 = (a*d0 - n0) / c - St;
        cand = [cand, real_roots([A*s1*s0 - Bw*X, A*(s1^2 + 2*s2*s0) + Bw, A*3*s1*s2, A*2*s2^2])]; %#ok<AGROW>
    end
end

feas = false; obj = NaN; x = NaN; s = NaN;
for xc = cand
    if ~isfinite(xc)
        continue
    end
    [ok, o, xv, sv] = evaluate(xc);
    if ok && (~feas || o < obj)
        feas = true; obj = o; x = xv; s = sv;
    end
end

    function [ok,o,xv,sv] = evaluate(xv)
        ok = false; o = NaN; sv = NaN;
        if ~(xv >= xlo - ftol*max(1,abs(xlo)) && xv <= xhi + ftol*max(1,abs(xhi)))
            return
        end
        xv = min(max(xv, xlo), xhi);
        Dx = d0 + d1*xv;
        Nx = n0 + xv*(n1 + xv*n2);
        lo = 0; hi = 1;
        for ii = 1:2
            av = alpha(ii) + beta(ii)*xv;
            if abs(gamma(ii)) <= tiny
                if av < -ftol || av > 1 + ftol
                    return
                end
                continue
            end
            u = -av/gamma(ii); v = (1-av)/gamma(ii);
            lo = max(lo, min(u,v)); hi = min(hi, max(u,v));
        end
        if abs(c) <= tiny
            % s does not enter the equality: q is pinned, s is free
            if abs(Dx) <= tiny
                return
            end
            q = Nx/Dx;
            if q < lo - ftol || q > hi + ftol
                return
            end
            sv = min(max(St,0),1);
        elseif abs(Dx) <= tiny
            % q drops out of the equality: s is pinned, q is free in [lo,hi]
            sv = -Nx/c;
            if lo > hi + ftol || sv < -ftol || sv > 1 + ftol
                return
            end
            sv = min(max(sv,0),1);
        else
            u = Nx/Dx; v = (Nx + c)/Dx;   % q at s = 0 and at s = 1
            lo = max(lo, min(u,v)); hi = min(hi, max(u,v));
            if lo > hi + ftol
                return
            end
            q = min(max((Nx + c*St)/Dx, lo), hi);
            sv = (q*Dx - Nx)/c;
        end
        o = wx*(xv/X - 1)^2 + ws*(sv/St - 1)^2;
        ok = true;
    end
end

function out = polymul(a, b)
out = zeros(1, numel(a) + numel(b) - 1);
for i = 1:numel(a)
    for j = 1:numel(b)
        out(i+j-1) = out(i+j-1) + a(i)*b(j);
    end
end
end

function out = polysub(a, b)
n = max(numel(a), numel(b));
out = zeros(1, n);
out(1:numel(a)) = a;
out(1:numel(b)) = out(1:numel(b)) - b;
end

function out = real_roots(c)
% Real roots of c(1) + c(2)*x + ... + c(4)*x^3 (degree <= 3), negligible
% leading coefficients dropped, cubic by Cardano/Viete, two Newton polishes.
c = [c(:).', zeros(1, 4 - numel(c))];
out = zeros(1, 0);
scale = max(abs(c));
if scale == 0
    return
end
d = 4;
while d > 1 && abs(c(d)) <= 1e-14*scale
    d = d - 1;
end
if d == 1
    return
elseif d == 2
    r = -c(1)/c(2);
elseif d == 3
    a = c(3); b = c(2); k = c(1);
    disc = b*b - 4*a*k;
    if disc < 0
        if disc < -1e-12*b*b
            return
        end
        disc = 0;
    end
    sq = sqrt(disc);
    if b >= 0
        qq = -0.5*(b + sq);
    else
        qq = -0.5*(b - sq);
    end
    if qq == 0
        r = qq/a;
    else
        r = [qq/a, k/qq];
    end
else
    a = c(3)/c(4); b = c(2)/c(4); k = c(1)/c(4);
    P = b - a*a/3;
    Q = 2*a^3/27 - a*b/3 + k;
    disc = (Q/2)^2 + (P/3)^3;
    if disc > 0
        sq = sqrt(disc);
        r = nthroot(-Q/2 + sq, 3) + nthroot(-Q/2 - sq, 3) - a/3;
    elseif P == 0
        r = -a/3;
    else
        m = 2*sqrt(-P/3);
        arg = 3*Q/(P*m);
        th = acos(min(1, max(-1, arg)))/3;
        r = m*cos(th - 2*pi*(0:2)/3) - a/3;
    end
end
for t = 1:numel(r)
    xv = r(t);
    for it = 1:2
        f = c(1) + xv*(c(2) + xv*(c(3) + xv*c(4)));
        df = c(2) + xv*(2*c(3) + xv*3*c(4));
        if df == 0
            break
        end
        xv = xv - f/df;
    end
    r(t) = xv;
end
out = r;
end
