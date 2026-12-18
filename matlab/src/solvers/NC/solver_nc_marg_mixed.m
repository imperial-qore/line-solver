function Pmarg = solver_nc_marg_mixed(sn, ist, tol)
% PMARG = SOLVER_NC_MARG_MIXED(SN, IST, TOL)
%
% Total queue-length distribution at station IST of an OPEN or MIXED
% product-form network, the open-class arm of @SolverNC/getProbMarg.
%
% The open chains enter through their utilizations rho_j = sum_c lambda_c
% L(j,c). Summing the open count out of every station leaves the closed network
% with the single-server demands deflated to L/(1-rho_j) and a constant
% 1/(1-rho_j) per station (exp(rho_j) at an infinite server). Station IST keeps
% its open count, so with G the deflated normalizing constant over the
% closed-chain lattice
%
%   single server:   P(n) = (1-rho_i) sum_c n!/(prod c_r! (n-|c|)!)
%                           prod L_ir^c_r rho_i^(n-|c|) G_-i(N-c)/G(N)
%   infinite server: P(n) = exp(-rho_i) sum_c prod(L_ir^c_r/c_r!)
%                           rho_i^(n-|c|)/(n-|c|)! G_-i(N-c)/G(N)
%
% The support is unbounded: PMARG(n+1) = P(n) stops at the first n where the
% remaining mass falls below TOL (default 1e-12) and is NOT renormalized. A
% station with an open class and several servers or a load-dependent rate has
% no such closed form and is refused, as is a non-product-form FCFS station.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 3 || isempty(tol)
    tol = 1e-12;
end
M = sn.nstations;
C = sn.nchains;
[Lchain, ~, Vchain, ~, Nchain] = sn_get_demands_chain(sn);
Lchain(~isfinite(Lchain)) = 0;
Nchain = Nchain(:)';
openC = ~isfinite(Nchain);
closedC = find(~openC);
nservers = sn.nservers(:);
isSource = (sn.nodetype(sn.stationToNode(:)) == NodeType.Source)';
if isSource(ist)
    line_error('LINE:input:Argument', mfilename, 'getProbMarg: the Source holds no jobs.');
end
lambda = zeros(1, C);
for c = find(openC)
    for s = find(isSource)
        rr = sn.rates(s, sn.inchain{c});
        if Vchain(s, c) > 0
            lambda(c) = lambda(c) + sum(rr(isfinite(rr)));
            Lchain(:, c) = Lchain(:, c) / Vchain(s, c);
        end
    end
end
rho = zeros(1, M);
for j = find(~isSource)
    rho(j) = sum(lambda(openC) .* Lchain(j, openC));
end
ST = zeros(size(sn.rates));
ok = isfinite(sn.rates) & sn.rates > 0;
ST(ok) = 1 ./ sn.rates(ok);
stations = find(~isSource);
Lc = Lchain(:, closedC);
hasLld = ~isempty(sn.lldscaling);
for j = stations
    if ~(rho(j) > 0 || any(Lc(j,:) > 0)) || isinf(nservers(j))
        continue
    end
    if nservers(j) > 1 || (hasLld && any(sn.lldscaling(j,:) ~= 1))
        line_error('LINE:unsupported:Structure', mfilename, 'getProbMarg: a station with several servers or a load-dependent rate has no product-form marginal in an open or mixed model.');
    end
    switch sn.sched(j)
        case {SchedStrategy.FCFS, SchedStrategy.SIRO}
            vis = ST(j,:) > 0;
            if any(vis) && max(ST(j,vis)) - min(ST(j,vis)) > 0
                line_error('LINE:unsupported:Structure', mfilename, 'getProbMarg: the product-form solution requires identical service times at FCFS nodes.');
            end
            if any(sn.phases(j, vis) > 1)
                line_error('LINE:unsupported:Structure', mfilename, 'getProbMarg: the product-form solution requires exponential service times at FCFS nodes.');
            end
        case {SchedStrategy.PS, SchedStrategy.LCFSPR}
            % insensitive
        otherwise
            line_error('LINE:unsupported:Structure', mfilename, sprintf('getProbMarg: scheduling %s has no product-form marginal.', SchedStrategy.toText(sn.sched(j))));
    end
    if rho(j) >= 1
        line_error('LINE:unsupported:Structure', mfilename, sprintf('getProbMarg: the open classes saturate station %d (utilization %g).', j, rho(j)));
    end
end

Nc = Nchain(closedC);
R = numel(Nc);
% per-chain rescaling: G(m) scales by s^m, which the ratio cancels
scale = ones(1, R);
for r = 1:R
    mx = max(abs(Lc(stations, r)));
    if ~isempty(mx) && mx > 0
        scale(r) = mx;
    end
end
Ls = Lc ./ scale;
stride = ones(1, R);
for r = 2:R
    stride(r) = stride(r-1) * (Nc(r-1) + 1);
end
lsz = prod(Nc + 1);
mvec = zeros(lsz, R);
for idx = 1:lsz
    t = idx - 1;
    for r = 1:R
        mvec(idx, r) = mod(t, Nc(r) + 1);
        t = floor(t / (Nc(r) + 1));
    end
end
others = stations(stations ~= ist);
G = local_conv(stations, Ls, rho, nservers, mvec, stride, Nc);
Gm = local_conv(others, Ls, rho, nservers, mvec, stride, Nc);
full = 1 + Nc * stride';
if R == 0
    full = 1;
end
GN = G(full);
isInf = isinf(nservers(ist));
ri = rho(ist);
Pmarg = [];
total = 0;
n = 0;
while true
    p = 0;
    for idx = 1:lsz
        c = mvec(idx, :);
        m = sum(c);
        if m > n
            continue
        end
        if R > 0
            gm = Gm(1 + (Nc - c) * stride');
        else
            gm = 1;
        end
        if gm == 0
            continue
        end
        lw = 0;
        for r = 1:R
            if c(r) > 0
                if Ls(ist, r) <= 0
                    lw = -Inf;
                    break
                end
                lw = lw + c(r) * log(Ls(ist, r)) - gammaln(c(r) + 1);
            end
        end
        if ~isfinite(lw)
            continue
        end
        o = n - m;
        if o > 0
            if ri <= 0
                continue
            end
            lw = lw + o * log(ri) - gammaln(o + 1);
        end
        if ~isInf
            lw = lw + gammaln(n + 1);
        end
        p = p + exp(lw) * gm / GN;
    end
    if isInf
        p = p * exp(-ri);
    else
        p = p * (1 - ri);
    end
    Pmarg(end+1) = p; %#ok<AGROW>
    total = total + p;
    n = n + 1;
    if total >= 1 - tol || (n > sum(Nc) && ri <= 0)
        break
    end
    if n > 1e6
        line_error('LINE:numerical:Instability', mfilename, 'getProbMarg: the open queue-length tail did not converge.');
    end
end
end

function g = local_conv(js, Ls, rho, nservers, mvec, stride, Nc)
% Deflated normalizing constant of the closed chains over their whole lattice,
% the single-server stations by Buzen's recursion and the infinite servers by
% convolution with prod L^m/m!.
lsz = size(mvec, 1);
R = size(mvec, 2);
g = zeros(lsz, 1);
g(1) = 1;
for j = js
    if isinf(nservers(j))
        gn = zeros(lsz, 1);
        for a = 1:lsz
            if g(a) == 0
                continue
            end
            for b = 1:lsz
                s = mvec(a,:) + mvec(b,:);
                if all(s <= Nc)
                    w = 1;
                    for r = 1:R
                        w = w * Ls(j, r)^mvec(b, r) / factorial(mvec(b, r));
                    end
                    gn(1 + s * stride') = gn(1 + s * stride') + g(a) * w;
                end
            end
        end
        g = gn;
    else
        defl = 1 / (1 - rho(j));
        for idx = 1:lsz
            acc = g(idx);
            for r = 1:R
                if mvec(idx, r) > 0
                    acc = acc + Ls(j, r) * defl * g(idx - stride(r));
                end
            end
            g(idx) = acc;
        end
    end
end
end
