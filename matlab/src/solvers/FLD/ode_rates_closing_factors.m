function rates = ode_rates_closing_factors(x, M, K, enabled, q_indices, Kic, nservers, w, sched_id, sigma2, lld, covblk)
% RATES = ODE_RATES_CLOSING_FACTORS(...) per-coordinate service share, before
% event indexing and before the constant rate factors are applied. Kept
% separate so the moment-closure methods can read the same service shares the
% ODE integrated (see SOLVER_FLUID_MOMENTS).
%
% SIGMA2 is the per-station closure variance (0 or omitted: first-order
% closure). LLD is `sn.lldscaling` (empty: no load dependence). COVBLK is a
% per-station cell of coordinate covariance blocks, which closes the DPS
% capacity-share ratio at second order (see FLUID_SHARE_CLOSURE). All three
% leave the legacy code path bit-identical when absent, so the untouched
% methods are unaffected.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 10 || isempty(sigma2)
    sigma2 = zeros(M,1);
end
if nargin < 11
    lld = [];
end
if nargin < 12
    covblk = {};
end
gaussian = any(sigma2 > 0);
hasLD = ~isempty(lld);

rates = x; % basic vector valid for INF and PS case min(ni,nservers(i))=ni
for i = 1:M
    if hasLD
        lldrow = lld(i,:);
        if all(lldrow == 1)
            lldrow = []; % station without load dependence keeps the plain branch
        end
    else
        lldrow = [];
    end
    switch sched_id(i) % source
        case SchedStrategy.INF
            % without load dependence each job is served at its own rate and
            % the share is the identity; alpha(n_i) scales the whole station
            if ~isempty(lldrow)
                idxIni = q_indices(i,1);
                idxEnd = q_indices(i,K) + Kic(i,K) - 1;
                ni = sum( x(idxIni:idxEnd) );
                if ni > 0
                    h = fluid_capacity_closure(ni, nservers(i), sigma2(i), lldrow, true);
                    rates(idxIni:idxEnd) = x(idxIni:idxEnd)/ni * h;
                end
            end
        case SchedStrategy.EXT  %EXT
            % this is treated by a delay except that we require mass
            % conservation in the local population
            for k=1:K
                idxIni = q_indices(i,k);
                idxEnd = q_indices(i,k) + Kic(i,k) - 1;
                if enabled(i,k)
                    rates(idxIni) = 1-sum(x(idxIni+1:idxEnd)); % keep total mass 1 into the source for all classes at all times, not needed for idxIni+1:idxEnd as rates is initialized equal to x
                end
            end
        case {SchedStrategy.PS, SchedStrategy.FCFS}
            idxIni = q_indices(i,1);
            idxEnd = q_indices(i,K) + Kic(i,K) - 1;
            blk = idxIni:idxEnd;
            ni = sum( x(blk) );
            if (gaussian || ~isempty(lldrow)) && ni > 0
                [h, dh] = fluid_capacity_closure(ni, nservers(i), sigma2(i), lldrow, false);
                Ci = [];
                if numel(covblk) >= i
                    Ci = covblk{i};
                end
                if isempty(Ci)
                    rates(blk) = x(blk)/ni * h;
                else
                    % THE SHARE AND THE CAPACITY ARE CLOSED JOINTLY. What the
                    % station clears is S_j*psi(N), and both factors move with
                    % N, so the product needs Cov(S_j,N)*psi'(n) on top of the
                    % two separate closures; see FLUID_SHARE_CLOSURE. With unit
                    % weights this is the DPS branch below.
                    [s, ~, cn] = fluid_share_closure(x(blk), ones(numel(blk),1), Ci);
                    rates(blk) = fluid_project_rate(s * h + dh * cn, x(blk), lldrow, h);
                end
            elseif ni > nservers(i) % case  min = ni handled by rates = x
                rates(blk) = x(blk)/ni * nservers(i);
            end
        case SchedStrategy.DPS %DPS
            % DPS is PS with a weighted share: the class-k coordinates get
            % w_k*x/ni of the station capacity psi(xi) instead of x/xi of it.
            % Do not guard the denominator with an ADDITIVE mean(w) term: it
            % never cancels, so the shares sum to 1 - mean(w)/ni and utilization
            % is depressed by that factor. The capacity is psi(xi) =
            % min(xi,c)*alpha(xi), not the full c, and ni > 0 guards the way
            % xi > 0 does in the PS/FCFS branch above, so equal weights reduce
            % DPS to PS identically.
            % The share itself is a RATIO, so evaluating it at the mean is a
            % separate closure from the min(): FLUID_SHARE_CLOSURE corrects it
            % at second order when a covariance block is supplied, and the
            % product of the two is closed jointly as in the PS branch.
            w(i,:) = w(i,:)/sum(w(i,:));

            lo = q_indices(i,1);
            hi = q_indices(i,K) + Kic(i,K) - 1;
            blk = lo:hi;
            wv = zeros(numel(blk),1);
            for k=1:K
                if enabled(i,k)
                    idx = (q_indices(i,k):(q_indices(i,k)+Kic(i,k)-1)) - lo + 1;
                    wv(idx) = w(i,k);
                end
            end
            xi = sum(x(blk));
            if xi > 0 && wv' * x(blk) > 0
                [psi, dpsi] = fluid_capacity_closure(xi, nservers(i), sigma2(i), lldrow, false);
                Ci = [];
                if numel(covblk) >= i
                    Ci = covblk{i};
                end
                [s, ~, cn] = fluid_share_closure(x(blk), wv, Ci);
                rates(blk) = fluid_project_rate(s * psi + dpsi * cn, x(blk), lldrow, psi);
            end
        case SchedStrategy.GPS
            % GPS splits the server by WEIGHT among the BACKLOGGED classes,
            % then equally among that class's own jobs. The share is a function
            % of the backlog indicator, so FLUID_GPS_SHARE closes it over the
            % 2^K patterns using P(X_k >= 1). No capacity term multiplies it:
            % GPS is single-server and the indicator already carries the idle
            % server, so the shares sum to 1 - P(station empty) by design.
            if nservers(i) > 1
                line_error('LINE:unsupported:MultiServer', mfilename,'Multi-server GPS stations are not supported yet.');
            end
            [xk, vk, blk_k] = local_class_moments(x, i, K, enabled, q_indices, Kic, covblk);
            wk = w(i,:)';
            sk = fluid_gps_share(xk, wk, vk);
            a = 1;
            if ~isempty(lldrow)
                a = fluid_lld_scaling(lldrow, sum(x(q_indices(i,1):(q_indices(i,K)+Kic(i,K)-1))));
            end
            for k = 1:K
                if enabled(i,k) && xk(k) > 0
                    rates(blk_k{k}) = x(blk_k{k})/xk(k) * sk(k) * a;
                end
            end
    end
end
end

function [xk, vk, blk_k] = local_class_moments(x, i, K, enabled, q_indices, Kic, covblk)
% per-class population and variance at station i, plus the coordinate blocks
xk = zeros(K,1);
vk = zeros(K,1);
blk_k = cell(K,1);
lo = q_indices(i,1);
Ci = [];
if numel(covblk) >= i
    Ci = covblk{i};
end
for k = 1:K
    if ~enabled(i,k)
        continue
    end
    blk_k{k} = q_indices(i,k):(q_indices(i,k)+Kic(i,k)-1);
    xk(k) = sum(x(blk_k{k}));
    if ~isempty(Ci)
        loc = blk_k{k} - lo + 1;
        vk(k) = max(0, sum(sum(Ci(loc,loc))));
    end
end
end
