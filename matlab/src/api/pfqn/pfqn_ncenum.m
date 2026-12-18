%{
%{
 % @file pfqn_ncenum.m
 % @brief Normalizing constant and mean measures by direct summation over the
 %        state space of a mixed open/closed limited load-dependent network.
%}
%}

%{
%{
 % @brief Normalizing constant and mean measures by direct summation over the
 %        state space of a mixed open/closed limited load-dependent network.
 %
 % Sums the BCMP product form term by term. Queueing station i holds the
 % occupancy vector n_i, with total |n_i|, and contributes
 %   f_i(n_i) = |n_i|! / prod_{j=1}^{|n_i|} a_i(j) * prod_r rho_ir^n_ir / n_ir!
 % where a_i(j) = mu(i,min(j,W)) is the limited load-dependent scaling (held
 % at its last column beyond W, all ones when W = 0), rho_ir = L(i,r) on a
 % closed chain and lambda(r)*L(i,r) on an open one. The delay contributes
 % prod_r Z(r)^n_0r / n_0r! over the closed chains. The sum runs over every
 % composition of each closed population N(r) across the stations it visits
 % (the delay included) and, on an open chain r, over n_ir = 0..cutoff(i,r) at
 % every station it visits: the infinite open state space is TRUNCATED there.
 %
 % Summation order. Within one station the open occupancies are summed first,
 % for every closed total t the station may hold, which is the same finite sum
 % rearranged by distributivity; the closed compositions are then enumerated
 % jointly. Nothing is computed by a recursion in the population. The cost is
 % prod_r C(N_r+m_r-1, m_r-1) closed states plus M * prod_r (cutoff+1) open
 % terms per closed total, so this is a reference method for small models.
 %
 % lG is log G(N) - log G(0), the closed-conditional constant that
 % pfqn_ncldmx reports, with G(0) the truncated open-only sum
 % prod_i sum_m f_i(m). On a closed model G(0) = 1 and lG is log G(N). An open
 % chain visiting the delay is an independent factor that cancels in the ratio,
 % and its delay queue length is lambda(r)*Z(r).
 %
 % XN on a closed chain is E[n_0r]/Z(r) when Z(r) > 0, else the departure rate
 % E[a_i(|n_i|) n_ir/|n_i|]/L(i,r) at the station of largest demand; on an open
 % chain it is lambda(r). QN and QZ are expectations under the same sum.
 %
 % Reference: F. Baskett, K. M. Chandy, R. R. Muntz, F. G. Palacios, "Open,
 % closed and mixed networks of queues with different classes of customers",
 % J. ACM 22(2):248-260, 1975.
 % @fn pfqn_ncenum(lambda, L, N, Z, mu, cutoff)
 % @param lambda Arrival rates (1 x R), zero on closed chains.
 % @param L Demands at the queueing stations (M x R), per unit of throughput.
 % @param N Populations (1 x R), Inf on open chains.
 % @param Z Delay demands (1 x R).
 % @param mu Limited load-dependent scalings (M x W), W >= 0.
 % @param cutoff Open-chain truncation, scalar or (M x R); read on open chains only.
 % @return lG Log of the closed-conditional normalizing constant.
 % @return XN Chain throughputs (1 x R).
 % @return QN Mean queue lengths at the queueing stations (M x R).
 % @return QZ Mean queue lengths at the delay (1 x R).
%}
%}
function [lG,XN,QN,QZ] = pfqn_ncenum(lambda,L,N,Z,mu,cutoff)
% [LG,XN,QN,QZ] = PFQN_NCENUM(LAMBDA,L,N,Z,MU,CUTOFF)

[M,R] = size(L);
lambda = reshape(lambda,1,R);
N = reshape(N,1,R);
if nargin < 4 || isempty(Z)
    Z = zeros(1,R);
end
Z = reshape(Z,1,R);
if nargin < 5 || isempty(mu)
    mu = zeros(M,0);
end
if nargin < 6 || isempty(cutoff)
    cutoff = Inf;
end
if isscalar(cutoff)
    cutoff = cutoff * ones(M,R);
end
if ~isequal(size(cutoff),[M,R])
    line_error('LINE:input:Argument', mfilename, 'cutoff must be a scalar or an %d x %d matrix (stations x chains).', M, R);
end
if size(mu,1) ~= M
    line_error('LINE:input:Argument', mfilename, 'mu must have one row per queueing station (%d).', M);
end
if any(L(:) < 0) || any(Z < 0) || any(lambda < 0) || any(mu(:) <= 0)
    line_error('LINE:input:Argument', mfilename, 'pfqn_ncenum requires nonnegative demands, think times and arrival rates, and positive load-dependent scalings.');
end

isOpen = isinf(N);
if any(lambda(~isOpen) > 0)
    line_error('LINE:input:Argument', mfilename, 'An arrival rate cannot be specified on a closed chain.');
end
Nc = N; Nc(isOpen) = 0;
if any(Nc < 0) || any(abs(Nc - round(Nc)) > 0)
    line_error('LINE:input:Argument', mfilename, 'pfqn_ncenum requires nonnegative integer closed populations.');
end
Nc = round(Nc);

rho = L;
rho(:,isOpen) = L(:,isOpen) .* repmat(lambda(isOpen),M,1);
openActive = (rho > 0) & repmat(isOpen,M,1);
if any(~isfinite(cutoff(openActive))) || any(cutoff(openActive) < 0)
    line_error('LINE:input:Argument', mfilename, ['Method enum truncates every open chain at options.cutoff jobs per station and chain, ' ...
        'and this model has an open chain with a non-finite cutoff. Set options.cutoff to a finite value.']);
end
cutoff(openActive) = round(cutoff(openActive));

Ntot = sum(Nc);
logrho = log(rho);
logrho(rho == 0) = 0; % multiplied by a zero count only

%% Per station: sum the open box for every closed total t = 0..Ntot
W = size(mu,2);
logPhi = zeros(M, Ntot+1);   % log sum_m f_i over the open box, closed part factored out
Eopen  = zeros(M, Ntot+1, R); % E[m_r | t] under the open box
Erate  = zeros(M, Ntot+1);   % E[a_i(n)/n | t], n = t + |m|, used for t >= 1
for i = 1:M
    oi = find(openActive(i,:));
    if isempty(oi)
        mbox = zeros(1,0);
    else
        grids = cell(1,numel(oi));
        for k = 1:numel(oi)
            grids{k} = 0:cutoff(i,oi(k));
        end
        [grids{:}] = ndgrid(grids{:});
        mbox = zeros(numel(grids{1}), numel(oi));
        for k = 1:numel(oi)
            mbox(:,k) = grids{k}(:);
        end
    end
    s = sum(mbox,2);
    if isempty(oi)
        s = 0;
        logp = 0;
    else
        logp = mbox * logrho(i,oi)' - sum(gammaln(mbox+1),2);
    end
    nmax = Ntot + max(s);
    % logA(n+1) = sum_{j=1}^{n} log a_i(j)
    if W == 0
        a = ones(1,nmax);
    else
        a = mu(i, min(1:nmax, W));
    end
    logA = [0, cumsum(log(a))];
    for t = 0:Ntot
        n = t + s;
        lw = gammaln(n+1) - logA(n+1)' + logp;
        lmax = max(lw);
        w = exp(lw - lmax);
        sw = sum(w);
        logPhi(i,t+1) = lmax + log(sw);
        for k = 1:numel(oi)
            Eopen(i,t+1,oi(k)) = (w' * mbox(:,k)) / sw;
        end
        if t >= 1
            Erate(i,t+1) = (w' * (a(n)' ./ n)) / sw;
        end
    end
end

%% Closed compositions, per chain, over the stations it visits plus the delay
closedR = find(~isOpen & Nc > 0);
nC = numel(closedR);
comp = cell(1,nC);    % rows: compositions over the M stations and the delay (column M+1)
pre  = cell(1,nC);    % per-row log of prod_i rho^k/k! times Z^k0/k0!
for c = 1:nC
    r = closedR(c);
    sup = find(rho(:,r) > 0)';
    if Z(r) > 0
        sup = [sup, M+1]; %#ok<AGROW>
    end
    if isempty(sup)
        line_error('LINE:input:Argument', mfilename, 'Closed chain %d has a positive population but no station with positive demand.', r);
    end
    K = multichoose(numel(sup), Nc(r));
    full = zeros(size(K,1), M+1);
    full(:,sup) = K;
    comp{c} = full;
    lw = [logrho(:,r); log(max(Z(r),realmin))]';
    pre{c} = full * lw' - sum(gammaln(full+1),2);
end

%% Joint enumeration: class 1 vectorized, the others by odometer
G = 0; ref = -Inf;
QC = zeros(M+1, R);  % sum w * n_ir over closed chains (row M+1 = delay)
QO = zeros(M, R);    % sum w * E[m_r | t_i] over open chains
XR = zeros(M, R);    % sum w * n_ir * E[a_i(n)/n | t_i]
if nC == 0
    blockRows = 1;
    sizes = [];
else
    blockRows = size(comp{1},1);
    sizes = cellfun(@(x) size(x,1), comp(2:end));
end
idx = ones(1, max(nC-1,0));
done = false;
nblock = 0;
while ~done
    nblock = nblock + 1;
    if mod(nblock,256) == 0 && lineTimeoutExceeded()
        line_error('LINE:numerical:Timeout', mfilename, 'Enumeration exceeded the wall-clock time budget (options.timeout).');
    end
    % closed counts of this block: B rows x (M+1) per closed chain
    if nC == 0
        tot = zeros(1, M);
        lw = 0;
    else
        tot = comp{1}(:,1:M);
        lw = pre{1};
        for c = 2:nC
            row = comp{c}(idx(c-1),:);
            tot = tot + repmat(row(1:M), blockRows, 1);
            lw = lw + pre{c}(idx(c-1));
        end
    end
    for i = 1:M
        lw = lw + logPhi(i, tot(:,i)+1)';
    end
    bmax = max(lw);
    if bmax > ref
        scale = exp(ref - bmax);
        G = G * scale; QC = QC * scale; QO = QO * scale; XR = XR * scale;
        ref = bmax;
    end
    w = exp(lw - ref);
    sw = sum(w);
    G = G + sw;
    for c = 1:nC
        r = closedR(c);
        if c == 1
            kr = comp{1};
            QC(:,r) = QC(:,r) + (w' * kr)';
        else
            kr = repmat(comp{c}(idx(c-1),:), blockRows, 1);
            QC(:,r) = QC(:,r) + sw * comp{c}(idx(c-1),:)';
        end
        for i = 1:M
            if rho(i,r) > 0
                XR(i,r) = XR(i,r) + w' * (kr(:,i) .* Erate(i, tot(:,i)+1)');
            end
        end
    end
    for i = 1:M
        for r = find(openActive(i,:))
            QO(i,r) = QO(i,r) + w' * Eopen(i, tot(:,i)+1, r)';
        end
    end
    % advance the odometer over chains 2..nC
    done = true;
    for c = 1:numel(idx)
        if idx(c) < sizes(c)
            idx(c) = idx(c) + 1;
            done = false;
            break
        end
        idx(c) = 1;
    end
end

lGN = ref + log(G);
lG0 = sum(logPhi(:,1));
lG = lGN - lG0;

QN = zeros(M,R);
QZ = zeros(1,R);
XN = zeros(1,R);
QN(:,closedR) = QC(1:M,closedR) / G;
QZ(closedR) = QC(M+1,closedR) / G;
QN(:,isOpen) = QO(:,isOpen) / G;
QZ(isOpen) = lambda(isOpen) .* Z(isOpen);
XN(isOpen) = lambda(isOpen);
for r = closedR
    if Z(r) > 0
        XN(r) = QZ(r) / Z(r);
    else
        [~,istar] = max(rho(:,r));
        XN(r) = XR(istar,r) / G / L(istar,r);
    end
end
end
