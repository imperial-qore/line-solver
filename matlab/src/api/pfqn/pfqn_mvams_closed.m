%{
%{
 % @file pfqn_mvams_closed.m
 % @brief Memory-bounded exact MVA for closed networks with multiserver stations.
%}
%}

%{
%{
 % @brief Memory-bounded exact MVA for closed networks with multiserver stations.
 % @fn pfqn_mvams_closed(L, N, Z, mi, S)
 % @param L Service demand matrix (M x R).
 % @param N Closed population vector (1 x R), non-negative integers.
 % @param Z Think time vector (1 x R), or a matrix whose rows are summed (default: zeros).
 % @param mi Replication factors (M x 1) with the PFQN_MVA meaning: station i is
 %        mi(i) identical copies of per-copy demand L(i,:), and QN, CN aggregate
 %        over the copies. Integer at any station with more than one server
 %        (default: ones).
 % @param S Number of servers per station (M x 1), positive integers or Inf
 %        (default: ones). A station with S >= sum(N) never queues.
 % @return XN Class throughputs (1 x R).
 % @return QN Mean queue lengths (M x R), aggregated over copies.
 % @return UN Busy probability 1-p_i(0|N) of one copy (M x 1), the convention of
 %         PFQN_MVALD and of the PFQN_MVAMS closed multiserver branch; for a
 %         single server it is the utilization.
 % @return CN Residence times (M x R), aggregated over copies.
 % @return lG Logarithm of the normalizing constant.
 % @return P0 p_i(0|N) per station (M x 1), computed without subtraction.
%}
%}
function [XN,QN,UN,CN,lG,P0] = pfqn_mvams_closed(L,N,Z,mi,S)
% [XN,QN,UN,CN,LG,P0] = PFQN_MVAMS_CLOSED(L,N,Z,MI,S)
%
% Reiser (1981), "Mean-value analysis and convolution method for
% queue-dependent servers in closed queueing networks", Performance
% Evaluation 1, 7-18. The queue-dependent MVA of Sec. 4 restricted to limited
% queue-dependent servers (Sec. 6.4): a station with c servers keeps only
% its marginals p_i(j|n), j=0..c-1, and
%
%   W_ir(n) = D_ir/c (1 + Q_i(n-1_r) + sum_{j=0}^{c-2} (c-1-j) p_i(j|n-1_r))
%   p_i(j|n) = (1/j) sum_r D_ir X_r(n) p_i(j-1|n-1_r),   j = 1..c-1.
%
% Single-server and delay stations keep no marginals. p_i(0|n) is never
% obtained as 1 - sum_j p_i(j|n) (Reiser eq. 24, which loses all accuracy
% once the station is a bottleneck, Chandy-Sauer); it follows from the
% complement-system relation (Reiser eq. 27) in its multichain form
%
%   p_i(0|n) = p_i(0|n-1_r) X_r(n) / X_r^[i](n),   any r with n_r > 0,
%
% which holds because p_i(0|n) = G^[i](n)/G(n) and X_r(n) = G(n-1_r)/G(n).
% The complement of a multiserver station still contains the other
% multiservers, so every sub-network obtained by removing copies of
% multiserver stations is solved in the same sweep (Reiser Sec. 6.5 calls
% this the nested complement solution); each sub-network needs only the
% sub-networks with one copy fewer, which the sweep has already evaluated at
% the same population. Every quantity is then a sum or product of
% non-negative numbers.
%
% The lattice is swept by total population level and only two levels are
% kept, so the state is O(B * maxlev * (R + M + sum_i c_i)) numbers, where
% maxlev is the size of the largest level {n : |n| = l, 0 <= n <= N} and
% B = prod_i (mi(i)+1) over the multiserver stations (1 < c_i < sum(N)),
% i.e. 2^K for K multiserver stations without replicas. PFQN_MVALD stores
% M*(sum(N)+1)*prod(N+1).
%
% p_i(0|N) of a delay station (needed for UN), and of a single server when
% P0 is requested, comes from the log normalizing constant of its own
% complement network, exp(lG^[i] - lG).

[M,R] = size(L);
N = N(:)';
if any(~isfinite(N)) || any(N < 0) || any(N ~= round(N))
    line_error('LINE:input:Argument', mfilename, 'N must be a vector of non-negative integers.');
end
if nargin < 3 || isempty(Z)
    Z = zeros(1,R);
elseif size(Z,1) > 1
    Z = sum(Z,1);
end
Z = Z(:)';
if nargin < 4 || isempty(mi)
    mi = ones(M,1);
end
mi = mi(:);
if nargin < 5 || isempty(S)
    S = ones(M,1);
end
S = S(:);
if any(S < 1) || any(isfinite(S) & S ~= round(S))
    line_error('LINE:input:Argument', mfilename, 'S must hold positive integers or Inf.');
end
if any(mi < 0) || any(S > 1 & mi ~= round(mi))
    line_error('LINE:input:Argument', mfilename, ['Replication factors must be non-negative, ' ...
        'and integer at stations with more than one server.']);
end
[XN,QN,UN,CN,lG,P0] = mvams_closed_kernel(L,N,Z,mi,S,nargout >= 6);
end

function [XN,QN,UN,CN,lG,P0] = mvams_closed_kernel(L,N,Z,mi,S,wantP0)
[M,R] = size(L);
Nt = sum(N);
XN = zeros(1,R);
QN = zeros(M,R);
CN = zeros(M,R);
UN = zeros(M,1);
P0 = ones(M,1);
lG = 0;
if Nt == 0
    for r = 1:R
        CN(:,r) = L(:,r).*mi;
    end
    return
end

% station roles at this population
isdelay = isinf(S) | (S > 1 & S >= Nt);   % never more jobs than servers
ss = find(~isdelay & S == 1)';
dl = find(isdelay)';
ms = find(~isdelay & S > 1 & mi > 0)';
K = numel(ms);
cms = S(ms)';

% sub-networks: number of copies kept of each multiserver station, in
% mixed radix, so that removing one copy of ms(k) lowers the index by stride(k)
radix = mi(ms)' + 1;
stride = ones(1,K);
for k = 2:K
    stride(k) = stride(k-1)*radix(k-1);
end
NB = prod(radix);
copies = zeros(NB,K);
for b = 1:NB
    rr = b - 1;
    for k = 1:K
        copies(b,k) = mod(rr, radix(k));
        rr = floor(rr / radix(k));
    end
end
btop = NB;

if mvams_closed_degenerate(L,N,Z,mi)
    line_error('LINE:input:Argument', mfilename, ...
        'A class with jobs has neither think time nor demand at any station.');
end

% cnt(q+1,s+1): population vectors over the first q classes with sum s
cnt = zeros(R+1,Nt+1);
cnt(1,1) = 1;
for r = 1:R
    for s = 0:Nt
        lo = max(0, s - N(r));
        cnt(r+1,s+1) = sum(cnt(r,(lo:s)+1));
    end
end
Cc = cumsum(cnt,2);

% level 0
Pprev = zeros(1,R);
Qprev = cell(NB,1);
pprev = cell(NB,K);
for b = 1:NB
    Qprev{b} = zeros(1,M);
    for k = 1:K
        if copies(b,k) > 0
            pprev{b,k} = [1, zeros(1,cms(k)-1)];
        end
    end
end
jw = cell(1,K);   % weights c-1-j for j = 0..c-2
for k = 1:K
    jw{k} = (cms(k)-1:-1:1)';
end
cumN = cumsum(N);
offs = [0, cumN(1:end-1)];
Wtop = zeros(M,R);
Xlev = cell(NB,1);

for lev = 1:Nt
    % population vectors of this level, ordered by MVAMS_CLOSED_RANK
    cand = zeros(0,R);
    for r = 1:R
        okc = Pprev(:,r) < N(r);
        if any(okc)
            Pc = Pprev(okc,:);
            Pc(:,r) = Pc(:,r) + 1;
            cand = [cand; Pc]; %#ok<AGROW>
        end
    end
    nL = cnt(R+1,lev+1);
    P = zeros(nL,R);
    P(mvams_closed_rank(cand,Cc)+1,:) = cand;
    idxPrev = zeros(nL,R);   % row of n-1_r in the previous level, 0 if n_r = 0
    for r = 1:R
        okr = P(:,r) > 0;
        Pm = P(okr,:);
        Pm(:,r) = Pm(:,r) - 1;
        idxPrev(okr,r) = mvams_closed_rank(Pm,Cc) + 1;
    end

    Xlev = cell(NB,1);
    Qcur = cell(NB,1);
    pcur = cell(NB,K);
    for b = 1:NB
        mult = mi';
        for k = 1:K
            mult(ms(k)) = copies(b,k);
        end
        absent = (mult <= 0);
        X = zeros(nL,R);
        Qn = zeros(nL,M);
        Qp = Qprev{b};
        keepW = (b == btop) && (lev == Nt);
        for r = 1:R
            okr = P(:,r) > 0;
            if ~any(okr)
                continue
            end
            pr = idxPrev(okr,r);
            W = zeros(numel(pr),M);
            if ~isempty(ss)
                W(:,ss) = L(ss,r)' .* (1 + Qp(pr,ss));
            end
            if ~isempty(dl)
                W(:,dl) = repmat(L(dl,r)', numel(pr), 1);
            end
            for k = 1:K
                if copies(b,k) > 0
                    m = ms(k);
                    c = cms(k);
                    pp = pprev{b,k};
                    W(:,m) = (L(m,r)/c) * (1 + Qp(pr,m) + pp(pr,1:c-1)*jw{k});
                end
            end
            % a station with no copies holds nothing
            W(:,absent) = 0;
            xr = P(okr,r) ./ (Z(r) + W*mult');
            X(okr,r) = xr;
            % a class with no demand in a complement sub-network has X = Inf
            % there and contributes nothing to any queue
            contrib = xr .* W;
            contrib(W == 0) = 0;
            Qn(okr,:) = Qn(okr,:) + contrib;
            if keepW
                Wtop(:,r) = W(1,:)';
            end
        end
        for k = 1:K
            if copies(b,k) == 0
                continue
            end
            m = ms(k);
            c = cms(k);
            pp = pprev{b,k};
            pm = zeros(nL,c);
            for r = 1:R
                if L(m,r) <= 0
                    continue
                end
                okr = P(:,r) > 0;
                if ~any(okr)
                    continue
                end
                pr = idxPrev(okr,r);
                pm(okr,2:c) = pm(okr,2:c) + (L(m,r)*X(okr,r)) .* pp(pr,1:c-1);
            end
            pm(:,2:c) = pm(:,2:c) ./ (1:c-1);
            % complement-system relation (Reiser eq. 27), multichain form,
            % along the class with the largest complement throughput, so that
            % a class absent from the complement (X = Inf) gives p(0) = 0
            Xc = Xlev{b - stride(k)};
            Xsel = Xc;
            Xsel(P == 0) = -Inf;
            [~,rs] = max(Xsel,[],2);
            lin = sub2ind([nL,R], (1:nL)', rs);
            xc = Xc(lin);
            ratio = X(lin) ./ xc;
            ratio(isinf(xc)) = 0;
            pm(:,1) = pp(idxPrev(lin),1) .* ratio;
            pcur{b,k} = pm;
        end
        Xlev{b} = X;
        Qcur{b} = Qn;
    end

    % log G along the path that fills class 1, then class 2, ..., as PFQN_MVALD
    q = find(cumN >= lev, 1, 'first');
    pathpop = min(N, max(0, lev - offs));
    prow = mvams_closed_rank(pathpop,Cc) + 1;
    lG = lG - log(Xlev{btop}(prow,q));

    Pprev = P;
    Qprev = Qcur;
    pprev = pcur;
end

Xf = Xlev{btop}(1,:);
XN = Xf;
for r = 1:R
    if N(r) > 0
        CN(:,r) = mi .* Wtop(:,r);
        QN(:,r) = Xf(r) * CN(:,r);
    else
        CN(:,r) = L(:,r).*mi;   % an absent class, as in PFQN_MVA
    end
end
% a single server is busy with the utilization of one copy
UN(ss) = L(ss,:) * Xf';
for k = 1:K
    m = ms(k);
    P0(m) = pprev{btop,k}(1,1);
    UN(m) = 1 - P0(m);
end
% p_i(0|N) from the complement network: delays always (UN), single servers
% only when P0 is requested
if wantP0
    need = [dl, ss];
else
    need = dl;
end
for i = need
    if mi(i) <= 0
        P0(i) = 1;
        UN(i) = 0;
        continue
    end
    if ~isdelay(i) && mi(i) < 1
        % a fraction of one single-server copy has no complement: its empty
        % probability is 1 - U, the only quantity defined there
        P0(i) = 1 - UN(i);
        continue
    end
    mic = mi;
    mic(i) = mic(i) - 1;
    if mvams_closed_degenerate(L,N,Z,mic)
        p0 = 0;
    else
        [~,~,~,~,lGc] = mvams_closed_kernel(L,N,Z,mic,S,false);
        p0 = exp(lGc - lG);
    end
    P0(i) = p0;
    if isdelay(i)
        UN(i) = 1 - p0;
    end
end
UN(mi <= 0) = 0;
end

function rk = mvams_closed_rank(P,Cc)
% 0-based rank of each row of P within its population level. Rows are
% ordered lexicographically on (n_R, ..., n_2); the rank is
% sum_{r>=2} [C(r-1 classes, S_r) - C(r-1 classes, S_r - n_r)],
% S_r = n_1 + ... + n_r, with C the prefix sum of the level counts.
R = size(P,2);
Sc = cumsum(P,2);
rk = zeros(size(P,1),1);
for r = 2:R
    rk = rk + reshape(Cc(r, Sc(:,r)+1), [], 1) - reshape(Cc(r, Sc(:,r)-P(:,r)+1), [], 1);
end
end

function tf = mvams_closed_degenerate(L,N,Z,mult)
% a class with jobs, no think time and no demand at any present station
if isempty(L)
    cload = zeros(1,numel(N));
else
    cload = sum(L .* mult(:), 1);
end
tf = any(N > 0 & Z <= 0 & cload <= 0);
end
