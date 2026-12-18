%{
%{
 % @file pfqn_explicit.m
 % @brief Explicit closed-form normalizing constant of a multiclass closed network.
%}
%}

%{
%{
 % @brief Explicit closed-form normalizing constant of a multiclass closed network.
 %
 % Evaluates the two explicit expressions of Casale, "Accelerating Performance
 % Inference over Closed Systems by Asymptotic Methods", ACM SIGMETRICS 2017,
 % Eqs. (15) and (16). Both instantiate the divided-difference form of
 % Corollary 3.2,
 %
 %    G(N) = sum_{0<=t<=N} (-1)^(|N|-|t|)/(N_1!...N_R!) prod_r nchoosek(N_r,t_r) g_t(|N|)
 %
 % by substituting a closed form for the single-class constant g_t(|N|) at the
 % induced demands theta_k(t) = sum_r t_r L(k,r):
 %
 %  Eq. (15), induced demands PAIRWISE DISTINCT. Gordon's partial-fraction
 %  formula g_t(|N|) = sum_k theta_k^(|N|+K-1) / prod_{i~=k}(theta_k-theta_i),
 %  with the convention 0/0 = 0. It is O(K) per term of the outer sum.
 %
 %  Eq. (16), induced demands REDUNDANT (repeated). With K' distinct induced
 %  demands theta_j of multiplicity m_j, the general partial-fraction
 %  expansion is used instead,
 %
 %    g_t(|N|) = sum_j (-1)^(m_j-1) theta_j^(|N|+K-m_j)
 %               * sum_{r>=0, |r|=m_j-1} (-1)^r_j nchoosek(|N|+r_j,r_j)
 %                 prod_{k~=j} nchoosek(m_k+r_k-1,r_k) theta_k^r_k / (theta_j-theta_k)^(m_k+r_k)
 %
 %  which reduces to Eq. (15) when every m_j is one. It costs
 %  sum_j nchoosek(K'+m_j-2,m_j-1) evaluations per term of the outer sum.
 %
 % The choice between the two is automatic: the induced demands are scanned
 % over every t of the outer sum and Eq. (16) is used as soon as two of them
 % are closer than tol relative to the largest induced demand at that t,
 % Eq. (15) otherwise. tol defaults to machine precision (eps).
 %
 % THINK TIME. Infinite servers enter through Corollary 3.4: applying the
 % finite difference (13) to the integrand of Eq. (20) leaves the same outer
 % sum, with g_t(|N|) the single-class constant of K queues at theta_k(t) and
 % one delay of demand z_t = sum_r t_r Z(r). Integrating v out of Eq. (20) at
 % R=1 gives that constant as the convolution
 %
 %    g_t(|N|) = sum_{m=0..|N|} z_t^m/m! * gq_t(|N|-m),   gq_t(0) = 1,
 %
 % of the delay term with the queue-only constant gq_t, which Eqs. (15) and
 % (16) give in closed form. The convolution has positive weights, so it adds
 % no cancellation of its own. Several delays add up into one, as their
 % demands do. Load-dependent rates need pfqn_explicit_ld, which keeps this
 % closed form as its inner kernel, or pfqn_divdiff_ld, which generalizes the
 % outer sum over a recursion instead.
 %
 % NUMERICS. Both expressions alternate in sign with terms far larger than the
 % result, so they are evaluated as signed log-sum-exps: this removes the
 % floating-point RANGE problem but not the cancellation, which is what makes
 % multiprecision arithmetic necessary on all but small models. The fourth
 % output reports the decimal digits lost, and a warning is raised once the
 % loss exceeds what double precision carries.
 %
 % SINGLE CLASS. At R=1 the multiclass constant IS the single-class constant
 % at demands L, so the outer sum is skipped: g_t(N) = t^N g_1(N) and
 % sum_t (-1)^(N-t) t^N/(t!(N-t)!) = S(N,N) = 1. Running the difference anyway
 % would add N alternating terms, and their cancellation, to a closed form that
 % carries none of them. What is left is O(K^2) work at any population, which is
 % why the single-class route is the cheap one on large N.
 %
 % @fn pfqn_explicit(L, N, tol, method, maxloss, Z)
 % @param L Service demand matrix (KxR) of single-server load-independent queues.
 % @param N Population vector (1xR).
 % @param tol Relative tolerance declaring two induced demands redundant (default: eps).
 % @param method 'auto' (default), 'distinct' to force Eq. (15), 'repeated' to force Eq. (16).
 % @param maxloss Cancellation budget in decimal digits. Finite values turn the
 %        warnings into a silent REFUSAL (lG=NaN) once the budget is exceeded,
 %        for callers that hold a fallback; default Inf keeps the warnings.
 % @param Z Think time vector (1xR or DxR), the delay of Corollary 3.4 (default: none).
 % @return lG Logarithm of the normalizing constant.
 % @return G Normalizing constant.
 % @return method Expression actually used, 'distinct' (Eq. 15) or 'repeated' (Eq. 16).
 % @return lossDigits Decimal digits lost to cancellation.
%}
%}
function [lG,G,method,lossDigits] = pfqn_explicit(L,N,tol,method,maxloss,Z)
N = N(:)';
R = length(N);
lossDigits = 0;
if nargin<6 || isempty(Z)
    Z = zeros(1,R);
end
Z = sum(Z,1); % several delays act as one, their demands add up
if nargin<3 || isempty(tol)
    tol = eps; % machine precision, the tolerance is relative to max(theta)
end
if nargin<5 || isempty(maxloss)
    maxloss = Inf; % warn rather than refuse, the caller has nowhere else to go
end
if nargin<4 || isempty(method)
    method = 'auto';
end
if ~any(strcmp(method,{'auto','distinct','repeated'}))
    line_error('LINE:unsupported:Method', mfilename,'Unrecognized method, use ''auto'', ''distinct'' (Eq. 15) or ''repeated'' (Eq. 16).');
end
if sum(N)<0
    lG = -Inf; G = 0; method = 'distinct';
    return
end
if sum(N)==0
    lG = 0; G = 1; method = 'distinct';
    return
end
if numel(Z) ~= R
    line_error(mfilename,'the think time vector must have one entry per class of N.');
end
if any(Z<0)
    line_error(mfilename,'the think times must be nonnegative.');
end
if isempty(L)
    % no queue: the delay alone, G = prod_r Z_r^N_r / N_r!
    if any(Z==0 & N>0)
        lG = -Inf;
    else
        lG = sum(N(N>0).*log(Z(N>0))) - sum(factln(N));
    end
    G = exp(lG); method = 'distinct';
    return
end
if size(L,2) ~= R
    line_error(mfilename,'the demand matrix must have one column per class of N.');
end
if any(L(:)<0)
    line_error(mfilename,'the demand matrix must be nonnegative.');
end
[K,~] = size(L);
Nt = sum(N);

% ---- redundancy scan: are the induced demands pairwise distinct at every t? ----
isRedundant = false;
if R==1
    % the induced demands at t are t*L, so both the tie structure and the
    % relative tolerance are those of L itself, at every t at once
    th = sort(L(:,1));
    scale = th(end);
    isRedundant = scale>0 && any(diff(th) <= tol*scale);
else
    t = pprod(N);
    while t>=0
        if sum(t)>0
            th = sort(L*t(:));
            scale = th(end);
            % scale==0 leaves every induced demand at zero, so g_t(|N|)=0 at
            % sum(N)>0 and the term takes no part in the sum
            if scale>0 && any(diff(th) <= tol*scale)
                isRedundant = true;
                break
            end
        end
        t = pprod(t,N);
    end
end
switch method
    case 'auto'
        if isRedundant
            method = 'repeated';
        else
            method = 'distinct';
        end
    case 'distinct'
        if isRedundant
            line_error(mfilename,'Eq. (15) requires pairwise distinct induced demands, but two of them agree to within tol. Use ''auto'' or ''repeated''.');
        end
end

if R==1
    % ---- single class: the divided difference is the identity, evaluate g ----
    % The multiclass constant at R=1 is the single-class constant at demands L,
    % so there is nothing for the difference to extract; see the header note.
    [lG,sgn,lossDigits] = explicit_gdelay(L(:,1),Nt,K,Z,method,tol);
else
    % ---- outer divided-difference sum over 0 <= t <= N ----
    nterms = prod(N+1);
    lterm = -Inf(nterms,1);
    sterm = zeros(nterms,1);
    innerLoss = 0;
    idx = 0;
    t = pprod(N);
    while t>=0
        idx = idx + 1;
        if sum(t)>0
            th = L*t(:);
            zt = Z*t(:);
            if max(th)>0 || zt>0
                [lg,sg,dl] = explicit_gdelay(th,Nt,K,zt,method,tol);
                innerLoss = max(innerLoss,dl);
                if sg~=0
                    lterm(idx) = lg - sum(factln(t)) - sum(factln(N-t));
                    sterm(idx) = sg*(-1)^(Nt-sum(t));
                end
            end
        end
        t = pprod(t,N);
    end

    [lG,sgn,lossDigits] = explicit_signedlogsumexp(lterm,sterm);
    lossDigits = max(lossDigits,innerLoss);
end
% A caller that named a cancellation budget has a fallback and wants a verdict,
% not a warning: refuse quietly. lossDigits is Inf when the sum vanished
% identically, which is a total loss rather than a legitimate G=0.
if isfinite(maxloss) && (sgn<0 || lossDigits>maxloss)
    lG = NaN; G = NaN;
    return
end
if sgn==0
    lG = -Inf; G = 0;
    return
elseif sgn<0
    line_warning(mfilename,'The explicit expression returned a negative value, double precision is exhausted by cancellation (%.1f digits lost). Multiprecision arithmetic is required.\n',lossDigits);
    lG = NaN; G = NaN;
    return
end
G = exp(lG);
if lossDigits > 15
    line_warning(mfilename,'Cancellation has consumed about %.1f decimal digits, more than double precision carries. The result is unreliable, multiprecision arithmetic is required.\n',lossDigits);
end
end

% Single-class constant of K queues at demands th and one delay of demand z,
% population Nt: Corollary 3.4 of Casale (SIGMETRICS 2017) at R=1, i.e. the
% convolution sum_m z^m/m! gq(Nt-m) of the delay term with the queue-only
% constant gq of Eq. (15) or (16). gq(0) = 1 is taken exactly rather than read
% off the partial fraction, and z = 0 leaves the m = 0 term alone.
function [lg,sg,lossDigits] = explicit_gdelay(th,Nt,K,z,method,tol)
if z<=0
    mmax = 0;
else
    mmax = Nt;
end
lterm = -Inf(mmax+1,1);
sterm = zeros(mmax+1,1);
lossDigits = 0;
for m=0:mmax
    n = Nt-m;
    if n==0
        lq = 0; sq = 1; dl = 0;
    elseif strcmp(method,'distinct')
        [lq,sq,dl] = explicit_gdistinct(th,n,K);
    else
        [lq,sq,dl] = explicit_grepeated(th,n,K,tol);
    end
    lossDigits = max(lossDigits,dl);
    if sq~=0
        if m>0
            lterm(m+1) = lq + m*log(z) - factln(m);
        else
            lterm(m+1) = lq;
        end
        sterm(m+1) = sq;
    end
end
if mmax==0
    lg = lterm(1); sg = sterm(1);
    if sg==0
        lg = -Inf;
    end
    return
end
[lg,sg,dl] = explicit_signedlogsumexp(lterm,sterm);
lossDigits = max(lossDigits,dl);
end
