function PH = kpcfit_ph_manual(E,varargin)
%  ** beta version **
%
%  PH = kpcfit_ph_manual(E,'option1','val1','option2','val2',...)
%
% DESCRIPTION
% Fit phase-type (PH) process using Kronecker Product Composition (KPC)
% method
%
% The PH is the Kronecker product composition (KPC) of NumPHs PH(2)
% distributions (Casale, Zhang, Smirni, "KPC-Toolbox: Simple yet effective
% trace fitting using Markovian arrival processes", QEST 2008). The k-th
% moment of a KPC is prod_j E_k(PH_j) / (k!)^(NumPHs-1); for PH blocks
% (alpha_j, T_j) it is the PH (kron(alpha_j), -kron(T_j)). The first block is
% an acyclic PH(2) (a hyperexponential with 'WantHyper'), the next NumPHs-2
% are hyperexponential H2, and the LAST block is the H2 solved in closed form
% so that the composition matches E(1), E(2), E(3) exactly. The free
% parameters, the initial probability and the log10 rate ratio of each of
% the first NumPHs-1 blocks, are chosen by fmincon to minimise sum_k |log10 E(k) - log10 Ehat(k)| over the first
% NumMoms moments, subject to the last block existing (SCV >= 1 and
% E3 >= 3/2 E2^2/E1). A diagonal D0 in every block after the first keeps
% the composition a valid PH. The starting point is drawn with rand, so the
% result depends on the rng state, but it is a fit of E.
%
% INPUT
%
% E            - vector of moments of consecutive order to be fitted (at
%                least three)
%
% EXAMPLE
%
% S % trace
% E = [];
% for k=1:6 E(k)=mean(S.^k); end
% PH = kpcfit_ph_manual(E);
%
% OPTION LIST
% 'WantHyper'  - boolean, if true returns hyper-exponential distribution
% 'NumStates'  - integer, number of states of the PH distribution, a power
%                of 2 equal to 2^NumPHs, default: 4
% 'NumPHs'     - integer, number of PH(2)s to be composed, default:
%                log2(NumStates) (i.e., 2 and PH(4))
% 'NumMoms'    - integer, moments considered in the moment matching problem, default: 6
% 'MaxIterMM'  - integer, maximum number of iterations for a single moment-matching fitting run

%% options
OptionNames = [
    'WantHyper ';
    'NumStates ';
    'NumPHs    ';
    'NumMoms   ';
    'MaxIterMM ';
    ];

OptionTypes = [
    'numeric';
    'numeric';
    'numeric';
    'numeric';
    'numeric'];

OptionValues = [];
for i = 1:size(OptionNames,1)
    options.(deblank(OptionNames(i,:)))=[];
end

% Default settings
options.WantHyper = false;
options.NumStates = 4;
options.NumPHs = [];
options.NumMoms = 6;
options.MaxIterMM = 100;

% Parse optional parameters (ParseOptPara would silently drop a logical value
% given to a 'numeric' option such as WantHyper)
for i = 2:2:numel(varargin)
    if islogical(varargin{i})
        varargin{i} = double(varargin{i});
    end
end
options=ParseOptPara(options,OptionNames,OptionTypes,OptionValues,varargin);
if mod(options.NumStates,2) ~= 0
    error('kpcfit_ph: number of states must be multiple of 2');
end
if isempty(options.NumPHs)
    options.NumPHs = round(log2(options.NumStates));
end
if options.NumPHs < 2 || 2^options.NumPHs ~= options.NumStates
    line_error('LINE:input:Argument', mfilename, sprintf(['a composition of NumPHs PH(2)s has 2^NumPHs states: ' ...
        'NumStates=%d and NumPHs=%d are inconsistent (NumPHs >= 2)'], options.NumStates, options.NumPHs));
end
E = E(:)';
if numel(E) < 3
    line_error('LINE:input:Argument', mfilename, 'at least three moments are needed: the last block matches E(1), E(2), E(3)');
end
J = options.NumPHs;
K = min(options.NumMoms, numel(E));
%
TOL=1e-10;
FEASTOL=1e-9; % relative slack on the existence of the last block
wstate = warning('off','all'); % fmincon and inv may warn on ill-conditioned trial points
restorewarn = onCleanup(@() warning(wstate)); %#ok<NASGU> also on an error path
optimoptions = optimset('Algorithm','active-set', ...
    'LargeScale','off', ...
    'MaxIter',options.MaxIterMM, ...
    'MaxFunEvals',1e10,  ...
    'MaxSQPIter',500,  ...
    'TolCon',TOL,  ...
    'Display','off', ...
    'OutputFcn',@kpcfit_ph_manual_outfun);

stagnval = 0;
stagniter = 0;
% two degrees of freedom for each of the first J-1 blocks (the scale is
% absorbed by the last block): x(2j-1) = initial probability of phase 1,
% x(2j) = log10 of the rate of phase 2 relative to phase 1
x0 = zeros(2*(J-1),1);
for j=1:J-1
    x0(2*j-1) = rand;
    x0(2*j) = 4*rand-2;
end
lb = repmat([0;-3],J-1,1);
ub = repmat([1;3],J-1,1);
lgkx = x0; % last good known x
fbest = Inf; % best objective value at a point where the last block exists
xbest = [];

fmincon(@objfun,x0,[],[],[],[],lb,ub,@nnlcon,optimoptions);
if isempty(xbest)
    xbest = lgkx;
end
[alpha, T] = xtoph(xbest);
warning(wstate);
if isempty(alpha)
    warning('PH distribution may not be valid: no point was found where the last PH(2) of the composition exists');
    PH = {NaN(2^J), NaN(2^J)};
    return
end
T = T * (phmoments(alpha, T, 1) / E(1)); % mean E(1)
PH = {T, -T*ones(size(T,1),1)*alpha};
if ~map_isfeasible(PH)
    warning('PH distribution may not be valid, check for negative rates in D1 or in off-diagonal of D0')
end


    function stop = kpcfit_ph_manual_outfun(x,optimValues,state) %#ok<INUSD>
        % fmincon OutputFcn named in OPTIMOPTIONS above. It is NESTED on
        % purpose: it records the last good known point in LGKX, which the
        % parent reads back after fmincon, and keeps the stagnation counters
        % STAGNVAL/STAGNITER, all three locals of the parent. The rule is
        % kpcfit_ph_outfun's (stop on a NaN iterate or objective, or after 100
        % consecutive iterations moving the objective by less than 1%), which
        % kpcfit_ph_search shares through globals instead.
        stop = false;
        if ~isnan(optimValues.fval) && sum(isnan(x)) == 0
            lgkx = x; % last good known solution
        else
            stop = true;
        end
        if stagnval == 0
            stagnval = optimValues.fval;
        end
        delta = abs(optimValues.fval-stagnval)/stagnval;
        if delta < 0.01
            stagniter = stagniter + 1;
            if stagniter == 100
                stop = true;
            end
        else
            stagniter = 0;
        end
        stagnval = optimValues.fval;
    end

    function m = phmoments(alpha, T, n)
        % E_k = k! alpha (-T)^-k e, k = 1..n, read from (alpha, T) directly:
        % map_moment goes through map_prob, the CTMC D0 + D1, which is
        % reducible when a block has a phase of zero initial probability
        M = inv(-T);
        v = ones(size(T,1),1);
        m = zeros(1,n);
        for k=1:n
            v = M*v;
            m(k) = factorial(k)*(alpha*v);
        end
    end

    function [alpha, T] = headph(x)
        % KPC of the first J-1 blocks, as (alpha, T)
        alpha = 1;
        T = -1;
        for jj=1:J-1
            p = min(max(x(2*jj-1),0),1);
            r = 10^x(2*jj);
            if jj == 1 && ~options.WantHyper
                Tb = [-1, 1; 0, -r]; % acyclic PH(2)
            else
                Tb = [-1, 0; 0, -r]; % hyperexponential: diagonal D0
            end
            alpha = kron(alpha, [p, 1-p]);
            T = -kron(T, Tb);
        end
    end

    function e = lastmoments(alpha, T)
        % moments the last block needs for the composition to match E(1:3)
        e = factorial(1:3).*E(1:3)./phmoments(alpha, T, 3);
    end

    function [alpha, T] = h2fit(e)
        % the H2 with moments e(1:3), or [] outside its existence region.
        % With m_k = e_k / k!, its two means are the roots of
        % x^2 - s x + q, s = (m3 - m1 m2) / (m2 - m1^2), q = s m1 - m2
        alpha = [];
        T = [];
        m1 = e(1); m2 = e(2)/2; m3 = e(3)/6;
        d = m2 - m1^2;
        if ~isfinite(d) || d < -FEASTOL*m1^2
            return
        end
        if d <= FEASTOL*m1^2
            % SCV 1 (to FEASTOL): the exponential, kept on two phases. An
            % Erlang-2 target needs exactly this last block, with the first
            % block at the APH(2) minimum SCV 1/2: a single feasible point,
            % which the search reaches only to its tolerance
            alpha = [0.5, 0.5];
            T = diag([-1/m1, -1/m1]);
            return
        end
        s = (m3 - m1*m2)/d;
        q = s*m1 - m2;
        disc = s^2 - 4*q;
        if ~isfinite(disc) || disc < 0 || q <= 0
            return
        end
        a = (s + sqrt(disc))/2;
        b = q/a;
        if ~(a > 0 && b > 0) || a == b
            return
        end
        p = (m1 - b)/(a - b);
        if ~(p >= 0 && p <= 1)
            return
        end
        alpha = [p, 1-p];
        T = diag([-1/a, -1/b]);
    end

    function [alpha, T] = xtoph(x)
        % the composed PH at x, or [] if its last block does not exist
        [ah, Th] = headph(x);
        [al, Tl] = h2fit(lastmoments(ah, Th));
        if isempty(al)
            alpha = [];
            T = [];
            return
        end
        alpha = kron(ah, al);
        T = -kron(Th, Tl);
    end

    function [c,ceq]=nnlcon(x)
        % the last block exists: SCV >= 1 and E3 >= 3/2 E2^2/E1
        [ah, Th] = headph(x);
        e = lastmoments(ah, Th);
        c = [2*e(1)^2/e(2) - 1; 1.5*e(2)^2/(e(1)*e(3)) - 1];
        if any(~isfinite(c))
            c = 1e10*ones(2,1);
        end
        ceq = [];
    end

    function f=objfun(x)
        c = nnlcon(x);
        if max(c) > FEASTOL
            % outside the region where the last block exists: a penalty that
            % decreases towards it and stays above any value reached inside,
            % so the search is not stranded on a flat plateau
            f = 10 + 100*sum(max(c,0));
            return
        end
        [ax, Tx] = xtoph(x); % not ALPHA/T: those would be shared with the parent
        if isempty(ax)
            f = 10;
            return
        end
        Eest = phmoments(ax, Tx, K);
        if any(~isfinite(Eest)) || any(Eest <= 0)
            f = 10;
            return
        end
        f = sum(abs(log10(E(1:K)) - log10(Eest)));
        if f < fbest
            % best point evaluated where the last block exists: the SQP
            % iterates may end slightly outside that region
            fbest = f;
            xbest = x;
        end
    end

end
