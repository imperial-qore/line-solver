function result = ssa_mlmc(problem, T, options)
% SSA_MLMC Estimate a vector terminal reward of a Markov jump process.
% problem.x0: d-by-1 counts; problem.nu: d-by-K fixed increments;
% problem.rates(x): K-by-1 nonnegative rates, defined also on auxiliary
% leap states; problem.observe(x): vector reward, defined on those states.
% Exact-corrected split coupling: Anderson & Higham, arXiv:1107.2181.
% Pilot paths are discarded and production counts are fixed before sampling.
% Intervals are pointwise normal approximations, not certified error bounds.
if nargin < 3, options = struct(); end
defaults = struct('absTol', 0.1, 'confidenceLevel', 0.95, 'levels', 3, ...
    'baseSteps', 4, 'refinementFactor', 2, 'pilotPaths', 64, ...
    'minPaths', 64, 'maxPaths', 1000000, 'maxEvents', 1000000, ...
    'seed', 23000);
fields = fieldnames(options);
for i=1:numel(fields)
    if ~isfield(defaults,fields{i}), error('LINE:MLMC:Option','Unknown MLMC option: %s',fields{i}); end
    defaults.(fields{i})=options.(fields{i});
end
o=defaults;
validateattributes(T,{'numeric'},{'scalar','real','finite','nonnegative'});
for name={'levels','baseSteps','refinementFactor','pilotPaths','minPaths','maxPaths','maxEvents','seed'}
    validateattributes(o.(name{1}),{'numeric'},{'scalar','real','finite','integer','nonnegative'});
end
if o.levels>20 || o.baseSteps<1 || o.refinementFactor<2 || o.pilotPaths<2 || o.minPaths<2 || o.maxPaths<2 || o.maxEvents<1
    error('LINE:MLMC:Option','Invalid hierarchy or sampling budget.');
end
validateattributes(o.confidenceLevel,{'numeric'},{'scalar','>',0,'<',1});
x0=problem.x0(:); S=problem.nu;
validateattributes(x0,{'numeric'},{'real','finite','integer','nonnegative','nonempty'});
validateattributes(S,{'numeric'},{'2d','real','finite','integer','nrows',numel(x0)});
f0=observe(x0); q=numel(f0);
tol=o.absTol(:);
if isscalar(tol), tol=repmat(tol,q,1); end
if numel(tol)~=q || any(~isfinite(tol) | tol<=0), error('LINE:MLMC:Option','absTol must be positive, scalar or one per reward.'); end
if o.baseSteps*o.refinementFactor^o.levels>o.maxEvents
    error('LINE:MLMC:Budget','MLMC hierarchy exceeds maxEvents per path.');
end
saved=rng; cleanup=onCleanup(@() rng(saved)); %#ok<NASGU>
rng(o.seed,'twister');
z=sqrt(2)*erfinv(o.confidenceLevel);
steps=T./(o.baseSteps*o.refinementFactor.^(0:o.levels));
if T>0 && any(steps==0), error('LINE:MLMC:Time','MLMC time steps underflow; use a coarser grid.'); end
nlevels=o.levels+2;
means=zeros(q,nlevels); variances=means; costs=zeros(1,nlevels);
counts=zeros(1,nlevels); pilotVariance=means;
if T==0
    result=struct('estimate',f0,'standardError',zeros(q,1),'confidenceInterval',[f0 f0], ...
        'samplingToleranceMet',true(q,1),'exactCorrectionIncluded',true, ...
        'biasStatus','zero','steps',steps,'pathsPerLevel',counts, ...
        'levelMeans',means,'levelVariances',variances,'pilotVariances',pilotVariance, ...
        'costsPerSample',costs,'confidenceLevel',o.confidenceLevel,'time',T);
    return
end
if nlevels*(o.pilotPaths+o.minPaths)>o.maxPaths
    error('LINE:MLMC:Budget','MLMC minimum sampling allocation exceeds maxPaths.');
end
for l=1:nlevels
    [~,pilotVariance(:,l),costs(l)]=batch(l,o.pilotPaths);
end
% Enforce every reward's variance constraint; max of the scalar allocations
% is conservative for a vector observation.
for r=1:q
    v=pilotVariance(r,:); target=(tol(r)/z)^2;
    counts=max(counts,ceil(sum(sqrt(v.*costs))/target*sqrt(v./costs)));
end
counts=max(counts,o.minPaths);
if any(~isfinite(counts)) || sum(counts)+nlevels*o.pilotPaths>o.maxPaths
    error('LINE:MLMC:Budget','MLMC pilot allocation exceeds maxPaths; increase budget or tolerance.');
end
for l=1:nlevels
    [means(:,l),variances(:,l)]=batch(l,counts(l));
end
value=sum(means,2); se=sqrt(sum(variances./counts,2));
result=struct('estimate',value,'standardError',se,'confidenceInterval',[value-z*se value+z*se], ...
    'samplingToleranceMet',z*se<=tol,'exactCorrectionIncluded',true, ...
    'biasStatus','zero-discretization-bias','steps',steps,'pathsPerLevel',counts,'levelMeans',means, ...
    'levelVariances',variances,'pilotVariances',pilotVariance,'costsPerSample',costs, ...
    'confidenceLevel',o.confidenceLevel,'time',T);

    function a=rates(x)
        a=problem.rates(x); a=a(:);
        if ~isreal(a) || numel(a)~=size(S,2) || any(~isfinite(a) | a<0) || ~isfinite(sum(a))
            error('LINE:MLMC:Rates','Rates must be finite, nonnegative and one per channel, including auxiliary states.');
        end
    end
    function f=observe(x)
        f=problem.observe(x); f=f(:);
        if isempty(f) || ~isreal(f) || any(~isfinite(f))
            error('LINE:MLMC:Reward','Rewards must be a finite real vector on physical and auxiliary states.');
        end
    end
    function [m,v,c]=batch(l,n)
        m=zeros(q,1); m2=m; work=0;
        for b=1:n
            [y,w]=sample(l); work=work+w;
            if any(~isfinite(y)), error('LINE:MLMC:Reward','MLMC reward difference overflow.'); end
            if numel(y)~=q, error('LINE:MLMC:Reward','Reward dimension changed.'); end
            delta=y-m; m=m+delta/b; m2=m2+delta.*(y-m);
        end
        if any(~isfinite(m)) || any(~isfinite(m2)), error('LINE:MLMC:Reward','MLMC moment overflow.'); end
        v=max(m2/(n-1),0); c=max(work/n,1);
    end
    function [y,work]=sample(l)
        x=x0; c=x0; work=0; K=size(S,2);
        if l==1
            h=steps(1); n=o.baseSteps;
            for j=1:n
                x=x+S*poissrnd(rates(x)*h); work=work+max(K,1);
            end
            y=observe(x); return
        end
        if l<=o.levels+1
            h=steps(l); n=o.baseSteps*o.refinementFactor^(l-1);
            if n>o.maxEvents, error('LINE:MLMC:Budget','Leap path exceeds maxEvents.'); end
            for j=0:n-1
                if mod(j,o.refinementFactor)==0, ac=rates(c); end
                af=rates(x); shared=min(af,ac);
                p=poissrnd(shared*h);
                x=x+S*(p+poissrnd((af-shared)*h));
                c=c+S*(p+poissrnd((ac-shared)*h));
                work=work+3*max(K,1);
            end
            y=observe(x)-observe(c); return
        end
        % Exact/finest pair: direct simulation of the 3K split channels.
        % Redrawing at a grid boundary is valid by exponential memorylessness.
        h=steps(end); n=o.baseSteps*o.refinementFactor^o.levels; t=0; events=0;
        if n>o.maxEvents, error('LINE:MLMC:Budget','Exact correction grid exceeds maxEvents.'); end
        for j=1:n
            ac=rates(c); boundary=j*h;
            while t<boundary
                ax=rates(x); shared=min(ax,ac); a=[shared;ax-shared;ac-shared]; total=sum(a);
                work=work+3*max(K,1);
                if ~isfinite(total), error('LINE:MLMC:Rates','MLMC split rate overflow.'); end
                if total==0, t=boundary; break; end
                dt=-log(max(realmin,rand))/total;
                if t+dt>=boundary, t=boundary; break; end
                if t+dt==t, error('LINE:MLMC:Rates','Event time cannot advance at this rate.'); end
                k=find(cumsum(a)>rand*total,1); channel=mod(k-1,K)+1;
                if k<=2*K, x=x+S(:,channel); end
                if k<=K || k>2*K, c=c+S(:,channel); end
                if any(x<0), error('LINE:MLMC:Model','Exact process left the nonnegative state domain.'); end
                t=t+dt; events=events+1;
                if events>o.maxEvents, error('LINE:MLMC:Budget','Exact correction exceeds maxEvents.'); end
            end
        end
        y=observe(x)-observe(c);
    end
end
