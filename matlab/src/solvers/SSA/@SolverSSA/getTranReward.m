function [Rt,t,names,estimates] = getTranReward(self,rewardName,varargin)
% GETTRANREWARD Pointwise MLMC reward estimates at explicitly requested times.
% [Rt,t,names,E]=s.getTranReward('jobs','times',[1 2 5],'absTol',0.1).
% E contains uncertainty and level diagnostics. Intervals are not simultaneous.
if nargin<2, rewardName=''; end
o=self.getOptions;
if ~strcmp(o.method,'mlmc')
    error('LINE:MLMC:Method','getTranReward requires SSA method mlmc.');
end
if ~strcmp(o.lang,'matlab')
    error('LINE:MLMC:Backend','lang=''%s'' cannot serve SolverSSA.getTranReward: MLMC reward callbacks require the native API.',o.lang);
end
if numel(o.timespan)~=2 || o.timespan(1)~=0 || ~isfinite(o.timespan(2))
    error('LINE:MLMC:Time','getTranReward requires timespan [0,T] with finite T.');
end
times=o.timespan(2);
for j=1:2:numel(varargin)
    if strcmpi(varargin{j},'times')
        times=varargin{j+1}; varargin(j:j+1)=[]; break
    end
end
validateattributes(times,{'numeric'},{'vector','real','finite','nonnegative','nonempty'});
p=inputParser;
addParameter(p,'absTol',0.1); addParameter(p,'confidenceLevel',0.95);
addParameter(p,'levels',3); addParameter(p,'baseSteps',4);
addParameter(p,'refinementFactor',2); addParameter(p,'pilotPaths',64);
addParameter(p,'minPaths',64); addParameter(p,'maxPaths',1000000);
addParameter(p,'maxEvents',1000000); parse(p,varargin{:}); opts=p.Results;
opts.seed=o.seed; problem=ssa_mlmc_problem(self.model,rewardName);
t=times(:); estimates=cell(numel(t),1);
for j=1:numel(t)
    estimates{j}=ssa_mlmc(problem,t(j),opts);
    estimates{j}.names=problem.names; estimates{j}.method=o.method;
end
names=estimates{1}.names; Rt=cell(numel(names),1);
for r=1:numel(names)
    Rt{r}=struct('t',t,'metric',cellfun(@(e) e.estimate(r),estimates),'name',names{r}, ...
        'standardError',cellfun(@(e) e.standardError(r),estimates));
end
if ~isempty(rewardName), Rt=Rt{1}; names=names{1}; end
end
