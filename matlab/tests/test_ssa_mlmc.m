function test_ssa_mlmc
addpath(genpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'lib')));
% Analytic reference checks for MLMC, independent of other LINE solvers.
p=struct('x0',0,'nu',[1 -1],'rates',@(x) [5;2*max(x(1),0)],'observe',@(x) x(1));
e=ssa_mlmc(p,1,struct('absTol',.25,'pilotPaths',128,'minPaths',256, ...
    'levels',2,'baseSteps',2,'seed',734));
truth=2.5*(1-exp(-2));
assert(abs(e.estimate-truth)<5*e.standardError);
assert(e.exactCorrectionIncluded && strcmp(e.biasStatus,'zero-discretization-bias'));
assert(abs(e.estimate-sum(e.levelMeans))<1e-12);
fprintf('immigration-death estimate %.12g stderr %.12g truth %.12g\n',e.estimate,e.standardError,truth);
coarse=struct('absTol',.2,'pilotPaths',128,'minPaths',256, ...
    'levels',0,'baseSteps',1,'seed',28);
corrected=ssa_mlmc(p,1,coarse);
assert(abs(corrected.estimate-truth)<5*corrected.standardError);
assert(corrected.levelMeans(end)<-2);
p.nu=1; p.rates=@(x) 4;
e=ssa_mlmc(p,1,struct('absTol',.5,'pilotPaths',32,'minPaths',64));
assert(all(e.levelMeans(2:end)==0) && all(e.levelVariances(2:end)==0));
p.x0=[10;0];p.nu=[-1 1;1 -1];p.rates=@(x) [8*max(x(1),0);3*max(x(2),0)];p.observe=@(x) sum(x);
e=ssa_mlmc(p,.2,struct('pilotPaths',16,'minPaths',16));
assert(e.estimate==10 && e.standardError==0);
model=Network('MLMC'); source=Source(model,'source'); delay=Delay(model,'delay'); sink=Sink(model,'sink');
c=OpenClass(model,'jobs'); source.setArrival(c,Exp(5)); delay.setService(c,Exp(2));
model.link(Network.serialRouting(source,delay,sink));
model.setReward('jobs',@(s) s.at(delay,c));
solver=SolverSSA(model,'method','mlmc','timespan',[0 1],'lang','matlab','seed',23);
[~,~,~,metadata]=solver.getTranReward('jobs','times',1,'absTol',.4,'pilotPaths',64,'minPaths',128,'levels',1);
e=metadata{1};
assert(abs(e.estimate-truth)<5*e.standardError);
[rt,t,~,metadata]=solver.getTranReward('jobs','times',[0]);
assert(t==0 && rt.metric==0 && metadata{1}.standardError==0);
closed=Network('closed MLMC'); a=Delay(closed,'a'); b=Queue(closed,'b',SchedStrategy.PS);
c=ClosedClass(closed,'c',6,a); d=ClosedClass(closed,'d',0,a);
a.setService(c,Exp(1)); a.setService(d,Exp(2)); b.setService(c,Exp(1)); b.setService(d,Exp(2));
routing=closed.initRoutingMatrix();
routing.set(c,d,a,b,1); routing.set(d,c,b,a,1); routing.set(d,d,a,b,1); routing.set(c,c,b,a,1);
closed.link(routing); closed.setReward('total',@(x,sn) sum(x));
solver=SolverSSA(closed,'method','mlmc','lang','matlab','timespan',[0 .5]);
[~,~,~,metadata]=solver.getTranReward('total','times',.5,'pilotPaths',8,'minPaths',8,'levels',1);
e=metadata{1};
assert(e.estimate==6 && e.standardError==0);
disp('SSA MLMC tests passed');
end
