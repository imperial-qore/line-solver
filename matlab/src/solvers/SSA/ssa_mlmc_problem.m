function problem = ssa_mlmc_problem(model, rewardName)
% SSA_MLMC_PROBLEM Compile exponential population networks into jump channels.
% Auxiliary leap populations are signed; rate laws use their positive part.
% No population is clipped, so every linear channel invariant is preserved.
% Rewards must therefore be defined on signed populations as well.
if nargin<2, rewardName=''; end
features=ssa_mlmc_feature_set();
used=model.getUsedLangFeatures(); keys=fieldnames(used.list);
for j=1:numel(keys)
    if used.list.(keys{j}) && ~features.list.(keys{j})
        error('LINE:MLMC:Unsupported','SSA MLMC does not support feature %s.',keys{j});
    end
end
for j=1:numel(model.nodes)
    node=model.nodes{j};
    if isa(node,'StatefulNode') && numel(node.statePrior)>1
        error('LINE:MLMC:Unsupported','MLMC requires a deterministic initial state.');
    end
end
sn=model.getStruct(true); M=sn.nstations; R=sn.nclasses;
if R>1 && any(sn.sched==SchedStrategy.FCFS)
    error('LINE:MLMC:Unsupported','SSA MLMC requires a population state; multiclass FCFS needs queue order.');
end
selected=1:numel(sn.reward);
if ~isempty(rewardName)
    selected=find(cellfun(@(r) strcmp(r.name,rewardName),sn.reward));
    if isempty(selected), error('LINE:MLMC:Reward','Unknown reward: %s',rewardName); end
end
x0=zeros(M*R,1); aggr=sn_get_state_aggr(sn);
nodeMap=configureDictionary('int32','int32'); classMap=configureDictionary('int32','int32');
for r=1:R, classMap(int32(r))=r; end
retained=find(sn.isstation(:) | sn.nodetype(:)==NodeType.Sink)';
keep=reshape(((retained(:)-1)*R+(1:R))',1,[]);
routing=dtmc_stochcomp(sn.rtnodes,keep);
routeIndex=zeros(sn.nnodes,1); routeIndex(retained)=1:numel(retained);
S=zeros(M*R,0); origins=[]; weights=[]; mu=sn.rates;
for i=1:M
    ind=sn.stationToNode(i); nodeMap(int32(ind))=i;
    if sn.nodetype(ind)~=NodeType.Source
        a=aggr{sn.nodeToStateful(ind)};
        if size(a,1)~=1, error('LINE:MLMC:Unsupported','MLMC requires a deterministic initial state.'); end
        x0((i-1)*R+(1:R))=a(:);
    end
    for r=1:R
        rate=mu(i,r);
        if isnan(rate) || rate==0, mu(i,r)=0; continue; end
        if ~isfinite(rate) || rate<0, error('LINE:MLMC:Unsupported','MLMC requires finite exponential rates.'); end
        row=full(routing((routeIndex(ind)-1)*R+r,:));
        if any(~isfinite(row) | row<0) || abs(sum(row)-1)>1e-10
            error('LINE:MLMC:Routing','Active station/class routing must sum to one.');
        end
        for dest=find(row>0)
            j=retained(ceil(dest/R)); s=mod(dest-1,R)+1; change=zeros(M*R,1);
            if sn.nodetype(ind)~=NodeType.Source, change((i-1)*R+r)=-1; end
            if sn.nodetype(j)~=NodeType.Sink
                if sn.nodetype(j)==NodeType.Source || ~sn.isstation(j)
                    error('LINE:MLMC:Routing','MLMC routes directly to queues, delays or sinks.');
                end
                change((sn.nodeToStation(j)-1)*R+s)=change((sn.nodeToStation(j)-1)*R+s)+1;
            end
            S(:,end+1)=change; origins(end+1)=(i-1)*R+r; weights(end+1)=row(dest); %#ok<AGROW>
        end
    end
end
problem=struct('x0',x0,'nu',sparse(S),'rates',@rates,'observe',@observe, ...
    'names',{cellfun(@(r) r.name,sn.reward(selected),'UniformOutput',false)});
    function a=rates(x)
        pops=reshape(max(x,0),R,M)'; d=zeros(M,R);
        for ii=1:M
            if sn.nodetype(sn.stationToNode(ii))==NodeType.Source
                d(ii,:)=mu(ii,:);
            elseif sn.sched(ii)==SchedStrategy.INF
                d(ii,:)=mu(ii,:).*pops(ii,:);
            else
                n=sum(pops(ii,:));
                if n>0, d(ii,:)=mu(ii,:).*pops(ii,:)*min(n,sn.nservers(ii))/n; end
            end
        end
        flat=reshape(d',[],1); a=flat(origins).*weights(:);
    end
    function f=observe(x)
        state=RewardState(x',sn,nodeMap,classMap); f=zeros(numel(selected),1);
        for rr=1:numel(selected)
            fn=sn.reward{selected(rr)}.fn;
            if isa(fn,'function_handle') && nargin(fn)==2, f(rr)=fn(x',sn);
            else, f(rr)=fn(state); end
        end
    end
end
