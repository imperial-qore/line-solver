function sysStateAggr = sampleSysAggr(self, numEvents, markActivePassive)
% SYSSTATEAGGR = SAMPLESYSAGGR(NUMEVENTS)

if GlobalConstants.DummyMode
    sysStateAggr = NaN;
    return
end

if nargin<2 %~exist('numEvents','var')
    numEvents = self.options.samples;
end

if nargin<3
    markActivePassive = false;
end

% lang='java' / lang='cpp': the backend's own JMT sample-path route (the JAR's
% SolverJMT.sampleSysAggr, or line-cli's JMT run); see JavaBackend.jmtSampleSysAggr
% and CppBackend.jmtSampleSysAggr. A backend that does not define it falls back here.
[served, sysStateAggr] = LineBackend.serve(self, 'jmtSampleSysAggr', numEvents, markActivePassive);
if served
    return
end

sn = self.getStruct;
numEvents = numEvents - 1; % we include the initialization as an event
Q = getAvgQLenHandles(self);
statStateAggr = cell(sn.nstations,1);

% create a temp model
modelCopy = self.model.copy;
modelCopy.resetNetwork;

% determine the nodes to logs
isNodeClassLogged = false(modelCopy.getNumberOfNodes, modelCopy.getNumberOfClasses);
for i= 1:modelCopy.getNumberOfStations
    ind = self.model.getNodeIndex(modelCopy.getStationNames{i});
    if sn.nodetype(ind) ~= NodeType.Source
        for r=1:modelCopy.getNumberOfClasses
            if ~Q{i,r}.disabled || nargin == 1
                isNodeClassLogged(ind,r) = true;
            else
                isNodeClassLogged(node,r) = true;
            end
        end
    end
end

% apply logging to the copied model
Plinked = sn.rtorig;
isNodeLogged = max(isNodeClassLogged,[],2);
logpath = lineTempDir;
modelCopy.linkAndLog(Plinked, isNodeLogged, logpath, true);
% start from the prior's row, drawn per run when the prior has several (setDrawnPreload)
setDrawnPreload(self, sn, modelCopy);

% simulate the model copy and retrieve log data
options = self.getOptions;
options.method = 'jsim';  % one run: 'default' on a finite timespan would start the transient ensemble
solverjmt = SolverJMT(modelCopy, options);
solverjmt.maxEvents = numEvents*sn.nnodes*sn.nclasses;
solverjmt.runAnalyzer(); % log data
logData = SolverJMT.parseLogs(modelCopy, isNodeLogged, MetricType.toText(MetricType.QLen));

% from here convert from nodes in logData to stations
event = {};
sn = modelCopy.getStruct;
for ist= 1:sn.nstations
    isf = sn.stationToStateful(ist);
    ind = sn.stationToNode(ist);
    t = [];
    nir = cell(1,sn.nclasses);
    event{isf,r} = {};
    if sn.nodetype(ind) == NodeType.Source
        nir{r} = [];
    else
        for r=1:sn.nclasses
            if ~isempty(logData{isf,r})
                [~,uniqTSi] = unique(logData{isf,r}.t);
                if isNodeClassLogged(isf,r)
                    if ~isempty(logData{isf,r})
                        t = logData{isf,r}.t(uniqTSi);
                        event{isf,r} = logData{isf,r}.event;
                        %t = [t(2:end);t(end)];
                        nir{r} = logData{isf,r}.QLen(uniqTSi);
                    end
                end
            else
                nir{r} = [];
                event{isf,r} = {};
            end
        end
    end
    if isfinite(self.options.timespan(2))
        stopAt = find(t>self.options.timespan(2),1,'first');
        if ~isempty(stopAt) && stopAt>1
            t = t(1:(stopAt-1));
            for r=1:length(nir)
                nir{r} = nir{r}(1:(stopAt-1));
            end
        end
    end
    statStateAggr{ist} = struct();
    statStateAggr{ist}.handle = self.model.stations{ist};
    statStateAggr{ist}.t = t;
    statStateAggr{ist}.state = cell2mat(nir);
    statStateAggr{ist}.event = {event{isf,:}};
    statStateAggr{ist}.isaggregate = true;
    %sysStateAggr.arv_job_id = logData{2}.arvID;
    %sysStateAggr.dep_job_id = logData{2}.depID;
end

tranSysStateAggr = cell(1,1+sn.nstations);

tranSysStateAggr{1} = []; % timestamps
for i=1:sn.nstations % stations
    if isempty(tranSysStateAggr{1})
        tranSysStateAggr{1} = statStateAggr{i}.t;
    else
        tumax = min(max(tranSysStateAggr{1}),max(statStateAggr{i}.t));
        tranSysStateAggr{1} = union(tranSysStateAggr{1}, statStateAggr{i}.t);
        tranSysStateAggr{1} = tranSysStateAggr{1}(tranSysStateAggr{1}<=tumax);
        tranSysStateAggr{1} = union(tranSysStateAggr{1}, statStateAggr{i}.t);
    end
end

for i=1:sn.nstations % stations
    ind = sn.stationToNode(i);
    tranSysStateAggr{1+i} = [];
    [~,uniqTSi] = unique(statStateAggr{i}.t);
    if sn.nodetype(ind) ~= NodeType.Source
        for j=1:sn.nclasses % classes
            % we floor the interpolation as we hold the last state
            if isscalar(uniqTSi)
                % One logged epoch (no event at this station within the timespan): the state holds from that
                % epoch on, which interp1 cannot express since it needs two grid points.
                Qijt = NaN*ones(length(tranSysStateAggr{1}),1);
                Qijt(tranSysStateAggr{1} >= statStateAggr{i}.t(uniqTSi)) = statStateAggr{i}.state(uniqTSi,j);
                tranSysStateAggr{1+i} = [tranSysStateAggr{1+i}, Qijt];
            elseif ~isempty(uniqTSi)
                Qijt = interp1(statStateAggr{i}.t(uniqTSi), statStateAggr{i}.state(uniqTSi,j), tranSysStateAggr{1},'previous');
                if isnan(Qijt(end))
                    Qijt(end)=Qijt(end-1);
                end
                tranSysStateAggr{1+i} = [tranSysStateAggr{1+i}, Qijt];
            else
                Qijt = NaN*ones(length(tranSysStateAggr{1}),1);
                tranSysStateAggr{1+i} = [tranSysStateAggr{1+i}, Qijt];
            end
        end
    else
        tranSysStateAggr{1+i} = [Inf];
    end
end

sysStateAggr = struct();
sysStateAggr.handle = self.model.stations';
sysStateAggr.t = tranSysStateAggr{1};
sysStateAggr.state = {tranSysStateAggr{2:end}};

% % % now put the events in the .event cell
% eventSysStateAggr = cell(sn.nstations, sn.nclasses); % timestamps
% for i=1:sn.nstations % stations
%     for r=1:sn.nclasses
%         if isempty(statStateAggr{i}.event)
%             eventSysStateAggr{i,r} = struct();
%         else
%             eventSysStateAggr{i,r} = struct();
%             for e=1:size(statStateAggr{i}.event{r},1)
%                 if ~isempty(statStateAggr{i}.event{r}{e})
%                     %statStateAggr{i}.event{r}{e}.t
%                     %etpos = find(sysStateAggr.t == statStateAggr{i}.event{r}{e}.t);
%                     %if ~isempty(etpos)
%                     evtype = statStateAggr{i}.event{r}{e}.event;
%                     evfield = EventType.toText(evtype);
%                     if ~isfield(eventSysStateAggr{i,r},evfield)
%                         eventSysStateAggr{i,r}.(EventType.toText(evtype)) = {};
%                     end
%                     eventSysStateAggr{i,r}.(EventType.toText(evtype)){end+1,1} = statStateAggr{i}.event{r}{e};
%                     %end
%                 end
%             end
%             %eventSysStateAggr{i,r} = statStateAggr{i}.event{r};
%         end
%     end
% end
% %sysStateAggr.t = [0; sysStateAggr.t(1:end-1)];
% sysStateAggr.event = eventSysStateAggr;

% Flatten the 2D `event` cell into a column cell of Event objects, sorted by
% time. Robust to the fact that some `event{i,j}` slots may be `[]` (numeric)
% rather than `{}` (cell) when nclasses>1, due to implicit cell-array growth.
flatEvents = {};
for ii=1:size(event,1)
    for jj=1:size(event,2)
        cellij = event{ii,jj};
        if iscell(cellij) && ~isempty(cellij)
            % A slot holding a plain double (the [] of a class that saw no
            % event there) cannot be an Event, so isa is asked only of the rest.
            isEv = ~cellfun('isclass', cellij, 'double');
            for kk=find(isEv(:)')
                isEv(kk) = isa(cellij{kk}, 'Event');
            end
            flatEvents = [flatEvents; reshape(cellij(isEv), [], 1)]; %#ok<AGROW>
        end
    end
end
if isempty(flatEvents)
    sysStateAggr.event = cell(0,1);
else
    event_t = zeros(size(flatEvents));
    for kk=1:numel(flatEvents)
        event_t(kk) = flatEvents{kk}.t;
    end
    [~,I] = sort(event_t);
    sysStateAggr.event = flatEvents(I);
end
sysStateAggr.isaggregate = true;
%sysStateAggr.arv_job_id = logData{2}.arvID;
%sysStateAggr.dep_job_id = logData{2}.depID;

if markActivePassive
    apevent = cell(1,length(sysStateAggr.t)-1);
    for ti = 1:length(apevent)
        apevent{ti} = struct('active',[],'passive',[]);
    end
    % apevent{k} is the interval (t(k), t(k+1)] and holds the event that closes
    % it, i.e. the one stamped t(k+1). An event stamped t(1) closes no interval
    % of this view (it precedes the first recorded state), so it is matched
    % against t(2:end) only and falls away instead of indexing apevent{0}.
    for e=1:length(sysStateAggr.event)
        ti = find(sysStateAggr.event{e}.t == sysStateAggr.t(2:end), 1, 'first');
        if ~isempty(ti)
        switch sysStateAggr.event{e}.event
            case EventType.ARV
                apevent{ti}.passive = sysStateAggr.event{e};
            otherwise
                apevent{ti}.active = sysStateAggr.event{e};
        end
        end
    end
    sysStateAggr.event = apevent';
end
end

function setDrawnPreload(self, sn, modelCopy)
% SETDRAWNPRELOAD(SELF, SN, MODELCOPY) The state a sample run starts from.
%
% A JSIM document preloads ONE state per station (writeJSIM refuses a prior
% with more than one non-zero entry), so every node with several candidate
% rows gets a single one on the logged copy before it is written: the row a
% prior with one non-zero entry names, or a row DRAWN from a prior with more
% (decision of 2026-12-06, TODO "JSIM preload follows stateprior"). parseLogs
% then starts the counts from the same row. The draw is the rule shared with
% the JAR (SolverJMT.preloadDraw), python (solver_jmt.jmt_preload_draw) and C++
% (jmt::jmt_preload_draw):
%   stream: MT19937 seeded with the run's JSIM seed by init_genrand (seed 0
%     read as 5489), u by genrand_res53, i.e. RandStream('mt19937ar') and rand;
%     the transient ensemble steps the seed per replication;
%   order: the stateful nodes in ascending index, ONE u per node whose prior
%     has more than one non-zero entry, none otherwise;
%   inverse CDF: the first row k with u*sum(prior) < cumsum(prior)(k).
% A private stream, so the global one is left alone.
seed = self.options.seed;
if seed == 0
    seed = 5489;
end
rs = RandStream('mt19937ar', 'Seed', seed);
for isf = 1:sn.nstateful
    s0 = sn.state{isf};
    prior = sn.stateprior{isf};
    if size(s0, 1) <= 1 || numel(prior) ~= size(s0, 1)
        continue
    end
    nz = find(prior(:) > 0);
    if numel(nz) > 1
        c = cumsum(prior(:)');
        k = find(rand(rs) * c(end) < c, 1);
    elseif numel(nz) == 1
        k = nz;
    else
        k = 1;
    end
    ind = sn.statefulToNode(isf);
    modelCopy.nodes{modelCopy.getNodeIndex(sn.nodenames{ind})}.setState(s0(k, :));
end
end
