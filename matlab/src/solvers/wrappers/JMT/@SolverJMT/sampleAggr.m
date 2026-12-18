function stationStateAggr = sampleAggr(self, node, numEvents, markActivePassive)
% STATIONSTATEAGGR = SAMPLEAGGR(NODE, NUMEVENTS)

if GlobalConstants.DummyMode
    stationStateAggr = NaN;
    return
end

if nargin<2 %~exist('node','var')
    line_error('LINE:input:Argument', mfilename,'sampleAggr requires to specify a node.');
end

if nargin<4
    markActivePassive = false;
end

if nargin<3
    numEvents_arg__ = [];
else
    numEvents_arg__ = numEvents;
end

% JMT itself cannot stop at a per-node event count, whichever backend drives it,
% so the warning is raised before the backend dispatch and reaches every path.
if nargin>=3 %exist('numEvents','var')
    line_warning(mfilename,'JMT does not allow to fix the number of events for individual nodes. The number of returned events may be inaccurate.\n');
    %numEvents = numEvents - 1; % we include the initialization as an event
end

% lang='java' / lang='cpp': the backend's own JMT sample-path route (the JAR's
% SolverJMT.sampleAggr, or line-cli's JMT run); see JavaBackend.jmtSampleAggr and
% CppBackend.jmtSampleAggr. A backend that does not define it falls back here.
[served, stationStateAggr] = LineBackend.serve(self, 'jmtSampleAggr', node, numEvents_arg__, markActivePassive);
if served
    return
end

sn = self.getStruct;

Q = getAvgQLenHandles(self);
% create a temp model
modelCopy = self.model.copy;
modelCopy.resetNetwork;

% determine the nodes to logs
isNodeClassLogged = false(modelCopy.getNumberOfNodes, modelCopy.getNumberOfClasses);
ind = self.model.getNodeIndex(node.name);
for r=1:modelCopy.getNumberOfClasses
    isNodeClassLogged(ind,r) = true;
end
% apply logging to the copied model
Plinked = sn.rtorig;
isNodeLogged = max(isNodeClassLogged,[],2);
logpath = lineTempDir;
modelCopy.linkAndLog(Plinked, isNodeLogged, logpath, true);
% start from the prior's row, drawn per run when the prior has several (setDrawnPreload)
setDrawnPreload(self, sn, modelCopy);
% simulate the model copy and retrieve log data
solverjmt = SolverJMT(modelCopy, self.getOptions);
if nargin>=3 && numEvents > 0
    solverjmt.maxEvents = numEvents*sn.nnodes*sn.nclasses;
else
    solverjmt.maxEvents = -1;
    numEvents = self.getOptions.samples;
end
solverjmt.getAvg(); % log data
logData = SolverJMT.parseLogs(modelCopy, isNodeLogged, MetricType.toText(MetricType.QLen));

% from here convert from nodes in logData to stations
sn = modelCopy.getStruct;
ind = self.model.getNodeIndex(node.getName);
t = [];
nir = cell(1,sn.nclasses);
event = cell(1,sn.nclasses);
%ids = cell(1,sn.nclasses);

for r=1:sn.nclasses
    if isempty(logData{ind,r})
        nir{r} = [];
    else
        [~,uniqTS] = unique(logData{ind,r}.t);
        % see _kb/11-conventions-and-gotchas.md (JMT sample-path node vs stateful index space)
        if isNodeClassLogged(ind,r)
            if ~isempty(logData{ind,r})
                t = logData{ind,r}.t(uniqTS);
                t = [t(2:end);t(end)];
                nir{r} = logData{ind,r}.QLen(uniqTS);
                event{r} = logData{ind,r}.event;
                %ids{r} = logData{ind,r}.
            end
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

if length(t) < 1+numEvents
    line_warning(mfilename,'LINE could not estimate correctly the JMT simulation length to return the desired number of events at the specified node. Try to re-run increasing the number of events.\n');
end

stationStateAggr = struct();
stationStateAggr.handle = node;
stationStateAggr.t = t;
stationStateAggr.t = stationStateAggr.t(1:min(length(t),1+numEvents),:);
stationStateAggr.t = [0; stationStateAggr.t(1:end-1)];
stationStateAggr.state = cell2mat(nir);
stationStateAggr.state = stationStateAggr.state(1:min(length(t),1+numEvents),:);
%stationStateAggr.job_id =

event = cellmerge(event);
event = {event{cellisa(event,'Event')}}';
event_t = zeros(size(event));
for kk=1:numel(event)
    event_t(kk) = event{kk}.t;
end
event_t = event_t(event_t <= max(stationStateAggr.t));
[~,I]=sort(event_t);
stationStateAggr.event = {event{I}};
stationStateAggr.event = stationStateAggr.event';
stationStateAggr.isaggregate = true;

if markActivePassive
    apevent = cell(1,length(stationStateAggr.t)-1);
    for ti = 1:length(apevent)
        apevent{ti} = struct('active',[],'passive',[]);
    end
    % apevent{k} is the interval (t(k), t(k+1)] and holds the event that closes
    % it, i.e. the one stamped t(k+1). An event stamped t(1) closes no interval
    % of this view (it precedes the first recorded state), so it is matched
    % against t(2:end) only and falls away instead of indexing apevent{0}.
    for e=1:length(stationStateAggr.event)
        ti = find(stationStateAggr.event{e}.t == stationStateAggr.t(2:end), 1, 'first');
        if ~isempty(ti)
            switch stationStateAggr.event{e}.event
                case EventType.ARV
                    apevent{ti}.passive = stationStateAggr.event{e};
                otherwise
                    apevent{ti}.active = stationStateAggr.event{e};
            end
        end
    end
    stationStateAggr.event = apevent';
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
