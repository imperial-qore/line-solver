function queueTable = getQueueTable(self)
% QUEUETABLE = GETQUEUETABLE(SELF)
% Queue measures (Agent, QLen, Busy, Util, ArvR, Tput, RespT) of the
% structured queue records (LALRecords.queue, as SolverMAM lowers an embedded
% network to them) of a LAL composition, only
% for queues whose template is unchanged. Network lowerings return their
% own queue measures; otherwise the measures are read off the state and
% action tables. Properties.UserData carries method, exact and truncated.
if ~isa(self.model, 'Composition')
    line_error('LINE:unsupported:Model', mfilename, 'getQueueTable requires a LAL composition.');
end
lal = lal_mam_ensure(self);
if isfield(lal, 'queue_measures') && istable(lal.queue_measures)
    queueTable = lal.queue_measures;
    return
end
snapshot = self.result.lalSignature.model;
events = containers.Map('KeyType', 'char', 'ValueType', 'char');
for k = 1:numel(snapshot.syncs)
    label = snapshot.syncs(k).active;
    passives = snapshot.syncs(k).passives;
    for e = 1:numel(passives)
        events(passives{e}) = label;
    end
end
for k = 1:numel(snapshot.min_syncs)
    act = snapshot.min_syncs(k).active;
    label = act{1};
    endpoints = [reshape(act, 1, []), reshape(snapshot.min_syncs(k).passives, 1, [])];
    for e = 1:numel(endpoints)
        events(endpoints{e}) = label;
    end
end
% a lowered embedded network presents node-event labels (Q.DEP[Jobs]); the
% per-route rows this table needs are kept in raw_action_table
actions = lal.action_table;
if isfield(lal, 'raw_action_table') && istable(lal.raw_action_table)
    actions = lal.raw_action_table;
end
actionLabels = cellstr(string(actions.Action));
actionValues = containers.Map(actionLabels, num2cell(actions.Throughput));
stateAgents = cellstr(string(lal.state_table.Agent));
stateNames = cellstr(string(lal.state_table.State));
stateProbs = lal.state_table.Probability;
names = {}; QLen = []; Busy = []; Util = []; ArvR = []; Tput = []; RespT = [];
for a = 1:numel(snapshot.agents)
    agent = snapshot.agents(a);
    info = agent.queue_info;
    if isempty(info)
        continue
    end
    rows = find(strcmp(stateAgents, agent.name));
    busy = 0; occupancy = 0; busyServers = 0;
    for r = reshape(rows, 1, [])
        st = stateNames{r};
        tail = strncmp(st, 'n_ge_', 5);
        if tail
            n = str2double(st(6:end));
        else
            n = str2double(st(3:end));
            occupancy = occupancy + n * stateProbs(r);
        end
        if n ~= 0
            busy = busy + stateProbs(r);
        end
        busyServers = busyServers + min(n, info.servers) * stateProbs(r);
    end
    if agent.unbounded_queue
        if isfield(lal, 'queue_means') && ~isempty(lal.queue_means)
            occupancy = lal_mam_queue_mean(lal.queue_means, agent.name);
        else
            occupancy = lal.mean_level;
        end
    end
    arrivals = {};
    for k = 1:numel(info.arrivals)
        key = [agent.name, '.', info.arrivals{k}];
        if isKey(events, key)
            arrivals{end+1} = events(key); %#ok<AGROW>
        end
    end
    departures = {};
    for k = 1:numel(info.departures)
        key = [agent.name, '.', info.departures{k}];
        if isKey(events, key)
            departures{end+1} = events(key); %#ok<AGROW>
        else
            departures{end+1} = key; %#ok<AGROW>
        end
    end
    for k = 1:numel(info.service_inputs)
        key = [agent.name, '.', info.service_inputs{k}];
        if isKey(events, key)
            departures{end+1} = events(key); %#ok<AGROW>
        end
    end
    % Every queue input/output appears at most once in a sync; retain
    % unique labels if a multiparty event supplies several endpoints.
    arrivalRate = lal_mam_label_sum(actionValues, arrivals);
    departureRate = lal_mam_label_sum(actionValues, departures);
    if departureRate > 0
        response = occupancy / departureRate;
    else
        response = NaN;
    end
    names{end+1, 1} = agent.name; %#ok<AGROW>
    QLen(end+1, 1) = occupancy; %#ok<AGROW>
    Busy(end+1, 1) = busy; %#ok<AGROW>
    Util(end+1, 1) = busyServers / info.servers; %#ok<AGROW>
    ArvR(end+1, 1) = arrivalRate; %#ok<AGROW>
    Tput(end+1, 1) = departureRate; %#ok<AGROW>
    RespT(end+1, 1) = response; %#ok<AGROW>
end
queueTable = table(names, QLen, Busy, Util, ArvR, Tput, RespT, ...
    'VariableNames', {'Agent', 'QLen', 'Busy', 'Util', 'ArvR', 'Tput', 'RespT'});
queueTable.Properties.UserData = struct('method', lal.method, 'exact', lal.exact, 'truncated', lal.truncated);
end

function total = lal_mam_label_sum(actionValues, labels)
labels = unique(labels, 'stable');
total = 0;
for k = 1:numel(labels)
    total = total + actionValues(labels{k});
end
end

function q = lal_mam_queue_mean(queueMeans, name)
% Queue means are a struct keyed by agent name, a containers.Map, or a
% table with Agent and QLen columns, depending on the lowering.
if isstruct(queueMeans)
    q = queueMeans.(matlab.lang.makeValidName(name));
elseif isa(queueMeans, 'containers.Map')
    q = queueMeans(name);
else
    q = queueMeans.QLen(strcmp(cellstr(string(queueMeans.Agent)), name));
end
end
