function outputFileName = writeJSIM(self, sn, outputFileName)
% FNAME = WRITEJSIM(SN, FNAME)

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin<3 || isempty(outputFileName)
    % Generate default temp path
    filePath = lineTempName('jsim');
    outputFileName = [filePath, filesep, 'model.jsim'];
end

% JMT has no round-robin (time-slice) server: refuse rather than export a model
% that JMT would simulate under a different discipline.
rrStations = find(sn.sched == SchedStrategy.RR);
if ~isempty(rrStations)
    line_error('LINE:unsupported:SchedStrategy_RR', mfilename, sprintf(['Station %s uses round-robin (RR) scheduling, ' ...
        'which JMT does not support; use SolverCTMC, SolverSSA or SolverLDES.'], sn.nodenames{sn.stationToNode(rrStations(1))}));
end
[simXMLElem, simXMLDoc] = saveXMLHeader(self, self.model.getLogPath);
[simXMLElem, simXMLDoc] = saveClasses(self, simXMLElem, simXMLDoc);

numOfClasses = sn.nclasses;
numOfNodes = sn.nnodes;
for i=1:numOfNodes
    ind = i;
    currentNode = self.model.nodes{i,1};
    node = simXMLDoc.createElement('node');
    node.setAttribute('name', currentNode.name);
    % Ahead of the sections, as SIMmodeldefinition.xsd sequences <node>: the
    % due dates an EDD or EDF buffer is ordered by. A no-op at every other
    % station.
    [simXMLDoc, node] = saveClassSoftDeadlines(self, simXMLDoc, node, ind);

    nodeSections = getSections(currentNode);
    for j=1:length(nodeSections)
        xml_section = simXMLDoc.createElement('section');
        currentSection = nodeSections{1,j};
        if ~isempty(currentSection)
            sectionClassName = currentSection.className;
            % Override className for preemptive strategies - JMT requires PreemptiveServer
            if strcmp(sectionClassName, 'Server') && isa(currentNode, 'Queue')
                sched = currentNode.schedStrategy;
                % EDF is here and EDD is not because EDFStrategy implements
                % jmt.engine.NetStrategies.QueuePutStrategies.PreemptiveStrategy
                % and EDDStrategy does not: Queue.process casts the server
                % section to PreemptiveServer for such a strategy, so an EDF
                % station left on a plain Server aborts the run with
                % "class jmt.engine.NodeSections.Server cannot be cast to class
                % jmt.engine.NodeSections.PreemptiveServer" (Queue.java:560).
                if sched == SchedStrategy.SRPT || sched == SchedStrategy.SRPTPRIO || ...
                   sched == SchedStrategy.LCFSPR || sched == SchedStrategy.LCFSPRPRIO || ...
                   sched == SchedStrategy.LCFSPI || sched == SchedStrategy.LCFSPIPRIO || ...
                   sched == SchedStrategy.FCFSPR || sched == SchedStrategy.FCFSPRPRIO || ...
                   sched == SchedStrategy.FCFSPI || sched == SchedStrategy.FCFSPIPRIO || ...
                   sched == SchedStrategy.EDF
                    sectionClassName = 'PreemptiveServer';
                end
            end
            xml_section.setAttribute('className', sectionClassName);
            switch sectionClassName
                case 'Buffer'
                    xml_section.setAttribute('className', 'Queue'); %overwrite with JMT class name
                    [simXMLDoc, xml_section] = saveBufferCapacity(self, simXMLDoc, xml_section, ind);
                    [simXMLDoc, xml_section] = saveDropStrategy(self, simXMLDoc, xml_section, ind);
                    % Retrial and impatience use different Queue constructors:
                    % With retrial: Queue(Integer, String[], ServiceStrategy[], QueueGetStrategy, QueuePutStrategy[])
                    % With impatience: Queue(Integer, String[], QueueGetStrategy, QueuePutStrategy[], Impatience[])
                    nodeHasRetrial = false;
                    nodes = self.model.getNodes();
                    bufNode = nodes{ind};
                    if isa(bufNode, 'Queue') && ~isempty(bufNode.retrialDelays)
                        for rr = 1:size(bufNode.retrialDelays, 2)
                            if ~isempty(bufNode.retrialDelays{1, rr})
                                nodeHasRetrial = true;
                                break;
                            end
                        end
                    end
                    if nodeHasRetrial
                        [simXMLDoc, xml_section] = saveRetrialDistributions(self, simXMLDoc, xml_section, ind);
                        [simXMLDoc, xml_section] = saveGetStrategy(self, simXMLDoc, xml_section, ind);
                        [simXMLDoc, xml_section] = savePutStrategy(self, simXMLDoc, xml_section, ind);
                    else
                        [simXMLDoc, xml_section] = saveGetStrategy(self, simXMLDoc, xml_section, ind);
                        [simXMLDoc, xml_section] = savePutStrategy(self, simXMLDoc, xml_section, ind);
                        [simXMLDoc, xml_section] = saveImpatience(self, simXMLDoc, xml_section, ind);
                    end
                case 'Server'
                    [simXMLDoc, xml_section] = saveNumberOfServers(self, simXMLDoc, xml_section, ind);
                    [simXMLDoc, xml_section] = saveServerVisits(self, simXMLDoc, xml_section);
                    [simXMLDoc, xml_section] = saveServiceStrategy(self, simXMLDoc, xml_section, ind);
                    [simXMLDoc, xml_section] = saveDelayOffStrategy(self, simXMLDoc, xml_section, ind);
                    % Job parallelism and heterogeneous pools. SimLoader picks the
                    % Server constructor by the positional types of the parameters,
                    % so these five must follow the service strategies as one block.
                    [simXMLDoc, xml_section] = saveClassParallelism(self, simXMLDoc, xml_section, ind);
                    [simXMLDoc, xml_section] = saveServerTypeNames(self, simXMLDoc, xml_section, ind);
                    [simXMLDoc, xml_section] = saveServersPerType(self, simXMLDoc, xml_section, ind);
                    [simXMLDoc, xml_section] = saveServerCompatibilities(self, simXMLDoc, xml_section, ind);
                    [simXMLDoc, xml_section] = saveHeteroSchedPolicy(self, simXMLDoc, xml_section, ind);
                    warnHeteroRates(self, ind);
                    % Note: SwitchoverStrategy is only supported by PollingServer in JMT
                    % Regular Server class does not support switchover times
                    if ~isempty(currentNode.switchoverTime)
                        line_warning(mfilename, 'JMT does not support switchover times for non-polling queues. Switchover times will be ignored for node %s.', currentNode.name);
                    end
                case 'PreemptiveServer'
                    [simXMLDoc, xml_section] = saveNumberOfServers(self, simXMLDoc, xml_section, ind);
                    [simXMLDoc, xml_section] = saveServerVisits(self, simXMLDoc, xml_section);
                    [simXMLDoc, xml_section] = saveServiceStrategy(self, simXMLDoc, xml_section, ind);
                    [simXMLDoc, xml_section] = saveDelayOffStrategy(self, simXMLDoc, xml_section, ind);
                case 'SharedServer'
                    xml_section.setAttribute('className', 'PSServer'); %overwrite with JMT class name
                    [simXMLDoc, xml_section] = saveNumberOfServers(self, simXMLDoc, xml_section, ind);
                    [simXMLDoc, xml_section] = saveServerVisits(self, simXMLDoc, xml_section);
                    [simXMLDoc, xml_section] = saveServiceStrategy(self, simXMLDoc, xml_section, ind);
                    [simXMLDoc, xml_section] = saveDelayOffStrategy(self, simXMLDoc, xml_section, ind);
                    [simXMLDoc, xml_section] = savePreemptiveStrategy(self, simXMLDoc, xml_section, ind);
                    [simXMLDoc, xml_section] = savePreemptiveWeights(self, simXMLDoc, xml_section, ind);
                case 'InfiniteServer'
                    xml_section.setAttribute('className', 'Delay'); %overwrite with JMT class name
                    [simXMLDoc, xml_section] = saveServiceStrategy(self, simXMLDoc, xml_section, ind);
                case 'PollingServer'
                    % we assume identical polling type on each buffer
                    switch sn.nodeparam{ind}{1}.pollingType
                        case PollingType.GATED
                            xml_section.setAttribute('className', 'GatedPollingServer'); %overwrite with JMT class name
                        case PollingType.EXHAUSTIVE
                            xml_section.setAttribute('className', 'ExhaustivePollingServer'); %overwrite with JMT class name
                        case PollingType.KLIMITED
                            xml_section.setAttribute('className', 'LimitedPollingServer'); %overwrite with JMT class name
                        case PollingType.DECREMENTING
                            line_error('LINE:unsupported:SchedStrategy_POLLING', mfilename,['JMT does not support the decrementing ' ...
                                '(semiexhaustive) polling discipline; use the LDES solver.']);
                        case PollingType.GLIMITED
                            line_error('LINE:unsupported:SchedStrategy_POLLING', mfilename,['JMT does not support the G-limited ' ...
                                'polling discipline; use the LDES solver.']);
                    end
                    [simXMLDoc, xml_section] = saveNumberOfServers(self, simXMLDoc, xml_section, ind);
                    [simXMLDoc, xml_section] = saveServerVisits(self, simXMLDoc, xml_section);
                    [simXMLDoc, xml_section] = saveServiceStrategy(self, simXMLDoc, xml_section, ind);
                    [simXMLDoc, xml_section] = saveSwitchoverStrategy(self, simXMLDoc, xml_section, ind);
                case 'RandomSource'
                    [simXMLDoc, xml_section] = saveArrivalStrategy(self, simXMLDoc, xml_section, ind);
                case 'Dispatcher'
                    xml_section.setAttribute('className', 'Router'); %overwrite with JMT class name
                    [simXMLDoc, xml_section] = saveRoutingStrategy(self, simXMLDoc, xml_section, ind);
                case 'StatelessClassSwitcher'
                    xml_section.setAttribute('className', 'ClassSwitch'); %overwrite with JMT class name
                    [simXMLDoc, xml_section] = saveClassSwitchStrategy(self, simXMLDoc, xml_section, ind);
                case 'Cache'
                    % CacheClassSwitcher section has className='Cache'
                    [simXMLDoc, xml_section] = saveCacheStrategy(self, simXMLDoc, xml_section, ind);
                case 'LogTunnel'
                    [simXMLDoc, xml_section] = saveLogTunnel(self, simXMLDoc, xml_section, ind);
                case 'Joiner'
                    xml_section.setAttribute('className', 'Join'); %overwrite with JMT class name
                    [simXMLDoc, xml_section] = saveJoinStrategy(self, simXMLDoc, xml_section, ind);
                case 'Forker'
                    xml_section.setAttribute('className', 'Fork'); %overwrite with JMT class name
                    [simXMLDoc, xml_section] = saveForkStrategy(self, simXMLDoc, xml_section, ind);
                case 'Storage'
                    xml_section.setAttribute('className', 'Storage'); %overwrite with JMT class name
                    [simXMLDoc, xml_section] = saveTotalCapacity(self, simXMLDoc, xml_section, ind);
                    [simXMLDoc, xml_section] = savePlaceCapacities(self, simXMLDoc, xml_section, ind);
                    [simXMLDoc, xml_section] = saveDropRule(self, simXMLDoc, xml_section, ind); % unfinished
                    [simXMLDoc, xml_section] = saveGetStrategy(self, simXMLDoc, xml_section, ind);
                    [simXMLDoc, xml_section] = savePutStrategies(self, simXMLDoc, xml_section, ind);
                case 'Enabling'
                    xml_section.setAttribute('className', 'Enabling'); %overwrite with JMT class name
                    [simXMLDoc, xml_section] = saveEnablingConditions(self, simXMLDoc, xml_section, ind);
                    [simXMLDoc, xml_section] = saveInhibitingConditions(self, simXMLDoc, xml_section, ind);
                case 'Firing'
                    xml_section.setAttribute('className', 'Firing'); %overwrite with JMT class name
                    [simXMLDoc, xml_section] = saveFiringOutcomes(self, simXMLDoc, xml_section, ind);
                case 'Timing'
                    xml_section.setAttribute('className', 'Timing'); %overwrite with JMT class name
                    [simXMLDoc, xml_section] = saveModeNames(self, simXMLDoc, xml_section, ind);
                    [simXMLDoc, xml_section] = saveNumbersOfServers(self, simXMLDoc, xml_section, ind);
                    [simXMLDoc, xml_section] = saveTimingStrategies(self, simXMLDoc, xml_section, ind);
                    [simXMLDoc, xml_section] = saveFiringPriorities(self, simXMLDoc, xml_section, ind);
                    [simXMLDoc, xml_section] = saveFiringWeights(self, simXMLDoc, xml_section, ind);
            end
            node.appendChild(xml_section);
        end
    end
    simXMLElem.appendChild(node);
end

[simXMLElem, simXMLDoc] = saveMetrics(self, simXMLElem, simXMLDoc);
[simXMLElem, simXMLDoc] = saveLinks(self, simXMLElem, simXMLDoc);
[simXMLElem, simXMLDoc] = saveRegions(self, simXMLElem, simXMLDoc);

hasReferenceNodes = false;
preloadNode = simXMLDoc.createElement('preload');
s0 = sn.state;
numOfStations = sn.nstations;
for i=1:numOfStations
    isReferenceNode = false;
    if sn.nodetype(sn.stationToNode(i))~=NodeType.Source && sn.nodetype(sn.stationToNode(i))~=NodeType.Join
        isf = sn.stationToStateful(i);
        % JSIM preloads ONE state, so the station starts in the state its
        % prior names. Several candidate rows are weighted by sn.stateprior:
        % a prior with a single non-zero entry selects that row; a prior with
        % more than one is refused here, since one document cannot hold a
        % distribution (decision of 2026-12-06, TODO "JSIM preload follows
        % stateprior"). The transient ensemble and the sample paths DRAW each
        % replication's state from the prior before they write the document,
        % so they reach here with a single row.
        s0row = s0{isf}(1,:);
        if size(s0{isf},1) > 1 && numel(sn.stateprior{isf}) == size(s0{isf},1)
            nzPrior = find(sn.stateprior{isf}(:) > 0);
            if numel(nzPrior) > 1
                line_error('LINE:unsupported:Analysis', mfilename, sprintf(['Station %s has %d initial states with ' ...
                    'non-zero prior, but a JSIM run preloads a single state. Use getTranAvg or sample*, which draw ' ...
                    'each replication''s initial state from the prior, or set a prior with one non-zero entry.'], ...
                    sn.nodenames{sn.stationToNode(i)}, numel(nzPrior)));
            elseif numel(nzPrior) == 1
                s0row = s0{isf}(nzPrior,:);
            end
        end
        [~, nir] = State.toMarginal(sn, sn.stationToNode(i), s0row);
        stationPopulationsNode = simXMLDoc.createElement('stationPopulations');
        stationPopulationsNode.setAttribute('stationName', sn.nodenames{sn.stationToNode(i)});
        for r=1:numOfClasses
            % Skip closed classes with 0 customers, unless state has jobs via class switching
            if isfinite(sn.njobs(r)) && sn.njobs(r) == 0 && nir(1,r) == 0
                continue;
            end

            classPopulationNode = simXMLDoc.createElement('classPopulation');
            if isinf(sn.njobs(r))
                % case 'open'
                isReferenceNode = true;
                classPopulationNode.setAttribute('population', sprintf('%d',round(nir(1,r))));
                classPopulationNode.setAttribute('refClass', sn.classnames{r});
                stationPopulationsNode.appendChild(classPopulationNode);
            else
                % case 'closed'
                isReferenceNode = true;
                classPopulationNode.setAttribute('population', sprintf('%d',round(nir(1,r))));
                classPopulationNode.setAttribute('refClass', sn.classnames{r});
                stationPopulationsNode.appendChild(classPopulationNode);
            end
        end
    end
    if isReferenceNode
        preloadNode.appendChild(stationPopulationsNode);
    end
    hasReferenceNodes = hasReferenceNodes + isReferenceNode;
end
if hasReferenceNodes
    simXMLElem.appendChild(preloadNode);
end

try
    xmlwrite(outputFileName, simXMLDoc);
catch ME
    getReport(ME,'basic')
    javaaddpath(which('xercesImpl-2.11.0.jar'));
    javaaddpath(which('xml-apis-2.11.0.jar'));
    pkg load io;
    xmlwrite(outputFileName, simXMLDoc);
end
end