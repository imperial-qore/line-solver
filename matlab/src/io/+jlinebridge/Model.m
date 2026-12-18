classdef Model
    % Network <-> jline.lang.Network: nodes, classes, service and routing,
    % plus workflows and random environments. Part of the JLINE facade.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)

        function set_csMatrix(line_node, jnode, jclasses)
            nClasses = length(line_node.model.classes);
            csMatrix = jnode.initClassSwitchMatrix();
            for i = 1:nClasses
                for j = 1:nClasses
                    csMatrix.set(jclasses{i}, jclasses{j}, line_node.server.csFun(i,j,0,0));
                end
            end
            jnode.setClassSwitchingMatrix(csMatrix);
        end

        function set_service(line_node, jnode, job_classes)
            if (isa(line_node, 'Sink') || isa(line_node, 'Router') || isa(line_node, 'Cache') || isa(line_node, 'Logger') || isa(line_node, 'ClassSwitch') || isa(line_node, 'Fork') || isa(line_node, 'Join') || isa(line_node, 'Place') || isa(line_node, 'Transition'))
                return;
            end

            for n = 1 : length(job_classes)
                if (isa(line_node, 'Queue') || isa(line_node, 'Delay'))
                    matlab_dist = line_node.getService(job_classes{n});
                elseif (isa(line_node, 'Source'))
                    matlab_dist = line_node.getArrivalProcess(job_classes{n});
                else
                    line_error('LINE:unsupported:Backend', 'JLINE','Node not supported by JLINE.');
                end
                service_dist = JLINE.from_line_distribution(matlab_dist);

                if (isa(line_node,'Queue') || isa(line_node, 'Delay'))
                    jnode.setService(jnode.getModel().getClasses().get(n-1), service_dist, line_node.schedStrategyPar(n));
                elseif (isa(line_node, 'Source'))
                    jnode.setArrival(jnode.getModel().getClasses().get(n-1), service_dist);
                end
            end
            if isa(line_node, 'Source') && ~isempty(line_node.markedClasses)
                % Marked arrival: the per-class setArrival above only stored K
                % copies of the stream; the binding of mark k to its class and
                % the single shared modulating chain is Source.setMarkedArrival.
                jmarked = java.util.ArrayList();
                for k = 1:numel(line_node.markedClasses)
                    jmarked.add(jnode.getModel().getClasses().get(line_node.markedClasses(k)-1));
                end
                jnode.setMarkedArrival(JLINE.from_line_distribution(line_node.markedProcess), jmarked);
            end
        end

        function set_delayoff(line_node, jnode, job_classes)
            % Transfer setup and delayoff times from MATLAB Queue to Java Queue
            if ~isa(line_node, 'Queue')
                return;
            end

            % Check if setupTime property exists and is not empty
            if ~isprop(line_node, 'setupTime') || isempty(line_node.setupTime)
                return;
            end

            for n = 1 : length(job_classes)
                c = job_classes{n}.index;
                % Check if both setupTime and delayoffTime are set for this class
                if c <= length(line_node.setupTime) && ~isempty(line_node.setupTime{1, c}) && ...
                   c <= length(line_node.delayoffTime) && ~isempty(line_node.delayoffTime{1, c})
                    % Convert MATLAB distributions to Java distributions
                    setup_dist = JLINE.from_line_distribution(line_node.setupTime{1, c});
                    delayoff_dist = JLINE.from_line_distribution(line_node.delayoffTime{1, c});
                    % Set delayoff on the Java Queue
                    jnode.setDelayOff(jnode.getModel().getClasses().get(n-1), setup_dist, delayoff_dist);
                end
            end
        end

        function set_line_service(jline_node, line_node, job_classes, line_classes)
            if (isa(line_node,'Sink')) || isa(line_node, 'ClassSwitch') || isa(line_node, 'Fork') || isa(line_node, 'Join') || isa(line_node, 'Place') || isa(line_node, 'Transition') || isa(line_node, 'Cache')
                return;
            end
            for n = 1:job_classes.size()
                if isa(line_node, 'Queue') && (line_node.schedStrategy == SchedStrategy.PAS || line_node.schedStrategy == SchedStrategy.OI)
                    % A PAS/OI queue is parameterized by mu(c) as a whole; the per-class
                    % processes of the JAR are only the derived mu([r]) and are rebuilt
                    % by setServiceRateFunction. Handled once after the loop.
                    continue;
                elseif (isa(line_node, 'Queue') || isa(line_node, 'Delay'))
                    jdist = jline_node.getServiceProcess(job_classes.get(n-1));
                    matlab_dist = JLINE.from_jline_distribution(jdist);
                    weight = jline_node.getSchedStrategyPar(job_classes.get(n-1));
                    line_node.setService(line_classes{n}, matlab_dist, weight);
                elseif (isa(line_node, 'Source'))
                    jdist = jline_node.getArrivalProcess(job_classes.get(n-1));
                    matlab_dist = JLINE.from_jline_distribution(jdist);
                    line_node.setArrival(line_classes{n}, matlab_dist);
                elseif (isa(line_node, 'Router'))
                    % no-op
                else
                    line_error('LINE:unsupported:Backend', 'JLINE','Node not supported by JLINE.');
                end
            end
            if isa(line_node, 'Queue') && (line_node.schedStrategy == SchedStrategy.PAS || line_node.schedStrategy == SchedStrategy.OI)
                jmuFun = jline_node.getServiceRateFunction();
                if isempty(jmuFun)
                    line_error('LINE:input:Model', 'JLINE', sprintf('PAS queue ''%s'' has no service rate function mu(c).', char(jline_node.getName())));
                end
                % The JAR keys mu on the ordered prefix of 0-based class indices; the
                % MATLAB handle takes the 1-based ordered list (see pas_handle_to_serializablefun)
                line_node.setServiceRateFunction(JLINE.pas_serializablefun_to_handle(jmuFun, char(jline_node.getName())));
                jswap = jline_node.getSwapGraph();
                if line_node.schedStrategy == SchedStrategy.PAS && ~isempty(jswap)
                    line_node.setSwapGraph(JLINE.from_jline_matrix(jswap));
                end
            end
            if isa(line_node, 'Source') && ~isempty(jline_node.getMarkedClasses())
                jmarkedClasses = jline_node.getMarkedClasses();
                markedList = cell(1, jmarkedClasses.size());
                for k = 1:jmarkedClasses.size()
                    markedList{k} = line_classes{jmarkedClasses.get(k-1).getIndex()};
                end
                line_node.setMarkedArrival(JLINE.from_jline_distribution(jline_node.getMarkedProcess()), markedList);
            end
        end

        function node_object = from_line_node(line_node, jnetwork, ~, forkNode, sn)
            % Handle optional sn argument
            if nargin < 5
                sn = [];
            end
            if isa(line_node, 'Delay')
                node_object = javaObject('jline.lang.nodes.Delay', jnetwork, line_node.getName);
            elseif isa(line_node, 'Queue')
                switch line_node.schedStrategy
                    case SchedStrategy.INF
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.INF);
                    case SchedStrategy.FCFS
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.FCFS);
                    case SchedStrategy.LCFS
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.LCFS);
                    case SchedStrategy.SIRO
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.SIRO);
                    case SchedStrategy.SJF
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.SJF);
                    case SchedStrategy.LJF
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.LJF);
                    case SchedStrategy.PS
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.PS);
                    case SchedStrategy.DPS
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.DPS);
                    case SchedStrategy.GPS
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.GPS);
                    case SchedStrategy.SEPT
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.SEPT);
                    case SchedStrategy.LEPT
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.LEPT);
                    case SchedStrategy.HOL
                        % HOL maps to the JAR's own HOL, not FCFSPRIO -- see _kb/12-interfaces-and-docs.md
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.HOL);
                    case SchedStrategy.FCFSPRIO
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.FCFSPRIO);
                    case SchedStrategy.FORK
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.FORK);
                    case SchedStrategy.EXT
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.EXT);
                    case SchedStrategy.REF
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.REF);
                    case SchedStrategy.LCFSPR
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.LCFSPR);
                    case SchedStrategy.LCFSPI
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.LCFSPI);
                    case SchedStrategy.LCFSPRIO
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.LCFSPRIO);
                    case SchedStrategy.LCFSPRPRIO
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.LCFSPRPRIO);
                    case SchedStrategy.LCFSPIPRIO
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.LCFSPIPRIO);
                    case SchedStrategy.FCFSPR
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.FCFSPR);
                    case SchedStrategy.FCFSPI
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.FCFSPI);
                    case SchedStrategy.FCFSPRPRIO
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.FCFSPRPRIO);
                    case SchedStrategy.FCFSPIPRIO
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.FCFSPIPRIO);
                    case SchedStrategy.PSPRIO
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.PSPRIO);
                    case SchedStrategy.DPSPRIO
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.DPSPRIO);
                    case SchedStrategy.GPSPRIO
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.GPSPRIO);
                    case SchedStrategy.POLLING
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.POLLING);
                    case SchedStrategy.RR
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.RR);
                    case SchedStrategy.SRPT
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.SRPT);
                    case SchedStrategy.SRPTPRIO
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.SRPTPRIO);
                    case SchedStrategy.PSJF
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.PSJF);
                    case SchedStrategy.FB
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.FB);
                    case SchedStrategy.LRPT
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.LRPT);
                    case SchedStrategy.EDD
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.EDD);
                    case SchedStrategy.EDF
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.EDF);
                    case SchedStrategy.LPS
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.LPS);
                    case SchedStrategy.SETF
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.SETF);
                    case SchedStrategy.FSP
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.FSP);
                    case SchedStrategy.PAS
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.PAS);
                    case SchedStrategy.OI
                        node_object = javaObject('jline.lang.nodes.Queue', jnetwork, line_node.getName, jline.lang.constant.SchedStrategy.OI);
                    case SchedStrategy.FCFM
                        % The Matching node carries a compatibility graph and per-class
                        % patience that no bridge path marshals; refuse it by name
                        % rather than build a plain Queue that would drop them.
                        line_error('LINE:unsupported:SchedStrategy_FCFM', 'JLINE', sprintf('JLINE conversion does not support the Matching node (FCFM) ''%s''; solve it with lang=''matlab''.', line_node.getName));
                    otherwise
                        line_error('LINE:unsupported:Backend', 'JLINE', sprintf('JLINE conversion does not support the %s scheduling strategy.', char(SchedStrategy.toText(line_node.schedStrategy))));
                end
                nservers = line_node.getNumberOfServers;
                if isinf(nservers)
                    node_object.setNumberOfServers(java.lang.Integer.MAX_VALUE);
                elseif nservers > 1
                    node_object.setNumberOfServers(line_node.getNumberOfServers);
                end
                if ~isempty(line_node.lldScaling)
                    node_object.setLoadDependence(JLINE.from_line_matrix(line_node.lldScaling));
                end
                if ~isempty(line_node.lcdScaling)
                    if isempty(sn)
                        line_error('LINE:unsupported:Backend', 'JLINE', "Class-dependent models require sn struct for MATLAB-to-JAVA translation.");
                    end
                    cdPeakJava = line_node.lcdScalingPeak;
                    if isscalar(cdPeakJava)
                        cdPeakJava = repmat(cdPeakJava, 1, sn.nclasses);
                    end
                    node_object.setLimitedClassDependence(JLINE.handle_to_serializablefun(line_node.lcdScaling, sn), JLINE.from_line_matrix(cdPeakJava(:)'));
                end
                if ~isempty(line_node.ljdScaling)
                    if isempty(sn)
                        line_error('LINE:unsupported:Backend', 'JLINE', "Joint-dependent models require sn struct for MATLAB-to-JAVA translation.");
                    end
                    jdPeakJava = line_node.ljdScalingPeak;
                    if isscalar(jdPeakJava)
                        jdPeakJava = repmat(jdPeakJava, 1, sn.nclasses);
                    end
                    node_object.setLimitedJointDependence(JLINE.handle_to_serializablefun(line_node.ljdScaling, sn), JLINE.from_line_matrix(jdPeakJava(:)'));
                end
                % Set queue capacity if finite
                if ~isinf(line_node.cap)
                    node_object.setCapacity(line_node.cap);
                end
                % Transfer LPS job limit (stored in schedStrategyPar(1))
                if line_node.schedStrategy == SchedStrategy.LPS && ~isempty(line_node.schedStrategyPar) && line_node.schedStrategyPar(1) >= 1
                    node_object.setLimit(int32(line_node.schedStrategyPar(1)));
                end
            elseif isa(line_node, 'Source')
                node_object = javaObject('jline.lang.nodes.Source', jnetwork, line_node.getName);
            elseif isa(line_node, 'Sink')
                node_object = javaObject('jline.lang.nodes.Sink', jnetwork, line_node.getName);
            elseif isa(line_node, 'Router')
                node_object = javaObject('jline.lang.nodes.Router', jnetwork, line_node.getName);
            elseif isa(line_node, 'ClassSwitch')
                node_object = javaObject('jline.lang.nodes.ClassSwitch', jnetwork, line_node.getName);
            elseif isa(line_node, 'Fork')
                node_object = javaObject('jline.lang.nodes.Fork', jnetwork, line_node.name);
                node_object.setTasksPerLink(line_node.output.tasksPerLink);
            elseif isa(line_node, 'Join')
                node_object = javaObject('jline.lang.nodes.Join', jnetwork, line_node.name, forkNode);
            elseif isa(line_node, 'Logger')
                node_object = javaObject('jline.lang.nodes.Logger', jnetwork, line_node.name, [line_node.filePath,line_node.fileName]);
                % Output-field flags transferred unconditionally (JAR defaults all false) -- see _kb/12-interfaces-and-docs.md
                node_object.setStartTime(strcmpi(char(line_node.getStartTime), 'true'));
                node_object.setLoggerName(strcmpi(char(line_node.getLoggerName), 'true'));
                node_object.setTimestamp(strcmpi(char(line_node.getTimestamp), 'true'));
                node_object.setJobID(strcmpi(char(line_node.getJobID), 'true'));
                node_object.setJobClass(strcmpi(char(line_node.getJobClass), 'true'));
                node_object.setTimeSameClass(strcmpi(char(line_node.getTimeSameClass), 'true'));
                node_object.setTimeAnyClass(strcmpi(char(line_node.getTimeAnyClass), 'true'));
            elseif isa(line_node, 'Cache')
                nitems = line_node.items.nitems;
                switch line_node.replacestrategy
                    case ReplacementStrategy.RR
                        repStrategy = jline.lang.constant.ReplacementStrategy.RR;
                    case ReplacementStrategy.FIFO
                        repStrategy = jline.lang.constant.ReplacementStrategy.FIFO;
                    case ReplacementStrategy.SFIFO
                        repStrategy = jline.lang.constant.ReplacementStrategy.SFIFO;
                    case ReplacementStrategy.LRU
                        repStrategy = jline.lang.constant.ReplacementStrategy.LRU;
                    case ReplacementStrategy.HLRU
                        repStrategy = jline.lang.constant.ReplacementStrategy.HLRU;
                    case ReplacementStrategy.CLIMB
                        repStrategy = jline.lang.constant.ReplacementStrategy.CLIMB;
                    case ReplacementStrategy.QLRU
                        repStrategy = jline.lang.constant.ReplacementStrategy.QLRU;
                    otherwise
                        % Named, rather than the "Unrecognized variable repStrategy"
                        % a policy with no branch here used to die on (HLRU, CLIMB
                        % and QLRU did until 2026-10-09).
                        line_error('LINE:unsupported:Cache', 'JLINE', sprintf(['Cache %s uses replacement ' ...
                            'strategy %s, which the JLINE bridge cannot map to the JAR.'], ...
                            line_node.name, ReplacementStrategy.toText(line_node.replacestrategy)));
                end
                if ~isempty(line_node.graph)
                    % graph is a per-item cell array of (h+1)x(h+1) matrices
                    gcells = line_node.graph;
                    if ~iscell(gcells), gcells = {gcells}; end
                    jGraph = javaArray('jline.util.matrix.Matrix', numel(gcells));
                    for gidx = 1:numel(gcells)
                        jGraph(gidx) = JLINE.from_line_matrix(gcells{gidx});
                    end
                    node_object = javaObject('jline.lang.nodes.Cache', jnetwork, line_node.name, nitems, JLINE.from_line_matrix(line_node.itemLevelCap), repStrategy, jGraph);
                else
                    node_object = javaObject('jline.lang.nodes.Cache', jnetwork, line_node.name, nitems, JLINE.from_line_matrix(line_node.itemLevelCap), repStrategy);
                end
                if isprop(line_node,'admissionProb') && ~isempty(line_node.admissionProb)
                    node_object.setAdmissionProb(line_node.admissionProb);
                end
                % per-item storage costs and per-list cost caps (ton21cache Sec. IX)
                if isprop(line_node,'itemSize') && ~isempty(line_node.itemSize)
                    node_object.setItemSizes(JLINE.from_line_matrix(line_node.itemSize(:)'));
                end
                if isprop(line_node,'costCap') && ~isempty(line_node.costCap)
                    node_object.setCostCaps(JLINE.from_line_matrix(line_node.costCap(:)'));
                end
            elseif isa(line_node, 'Place')
                if line_node.isQueueing()
                    % Reconstructed with its scheduling strategy for setService -- see _kb/12-interfaces-and-docs.md
                    jsched = jline.lang.constant.SchedStrategy.fromText(SchedStrategy.toText(line_node.schedStrategy));
                    node_object = javaObject('jline.lang.nodes.Place', jnetwork, line_node.getName, jsched);
                else
                    node_object = javaObject('jline.lang.nodes.Place', jnetwork, line_node.getName);
                end
            elseif isa(line_node, 'Transition')
                % A MATLAB function handle cannot cross into a Java
                % SerializableFunction, so g(marking) would be dropped and the
                % solve would return nominal (unscaled) firing rates silently
                if isprop(line_node, 'firingRateDependence') && ...
                        any(~cellfun(@isempty, line_node.firingRateDependence))
                    line_error('LINE:unsupported:Backend', 'JLINE', sprintf(['Transition ''%s'' has a marking-dependent firing rate, ' ...
                        'which cannot be marshalled to JLINE. Use lang=''matlab'' or lang=''python''.'], ...
                        line_node.getName));
                end
                node_object = javaObject('jline.lang.nodes.Transition', jnetwork, line_node.getName);
                % Modes are added later in from_line_network after classes are created
            else
                line_error('LINE:unsupported:Backend', 'JLINE','Node not supported by JLINE.');
            end
        end

        function node_object = from_jline_node(jline_node, model, job_classes)
            if isa(jline_node, 'jline.lang.nodes.Delay')
                node_object = Delay(model, jline_node.getName.toCharArray');
            elseif isa(jline_node, 'jline.lang.nodes.Queue')
                schedStrategy = jline_node.getSchedStrategy;
                switch schedStrategy.name().toCharArray'
                    case 'INF'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.INF);
                    case 'FCFS'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.FCFS);
                    case 'LCFS'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.LCFS);
                    case 'SIRO'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.SIRO);
                    case 'SJF'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.SJF);
                    case 'LJF'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.LJF);
                    case 'PS'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.PS);
                    case 'DPS'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.DPS);
                    case 'GPS'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.GPS);
                    case 'SEPT'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.SEPT);
                    case 'LEPT'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.LEPT);
                    case {'HOL', 'FCFSPRIO'}
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.FCFSPRIO);
                    case 'FORK'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.FORK);
                    case 'EXT'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.EXT);
                    case 'REF'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.REF);
                    case 'LCFSPR'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.LCFSPR);
                    case 'SRPT'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.SRPT);
                    case 'SRPTPRIO'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.SRPTPRIO);
                    case 'PSJF'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.PSJF);
                    case 'FB'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.FB);
                    case 'LRPT'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.LRPT);
                    case 'PSPRIO'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.PSPRIO);
                    case 'DPSPRIO'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.DPSPRIO);
                    case 'GPSPRIO'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.GPSPRIO);
                    case 'LCFSPI'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.LCFSPI);
                    case 'LCFSPRIO'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.LCFSPRIO);
                    case 'LCFSPRPRIO'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.LCFSPRPRIO);
                    case 'LCFSPIPRIO'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.LCFSPIPRIO);
                    case 'FCFSPR'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.FCFSPR);
                    case 'FCFSPI'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.FCFSPI);
                    case 'FCFSPRPRIO'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.FCFSPRPRIO);
                    case 'FCFSPIPRIO'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.FCFSPIPRIO);
                    case 'POLLING'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.POLLING);
                    case 'RR'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.RR);
                    case 'EDD'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.EDD);
                    case 'EDF'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.EDF);
                    case 'LPS'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.LPS);
                    case 'SETF'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.SETF);
                    case 'FSP'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.FSP);
                    case 'PAS'
                        % mu(c) is recovered in set_line_service as a handle onto the Java table
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.PAS);
                    case 'OI'
                        node_object = Queue(model, jline_node.getName.toCharArray', SchedStrategy.OI);
                    otherwise
                        line_error('LINE:unsupported:Backend', 'JLINE', sprintf('JLINE-to-LINE conversion does not support the %s scheduling strategy.', char(schedStrategy.name())));
                end
                node_object.setNumberOfServers(jline_node.getNumberOfServers);
                cap = jline_node.getCap();
                if cap < intmax && cap > 0
                    node_object.setCapacity(cap);
                end
                if ~isempty(JLINE.from_jline_matrix(jline_node.getLimitedLoadDependence))
                    node_object.setLoadDependence(JLINE.from_jline_matrix(jline_node.getLimitedLoadDependence));
                end
            elseif isa(jline_node, 'jline.lang.nodes.Source')
                node_object = Source(model, jline_node.getName.toCharArray');
            elseif isa(jline_node, 'jline.lang.nodes.Sink')
                node_object = Sink(model, jline_node.getName.toCharArray');
            elseif isa(jline_node, 'jline.lang.nodes.Router')
                node_object = Router(model, jline_node.getName.toCharArray');
            elseif isa(jline_node, 'jline.lang.nodes.ClassSwitch')
                nClasses = job_classes.size;
                csMatrix = zeros(nClasses, nClasses);
                for r = 1:nClasses
                    for s = 1:nClasses
                        csMatrix(r,s) = jline_node.getServer.applyCsFun(r-1,s-1);
                    end
                end
                node_object = ClassSwitch(model, jline_node.getName.toCharArray', csMatrix);
            elseif isa(jline_node, 'jline.lang.nodes.Cache')
                numItems = jline_node.getNumberOfItems();
                itemLevelCap = JLINE.from_jline_matrix(jline_node.getItemLevelCap());
                replPolicy = jline_node.getReplacementStrategy();
                switch char(replPolicy)
                    case 'LRU'
                        rp = ReplacementStrategy.LRU;
                    case 'FIFO'
                        rp = ReplacementStrategy.FIFO;
                    case 'RR'
                        rp = ReplacementStrategy.RR;
                    otherwise
                        rp = ReplacementStrategy.LRU;
                end
                node_object = Cache(model, jline_node.getName.toCharArray', numItems, itemLevelCap, rp);
                % hitClass, missClass, and popularity set later in jline_to_line
            elseif isa(jline_node, 'jline.lang.nodes.Fork')
                node_object = Fork(model, jline_node.getName.toCharArray');
                tpl = jline_node.getOutput().tasksPerLink;
                if tpl > 1
                    node_object.setTasksPerLink(tpl);
                end
            elseif isa(jline_node, 'jline.lang.nodes.Join')
                node_object = Join(model, jline_node.getName.toCharArray');
                % joinOf is set later in jline_to_line after all nodes are created
            elseif isa(jline_node, 'jline.lang.nodes.Place')
                node_object = Place(model, jline_node.getName.toCharArray');
            elseif isa(jline_node, 'jline.lang.nodes.Transition')
                node_object = Transition(model, jline_node.getName.toCharArray');
                % Note: Mode configurations need to be set after classes are created
            else
                line_error('LINE:unsupported:Backend', 'JLINE','Node not supported by JLINE.');
            end
        end

        function node_class = from_line_class(line_class, jnetwork)
            % Check signal classes first (before their base classes)
            if isa(line_class, 'ClosedSignal')
                % ClosedSignal -> jline.lang.ClosedSignal
                jSignalType = jline.lang.constant.SignalType.fromID(line_class.signalType);
                [jRemDist, jRemPol] = JLINE.from_line_signal_removal(line_class);
                if isempty(jRemDist) && isempty(jRemPol)
                    node_class = javaObject('jline.lang.ClosedSignal', jnetwork, line_class.getName, jSignalType, jnetwork.getNodeByName(line_class.refstat.getName), line_class.priority);
                else
                    node_class = javaObject('jline.lang.ClosedSignal', jnetwork, line_class.getName, jSignalType, jnetwork.getNodeByName(line_class.refstat.getName), line_class.priority, jRemDist, jRemPol);
                end
            elseif isa(line_class, 'Signal') || isa(line_class, 'OpenSignal')
                % Signal/OpenSignal -> jline.lang.Signal (includes CATASTROPHE type)
                jSignalType = jline.lang.constant.SignalType.fromID(line_class.signalType);
                [jRemDist, jRemPol] = JLINE.from_line_signal_removal(line_class);
                if isempty(jRemDist) && isempty(jRemPol)
                    node_class = javaObject('jline.lang.Signal', jnetwork, line_class.getName, jSignalType, line_class.priority);
                else
                    node_class = javaObject('jline.lang.Signal', jnetwork, line_class.getName, jSignalType, line_class.priority, jRemDist, jRemPol);
                end
            elseif isa(line_class, 'OpenClass')
                node_class = javaObject('jline.lang.OpenClass', jnetwork, line_class.getName, line_class.priority);
            elseif isa(line_class, 'SelfLoopingClass')
                node_class = javaObject('jline.lang.SelfLoopingClass', jnetwork, line_class.getName, line_class.population, jnetwork.getNodeByName(line_class.refstat.getName), line_class.priority);
            elseif isa(line_class, 'ClosedClass')
                node_class = javaObject('jline.lang.ClosedClass', jnetwork, line_class.getName, line_class.population, jnetwork.getNodeByName(line_class.refstat.getName), line_class.priority);
            else
                line_error('LINE:unsupported:Backend', 'JLINE','Class type not supported by JLINE.');
            end
            % Transfer relative deadline (used by EDD/EDF scheduling)
            if isprop(line_class, 'deadline') && ~isempty(line_class.deadline) && ~isinf(line_class.deadline)
                node_class.setDeadline(line_class.deadline);
            end
            if line_class.isReferenceClass()
                node_class.setReferenceClass(true);
            end
        end

        function node_class = from_jline_class(jclass, model)
            % Check signal classes first (their base classes would match below)
            if isa(jclass, 'jline.lang.ClosedSignal')
                [remDist, remPol] = JLINE.from_jline_signal_removal(jclass);
                node_class = ClosedSignal(model, jclass.getName.toCharArray', jclass.getSignalType().getID(), model.getNodeByName(jclass.getReferenceStation.getName), jclass.getPriority, remDist, remPol);
            elseif isa(jclass, 'jline.lang.OpenSignal')
                node_class = OpenSignal(model, jclass.getName.toCharArray', jclass.getSignalType().getID(), jclass.getPriority);
            elseif isa(jclass, 'jline.lang.Signal')
                [remDist, remPol] = JLINE.from_jline_signal_removal(jclass);
                node_class = Signal(model, jclass.getName.toCharArray', jclass.getSignalType().getID(), jclass.getPriority, remDist, remPol);
            elseif isa(jclass, 'jline.lang.OpenClass')
                node_class = OpenClass(model, jclass.getName.toCharArray', jclass.getPriority);
            elseif isa(jclass, 'jline.lang.SelfLoopingClass')
                node_class = SelfLoopingClass(model, jclass.getName.toCharArray', jclass.getNumberOfJobs, model.getNodeByName(jclass.getReferenceStation.getName), jclass.getPriority);
            elseif isa(jclass, 'jline.lang.ClosedClass')
                node_class = ClosedClass(model, jclass.getName.toCharArray', jclass.getNumberOfJobs, model.getNodeByName(jclass.getReferenceStation.getName), jclass.getPriority);
            else
                line_error('LINE:unsupported:Backend', 'JLINE','Class type not supported by JLINE.');
            end
            % Transfer relative deadline (used by EDD/EDF scheduling)
            dl = jclass.getDeadline();
            if isfinite(dl)
                node_class.deadline = dl;
            end
        end

        function set_derived_routing(jrt_matrix, jclasses, jnodes, sn, connections, matlab2java_node_idx, i, k)
            % Routing entries for a (node,class) pair whose strategy the JAR
            % DERIVES from its connection matrix rather than from declared
            % probabilities: RAND, JSQ and SQ.
            %
            % link() builds that connection matrix out of the entries it is
            % given and nothing else, so a pair contributing none leaves the
            % node with NO outgoing arc: getRoutingMatrix then writes an
            % all-zero row for it and every solver reads the model as
            % degenerate -- an empty AvgTable, or the whole closed population
            % parked at one station. The probabilities are MATLAB's own
            % resolution (sn.rtnodes), which already excludes the Sink for a
            % closed class and routes nothing out of a Source; the JAR
            % re-derives the same uniform split once the strategy is
            % re-declared after link().
            K = sn.nclasses;
            jsrc = jnodes.get(matlab2java_node_idx(i));
            for j = find(connections(i,:))
                jdest_idx = matlab2java_node_idx(j);
                % A destination reached under a class switch is still one arc:
                % the switch travels on the ClassSwitch node's own csMatrix and
                % never on this entry, so the whole (i,k)->j mass is what says
                % whether the connection is there.
                pij = sum(sn.rtnodes((i-1)*K+k, (j-1)*K+(1:K)));
                if jdest_idx >= 0 && pij > 0
                    jrt_matrix.set(jclasses.get(k-1), jclasses.get(k-1), jsrc, jnodes.get(jdest_idx), pij);
                end
            end
        end

        function from_line_links(model, jmodel)
            connections = model.getConnectionMatrix();
            [m, ~] = size(connections);
            jnodes = jmodel.getNodes();
            jclasses = jmodel.getClasses();
            njclasses = jclasses.size();
            line_nodes = model.getNodes;
            sn = model.getStruct;

            % (node,class) pairs whose routing the JAR DERIVES from its own
            % connection matrix (RAND, JSQ, SQ), re-declared after link().
            derivedRouting = zeros(0,2);

            % Build mapping from MATLAB node index to Java node index
            % (accounting for skipped auto-added ClassSwitch nodes)
            matlab2java_node_idx = zeros(1, length(line_nodes));
            jidx = 0;
            for i = 1:length(line_nodes)
                if isa(line_nodes{i}, 'ClassSwitch') && line_nodes{i}.autoAdded
                    matlab2java_node_idx(i) = -1;  % Mark as skipped
                else
                    matlab2java_node_idx(i) = jidx;
                    jidx = jidx + 1;
                end
            end

            %nodevisits = cellsum(sn.nodevisits);
            % [ ] Update to consider different weights/routing for classes
            if isempty(sn.rtorig)
                useLinkMethod = false; % this model did not call link()
            else
                jrt_matrix = jmodel.initRoutingMatrix();
                useLinkMethod = true;
            end

            % For models with auto-added ClassSwitch nodes, use sn.rtorig directly
            % to set up routing with proper class switching
            hasAutoCS = false;
            for i = 1:length(line_nodes)
                if isa(line_nodes{i}, 'ClassSwitch') && line_nodes{i}.autoAdded
                    hasAutoCS = true;
                    break;
                end
            end

            if useLinkMethod && hasAutoCS
                % sn.rtorig already excludes auto-added ClassSwitch nodes (station-indexed) -- see _kb/12-interfaces-and-docs.md
                for r = 1:njclasses
                    for s = 1:njclasses
                        if ~isempty(sn.rtorig{r,s})
                            Prs = sn.rtorig{r,s};
                            [nrows, ncols] = size(Prs);
                            for i = 1:nrows
                                for j = 1:ncols
                                    if Prs(i,j) > 0
                                        % sn.rtorig uses station indices which map to non-CS nodes
                                        % Find the java node indices by matching station index to node
                                        jsrc_idx = i - 1;  % Direct mapping since rtorig excludes CS
                                        jdest_idx = j - 1;
                                        jrt_matrix.set(jclasses.get(r-1), jclasses.get(s-1), jnodes.get(jsrc_idx), jnodes.get(jdest_idx), Prs(i,j));
                                    end
                                end
                            end
                        end
                    end
                end
                % rtorig carries PROBABILITIES, never the strategies, so every
                % node would come out of link() as PROB. Harmless for RAND,
                % whose resolution IS the uniform split rtorig already carries,
                % but JSQ and SQ would lose their state dependence and be
                % solved as static probabilities. The arcs are already in
                % place, so these pairs need only the re-declaration below.
                for i = 1:m
                    if isa(line_nodes{i}, 'ClassSwitch') && line_nodes{i}.autoAdded
                        continue;
                    end
                    for k = 1:njclasses
                        kstrat = RoutingStrategy.fromText(line_nodes{i}.output.outputStrategy{k}{2});
                        if kstrat == RoutingStrategy.RAND || kstrat == RoutingStrategy.JSQ ...
                                || kstrat == RoutingStrategy.SQ
                            derivedRouting(end+1,:) = [i, k];
                        end
                    end
                end
            else
                % Original logic for models without auto-added ClassSwitch
                for i = 1:m
                    line_node = line_nodes{i};

                    % Skip auto-added ClassSwitch nodes - Java will add them automatically
                    if isa(line_node, 'ClassSwitch') && line_node.autoAdded
                        continue;
                    end

                    jnode_idx = matlab2java_node_idx(i);
                    for k = 1:njclasses
                        output_strat = line_node.output.outputStrategy{k};
                        switch RoutingStrategy.fromText(output_strat{2})
                            case RoutingStrategy.DISABLED
                                jnodes.get(jnode_idx).setRouting(jclasses.get(k-1),jline.lang.constant.RoutingStrategy.DISABLED);
                            case RoutingStrategy.RAND
                                jnodes.get(jnode_idx).setRouting(jclasses.get(k-1),jline.lang.constant.RoutingStrategy.RAND);
                                outlinks_i=find(connections(i,:));
                                if useLinkMethod
                                    % RAND's destinations ARE the connection matrix -- see _kb/12-interfaces-and-docs.md
                                    derivedRouting(end+1,:) = [i, k];
                                    JLINE.set_derived_routing(jrt_matrix, jclasses, jnodes, sn, connections, matlab2java_node_idx, i, k);
                                else
                                    for j= outlinks_i(:)'
                                        jdest_idx = matlab2java_node_idx(j);
                                        if jdest_idx >= 0
                                            jmodel.addLink(jnodes.get(jnode_idx), jnodes.get(jdest_idx));
                                        end
                                    end
                                end
                            case RoutingStrategy.RROBIN
                                jnodes.get(jnode_idx).setRouting(jclasses.get(k-1),jline.lang.constant.RoutingStrategy.RROBIN);
                                outlinks_i=find(connections(i,:))';
                                if useLinkMethod
                                    line_error('LINE:unsupported:RoutingStrategy_RROBIN', 'JLINE','RROBIN cannot be used together with the link() command.');
                                end
                                for j= outlinks_i(:)'
                                    jdest_idx = matlab2java_node_idx(j);
                                    if jdest_idx >= 0
                                        jmodel.addLink(jnodes.get(jnode_idx), jnodes.get(jdest_idx));
                                    end
                                end
                            case RoutingStrategy.SDR
                                % Krzesinski state-dependent routing: the JAR
                                % takes the whole subnetwork in one call, so the
                                % declared branch topology is translated from
                                % MATLAB node objects to the JAR's own nodes.
                                % See _kb/16-state-dependent-routing.md
                                outlinks_i=find(connections(i,:))';
                                if useLinkMethod
                                    line_error('LINE:unsupported:RoutingStrategy_SDR', 'JLINE','State-dependent routing cannot be used together with the link() command.');
                                end
                                for j= outlinks_i(:)'
                                    jdest_idx = matlab2java_node_idx(j);
                                    if jdest_idx >= 0
                                        jmodel.addLink(jnodes.get(jnode_idx), jnodes.get(jdest_idx));
                                    end
                                end
                                decl = output_strat{3}{1};
                                B = numel(decl.branch);
                                jbranches = java.util.ArrayList();
                                jbranches.add(java.util.ArrayList());  % index 1 is the complement M-V
                                for b = 2:B
                                    jb = java.util.ArrayList();
                                    for q = 1:numel(decl.branch{b})
                                        jb.add(jmodel.getNodeByName(decl.branch{b}{q}.getName()));
                                    end
                                    jbranches.add(jb);
                                end
                                jlevel = int32(decl.level(:)');
                                jC = decl.C(:)';
                                jd = decl.d;
                                jnodes.get(jnode_idx).setStateDepRouting(jclasses.get(k-1), ...
                                    jmodel.getNodeByName(decl.departure.getName()), ...
                                    jbranches, jlevel, jC, jd);
                            case RoutingStrategy.WRROBIN
                                outlinks_i=find(connections(i,:))';
                                for j= outlinks_i(:)'
                                    jdest_idx = matlab2java_node_idx(j);
                                    if jdest_idx >= 0
                                        jmodel.addLink(jnodes.get(jnode_idx), jnodes.get(jdest_idx));
                                    end
                                end
                                if useLinkMethod
                                    line_error('LINE:unsupported:RoutingStrategy_RROBIN', 'JLINE','RROBIN cannot be used together with the link() command.');
                                end
                                for j= 1:length(output_strat{3})
                                    node_target = jmodel.getNodeByName(output_strat{3}{j}{1}.getName());
                                    weight = output_strat{3}{j}{2};
                                    jnodes.get(jnode_idx).setRouting(jclasses.get(k-1),jline.lang.constant.RoutingStrategy.WRROBIN, node_target, weight);
                                end
                            case RoutingStrategy.PROB
                                outlinks_i=find(connections(i,:));
                                jnodes.get(jnode_idx).setRouting(jclasses.get(k-1), jline.lang.constant.RoutingStrategy.PROB);
                                if ~useLinkMethod
                                    for j= outlinks_i(:)'
                                        jdest_idx = matlab2java_node_idx(j);
                                        if jdest_idx >= 0
                                            jmodel.addLink(jnodes.get(jnode_idx), jnodes.get(jdest_idx));
                                        end
                                    end
                                end
                                if length(output_strat) >= 3
                                    probabilities = output_strat{3};
                                    for j = 1:length(probabilities)
                                        dest_idx = probabilities{j}{1}.index;
                                        jdest_idx = matlab2java_node_idx(dest_idx);
                                        if (connections(i, dest_idx) ~= 0) && jdest_idx >= 0
                                            if useLinkMethod
                                                jrt_matrix.set(jclasses.get(k-1), jclasses.get(k-1), jnodes.get(jnode_idx), jnodes.get(jdest_idx), probabilities{j}{2});
                                            else
                                                jnodes.get(jnode_idx).setProbRouting(jclasses.get(k-1), jnodes.get(jdest_idx), probabilities{j}{2});
                                            end
                                        end
                                    end
                                end
                            case RoutingStrategy.JSQ
                                jnodes.get(jnode_idx).setRouting(jclasses.get(k-1),jline.lang.constant.RoutingStrategy.JSQ);
                                outlinks_i=find(connections(i,:))';
                                if ~useLinkMethod
                                    for j= outlinks_i(:)'
                                        jdest_idx = matlab2java_node_idx(j);
                                        if jdest_idx >= 0
                                            jmodel.addLink(jnodes.get(jnode_idx), jnodes.get(jdest_idx));
                                        end
                                    end
                                else
                                    derivedRouting(end+1,:) = [i, k];
                                    JLINE.set_derived_routing(jrt_matrix, jclasses, jnodes, sn, connections, matlab2java_node_idx, i, k);
                                end
                            case RoutingStrategy.SQ
                                jnodes.get(jnode_idx).setRouting(jclasses.get(k-1),jline.lang.constant.RoutingStrategy.SQ);
                                if length(output_strat) >= 3 && ~isempty(output_strat{3})
                                    dparam = output_strat{3}{1};
                                    jnodes.get(jnode_idx).setSQRouting(jclasses.get(k-1), int32(dparam));
                                end
                                outlinks_i=find(connections(i,:))';
                                if ~useLinkMethod
                                    for j= outlinks_i(:)'
                                        jdest_idx = matlab2java_node_idx(j);
                                        if jdest_idx >= 0
                                            jmodel.addLink(jnodes.get(jnode_idx), jnodes.get(jdest_idx));
                                        end
                                    end
                                else
                                    derivedRouting(end+1,:) = [i, k];
                                    JLINE.set_derived_routing(jrt_matrix, jclasses, jnodes, sn, connections, matlab2java_node_idx, i, k);
                                end
                            otherwise
                                line_warning('JLINE', sprintf('''%s'' routing strategy not supported by JLINE, setting as Disabled.\n',output_strat{2}));
                                jnodes.get(jnode_idx).setRouting(jclasses.get(k-1),jline.lang.constant.RoutingStrategy.DISABLED);
                        end
                    end
                end
            end
            if useLinkMethod
                jmodel.link(jrt_matrix);
                % link() declares every entry it applies as PROB, so the pairs
                % whose routing the JAR derives from the connection matrix are
                % re-declared here, as LineModelIO's own JSON reader does after
                % link(P): setRouting leaves the single null-destination entry
                % those strategies are read from.
                for z = 1:size(derivedRouting,1)
                    dn = derivedRouting(z,1); dk = derivedRouting(z,2);
                    jnode = jnodes.get(matlab2java_node_idx(dn));
                    dstrat = line_nodes{dn}.output.outputStrategy{dk};
                    switch RoutingStrategy.fromText(dstrat{2})
                        case RoutingStrategy.RAND
                            jnode.setRouting(jclasses.get(dk-1), jline.lang.constant.RoutingStrategy.RAND);
                        case RoutingStrategy.JSQ
                            jnode.setRouting(jclasses.get(dk-1), jline.lang.constant.RoutingStrategy.JSQ);
                        case RoutingStrategy.SQ
                            jnode.setRouting(jclasses.get(dk-1), jline.lang.constant.RoutingStrategy.SQ);
                            if length(dstrat) >= 3 && ~isempty(dstrat{3})
                                jnode.setSQRouting(jclasses.get(dk-1), int32(dstrat{3}{1}));
                            end
                    end
                end
                % Align the sn.rtorig be the same, treating artificial
                % ClassSwitch nodes as if they were explicitly specified
                jsn = jmodel.getStruct(true);
                rtorig = java.util.HashMap();
                if ~isempty(model.sn.rtorig)
                    if iscell(model.sn.rtorig)
                        for r = 1:njclasses
                            sub_rtorig = java.util.HashMap();
                            for s = 1:njclasses
                                sub_rtorig.put(jclasses.get(s-1), JLINE.from_line_matrix(model.sn.rtorig{r,s}));
                            end
                            rtorig.put(jclasses.get(r-1), sub_rtorig);
                        end
                    end
                end
                jsn.rtorig = rtorig;
            end
        end

        function model = from_jline_routing(model, jnetwork)
            jnodes = jnetwork.getNodes();
            jclasses = jnetwork.getClasses();
            n_nodes = jnodes.size();
            network_nodes = model.getNodes;
            network_classes = model.getClasses;

            % Build name-to-MATLAB-node map (JAR and MATLAB may order nodes differently)
            node_by_name = configureDictionary('string','cell');
            for nn = 1:length(network_nodes)
                node_by_name{network_nodes{nn}.name} = network_nodes{nn};
            end

            connections = JLINE.from_jline_matrix(jnetwork.getConnectionMatrix());
            [row,col] = find(connections);
            for i=1:length(row)
                from_name = char(jnodes.get(row(i)-1).getName());
                to_name = char(jnodes.get(col(i)-1).getName());
                model.addLink(node_by_name{from_name}, node_by_name{to_name});
            end

            for n = 1 : n_nodes
                jnode = jnodes.get(n-1);
                cur_node = node_by_name{char(jnode.getName())};
                output_strategies = jnode.getOutputStrategies();
                n_strategies = output_strategies.size();
                for m = 1 : n_strategies
                    output_strat = output_strategies.get(m-1);
                    routing_strat = output_strat.getRoutingStrategy;
                    routing_strat_classidx = output_strat.getJobClass.getIndex();
                    switch char(routing_strat)
                        case 'RAND'
                            cur_node.setRouting(network_classes{routing_strat_classidx}, RoutingStrategy.RAND);
                        case 'RROBIN'
                            cur_node.setRouting(network_classes{routing_strat_classidx}, RoutingStrategy.RROBIN);
                        case 'WRROBIN'
                            dest = output_strat.getDestination();
                            if ~isempty(dest)
                                dest_name = char(dest.getName());
                                if isKey(node_by_name, dest_name)
                                    weight = output_strat.getProbability();
                                    cur_node.setRouting(network_classes{routing_strat_classidx}, RoutingStrategy.WRROBIN, node_by_name{dest_name}, weight);
                                end
                            end
                        case 'DISABLED'
                            cur_node.setRouting(network_classes{routing_strat_classidx}, RoutingStrategy.DISABLED);
                    end
                end
            end
        end

        function model = from_jline_links(model, jnetwork)
            P = model.initRoutingMatrix;
            jnodes = jnetwork.getNodes();
            jclasses = jnetwork.getClasses();
            n_classes = jclasses.size();
            n_nodes = jnodes.size();
            network_nodes = model.getNodes;

            % Build JAR-to-MATLAB node index mapping (node orders may differ)
            jar2ml = zeros(1, n_nodes);
            for jj = 1:n_nodes
                jar_name = char(jnodes.get(jj-1).getName());
                for mm = 1:length(network_nodes)
                    if strcmp(network_nodes{mm}.name, jar_name)
                        jar2ml(jj) = mm;
                        break;
                    end
                end
            end

            % rtorig is the matrix the JAR model was linked with, so it is
            % complete for EVERY class. The OutputStrategy scan below is not: a
            % class routed by a non-PROB strategy (RAND, RROBIN, ...) holds a
            % single entry with a NULL destination, so its whole row is invisible
            % there. Reading the strategies first therefore silently dropped
            % every connection used only by such a class -- a Delay self-loop
            % under RAND (cqn_mmpp2_service) and a Router's outgoing links
            % (cache_replc_routing), which severed the network. rtorig is
            % preferred whenever it is available and the scan is the fallback.
            % Its order is that of the nodes BEFORE link ran, i.e. without the
            % auto-added CS nodes; a mismatch means that broke -- see _kb/12.
            usedRtorig = false;
            sn = jnetwork.getStruct;
            n_ml_nodes = length(model.getNodes);
            if ~isempty(sn.rtorig)
                rtblocks = cell(n_classes, n_classes);
                sized = true;
                for r = 1:n_classes
                    for s = 1:n_classes
                        rtMat = JLINE.from_jline_matrix(sn.rtorig.get(jclasses.get(r-1)).get(jclasses.get(s-1)));
                        if ~isempty(rtMat)
                            if ~isequal(size(rtMat), [n_ml_nodes, n_ml_nodes])
                                sized = false;
                            end
                            rtblocks{r,s} = rtMat;
                            usedRtorig = usedRtorig || any(rtMat(:) > 0);
                        end
                    end
                end
                if sized && usedRtorig
                    for r = 1:n_classes
                        for s = 1:n_classes
                            if ~isempty(rtblocks{r,s})
                                P{r,s} = rtblocks{r,s};
                            end
                        end
                    end
                else
                    usedRtorig = false;
                end
            end

            if ~usedRtorig
                for n = 1 : n_nodes
                    jnode = jnodes.get(n-1);
                    output_strategies = jnode.getOutputStrategies();
                    n_strategies = output_strategies.size();
                    for m = 1 : n_strategies
                        output_strat = output_strategies.get(m-1);
                        dest = output_strat.getDestination();
                        if~isempty(dest) % disabled strategy
                            in_idx = jar2ml(jnetwork.getNodeIndex(jnode)+1);
                            out_idx = jar2ml(jnetwork.getNodeIndex(dest)+1);
                            if in_idx == 0 || out_idx == 0
                                continue; % node absent from the rebuilt model
                            end
                            if n_classes == 1
                                P{1}(in_idx,out_idx) = output_strat.getProbability();
                            else
                                strat_class = output_strat.getJobClass();
                                class_idx = jnetwork.getJobClassIndex(strat_class)+1;
                                P{class_idx,class_idx}(in_idx,out_idx) = output_strat.getProbability();
                            end
                        end
                    end
                end
            end

            model.link(P);

            % Restore non-PROB routing strategies (RROBIN, WRROBIN, etc.)
            % after link(), which sets all routing to PROB
            network_nodes = model.getNodes;
            network_classes = model.getClasses;
            node_by_name = configureDictionary('string','cell');
            for nn = 1:length(network_nodes)
                node_by_name{network_nodes{nn}.name} = network_nodes{nn};
            end
            for n = 1 : n_nodes
                jnode = jnodes.get(n-1);
                if ~isKey(node_by_name, char(jnode.getName()))
                    continue; % a node link() re-created carries link()'s routing
                end
                cur_node = node_by_name{char(jnode.getName())};
                output_strategies = jnode.getOutputStrategies();
                n_strategies = output_strategies.size();
                for m = 1 : n_strategies
                    output_strat = output_strategies.get(m-1);
                    routing_strat = output_strat.getRoutingStrategy;
                    routing_strat_classidx = output_strat.getJobClass.getIndex();
                    switch char(routing_strat)
                        % RAND and DISABLED are DECLARED, not derived: link(P)
                        % installs the resolved probabilities as PROB, so without
                        % this the round-tripped model reports a different
                        % strategy than the one it was built with (numerically
                        % equal only while the outlinks stay equiprobable).
                        case 'RAND'
                            cur_node.setRouting(network_classes{routing_strat_classidx}, RoutingStrategy.RAND);
                        case 'DISABLED'
                            cur_node.setRouting(network_classes{routing_strat_classidx}, RoutingStrategy.DISABLED);
                        case 'RROBIN'
                            cur_node.setRouting(network_classes{routing_strat_classidx}, RoutingStrategy.RROBIN);
                        case 'WRROBIN'
                            dest = output_strat.getDestination();
                            if ~isempty(dest)
                                dest_name = char(dest.getName());
                                if isKey(node_by_name, dest_name)
                                    % Clear stale PROB entries before first WRROBIN weight
                                    classIdx = routing_strat_classidx;
                                    if length(cur_node.output.outputStrategy) >= classIdx && ...
                                            length(cur_node.output.outputStrategy{1, classIdx}) >= 3
                                        curStrat = cur_node.output.outputStrategy{1, classIdx}{2};
                                        if ~strcmp(curStrat, 'WeightedRoundRobin')
                                            cur_node.output.outputStrategy{1, classIdx}{3} = {};
                                        end
                                    end
                                    weight = output_strat.getProbability();
                                    cur_node.setRouting(network_classes{routing_strat_classidx}, RoutingStrategy.WRROBIN, node_by_name{dest_name}, weight);
                                end
                            end
                    end
                end
            end

            % Invalidate cached struct after modifying routing strategies
            model.resetStruct();

            %Align the sn.rtorig be the same (Assume Java network is
            %created by calling Network.link)
            sn = jnetwork.getStruct;
            rtorig = cell(n_classes, n_classes);
            for r = 1:n_classes
                for s = 1:n_classes
                    rtorig{r,s} = JLINE.from_jline_matrix(sn.rtorig.get(jclasses.get(r-1)).get(jclasses.get(s-1)));
                end
            end
            model.sn.rtorig = rtorig;
        end

        function [jnetwork] = from_line_network(model)
            %w = warning;
            %warning('off');
            sn = model.getStruct;

            jnetwork = javaObject('jline.lang.Network', model.getName);
            % setChecks carried over before link() (SolverLN fast-mode layers) -- see _kb/12-interfaces-and-docs.md
            jnetwork.setChecks(logical(model.getChecks));
            line_nodes = model.getNodes;
            line_classes = model.getClasses;

            jnodes = cell(1,length(line_nodes));
            jclasses = cell(1,length(line_classes));

            for n = 1 : length(line_nodes)
                % Skip auto-added ClassSwitch nodes - Java's link() will add them automatically
                if isa(line_nodes{n}, 'ClassSwitch') && line_nodes{n}.autoAdded
                    continue;
                end
                if isa(line_nodes{n}, 'Join')
                    jnodes{n} = JLINE.from_line_node(line_nodes{n}, jnetwork, line_classes, jnodes{line_nodes{n}.joinOf.index}, sn);
                else
                    jnodes{n} = JLINE.from_line_node(line_nodes{n}, jnetwork, line_classes, [], sn);
                end
            end

            for n = 1 : length(line_classes)
                jclasses{n} = JLINE.from_line_class(line_classes{n}, jnetwork);
            end

            % Set up forJobClass associations for signal classes
            for n = 1 : length(line_classes)
                if (isa(line_classes{n}, 'Signal') || isa(line_classes{n}, 'OpenSignal') || isa(line_classes{n}, 'ClosedSignal'))
                    if ~isempty(line_classes{n}.targetJobClass)
                        targetIdx = line_classes{n}.targetJobClass.index;
                        jclasses{n}.forJobClass(jclasses{targetIdx});
                    end
                end
            end

            for n = 1: length(jnodes)
                if isempty(jnodes{n})
                    continue;  % Skip nodes that were not converted (e.g., auto-added ClassSwitch)
                end
                JLINE.set_service(line_nodes{n}, jnodes{n}, line_classes);
                JLINE.set_delayoff(line_nodes{n}, jnodes{n}, line_classes);
            end

            % Set drop rules for stations (after classes are created)
            for n = 1: length(jnodes)
                if isempty(jnodes{n})
                    continue;  % Skip nodes that were not converted
                end
                if isa(line_nodes{n}, 'Station') && ~isa(line_nodes{n}, 'Source')
                    for r = 1:length(line_classes)
                        if length(line_nodes{n}.dropRule) >= r && ~isempty(line_nodes{n}.dropRule(r))
                            dropRule = line_nodes{n}.dropRule(r);
                            switch dropRule
                                case DropStrategy.DROP
                                    jnodes{n}.setDropRule(jclasses{r}, jline.lang.constant.DropStrategy.Drop);
                                case DropStrategy.BAS
                                    jnodes{n}.setDropRule(jclasses{r}, jline.lang.constant.DropStrategy.BlockingAfterService);
                                case DropStrategy.BBS
                                    jnodes{n}.setDropRule(jclasses{r}, jline.lang.constant.DropStrategy.BlockingBeforeService);
                                case DropStrategy.RSRD
                                    jnodes{n}.setDropRule(jclasses{r}, jline.lang.constant.DropStrategy.ReServiceOnRejection);
                                % WAITQ (-1, MATLAB's universal default) is never transferred -- see _kb/12-interfaces-and-docs.md
                            end
                        end
                    end
                    % Transfer per-class capacity limits (setChainCapacity/classCap)
                    if ~isempty(line_nodes{n}.classCap)
                        for r = 1:min(length(line_classes), length(line_nodes{n}.classCap))
                            if isfinite(line_nodes{n}.classCap(r)) && line_nodes{n}.classCap(r) >= 0
                                jnodes{n}.setClassCap(jclasses{r}, int32(line_nodes{n}.classCap(r)));
                            end
                        end
                    end
                end
            end

            % Set polling type and switchover times for polling queues
            for n = 1: length(jnodes)
                if isempty(jnodes{n})
                    continue;
                end
                if isa(line_nodes{n}, 'Queue') && line_nodes{n}.schedStrategy == SchedStrategy.POLLING
                    % Set polling type
                    if ~isempty(line_nodes{n}.pollingType) && ~isempty(line_nodes{n}.pollingType{1})
                        pollingType = line_nodes{n}.pollingType{1};
                        switch pollingType
                            case PollingType.GATED
                                jPollingType = jline.lang.constant.PollingType.GATED;
                            case PollingType.EXHAUSTIVE
                                jPollingType = jline.lang.constant.PollingType.EXHAUSTIVE;
                            case PollingType.KLIMITED
                                jPollingType = jline.lang.constant.PollingType.KLIMITED;
                            case PollingType.DECREMENTING
                                jPollingType = jline.lang.constant.PollingType.DECREMENTING;
                            case PollingType.GLIMITED
                                jPollingType = jline.lang.constant.PollingType.GLIMITED;
                            otherwise
                                line_error('LINE:unsupported:Backend', 'JLINE', sprintf('Unsupported polling type for the Java backend: %d.', PollingType.toId(pollingType)));
                        end
                        if (pollingType == PollingType.KLIMITED || pollingType == PollingType.GLIMITED) && ~isempty(line_nodes{n}.pollingPar)
                            jnodes{n}.setPollingType(jPollingType, int32(line_nodes{n}.pollingPar));
                        else
                            jnodes{n}.setPollingType(jPollingType);
                        end
                    end
                    % Set switchover times
                    if ~isempty(line_nodes{n}.switchoverTime)
                        for r = 1:length(line_classes)
                            if length(line_nodes{n}.switchoverTime) >= r && ~isempty(line_nodes{n}.switchoverTime{r})
                                soTime = line_nodes{n}.switchoverTime{r};
                                if ~isa(soTime, 'Immediate')
                                    jnodes{n}.setSwitchover(jclasses{r}, JLINE.from_line_distribution(soTime));
                                end
                            end
                        end
                    end
                end
            end

            % Round-robin time slices (quantum), per class
            for n = 1: length(jnodes)
                if isempty(jnodes{n}) || ~isa(line_nodes{n}, 'Queue') || line_nodes{n}.schedStrategy ~= SchedStrategy.RR
                    continue;
                end
                for r = 1:length(line_classes)
                    if length(line_nodes{n}.quantum) >= r && ~isempty(line_nodes{n}.quantum{r})
                        jnodes{n}.setQuantum(jclasses{r}, JLINE.from_line_distribution(line_nodes{n}.quantum{r}));
                    end
                end
            end

            % Transfer impatience features (reneging, balking, retrial) for queues
            % These require classes to be created first.
            for n = 1: length(jnodes)
                if isempty(jnodes{n})
                    continue;
                end
                if ~isa(line_nodes{n}, 'Queue')
                    continue;
                end
                % Immediate feedback (self-looping jobs stay in service): either
                % 'all' or a cell array of class indices on the MATLAB side
                if ~isempty(line_nodes{n}.immediateFeedback)
                    if ischar(line_nodes{n}.immediateFeedback)
                        jnodes{n}.setImmediateFeedback(true);
                    elseif iscell(line_nodes{n}.immediateFeedback)
                        for fbc = 1:length(line_nodes{n}.immediateFeedback)
                            jnodes{n}.setImmediateFeedback(jclasses{line_nodes{n}.immediateFeedback{fbc}});
                        end
                    end
                end
                for r = 1:length(line_classes)
                    % Reneging (timer-based patience). Only RENEGING is supported;
                    % BALKING via setPatience is rejected by both MATLAB and the JAR.
                    if ~isempty(line_nodes{n}.patienceDistributions) && ...
                            r <= length(line_nodes{n}.patienceDistributions) && ...
                            ~isempty(line_nodes{n}.patienceDistributions{1, r})
                        patDist = line_nodes{n}.patienceDistributions{1, r};
                        if ~isa(patDist, 'Disabled')
                            impType = ImpatienceType.RENEGING;
                            if ~isempty(line_nodes{n}.impatienceTypes) && ...
                                    r <= length(line_nodes{n}.impatienceTypes) && ...
                                    ~isempty(line_nodes{n}.impatienceTypes{1, r})
                                impType = line_nodes{n}.impatienceTypes{1, r};
                            end
                            jImpType = jline.lang.constant.ImpatienceType.fromID(int32(impType));
                            jnodes{n}.setPatience(jclasses{r}, jImpType, JLINE.from_line_distribution(patDist));
                        end
                    end
                    % Balking (state-based, queue-length/expected-wait thresholds)
                    if ~isempty(line_nodes{n}.balkingStrategies) && ...
                            r <= length(line_nodes{n}.balkingStrategies) && ...
                            ~isempty(line_nodes{n}.balkingStrategies{1, r})
                        balkStrat = line_nodes{n}.balkingStrategies{1, r};
                        switch balkStrat
                            case BalkingStrategy.QUEUE_LENGTH
                                jBalkStrat = jline.lang.constant.BalkingStrategy.QUEUE_LENGTH;
                            case BalkingStrategy.EXPECTED_WAIT
                                jBalkStrat = jline.lang.constant.BalkingStrategy.EXPECTED_WAIT;
                            case BalkingStrategy.COMBINED
                                jBalkStrat = jline.lang.constant.BalkingStrategy.COMBINED;
                            otherwise
                                jBalkStrat = jline.lang.constant.BalkingStrategy.QUEUE_LENGTH;
                        end
                        thresholds = line_nodes{n}.balkingThresholds{1, r};
                        jThresholds = java.util.ArrayList();
                        for ti = 1:length(thresholds)
                            th = thresholds{ti};
                            minJobs = th{1};
                            maxJobs = th{2};
                            if isinf(maxJobs)
                                maxJobs = java.lang.Integer.MAX_VALUE;
                            end
                            jThresholds.add(javaObject('jline.lang.constant.BalkingThreshold', int32(minJobs), int32(maxJobs), th{3}));
                        end
                        jnodes{n}.setBalking(jclasses{r}, jBalkStrat, jThresholds);
                    end
                    % Retrial (orbit + retrial delay distribution)
                    if ~isempty(line_nodes{n}.retrialDelays) && ...
                            r <= length(line_nodes{n}.retrialDelays) && ...
                            ~isempty(line_nodes{n}.retrialDelays{1, r})
                        retDist = line_nodes{n}.retrialDelays{1, r};
                        if ~isa(retDist, 'Disabled')
                            maxAttempts = -1;
                            if ~isempty(line_nodes{n}.retrialMaxAttempts) && r <= length(line_nodes{n}.retrialMaxAttempts)
                                maxAttempts = line_nodes{n}.retrialMaxAttempts(r);
                            end
                            jnodes{n}.setRetrial(jclasses{r}, JLINE.from_line_distribution(retDist), int32(maxAttempts));
                        end
                    end
                    % Orbit impatience (abandonment from the retrial orbit)
                    if ~isempty(line_nodes{n}.orbitImpatienceDistributions) && ...
                            r <= length(line_nodes{n}.orbitImpatienceDistributions) && ...
                            ~isempty(line_nodes{n}.orbitImpatienceDistributions{1, r})
                        orbDist = line_nodes{n}.orbitImpatienceDistributions{1, r};
                        if ~isa(orbDist, 'Disabled')
                            jnodes{n}.setOrbitImpatience(jclasses{r}, JLINE.from_line_distribution(orbDist));
                        end
                    end
                    % Batch rejection probability (retrial queues)
                    if ~isempty(line_nodes{n}.batchRejectProb) && ...
                            r <= length(line_nodes{n}.batchRejectProb) && ...
                            line_nodes{n}.batchRejectProb(r) > 0
                        jnodes{n}.setBatchRejectProbability(jclasses{r}, line_nodes{n}.batchRejectProb(r));
                    end
                end
            end

            % PAS rate function + swap graph transfer; requires classes created first -- see _kb/12-interfaces-and-docs.md
            for n = 1: length(jnodes)
                if isempty(jnodes{n})
                    continue;
                end
                if ~isa(line_nodes{n}, 'Queue') || ...
                        (line_nodes{n}.schedStrategy ~= SchedStrategy.PAS && line_nodes{n}.schedStrategy ~= SchedStrategy.OI)
                    continue;
                end
                if isempty(line_nodes{n}.svcRateFun)
                    line_error('LINE:input:Model', 'JLINE', sprintf('PAS queue ''%s'' has no service rate function mu(c); set it via setService(@(c) ...).', line_nodes{n}.getName));
                end
                if isinf(line_nodes{n}.cap)
                    line_error('LINE:unsupported:Backend', 'JLINE', sprintf('PAS queue ''%s'' requires a finite capacity for JLINE conversion; set it via setCap(...).', line_nodes{n}.getName));
                end
                jSerFun = JLINE.pas_handle_to_serializablefun(line_nodes{n}.svcRateFun, sn.nclasses, line_nodes{n}.cap);
                jnodes{n}.setServiceRateFunction(jSerFun);
                % Transfer the swap graph if explicitly set (otherwise the JAR
                % defaults to a complete graph at struct refresh, as MATLAB does)
                if ~isempty(line_nodes{n}.swapGraph)
                    jnodes{n}.setSwapGraph(JLINE.from_line_matrix(line_nodes{n}.swapGraph));
                end
            end

            % Transfer heterogeneous server types and their per-(serverType,class)
            % service distributions. Requires classes to be created first.
            for n = 1: length(jnodes)
                if isempty(jnodes{n})
                    continue;
                end
                if ~isa(line_nodes{n}, 'Queue') || isempty(line_nodes{n}.serverTypes)
                    continue;
                end
                % Map MATLAB class names to Java class objects
                % Add each server type with its compatible classes
                jServerTypes = cell(1, length(line_nodes{n}.serverTypes));
                for st = 1:length(line_nodes{n}.serverTypes)
                    serverType = line_nodes{n}.serverTypes{st};
                    jCompat = java.util.ArrayList();
                    compatClasses = serverType.getCompatibleClasses();
                    for cc = 1:length(compatClasses)
                        jCompat.add(jclasses{compatClasses{cc}.index});
                    end
                    jST = javaObject('jline.lang.constant.ServerType', serverType.getName(), int32(serverType.getNumOfServers()), jCompat);
                    jnodes{n}.addServerType(jST);
                    jServerTypes{st} = jST;
                end
                % Set heterogeneous scheduling policy
                switch line_nodes{n}.heteroSchedPolicy
                    case HeteroSchedPolicy.ORDER
                        jHetPol = jline.lang.constant.HeteroSchedPolicy.ORDER;
                    case HeteroSchedPolicy.ALIS
                        jHetPol = jline.lang.constant.HeteroSchedPolicy.ALIS;
                    case HeteroSchedPolicy.ALFS
                        jHetPol = jline.lang.constant.HeteroSchedPolicy.ALFS;
                    case HeteroSchedPolicy.FAIRNESS
                        jHetPol = jline.lang.constant.HeteroSchedPolicy.FAIRNESS;
                    case HeteroSchedPolicy.FSF
                        jHetPol = jline.lang.constant.HeteroSchedPolicy.FSF;
                    case HeteroSchedPolicy.RAIS
                        jHetPol = jline.lang.constant.HeteroSchedPolicy.RAIS;
                    otherwise
                        jHetPol = jline.lang.constant.HeteroSchedPolicy.ORDER;
                end
                jnodes{n}.setHeteroSchedPolicy(jHetPol);
                % Set per-(serverType, class) service distributions
                for st = 1:length(line_nodes{n}.serverTypes)
                    serverType = line_nodes{n}.serverTypes{st};
                    for r = 1:length(line_classes)
                        hetDist = line_nodes{n}.getHeteroService(line_classes{r}, serverType);
                        if ~isempty(hetDist)
                            jnodes{n}.setService(jclasses{r}, jServerTypes{st}, JLINE.from_line_distribution(hetDist));
                        end
                    end
                end
            end

            for n = 1: length(jnodes)
                if isempty(jnodes{n})
                    continue;  % Skip nodes that were not converted
                end
                if isa(line_nodes{n},"ClassSwitch") && ~line_nodes{n}.autoAdded
                    % Only set csMatrix for user-defined ClassSwitch nodes (not auto-added)
                    JLINE.set_csMatrix(line_nodes{n}, jnodes{n}, jclasses);
                elseif isa(line_nodes{n},"Join")
                    jnodes{n}.initJoinJobClasses();
                    % Restore RAND routing for all classes, matching ClosedClass/OpenClass
                    % constructor behavior (initJoinJobClasses sets DISABLED by default)
                    for r = 1 : sn.nclasses
                        jnodes{n}.setRouting(jclasses{r}, jline.lang.constant.RoutingStrategy.RAND);
                    end
                    % Join quorum strategy/count transferred after initJoinJobClasses resets defaults
                    for r = 1 : sn.nclasses
                        if length(line_nodes{n}.input.joinStrategy) >= r && ~isempty(line_nodes{n}.input.joinStrategy{r}) ...
                                && line_nodes{n}.input.joinStrategy{r} == JoinStrategy.PARTIAL
                            jnodes{n}.setStrategy(jclasses{r}, jline.lang.constant.JoinStrategy.PARTIAL);
                        end
                        if length(line_nodes{n}.input.joinRequired) >= r && ~isempty(line_nodes{n}.input.joinRequired{r}) ...
                                && line_nodes{n}.input.joinRequired{r} > 0
                            jnodes{n}.setRequired(jclasses{r}, line_nodes{n}.input.joinRequired{r});
                        end
                    end
                elseif isa(line_nodes{n},"Cache")
                    hitC = line_nodes{n}.server.hitClass;
                    missC = line_nodes{n}.server.missClass;
                    for r = 1 : sn.nclasses
                        % Per-class cache setup gated on what the class actually has, not hitClass alone -- see _kb/09-ldes-and-cache.md
                        hasPop = numel(line_nodes{n}.popularity) >= r ...
                            && ~isempty(line_nodes{n}.popularity{r}) ...
                            && ~isa(line_nodes{n}.popularity{r},'Disabled');
                        hasHit = length(hitC) >= r && full(hitC(r)) > 0;
                        hasMiss = length(missC) >= r && full(missC(r)) > 0;
                        if hasPop
                            jnodes{n}.setRead(jclasses{r}, JLINE.from_line_distribution(line_nodes{n}.popularity{r}));
                        end
                        if hasHit
                            jnodes{n}.setHitClass(jclasses{r}, jclasses{full(hitC(r))});
                        end
                        if hasMiss
                            jnodes{n}.setMissClass(jclasses{r}, jclasses{full(missC(r))});
                        end
                    end
                    % Transfer accessProb from MATLAB to Java
                    if ~isempty(line_nodes{n}.accessProb)
                        accessProbMat = line_nodes{n}.accessProb;
                        [K1, K2] = size(accessProbMat);
                        jAccessProb = javaArray('jline.util.matrix.Matrix', K1, K2);
                        for k1 = 1:K1
                            for k2 = 1:K2
                                if ~isempty(accessProbMat{k1, k2})
                                    jAccessProb(k1, k2) = JLINE.from_line_matrix(accessProbMat{k1, k2});
                                end
                            end
                        end
                        jnodes{n}.setAccessProb(jAccessProb);
                    end
                    % attachRetrievalSystem restores delayed-hit bookkeeping the JAR solvers detect -- see _kb/09-ldes-and-cache.md
                    if ~isempty(line_nodes{n}.retrievalSystemQueueIndices) ...
                            && numEntries(line_nodes{n}.retrievalSystemQueueIndices) > 0
                        rsqi = line_nodes{n}.retrievalSystemQueueIndices;
                        rclasses = line_nodes{n}.server.retrievalClasses; % [nItems x nclasses], 1-based or -1
                        nItemsRS = size(rclasses, 1);
                        keysRS = keys(rsqi);
                        for kk = 1:numel(keysRS)
                            jobinIdx0 = double(keysRS(kk));            % 0-based arrival class index
                            jobinClassObj = jclasses{jobinIdx0 + 1};
                            queueIdxs = rsqi{keysRS(kk)};              % 1-based MATLAB node indices
                            qList = javaObject('java.util.ArrayList');
                            for q = 1:numel(queueIdxs)
                                qList.add(java.lang.Integer(int32(queueIdxs(q) - 1))); % 0-based node index
                            end
                            rcArr = javaArray('jline.lang.JobClass', nItemsRS);
                            for i = 1:nItemsRS
                                rIdx = rclasses(i, jobinIdx0 + 1);
                                if rIdx >= 1
                                    rcArr(i) = jclasses{rIdx};
                                end
                            end
                            jnodes{n}.attachRetrievalSystem(jobinClassObj, qList, rcArr);
                        end
                    end
                elseif isa(line_nodes{n}, "Place") && line_nodes{n}.isQueueing()
                    % QPN embedded queue marshalled after classes exist; setService flips the Place to queueing -- see _kb/12-interfaces-and-docs.md
                    for r = 1:sn.nclasses
                        if numel(line_nodes{n}.serviceProcess) >= r && ~isempty(line_nodes{n}.serviceProcess{r})
                            jdist = JLINE.from_line_distribution(line_nodes{n}.serviceProcess{r});
                            jnodes{n}.setService(jclasses{r}, jdist);
                        end
                    end
                    nsrv = line_nodes{n}.numberOfServers;
                    if ~isinf(nsrv)
                        jnodes{n}.setNumberOfServers(int32(nsrv));
                    end
                    for r = 1:sn.nclasses
                        if numel(line_nodes{n}.departureDiscipline) >= r && line_nodes{n}.departureDiscipline(r) > 0
                            jnodes{n}.setDepartureDiscipline(jclasses{r}, ...
                                jline.lang.constant.DepartureDiscipline.fromID(line_nodes{n}.departureDiscipline(r)));
                        end
                    end
                elseif isa(line_nodes{n}, "Transition")
                    % First, add modes (must be done after classes are created)
                    for m = 1:line_nodes{n}.getNumberOfModes()
                        modeName = line_nodes{n}.modeNames{m};
                        jmode = jnodes{n}.addMode(modeName);
                        % Set timing strategy
                        switch line_nodes{n}.timingStrategies(m)
                            case TimingStrategy.TIMED
                                jnodes{n}.setTimingStrategy(jmode, jline.lang.constant.TimingStrategy.TIMED);
                            case TimingStrategy.IMMEDIATE
                                jnodes{n}.setTimingStrategy(jmode, jline.lang.constant.TimingStrategy.IMMEDIATE);
                        end
                        % Set distribution
                        jnodes{n}.setDistribution(jmode, JLINE.from_line_distribution(line_nodes{n}.distributions{m}));
                        % Set firing weights and priorities
                        jnodes{n}.setFiringWeights(jmode, line_nodes{n}.firingWeights(m));
                        jnodes{n}.setFiringPriorities(jmode, int32(line_nodes{n}.firingPriorities(m)));
                        % Set number of servers
                        nsrv = line_nodes{n}.numberOfServers(m);
                        if isinf(nsrv)
                            jnodes{n}.setNumberOfServers(jmode, java.lang.Integer(intmax('int32')));
                        else
                            jnodes{n}.setNumberOfServers(jmode, java.lang.Integer(int32(nsrv)));
                        end
                    end
                    % Now set enabling conditions, inhibiting conditions, and firing outcomes
                    jmodes = jnodes{n}.getModes();
                    for m = 1:line_nodes{n}.getNumberOfModes()
                        jmode = jmodes.get(m-1);
                        enabCond = line_nodes{n}.enablingConditions{m};
                        inhibCond = line_nodes{n}.inhibitingConditions{m};
                        firingOut = line_nodes{n}.firingOutcomes{m};
                        % Condition matrices sized at addMode time; bound access by their own row count to avoid over-indexing
                        for r = 1:sn.nclasses
                            for i = 1:length(line_nodes)
                                % Set enabling conditions
                                if i <= size(enabCond, 1) && enabCond(i, r) > 0 && isa(line_nodes{i}, 'Place')
                                    jnodes{n}.setEnablingConditions(jmode, jclasses{r}, jnodes{i}, enabCond(i, r));
                                end
                                % Set inhibiting conditions
                                if i <= size(inhibCond, 1) && inhibCond(i, r) < Inf && isa(line_nodes{i}, 'Place')
                                    jnodes{n}.setInhibitingConditions(jmode, jclasses{r}, jnodes{i}, inhibCond(i, r));
                                end
                                % Set firing outcomes
                                if i <= size(firingOut, 1) && firingOut(i, r) ~= 0
                                    jnodes{n}.setFiringOutcome(jmode, jclasses{r}, jnodes{i}, firingOut(i, r));
                                end
                            end
                        end
                    end
                end
            end

            % Node states transferred before from_line_links to precede the JAR's initDefault validation -- see _kb/12-interfaces-and-docs.md
            for n = 1: length(line_nodes)
                if isempty(jnodes{n})
                    continue;
                end
                if line_nodes{n}.isStateful
                    jnodes{n}.setState(JLINE.from_line_matrix(line_nodes{n}.getState));
                    jnodes{n}.setStateSpace(JLINE.from_line_matrix(line_nodes{n}.getStateSpace));
                    jnodes{n}.setStatePrior(JLINE.from_line_matrix(line_nodes{n}.getStatePrior));
                end
            end

            % Assume JLINE and LINE network are both created via link
            JLINE.from_line_links(model, jnetwork);

            % Transfer finite capacity regions from MATLAB to Java
            if ~isempty(model.regions)
                for f = 1:length(model.regions)
                    fcr = model.regions{f};
                    % Convert MATLAB node list to Java list
                    javaNodeList = java.util.ArrayList();
                    for i = 1:length(fcr.nodes)
                        matlabNode = fcr.nodes{i};
                        % Find corresponding Java node by name
                        nodeName = matlabNode.getName();
                        for j = 1:length(line_nodes)
                            if strcmp(line_nodes{j}.getName(), nodeName) && ~isempty(jnodes{j})
                                javaNodeList.add(jnodes{j});
                                break;
                            end
                        end
                    end
                    % Create Java FCR
                    jfcr = jnetwork.addRegion(javaNodeList);
                    % Set global max jobs
                    if fcr.globalMaxJobs > 0 && ~isinf(fcr.globalMaxJobs)
                        jfcr.setGlobalMaxJobs(fcr.globalMaxJobs);
                    end
                    % Global memory budget passed unrounded (fractional classSize footprints are legitimate)
                    if fcr.globalMaxMemory > 0 && ~isinf(fcr.globalMaxMemory)
                        jfcr.setGlobalMaxMemory(fcr.globalMaxMemory);
                    end
                    % Set per-class max jobs, memory, footprint, weight, drop rules
                    for r = 1:length(line_classes)
                        if length(fcr.classMaxJobs) >= r && fcr.classMaxJobs(r) > 0 && ~isinf(fcr.classMaxJobs(r))
                            jfcr.setClassMaxJobs(jclasses{r}, fcr.classMaxJobs(r));
                        end
                        if length(fcr.classMaxMemory) >= r && fcr.classMaxMemory(r) > 0 && ~isinf(fcr.classMaxMemory(r))
                            jfcr.setClassMaxMemory(jclasses{r}, round(fcr.classMaxMemory(r)));
                        end
                        % classSize passed unrounded, matching the JMT XML writer; default-valued (1) entries skipped as redundant
                        if length(fcr.classSize) >= r && isfinite(fcr.classSize(r)) && fcr.classSize(r) >= 0 && fcr.classSize(r) ~= 1
                            jfcr.setClassSize(jclasses{r}, fcr.classSize(r));
                        end
                        if length(fcr.classWeight) >= r && isfinite(fcr.classWeight(r)) && fcr.classWeight(r) > 0 && fcr.classWeight(r) ~= 1
                            jfcr.setClassWeight(jclasses{r}, fcr.classWeight(r));
                        end
                        if length(fcr.dropRule) >= r
                            % Convert MATLAB DropStrategy numeric to Java DropStrategy enum
                            jDropStrategy = jline.lang.constant.DropStrategy.fromID(fcr.dropRule(r));
                            jfcr.setDropRule(jclasses{r}, jDropStrategy);
                        end
                    end
                    % Transfer linear constraints if set
                    if fcr.hasLinearConstraints()
                        jA = JLINE.from_line_matrix(fcr.constraintA);
                        jb = JLINE.from_line_matrix(fcr.constraintB);
                        jfcr.setLinearConstraints(jA, jb);
                    end
                end
            end

            % CTMC reward handles marshalled as a tabulated TabulatedRewardFunction -- see _kb/12-interfaces-and-docs.md
            if (isstruct(sn) && isfield(sn, 'reward') || isprop(sn, 'reward')) && ~isempty(sn.reward)
                for ri = 1:length(sn.reward)
                    jnetwork.setReward(sn.reward{ri}.name, JLINE.reward_handle_to_tabulatedfun(sn.reward{ri}.fn, sn));
                end
            end

            % Node states transferred before initDefault so it only fills nodes still lacking one
            for n = 1: length(line_nodes)
                if isempty(jnodes{n})
                    continue;  % Skip nodes that were not converted
                end
                if line_nodes{n}.isStateful
                    jnodes{n}.setState(JLINE.from_line_matrix(line_nodes{n}.getState));
                    jnodes{n}.setStateSpace(JLINE.from_line_matrix(line_nodes{n}.getStateSpace));
                    jnodes{n}.setStatePrior(JLINE.from_line_matrix(line_nodes{n}.getStatePrior));
                end
            end
            jnetwork.initDefault;
            % Force struct refresh so sn.state reflects updated node states
            jnetwork.setHasStruct(false);

        end

        function jnetwork = line_to_jline(model)
            jnetwork = LINE2JLINE(model);
        end

        function muFun = pas_serializablefun_to_handle(jmuFun, nodeName)
            % MUFUN = PAS_SERIALIZABLEFUN_TO_HANDLE(JMUFUN, NODENAME)
            % The MATLAB mu(c) handle (1-based ordered class list) of a JAR PAS/OI
            % service rate function. A jline.util.PrecomputedRateFunction is a
            % TABLE, not the function: pas_handle_to_serializablefun stores every
            % ordered sequence of length 1..cap and the table answers its default
            % 0.0 for anything else, which would read as a silent zero service
            % rate. Its coverage is recovered exactly from the table itself
            % (size = sum_{k=1..cap} K^k), and the handle refuses a list outside
            % it instead of returning that default. Any other JAR function is
            % evaluated directly.
            if isa(jmuFun, 'jline.util.PrecomputedRateFunction')
                K = double(jmuFun.getNumClasses());
                n = double(jmuFun.size());
                cap = 0; tot = 0; term = 1;
                while tot < n
                    cap = cap + 1;
                    term = term * K;
                    tot = tot + term;
                end
                if tot ~= n
                    line_error('LINE:internal:Invariant', 'JLINE', sprintf(['PAS queue ''%s'': the JAR rate table ' ...
                        'holds %d entries, which is not the sum_{k=1..cap} %d^k of a complete ordered ' ...
                        'enumeration, so its coverage cannot be recovered.'], nodeName, n, K));
                end
                muFun = @(c) JLINE.pas_table_lookup(jmuFun, c, K, cap, nodeName);
            else
                muFun = @(c) double(jmuFun.apply(JLINE.from_line_matrix(reshape(c, 1, []) - 1)));
            end
        end

        function val = pas_table_lookup(jmuFun, c, K, cap, nodeName)
            % VAL = PAS_TABLE_LOOKUP(JMUFUN, C, K, CAP, NODENAME)
            % mu(c) read off a precomputed JAR rate table covering every ordered
            % list of length 1..CAP over classes 1..K; a list outside it is an error.
            % The empty list is an idle station, whose rate is 0 by definition
            % (as pas_swap2order states), not a table lookup.
            c = reshape(c, 1, []);
            if isempty(c)
                val = 0;
                return
            end
            if numel(c) > cap || any(c < 1 | c > K | c ~= round(c))
                line_error('LINE:input:Model', 'JLINE', sprintf(['PAS queue ''%s'': mu(c) was recovered from ' ...
                    'the JAR as a table precomputed over the ordered class lists of length 1..%d on %d ' ...
                    'classes, and c = [%s] lies outside it; the table would answer 0.0 there, which is ' ...
                    'not mu(c). Rebuild the model in MATLAB with the original rate function.'], ...
                    nodeName, cap, K, num2str(c)));
            end
            val = double(jmuFun.apply(JLINE.from_line_matrix(c - 1)));
        end

        function tf = jline_uses_links(jnetwork)
            % True when jline_to_line restores the routing with link(rtorig).
            % State-dependent routing (RROBIN, WRROBIN, JSQ, SQ) cannot go
            % through link(P), which overwrites every strategy with PROB, and a
            % model with no rtorig was never linked in the first place.
            network_nodes = jnetwork.getNodes;
            for n = 1 : network_nodes.size
                output_strategies = network_nodes.get(n-1).getOutputStrategies();
                for m = 1 : output_strategies.size()
                    rs = char(output_strategies.get(m-1).getRoutingStrategy);
                    if any(strcmp(rs, {'RROBIN','WRROBIN','JSQ','SQ'}))
                        tf = false;
                        return;
                    end
                end
            end
            tf = ~isempty(jnetwork.getStruct.rtorig);
        end

        function model = jline_to_line(jnetwork)
            if isa(jnetwork,'JNetwork')
                jnetwork = jnetwork.obj;
            end
            %javaaddpath(jar_loc);
            model = Network(char(jnetwork.getName));
            network_nodes = jnetwork.getNodes;
            job_classes = jnetwork.getClasses;

            line_nodes = cell(network_nodes.size,1);
            line_classes = cell(job_classes.size,1);

            % An auto-added ClassSwitch is a PRODUCT of link(P), which re-creates
            % it, so creating it here too collides on the name -- see _kb/12.
            useLinks = JLINE.jline_uses_links(jnetwork);
            autoCS = false(1, network_nodes.size);
            if useLinks
                for n = 1 : network_nodes.size
                    jn = network_nodes.get(n-1);
                    autoCS(n) = isa(jn, 'jline.lang.nodes.ClassSwitch') && jn.autoAdded;
                end
            end

            for n = 1 : network_nodes.size
                if ~isa(network_nodes.get(n-1), 'jline.lang.nodes.ClassSwitch')
                    line_nodes{n} = JLINE.from_jline_node(network_nodes.get(n-1), model, job_classes);
                end
            end

            for n = 1 : job_classes.size
                line_classes{n} = JLINE.from_jline_class(job_classes.get(n-1), model);
            end

            % Deferred signal target association (forJobClass), once all
            % classes exist
            for n = 1 : job_classes.size
                jc = job_classes.get(n-1);
                if isa(jc, 'jline.lang.ClosedSignal') || isa(jc, 'jline.lang.OpenSignal') || isa(jc, 'jline.lang.Signal')
                    jtarget = jc.getTargetJobClass();
                    if ~isempty(jtarget)
                        tname = char(jtarget.getName);
                        for m = 1 : job_classes.size
                            if strcmp(line_classes{m}.name, tname)
                                line_classes{n}.forJobClass(line_classes{m});
                                break;
                            end
                        end
                    end
                end
            end

            for n = 1 : network_nodes.size
                if isa(network_nodes.get(n-1), 'jline.lang.nodes.ClassSwitch') && ~autoCS(n)
                    line_nodes{n} = JLINE.from_jline_node(network_nodes.get(n-1), model, job_classes);
                end
            end

            % Deferred Fork/Join linking: set joinOf on Join nodes
            for n = 1 : network_nodes.size
                jnode = network_nodes.get(n-1);
                if isa(jnode, 'jline.lang.nodes.Join') && ~isempty(jnode.joinOf)
                    forkName = char(jnode.joinOf.getName);
                    for m = 1 : network_nodes.size
                        if ~isempty(line_nodes{m}) && isa(line_nodes{m}, 'Fork') && strcmp(line_nodes{m}.name, forkName)
                            line_nodes{n}.joinOf = line_nodes{m};
                            break;
                        end
                    end
                end
            end

            % Deferred Cache setup: set hitClass, missClass, popularity
            for n = 1 : network_nodes.size
                jnode = network_nodes.get(n-1);
                if isa(jnode, 'jline.lang.nodes.Cache') && isa(line_nodes{n}, 'Cache')
                    cacheNode = line_nodes{n};
                    % hitClass and missClass are stored as index vectors
                    hitClassVec = JLINE.from_jline_matrix(jnode.getHitClass());
                    missClassVec = JLINE.from_jline_matrix(jnode.getMissClass());
                    for r = 1:job_classes.size
                        hitIdx = hitClassVec(r);
                        if hitIdx >= 0 && (hitIdx + 1) <= job_classes.size
                            cacheNode.setHitClass(line_classes{r}, line_classes{hitIdx + 1});
                        end
                        missIdx = missClassVec(r);
                        if missIdx >= 0 && (missIdx + 1) <= job_classes.size
                            cacheNode.setMissClass(line_classes{r}, line_classes{missIdx + 1});
                        end
                    end
                    % Popularity distributions
                    for r = 1:job_classes.size
                        try
                            popDist = jnode.popularityGet(0, r-1);
                            if ~isempty(popDist) && popDist.isDiscrete()
                                matlabDist = JLINE.from_jline_distribution(popDist);
                                if ~isempty(matlabDist)
                                    cacheNode.setRead(line_classes{r}, matlabDist);
                                end
                            end
                        catch
                            % No popularity for this class
                        end
                    end
                end
            end

            for n = 1 : network_nodes.size
                if isempty(line_nodes{n}); continue; end
                JLINE.set_line_service(network_nodes.get(n-1), line_nodes{n}, job_classes, line_classes);
            end

            % Round-robin time slices (quantum), per class
            for n = 1 : network_nodes.size
                if isempty(line_nodes{n}) || ~isa(line_nodes{n}, 'Queue') || line_nodes{n}.schedStrategy ~= SchedStrategy.RR
                    continue;
                end
                jq = network_nodes.get(n-1);
                for r = 1:length(line_classes)
                    jqd = jq.getQuantum(job_classes.get(r-1));
                    if ~isempty(jqd)
                        line_nodes{n}.setQuantum(line_classes{r}, JLINE.from_jline_distribution(jqd));
                    end
                end
            end

            % Configure Transition modes (distributions, enabling/inhibiting/firing, etc.)
            for n = 1 : network_nodes.size
                jnode = network_nodes.get(n-1);
                if isa(jnode, 'jline.lang.nodes.Transition') && isa(line_nodes{n}, 'Transition')
                    tnode = line_nodes{n};
                    jmodes = jnode.getModes();
                    nmodes = jmodes.size();
                    for m = 1 : nmodes
                        jmode = jmodes.get(m-1);
                        modeName = char(jmode.getName());
                        % addMode if not yet present (Transition starts with one default mode)
                        if m > tnode.getNumberOfModes()
                            tnode.addMode(modeName);
                        else
                            tnode.setModeNames(m, modeName);
                        end
                        % Timing strategy
                        ts = jnode.timingStrategies.get(jmode);
                        if ~isempty(ts)
                            tsName = char(ts.name());
                            if strcmp(tsName, 'IMMEDIATE')
                                tnode.setTimingStrategy(m, TimingStrategy.IMMEDIATE);
                            else
                                tnode.setTimingStrategy(m, TimingStrategy.TIMED);
                            end
                        end
                        % Distribution
                        jdist = jnode.getFiringDistribution(jmode);
                        if ~isempty(jdist)
                            matlabDist = JLINE.from_jline_distribution(jdist);
                            if ~isempty(matlabDist)
                                tnode.setDistribution(m, matlabDist);
                            end
                        end
                        % Number of servers
                        numSrv = jnode.getNumberOfModeServers(jmode);
                        if numSrv == intmax('int32') || numSrv == intmax('int64')
                            tnode.setNumberOfServers(m, Inf);
                        else
                            tnode.setNumberOfServers(m, double(numSrv));
                        end
                        % Firing priority and weight (read from matrices by mode index)
                        if jnode.firingPriorities.getNumElements() > (m-1)
                            tnode.setFiringPriorities(m, jnode.firingPriorities.get(m-1));
                        end
                        if jnode.firingWeights.getNumElements() > (m-1)
                            tnode.setFiringWeights(m, jnode.firingWeights.get(m-1));
                        end
                        % Enabling conditions
                        ecMat = jnode.enablingConditions.get(jmode);
                        if ~isempty(ecMat)
                            nrows = ecMat.getNumRows();
                            ncols = ecMat.getNumCols();
                            for ni = 1 : nrows
                                for ci = 1 : ncols
                                    val = ecMat.get(ni-1, ci-1);
                                    if val > 0 && ni <= length(line_nodes) && isa(line_nodes{ni}, 'Place')
                                        tnode.setEnablingConditions(m, ci, line_nodes{ni}, val);
                                    end
                                end
                            end
                        end
                        % Inhibiting conditions
                        icMat = jnode.inhibitingConditions.get(jmode);
                        if ~isempty(icMat)
                            nrows = icMat.getNumRows();
                            ncols = icMat.getNumCols();
                            for ni = 1 : nrows
                                for ci = 1 : ncols
                                    val = icMat.get(ni-1, ci-1);
                                    if isfinite(val) && val > 0 && ni <= length(line_nodes) && isa(line_nodes{ni}, 'Place')
                                        tnode.setInhibitingConditions(m, ci, line_nodes{ni}, val);
                                    end
                                end
                            end
                        end
                        % Firing outcomes
                        foMat = jnode.firingOutcomes.get(jmode);
                        if ~isempty(foMat)
                            nrows = foMat.getNumRows();
                            ncols = foMat.getNumCols();
                            for ni = 1 : nrows
                                for ci = 1 : ncols
                                    val = foMat.get(ni-1, ci-1);
                                    if val ~= 0 && ni <= length(line_nodes)
                                        tnode.setFiringOutcome(m, ci, line_nodes{ni}, val);
                                    end
                                end
                            end
                        end
                    end
                end
            end

            if useLinks
                % Use link() method
                model = JLINE.from_jline_links(model, jnetwork);
            else
                % Do not use link() method
                model = JLINE.from_jline_routing(model, jnetwork);
            end

            % Restore initial state on Place nodes after linking
            for n = 1 : network_nodes.size
                jnode = network_nodes.get(n-1);
                if isa(jnode, 'jline.lang.nodes.Place') && ~isempty(line_nodes{n}) && isa(line_nodes{n}, 'Place')
                    jst = jnode.getState();
                    if ~isempty(jst) && ~jst.isEmpty()
                        line_nodes{n}.setState(JLINE.from_jline_matrix(jst));
                    end
                end
            end

            % FCR transfer, reverse of the from_line_network block above
            jregions = jnetwork.getRegions();
            for f = 1 : jregions.size()
                jfcr = jregions.get(f-1);
                jrnodes = jfcr.getNodes();
                regionNodes = cell(1, jrnodes.size());
                for i = 1 : jrnodes.size()
                    rname = char(jrnodes.get(i-1).getName());
                    for n = 1 : length(line_nodes)
                        if ~isempty(line_nodes{n}) && strcmp(line_nodes{n}.getName(), rname)
                            regionNodes{i} = line_nodes{n};
                            break;
                        end
                    end
                end
                fcr = model.addRegion(regionNodes);
                gmj = jfcr.getGlobalMaxJobs();
                if gmj > 0
                    fcr.setGlobalMaxJobs(gmj);
                end
                gmm = jfcr.getGlobalMaxMemory();
                if gmm > 0
                    fcr.setGlobalMaxMemory(gmm);
                end
                for r = 1 : length(line_classes)
                    jclass = job_classes.get(r-1);
                    cmj = jfcr.getClassMaxJobs(jclass);
                    if cmj > 0
                        fcr.setClassMaxJobs(line_classes{r}, cmj);
                    end
                    cmm = jfcr.getClassMaxMemory(jclass);
                    if cmm > 0
                        fcr.setClassMaxMemory(line_classes{r}, cmm);
                    end
                    cw = jfcr.getClassWeight(jclass);
                    if isfinite(cw) && cw > 0 && cw ~= 1
                        fcr.setClassWeight(line_classes{r}, cw);
                    end
                    cs = jfcr.getClassSize(jclass);
                    if isfinite(cs) && cs >= 0 && cs ~= 1
                        fcr.setClassSize(line_classes{r}, cs);
                    end
                    % Java getID() uses the MATLAB numeric ids (fromID accepts
                    % them on the forward path), so the id round-trips directly.
                    fcr.setDropRule(line_classes{r}, jfcr.getDropStrategy(jclass).getID());
                end
                jlin = jfcr.getLinearConstraints();
                if ~isempty(jlin)
                    fcr.setConstraint(JLINE.from_jline_matrix(jlin(1)), JLINE.from_jline_matrix(jlin(2)));
                end
            end
        end

        function jSched = to_jline_sched_strategy(schedId)
            % Convert MATLAB SchedStrategy id to jline SchedStrategy enum
            switch schedId
                case SchedStrategy.REF
                    jSched = jline.lang.constant.SchedStrategy.REF;
                case SchedStrategy.INF
                    jSched = jline.lang.constant.SchedStrategy.INF;
                case SchedStrategy.FCFS
                    jSched = jline.lang.constant.SchedStrategy.FCFS;
                case SchedStrategy.LCFS
                    jSched = jline.lang.constant.SchedStrategy.LCFS;
                case SchedStrategy.SIRO
                    jSched = jline.lang.constant.SchedStrategy.SIRO;
                case SchedStrategy.SJF
                    jSched = jline.lang.constant.SchedStrategy.SJF;
                case SchedStrategy.LJF
                    jSched = jline.lang.constant.SchedStrategy.LJF;
                case SchedStrategy.PS
                    jSched = jline.lang.constant.SchedStrategy.PS;
                case SchedStrategy.DPS
                    jSched = jline.lang.constant.SchedStrategy.DPS;
                case SchedStrategy.GPS
                    jSched = jline.lang.constant.SchedStrategy.GPS;
                case SchedStrategy.SEPT
                    jSched = jline.lang.constant.SchedStrategy.SEPT;
                case SchedStrategy.LEPT
                    jSched = jline.lang.constant.SchedStrategy.LEPT;
                case SchedStrategy.HOL
                    % preserve HOL (exact M/G/1 priority in the JAR) rather than
                    % collapsing to FCFSPRIO (egflin approximation)
                    jSched = jline.lang.constant.SchedStrategy.HOL;
                case SchedStrategy.FCFSPRIO
                    jSched = jline.lang.constant.SchedStrategy.FCFSPRIO;
                case SchedStrategy.FORK
                    jSched = jline.lang.constant.SchedStrategy.FORK;
                case SchedStrategy.EXT
                    jSched = jline.lang.constant.SchedStrategy.EXT;
                case SchedStrategy.LCFSPR
                    jSched = jline.lang.constant.SchedStrategy.LCFSPR;
                case SchedStrategy.PSPRIO
                    jSched = jline.lang.constant.SchedStrategy.PSPRIO;
                case SchedStrategy.DPSPRIO
                    jSched = jline.lang.constant.SchedStrategy.DPSPRIO;
                case SchedStrategy.GPSPRIO
                    jSched = jline.lang.constant.SchedStrategy.GPSPRIO;
                otherwise
                    jSched = jline.lang.constant.SchedStrategy.FCFS;
            end
        end

        function tf = is_custom_handle(funCell, e, h, defaultStr)
            % IS_CUSTOM_HANDLE True if funCell{e,h} is a function handle that
            % differs from the given identity default (whitespace-insensitive
            % func2str comparison).
            tf = false;
            if isempty(funCell) || size(funCell,1) < e || size(funCell,2) < h
                return;
            end
            fh = funCell{e,h};
            if isempty(fh) || ~isa(fh, 'function_handle')
                return;
            end
            tf = ~strcmp(regexprep(func2str(fh), '\s+', ''), defaultStr);
        end

        function jwf = from_line_workflow(line_wf)
            % Convert a MATLAB Workflow to a JAR Workflow.
            jwf = javaObject('jline.lang.workflow.Workflow', java.lang.String(line_wf.getName()));
            acts = line_wf.activities;
            for a = 1:length(acts)
                act = acts{a};
                actName = java.lang.String(act.name);
                if ~isempty(act.hostDemand) && isa(act.hostDemand, 'Distribution')
                    jdist = JLINE.from_line_distribution(act.hostDemand);
                    jwf.addActivity(actName, jdist);
                else
                    jwf.addActivity(actName, 1.0);
                end
            end
            precs = line_wf.precedences;
            for p = 1:length(precs)
                prec = precs(p);
                preActs = java.util.ArrayList();
                for k = 1:length(prec.preActs)
                    preActs.add(java.lang.String(prec.preActs{k}));
                end
                postActs = java.util.ArrayList();
                for k = 1:length(prec.postActs)
                    postActs.add(java.lang.String(prec.postActs{k}));
                end
                preTypeStr = java.lang.String(ActivityPrecedenceType.toText(prec.preType));
                postTypeStr = java.lang.String(ActivityPrecedenceType.toText(prec.postType));
                if ~isempty(prec.preParams)
                    preParamsMat = JLINE.from_line_matrix(prec.preParams(:)');
                else
                    preParamsMat = javaObject('jline.util.matrix.Matrix', 0, 0);
                end
                if ~isempty(prec.postParams)
                    postParamsMat = JLINE.from_line_matrix(prec.postParams(:)');
                else
                    postParamsMat = javaObject('jline.util.matrix.Matrix', 0, 0);
                end
                jprec = javaObject('jline.lang.layered.ActivityPrecedence', ...
                    preActs, postActs, preTypeStr, postTypeStr, preParamsMat, postParamsMat);
                jwf.addPrecedence(jprec);
            end
        end

        function jenv = from_line_environment(line_env)
            % Convert a MATLAB Environment to a JAR Environment.
            E = height(line_env.envGraph.Nodes);
            jenv = javaObject('jline.lang.Environment', java.lang.String(line_env.getName()), int32(E));
            for e = 1:E
                stageName = char(line_env.envGraph.Nodes.Name{e});
                stageType = char(line_env.envGraph.Nodes.Type{e});
                stageModel = line_env.ensemble{e};
                jmodel = JLINE.from_line_network(stageModel);
                jenv.addStage(int32(e-1), java.lang.String(stageName), java.lang.String(stageType), jmodel);
            end
            if ~isempty(line_env.env)
                [Erows, Ecols] = size(line_env.env);
                for e = 1:Erows
                    for h = 1:Ecols
                        d = line_env.env{e,h};
                        if isempty(d) || isa(d, 'Disabled')
                            continue;
                        end
                        % Custom reset handles cannot marshal to JAR functional interfaces; error rather than drop silently
                        if JLINE.is_custom_handle(line_env.resetFun, e, h, '@(q)q') ...
                                || JLINE.is_custom_handle(line_env.resetEnvRatesFun, e, h, '@(originalDist,QExit,UExit,TExit)originalDist') ...
                                || JLINE.is_custom_handle(line_env.resetStateFun, e, h, '@(pi)pi')
                            line_error('LINE:unsupported:Backend', 'JLINE', sprintf('JLINE conversion cannot marshal the custom reset function on Environment transition %d->%d (resetFun/resetEnvRatesFun/resetStateFun); use the MATLAB-native SolverENV for this model.', e, h));
                        end
                        jdist = JLINE.from_line_distribution(d);
                        jenv.addTransition(int32(e-1), int32(h-1), jdist);
                    end
                end
            end
            jenv.init();
        end

    end
end
