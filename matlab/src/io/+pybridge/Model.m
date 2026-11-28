classdef Model
    % LINE models -> native py.line_solver models, element by element or over
    % the JSON bridge. Part of the PYLINE facade.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)

        function pynetwork = line_to_pyline(model)
            % LINE_TO_PYLINE  Top-level entry: LINE model -> py.line_solver model.
            switch class(model)
                case {'Network', 'MNetwork'}
                    pynetwork = PYLINE.from_line_network(model);
                case 'LayeredNetwork'
                    pynetwork = PYLINE.from_line_layered_network(model);
                otherwise
                    line_error('LINE:unsupported:Backend', 'PYLINE', sprintf('PYLINE (lang=python) does not support model class ''%s'' yet.', class(model)));
            end
        end

        function pynet = from_line_network(model)
            % FROM_LINE_NETWORK  Build a native Python Network from a LINE Network.
            PYLINE.assertPythonReady();
            L = py.importlib.import_module('line_solver');

            line_nodes = model.getNodes;
            line_classes = model.getClasses;
            nnodes = length(line_nodes);
            nclasses = length(line_classes);

            % see CLAUDE.md (lang='python' backend: Model bridge) for rationale.
            % An OI/PAS station joins them because its mu(c) is a MATLAB FUNCTION
            % HANDLE, which has no py.* form; linemodel_save already materializes
            % it as the 'oiServiceRate' macrostate table the native reader reads.
            if any(cellfun(@(nd) isa(nd, 'Cache') || isa(nd, 'Place') || isa(nd, 'Transition') ...
                    || (isa(nd, 'Queue') && ~isempty(nd.svcRateFun)), line_nodes)) ...
                    || PYLINE.needsJsonBridge(model, line_nodes)
                pynet = PYLINE.from_line_via_json(model);
                return
            end

            pynet = L.Network(model.getName);

            % A Logger reports its bare file name and its directory separately,
            % and the native Logger falls back to the model's log path when it is
            % handed a name carrying no directory. linkAndLog INJECTS Loggers, so
            % carry the path across here rather than only when a user model names
            % one of its own.
            logPath = model.getLogPath;
            if ~isempty(logPath)
                pynet.setLogPath(logPath);
            end

            % 1) Nodes first (closed classes reference a station node)
            pynodes = cell(1, nnodes);
            for n = 1:nnodes
                if isa(line_nodes{n}, 'ClassSwitch') && line_nodes{n}.autoAdded
                    continue; % Python link() re-adds auto ClassSwitch nodes
                end
                if isa(line_nodes{n}, 'Join')
                    forkNode = pynodes{line_nodes{n}.joinOf.index};
                    pynodes{n} = PYLINE.from_line_node(line_nodes{n}, pynet, L, forkNode);
                else
                    pynodes{n} = PYLINE.from_line_node(line_nodes{n}, pynet, L, []);
                end
            end

            % 2) Classes
            pyclasses = cell(1, nclasses);
            for r = 1:nclasses
                pyclasses{r} = PYLINE.from_line_class(line_classes{r}, pynet, L, pynodes);
            end

            % 3) Service / arrival processes
            for n = 1:nnodes
                if isempty(pynodes{n})
                    continue;
                end
                PYLINE.set_service(line_nodes{n}, pynodes{n}, line_classes, pyclasses, L);
            end

            % 3b) Per-class station attributes that need the classes to exist
            for n = 1:nnodes
                if isempty(pynodes{n})
                    continue;
                end
                PYLINE.set_drop_rules(line_nodes{n}, pynodes{n}, pyclasses, L);
            end

            % 4) Routing
            PYLINE.from_line_links(model, pynet, pynodes, pyclasses, L);

            % 5) THE MODEL'S INITIAL STATE, marshalled LAST because link()
            % rebuilds the struct and would discard it.
            %
            % Nothing carried it before, so every lang='python' solve ran at the
            % NATIVE default initialization. That is invisible for a steady-state
            % mean off an ergodic chain, which is why it survived; it decides a
            % TRANSIENT outright. On init_state_fcfs_nonexp all three priors came
            % back as one number (0.171991) where the reference reports 0.175091,
            % 0.175972 and 0.175821 -- the bridge answering Prior 1's question
            % three times under three names, and only visible once PYLINE.tranAvg
            % existed to ask a transient question at all. This is the py.* twin
            % of the `initialState` key the JSON wire carries for the C++ and JAR
            % routes.
            %
            % A NEGATIVE ENTRY IS NOT A STATE but the "ignore this station" flag
            % of the getProb* family, filtered here as linemodel_save filters it:
            % read as a state it would start the chain where the model never is.
            % A STATE ROW IS AN ENCODING, NOT A VALUE, so the single-row case
            % crosses as the per-class MARGINAL and is re-encoded natively by
            % initFromMarginal. Sending MATLAB's row verbatim sends MATLAB's
            % encoding: on init_state_fcfs_nonexp, whose FCFS station carries
            % PH phases, the row initDefault leaves is read differently on the
            % native side and Prior 1 came back 0.171991 against the reference's
            % 0.175091, while the two initFromMarginal priors -- whose rows
            % happen to agree -- passed. The marginal says WHERE THE JOBS ARE,
            % which is what the reference means by an initial state, and each
            % codebase then builds its own row for it.
            hasPrior = false;
            for n = 1:nnodes
                if isempty(pynodes{n}) || ~isa(line_nodes{n}, 'StatefulNode')
                    continue
                end
                if numel(double(line_nodes{n}.statePrior(:))) > 1
                    hasPrior = true;
                end
            end
            if hasPrior
                % A genuine DISTRIBUTION over several rows: the native analyzer
                % iterates the support and weights the results, so the space and
                % the prior have to cross together and verbatim -- a marginal
                % cannot express a mixture.
                for n = 1:nnodes
                    if isempty(pynodes{n}) || ~isa(line_nodes{n}, 'StatefulNode')
                        continue
                    end
                    prior = double(line_nodes{n}.statePrior(:));
                    space = double(full(line_nodes{n}.space));
                    if isempty(space) || any(space(:) < 0) || size(space, 1) ~= numel(prior)
                        continue
                    end
                    pynodes{n}.setStateSpace(PYLINE.from_line_matrix(space));
                    pynodes{n}.setStatePrior(PYLINE.from_line_matrix(prior'));
                    pynodes{n}.setState(PYLINE.from_line_matrix(space(1, :)));
                end
            else
                snState = model.getStruct(true);  % sync node states into sn.state
                nir = zeros(snState.nstations, snState.nclasses);
                ok = true;
                for ist = 1:snState.nstations
                    isf = snState.stationToStateful(ist);
                    row = snState.state{isf};
                    % A NEGATIVE ENTRY IS NOT A STATE but the "ignore this
                    % station" flag of the getProb* family; nothing is sent when
                    % one is present, and the native side keeps its own default.
                    if isempty(row) || any(row(:) < 0)
                        ok = false;
                        break
                    end
                    [~, marg] = State.toMarginal(snState, snState.stationToNode(ist), row(1, :));
                    nir(ist, :) = double(marg(1, :));
                end
                if ok
                    pynet.initFromMarginal(PYLINE.from_line_matrix(nir));
                end
            end
        end

        function tf = needsJsonBridge(model, line_nodes)
            % TF = NEEDSJSONBRIDGE(MODEL, LINE_NODES)
            % True when a station carries a feature the element-by-element py.*
            % construction below does not marshal.
            %
            % SILENTLY DROPPING ONE IS THE WORST OUTCOME: from_line_node carries
            % the discipline, the server count, the capacity and the
            % load-dependent scaling and NOTHING ELSE, so a setup time, a server
            % breakdown, a switchover, a balking rule or a finite capacity region
            % crossed as a model that simply did not have it -- lqn_setup came
            % back with processor Util 0.75 against 0.436 because the setup layer
            % lost its setup. linemodel_save serializes every one of these, so
            % the whole model goes through the JSON bridge instead, exactly as a
            % Cache, an SPN or an OI/PAS station already does.
            tf = false;
            if isprop(model, 'regions') && ~isempty(model.regions)
                tf = true;
                return
            end
            props = {'setupTime', 'delayoffTime', 'switchoverTime', 'pollingType', ...
                'balkingStrategies', 'balkingThresholds', 'retrialDelays', ...
                'orbitImpatienceDistributions', 'patienceDistributions', ...
                'breakdownFailure', 'breakdownRepair', 'serverTypes', ...
                'serverParallelism', ...
                'immediateFeedback', 'lcdScaling', 'arrivalBatch', 'quantum'};
            for n = 1:numel(line_nodes)
                nd = line_nodes{n};
                for p = 1:numel(props)
                    if ~isprop(nd, props{p})
                        continue
                    end
                    v = nd.(props{p});
                    if iscell(v)
                        if any(~cellfun(@isempty, v(:)))
                            tf = true;
                            return
                        end
                    elseif ~isempty(v)
                        tf = true;
                        return
                    end
                end
            end
        end

        function pynode = from_line_node(line_node, pynet, L, forkNode)
            % FROM_LINE_NODE  LINE node -> py.line_solver node.
            if isa(line_node, 'Source')
                pynode = L.Source(pynet, line_node.getName);
            elseif isa(line_node, 'Sink')
                pynode = L.Sink(pynet, line_node.getName);
            elseif isa(line_node, 'Router')
                pynode = L.Router(pynet, line_node.getName);
            elseif isa(line_node, 'Delay')
                pynode = L.Delay(pynet, line_node.getName);
            elseif isa(line_node, 'Fork')
                pynode = L.Fork(pynet, line_node.getName);
                if ~isempty(line_node.output) && isprop(line_node.output, 'tasksPerLink') && ~isempty(line_node.output.tasksPerLink)
                    tpl = double(line_node.output.tasksPerLink);
                    % Standard forks use tasksPerLink=1 (the native default); only
                    % override when a quorum / task multiplier is actually set.
                    if any(tpl(:) ~= 1)
                        pynode.setTasksPerLink(PYLINE.from_line_matrix(tpl(:)'));
                    end
                end
            elseif isa(line_node, 'Join')
                pynode = L.Join(pynet, line_node.getName, forkNode);
            elseif isa(line_node, 'ClassSwitch')
                % Explicit ClassSwitch: the K x K switch-probability matrix lives
                % in server.csMatrix; the node routes class-preserving to/from its
                % neighbours (switching happens inside the node). Auto-added
                % ClassSwitch nodes are skipped upstream and re-added by link().
                csMatrix = line_node.server.csMatrix;
                pynode = L.ClassSwitch(pynet, line_node.getName, PYLINE.from_line_matrix(csMatrix));
            elseif isa(line_node, 'Logger')
                % NO USER MODEL NAMES ONE: linkAndLog injects 'Arv_<node>'
                % Loggers to carry log-based sampling, so a bridged sampleAggr /
                % sampleSysAggr meets them and nothing else does. MATLAB holds the
                % file name and its directory apart while the native constructor
                % takes one path and splits it again, so rejoin before crossing.
                pynode = L.Logger(pynet, line_node.getName, ...
                    fullfile(line_node.filePath, line_node.fileName));
                % The seven flags decide which COLUMNS the CSV carries, and the
                % reader parses it by column: a Logger that crossed with native
                % defaults would write a differently shaped file and be misread
                % rather than refused.
                %
                % EACH ONE IS THE CHAR 'true' OR 'false', NOT A LOGICAL -- the
                % MATLAB setters store the word (Logger.m setStartTime and its
                % six siblings). `logical('false')` is [1 1 1 1 1], five true
                % entries, so converting that way sends an ARRAY and sends the
                % WRONG VALUE: every flag arrives set, and the native writer's
                % `'true' if flag else 'false'` raises "the truth value of an
                % array with more than one element is ambiguous".
                pynode.setStartTime(PYLINE.loggerFlag(line_node.getStartTime));
                pynode.setLoggerName(PYLINE.loggerFlag(line_node.getLoggerName));
                pynode.setTimestamp(PYLINE.loggerFlag(line_node.getTimestamp));
                pynode.setJobID(PYLINE.loggerFlag(line_node.getJobID));
                pynode.setJobClass(PYLINE.loggerFlag(line_node.getJobClass));
                pynode.setTimeSameClass(PYLINE.loggerFlag(line_node.getTimeSameClass));
                pynode.setTimeAnyClass(PYLINE.loggerFlag(line_node.getTimeAnyClass));
            elseif isa(line_node, 'Queue')
                pysched = PYLINE.to_py_sched(line_node.schedStrategy, L);
                pynode = L.Queue(pynet, line_node.getName, pysched);
                nservers = line_node.getNumberOfServers;
                % INFINITE IS NOT intmax. Materializing it as 2^31-1 servers
                % turned the station into a multiserver whose per-class Util is
                % T*S/c ~ 1e-9 instead of the mean number busy, and SolverLN
                % reads that Util to set every INF task's think time -- which is
                % how a bridged LQN drifted from its native answer (tut11
                % DBProcessor Util 0.83 vs 0.994). The native Queue already
                % holds an infinite server count, so leave it alone.
                if isinf(nservers)
                    % nothing to set: the native default is already infinite
                elseif nservers > 1
                    pynode.setNumberOfServers(int32(nservers));
                end
                if ~isinf(line_node.cap)
                    pynode.setCapacity(int32(line_node.cap));
                end
                if ~isempty(line_node.lldScaling)
                    pynode.setLoadDependence(PYLINE.from_line_matrix(line_node.lldScaling));
                end
            else
                line_error('LINE:unsupported:Backend', 'PYLINE', sprintf('PYLINE (lang=python) does not support node ''%s'' (%s) yet.', line_node.getName, class(line_node)));
            end
        end

        function pysched = to_py_sched(schedId, L)
            % TO_PY_SCHED  SchedStrategy id -> py.line_solver.SchedStrategy enum.
            name = char(SchedStrategy.toProperty(SchedStrategy.toText(schedId)));
            try
                pysched = L.SchedStrategy.(name);
            catch
                line_error('LINE:unsupported:Backend', 'PYLINE', sprintf('PYLINE (lang=python) does not support the %s scheduling strategy yet.', name));
            end
        end

        function pyclass = from_line_class(line_class, pynet, L, pynodes)
            % FROM_LINE_CLASS  LINE job class -> py.line_solver class.
            % THE SIGNAL BRANCHES MUST COME FIRST. OpenSignal derives from
            % OpenClass and ClosedSignal from ClosedClass, so testing the bases
            % first matches a G-network signal and marshals it as an ORDINARY
            % class: the negative customers stop removing jobs and the bridge
            % silently solves a different model (on ag_gnetwork the signal class
            % picked up a queue length, a utilization and a throughput where
            % MATLAB has zero). A silent downgrade is worse than a refusal, and
            % nothing downstream can detect it.
            if isa(line_class, 'OpenSignal')
                pyclass = L.OpenSignal(pynet, line_class.getName, ...
                    PYLINE.to_py_signal_type(line_class.signalType, L), ...
                    int32(line_class.priority));
                PYLINE.set_signal_removal(line_class, pyclass, L);
            elseif isa(line_class, 'ClosedSignal')
                refnode = pynodes{line_class.refstat.index};
                pyclass = L.ClosedSignal(pynet, line_class.getName, ...
                    PYLINE.to_py_signal_type(line_class.signalType, L), ...
                    refnode, int32(line_class.priority));
                PYLINE.set_signal_removal(line_class, pyclass, L);
            elseif isa(line_class, 'OpenClass')
                pyclass = L.OpenClass(pynet, line_class.getName, int32(line_class.priority));
            elseif isa(line_class, 'SelfLoopingClass')
                refnode = pynodes{line_class.refstat.index};
                pyclass = L.SelfLoopingClass(pynet, line_class.getName, int32(line_class.population), refnode, int32(line_class.priority));
            elseif isa(line_class, 'ClosedClass')
                refnode = pynodes{line_class.refstat.index};
                pyclass = L.ClosedClass(pynet, line_class.getName, int32(line_class.population), refnode, int32(line_class.priority));
            else
                line_error('LINE:unsupported:Backend', 'PYLINE', sprintf('PYLINE (lang=python) does not support class type ''%s'' yet.', class(line_class)));
            end
        end

        function pytype = to_py_signal_type(signalType, L)
            % TO_PY_SIGNAL_TYPE  MATLAB SignalType constant -> py SignalType.
            % Bridged through the LOWERCASE TEXT both enums already use on the
            % JSON wire, never through the ordinal: MATLAB numbers REPLY 0 and
            % NEGATIVE 1, while the python member values are the strings, so an
            % ordinal handed over directly would silently pick another signal.
            pytype = L.SignalType(SignalType.toText(signalType));
        end

        function set_signal_removal(line_class, pyclass, L)
            % SET_SIGNAL_REMOVAL  Transfer how many jobs a signal removes, and
            % which. Empty removalDistribution means "exactly one", which is the
            % native default, so it is left alone rather than encoded.
            if ~isempty(line_class.removalDistribution)
                pyclass.setRemovalDistribution(PYLINE.from_line_distribution( ...
                    line_class.removalDistribution, L));
            end
            if ~isempty(line_class.removalPolicy)
                pyclass.setRemovalPolicy(L.RemovalPolicy( ...
                    RemovalPolicy.toText(line_class.removalPolicy)));
            end
        end

        function set_service(line_node, pynode, line_classes, pyclasses, L)
            % SET_SERVICE  Transfer arrival/service processes.
            if isa(line_node, 'Sink') || isa(line_node, 'Router') || isa(line_node, 'ClassSwitch') || ...
                    isa(line_node, 'Fork') || isa(line_node, 'Join') || isa(line_node, 'Cache') || isa(line_node, 'Logger')
                return;
            end
            for r = 1:length(line_classes)
                if isa(line_node, 'Source')
                    matlab_dist = line_node.getArrivalProcess(line_classes{r});
                    if isempty(matlab_dist) || isa(matlab_dist, 'Disabled')
                        continue;
                    end
                    pynode.setArrival(pyclasses{r}, PYLINE.from_line_distribution(matlab_dist, L));
                elseif isa(line_node, 'Queue') || isa(line_node, 'Delay')
                    matlab_dist = line_node.getService(line_classes{r});
                    if isempty(matlab_dist) || isa(matlab_dist, 'Disabled')
                        continue;
                    end
                    % THE SCHEDULING WEIGHT IS THE THIRD ARGUMENT OF setService,
                    % and it is model data with no derivation: under DPS/GPS it
                    % is the share the class is served at. Dropped, the native
                    % Python built the same station with every weight at 1, so
                    % cqn_scheduling_dps solved a DIFFERENT model -- CTMC and
                    % JMT alike disagreed with MATLAB by up to 47% on Queue2,
                    % which no tolerance should absorb.
                    %
                    % LPS IS EXCLUDED because its schedStrategyPar(1) is not a
                    % weight at all -- setLimit stores the concurrency limit
                    % there, and the native side keeps that in its own field.
                    if isa(line_node, 'Queue') && numel(line_node.schedStrategyPar) >= r ...
                            && SchedStrategy.toId(line_node.schedStrategy) ~= SchedStrategy.LPS
                        pynode.setService(pyclasses{r}, ...
                            PYLINE.from_line_distribution(matlab_dist, L), ...
                            line_node.schedStrategyPar(r));
                    else
                        pynode.setService(pyclasses{r}, PYLINE.from_line_distribution(matlab_dist, L));
                    end
                end
            end
        end

        function set_drop_rules(line_node, pynode, pyclasses, L)
            % SET_DROP_RULES  Transfer Station.dropRule, the per-class rule that
            % says what a full buffer does to an arriving job. It is user state
            % with no derivation, so a rule that fails to cross is invisible: on
            % cqn_bas_blocking the native SolverMVA then sees a finite capacity
            % with no blocking policy attached and REFUSES the model, because its
            % finite-capacity gate exempts Blocking-After-Service alone.
            if ~isa(line_node, 'Station') || isa(line_node, 'Source') || isa(line_node, 'Sink')
                return;
            end
            rules = line_node.dropRule;
            for r = 1:min(numel(rules), numel(pyclasses))
                if isempty(pyclasses{r}) || rules(r) == 0
                    continue; % 0 is the "never set" slot MATLAB leaves when growing the array
                end
                pynode.setDropRule(pyclasses{r}, PYLINE.to_py_drop_rule(rules(r), L));
            end
        end

        function pyrule = to_py_drop_rule(dropId, L)
            % TO_PY_DROP_RULE  MATLAB DropStrategy id -> py DropStrategy member.
            % Resolved through the member NAME. The two enums happen to agree
            % numerically today, but DropStrategy.toText returns prose ('BAS
            % blocking') that no python member is keyed by, so an ordinal is the
            % only other option and an ordinal is exactly what silently picks the
            % wrong member the day one side renumbers.
            switch dropId
                case DropStrategy.WAITQ
                    name = 'WAITQ';
                case DropStrategy.DROP
                    name = 'DROP';
                case DropStrategy.BAS
                    name = 'BAS';
                case DropStrategy.BBS
                    name = 'BBS';
                case DropStrategy.RSRD
                    name = 'RSRD';
                case DropStrategy.RETRIAL
                    name = 'RETRIAL';
                case DropStrategy.RETRIAL_WITH_LIMIT
                    name = 'RETRIAL_WITH_LIMIT';
                otherwise
                    line_error('LINE:unsupported:Backend', 'PYLINE', sprintf('PYLINE (lang=python) does not support drop rule %d yet.', dropId));
            end
            pyrule = L.DropStrategy.(name);
        end

        function pydist = from_line_distribution(line_dist, L)
            % FROM_LINE_DISTRIBUTION  LINE distribution -> py.line_solver process.
            if isa(line_dist, 'Exp')
                pydist = L.Exp(line_dist.getParam(1).paramValue);
            elseif isa(line_dist, 'Erlang')
                pydist = L.Erlang(line_dist.getParam(1).paramValue, int32(line_dist.getParam(2).paramValue));
            elseif isa(line_dist, 'HyperExp')
                pydist = L.HyperExp(line_dist.getParam(1).paramValue, line_dist.getParam(2).paramValue, line_dist.getParam(3).paramValue);
            % THE FAMILY MUST SURVIVE THE CROSSING, not just the (alpha,T): a
            % featset names APH and Coxian and does NOT name PH, so collapsing
            % either one to L.PH made every solver reject its own model.
            elseif isa(line_dist, 'APH')
                alpha = line_dist.getParam(1).paramValue;
                T = line_dist.getParam(2).paramValue;
                pydist = L.APH(PYLINE.from_line_matrix(alpha(:)'), PYLINE.from_line_matrix(T));
            elseif isa(line_dist, 'PH')
                alpha = line_dist.getParam(1).paramValue;
                T = line_dist.getParam(2).paramValue;
                pydist = L.PH(PYLINE.from_line_matrix(alpha(:)'), PYLINE.from_line_matrix(T));
            elseif isa(line_dist, 'Coxian') % includes Cox2
                mu = line_dist.getParam(1).paramValue;
                phi = line_dist.getParam(2).paramValue;
                pydist = L.Coxian(PYLINE.from_line_matrix(mu(:)'), PYLINE.from_line_matrix(phi(:)'));
            elseif isa(line_dist, 'Det')
                pydist = L.Det(line_dist.getParam(1).paramValue);
            elseif isa(line_dist, 'Gamma')
                pydist = L.Gamma(line_dist.getParam(1).paramValue, line_dist.getParam(2).paramValue);
            elseif isa(line_dist, 'Pareto')
                pydist = L.Pareto(line_dist.getParam(1).paramValue, line_dist.getParam(2).paramValue);
            elseif isa(line_dist, 'Weibull')
                pydist = L.Weibull(line_dist.getParam(1).paramValue, line_dist.getParam(2).paramValue);
            elseif isa(line_dist, 'LogLogistic')
                pydist = L.LogLogistic(line_dist.getParam(2).paramValue, line_dist.getParam(1).paramValue);
            elseif isa(line_dist, 'MassAtOrigin')
                pydist = L.MassAtOrigin(pybridge.Model.from_line_distribution(line_dist.getInner(), L), line_dist.getP0());
            elseif isa(line_dist, 'Defective')
                pydist = L.Defective(pybridge.Model.from_line_distribution(line_dist.getInner(), L), line_dist.getPInf());
            elseif isa(line_dist, 'Lognormal')
                pydist = L.Lognormal(line_dist.getParam(1).paramValue, line_dist.getParam(2).paramValue);
            elseif isa(line_dist, 'Uniform')
                pydist = L.Uniform(line_dist.getParam(1).paramValue, line_dist.getParam(2).paramValue);
            elseif isa(line_dist, 'Normal')
                pydist = L.Normal(line_dist.getParam(1).paramValue, line_dist.getParam(2).paramValue);
            elseif isa(line_dist, 'MMPP2')
                pydist = L.MMPP2(line_dist.getParam(1).paramValue, line_dist.getParam(2).paramValue, ...
                    line_dist.getParam(3).paramValue, line_dist.getParam(4).paramValue);
            elseif isa(line_dist, 'MAP')
                pydist = L.MAP(PYLINE.from_line_matrix(line_dist.D(0)), PYLINE.from_line_matrix(line_dist.D(1)));
            elseif isa(line_dist, 'MMPP')
                pydist = L.MAP(PYLINE.from_line_matrix(line_dist.D(0)), PYLINE.from_line_matrix(line_dist.D(1)));
            elseif isa(line_dist, 'ME')
                pydist = L.ME(PYLINE.from_line_matrix(line_dist.getParam(1).paramValue), PYLINE.from_line_matrix(line_dist.getParam(2).paramValue));
            elseif isa(line_dist, 'RAP')
                pydist = L.RAP(PYLINE.from_line_matrix(line_dist.getParam(1).paramValue), PYLINE.from_line_matrix(line_dist.getParam(2).paramValue));
            elseif isa(line_dist, 'NHPP')
                pydist = L.NHPP(PYLINE.from_line_matrix(line_dist.getBreakpoints()), PYLINE.from_line_matrix(line_dist.getRates()), logical(line_dist.isCyclic()));
            elseif isa(line_dist, 'NNPP')
                if strcmp(line_dist.getKind(), 'eptmp')
                    pydist = L.NNPP.eptmp(py.list(num2cell(line_dist.alpha)), py.list(num2cell(line_dist.gamma)), ...
                        py.list(num2cell(line_dist.omega)), py.list(num2cell(line_dist.phi)), line_dist.getHorizon(), ...
                        line_dist.getDispersion(), logical(line_dist.isCyclic()), py.int(line_dist.getQ()));
                else
                    pydist = L.NNPP.piecewise_linear(py.list(num2cell(line_dist.times)), py.list(num2cell(line_dist.rates)), ...
                        line_dist.getDispersion(), logical(line_dist.isCyclic()), py.int(line_dist.getQ()));
                end
            elseif isa(line_dist, 'BMMAPt')
                % The BATCH marked schedule: mark-major, then batch, then segment.
                % Only the blocks cross; the Python constructor derives the
                % batch-aggregated D1k and the aggregate D1 exactly as MATLAB does.
                segA = line_dist.getD0Segments();
                pyA = py.list();
                for k = 1:numel(segA)
                    pyA.append(PYLINE.from_line_matrix(segA{k}));
                end
                blocks = line_dist.getBatchBlocks();
                pyBlocks = py.list();
                for c = 1:numel(blocks)
                    pyc = py.list();
                    for b = 1:numel(blocks{c})
                        pyb = py.list();
                        for k = 1:numel(blocks{c}{b})
                            pyb.append(PYLINE.from_line_matrix(blocks{c}{b}{k}));
                        end
                        pyc.append(pyb);
                    end
                    pyBlocks.append(pyc);
                end
                pydist = L.BMMAPt(PYLINE.from_line_matrix(line_dist.getBreakpoints()), pyA, pyBlocks, logical(line_dist.isCyclic()));
            elseif isa(line_dist, 'MMAPt') || isa(line_dist, 'MPHt')
                % The MARKED schedules: mark-major lists of per-segment matrices.
                if isa(line_dist, 'MMAPt')
                    segA = line_dist.getD0Segments(); blocks = line_dist.getMarkSegments();
                else
                    segA = line_dist.getAlphaSegments(); blocks = line_dist.getExitSegments();
                end
                pyA = py.list();
                for k = 1:numel(segA)
                    pyA.append(PYLINE.from_line_matrix(segA{k}));
                end
                pyBlocks = py.list();
                for c = 1:numel(blocks)
                    pyc = py.list();
                    for k = 1:numel(blocks{c})
                        pyc.append(PYLINE.from_line_matrix(blocks{c}{k}));
                    end
                    pyBlocks.append(pyc);
                end
                if isa(line_dist, 'MMAPt')
                    pydist = L.MMAPt(PYLINE.from_line_matrix(line_dist.getBreakpoints()), pyA, pyBlocks, logical(line_dist.isCyclic()));
                else
                    pyS = py.list();
                    Sseg = line_dist.getSSegments();
                    for k = 1:numel(Sseg)
                        pyS.append(PYLINE.from_line_matrix(Sseg{k}));
                    end
                    pydist = L.MPHt(PYLINE.from_line_matrix(line_dist.getBreakpoints()), pyA, pyS, pyBlocks, logical(line_dist.isCyclic()));
                end
            elseif isa(line_dist, 'MPH') % before MarkedMAP (MPH < MarkedMAP)
                pyExits = py.list();
                for c = 1:line_dist.getNumberOfTypes
                    pyExits.append(PYLINE.from_line_matrix(line_dist.getExitVector(c)));
                end
                pydist = L.MPH(PYLINE.from_line_matrix(line_dist.getAlpha()), ...
                    PYLINE.from_line_matrix(line_dist.getSubgenerator()), pyExits);
            elseif isa(line_dist, 'MAPt') || isa(line_dist, 'PHt')
                if isa(line_dist, 'MAPt')
                    segA = line_dist.getD0Segments(); segB = line_dist.getD1Segments();
                else
                    segA = line_dist.getAlphaSegments(); segB = line_dist.getSSegments();
                end
                pyA = py.list(); pyB = py.list();
                for k = 1:numel(segA)
                    pyA.append(PYLINE.from_line_matrix(segA{k}));
                    pyB.append(PYLINE.from_line_matrix(segB{k}));
                end
                if isa(line_dist, 'MAPt')
                    pydist = L.MAPt(PYLINE.from_line_matrix(line_dist.getBreakpoints()), pyA, pyB, logical(line_dist.isCyclic()));
                else
                    pydist = L.PHt(PYLINE.from_line_matrix(line_dist.getBreakpoints()), pyA, pyB, logical(line_dist.isCyclic()));
                end
            elseif isa(line_dist, 'Zipf')
                pydist = L.Zipf(line_dist.getParam(3).paramValue, int32(line_dist.getParam(4).paramValue));
            elseif isa(line_dist, 'Trace') % before Replayer (Trace < Replayer)
                pydist = L.Trace(line_dist.params{1}.paramValue);
            elseif isa(line_dist, 'Replayer')
                pydist = L.Replayer(line_dist.params{1}.paramValue);
            elseif isa(line_dist, 'Bernoulli')
                pydist = L.Bernoulli(line_dist.getParam(1).paramValue);
            elseif isa(line_dist, 'Binomial')
                pydist = L.Binomial(int32(line_dist.getParam(1).paramValue), line_dist.getParam(2).paramValue);
            elseif isa(line_dist, 'Geometric')
                pydist = L.Geometric(line_dist.getParam(1).paramValue);
            elseif isa(line_dist, 'Poisson')
                pydist = L.Poisson(line_dist.getParam(1).paramValue);
            elseif isa(line_dist, 'DiscreteUniform')
                pydist = L.DiscreteUniform(int32(line_dist.getParam(1).paramValue), int32(line_dist.getParam(2).paramValue));
            elseif isa(line_dist, 'DiscreteSampler')
                pydist = L.DiscreteSampler(PYLINE.from_line_matrix(line_dist.getParam(1).paramValue), PYLINE.from_line_matrix(line_dist.getParam(2).paramValue));
            elseif isa(line_dist, 'Immediate')
                pydist = L.Immediate();
            elseif isempty(line_dist) || isa(line_dist, 'Disabled')
                pydist = L.Disabled();
            else
                line_error('LINE:unsupported:Backend', 'PYLINE', sprintf('PYLINE (lang=python) does not support distribution ''%s'' yet.', class(line_dist)));
            end
        end

        function set_derived_routing(rm, pyclasses, pynodes, sn, connections, m2p, i, k)
            % Routing entries for a (node,class) pair whose strategy the native
            % side DERIVES from its connection matrix rather than from declared
            % probabilities: RAND, JSQ and SQ.
            %
            % link() builds that connection matrix out of the entries it is
            % given and nothing else, so a pair contributing none leaves the
            % node with NO outgoing arc and every solver reads the model as
            % degenerate -- an empty result, or the whole closed population
            % parked at one station. The probabilities are MATLAB's own
            % resolution (sn.rtnodes), which already excludes the Sink for a
            % closed class and routes nothing out of a Source; the native side
            % re-derives the same uniform split once the strategy is
            % re-declared after link().
            K = sn.nclasses;
            for j = find(connections(i,:))
                % A destination reached under a class switch is still one arc:
                % the switch travels on the ClassSwitch node's own csMatrix and
                % never on this entry, so the whole (i,k)->j mass is what says
                % whether the connection is there.
                pij = sum(sn.rtnodes((i-1)*K+k, (j-1)*K+(1:K)));
                if m2p(j) >= 0 && pij > 0
                    rm.set(pyclasses{k}, pyclasses{k}, pynodes{i}, pynodes{j}, pij);
                end
            end
        end

        function redeclare_derived_routing(pynodes, pyclasses, line_nodes, derivedRouting, L)
            % link() declares every entry it applies as PROB, so the pairs whose
            % routing the native side derives from the connection matrix are
            % re-declared afterwards, as the native JSON reader does after
            % link(P).
            for z = 1:size(derivedRouting,1)
                dn = derivedRouting(z,1); dk = derivedRouting(z,2);
                dstrat = line_nodes{dn}.output.outputStrategy{dk};
                switch RoutingStrategy.fromText(dstrat{2})
                    case RoutingStrategy.RAND
                        pynodes{dn}.setRouting(pyclasses{dk}, L.RoutingStrategy.RAND);
                    case RoutingStrategy.JSQ
                        pynodes{dn}.setRouting(pyclasses{dk}, L.RoutingStrategy.JSQ);
                    case RoutingStrategy.SQ
                        if length(dstrat) >= 3 && ~isempty(dstrat{3})
                            pynodes{dn}.setRouting(pyclasses{dk}, L.RoutingStrategy.SQ, int32(dstrat{3}{1}));
                        else
                            pynodes{dn}.setRouting(pyclasses{dk}, L.RoutingStrategy.SQ);
                        end
                end
            end
        end

        function from_line_links(model, pynet, pynodes, pyclasses, L)
            % FROM_LINE_LINKS  Reconstruct routing on the Python model.
            connections = model.getConnectionMatrix();
            line_nodes = model.getNodes;
            sn = model.getStruct;
            nclasses = length(pyclasses);

            % (node,class) pairs whose routing the native side DERIVES from its
            % own connection matrix (RAND, JSQ, SQ), re-declared after link().
            derivedRouting = zeros(0,2);

            % MATLAB node index -> Python node index (skip auto ClassSwitch)
            m2p = zeros(1, length(line_nodes));
            pidx = 0;
            for i = 1:length(line_nodes)
                if isa(line_nodes{i}, 'ClassSwitch') && line_nodes{i}.autoAdded
                    m2p(i) = -1;
                else
                    m2p(i) = pidx;
                    pidx = pidx + 1;
                end
            end

            useLinkMethod = ~isempty(sn.rtorig);
            hasAutoCS = any(cellfun(@(nd) isa(nd, 'ClassSwitch') && nd.autoAdded, line_nodes));

            if useLinkMethod
                rm = L.RoutingMatrix(pynet);
            end

            if useLinkMethod && hasAutoCS
                % Class-switching routing lives in sn.rtorig (station-indexed,
                % already excluding auto ClassSwitch nodes).
                for r = 1:nclasses
                    for s = 1:nclasses
                        Prs = sn.rtorig{r, s};
                        if isempty(Prs)
                            continue;
                        end
                        [nrows, ncols] = size(Prs);
                        for i = 1:nrows
                            for j = 1:ncols
                                if Prs(i, j) > 0
                                    rm.set(pyclasses{r}, pyclasses{s}, pynodes{i}, pynodes{j}, Prs(i, j));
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
                % place, so these pairs need only the re-declaration.
                for i = 1:length(line_nodes)
                    if isa(line_nodes{i}, 'ClassSwitch') && line_nodes{i}.autoAdded
                        continue;
                    end
                    for k = 1:nclasses
                        kstrat = RoutingStrategy.fromText(line_nodes{i}.output.outputStrategy{k}{2});
                        if kstrat == RoutingStrategy.RAND || kstrat == RoutingStrategy.JSQ ...
                                || kstrat == RoutingStrategy.SQ
                            derivedRouting(end+1,:) = [i, k];
                        end
                    end
                end
                pynet.link(rm);
                PYLINE.redeclare_derived_routing(pynodes, pyclasses, line_nodes, derivedRouting, L);
                return
            end

            for i = 1:size(connections, 1)
                line_node = line_nodes{i};
                if isa(line_node, 'ClassSwitch') && line_node.autoAdded
                    continue;
                end
                pi_idx = m2p(i);
                for k = 1:nclasses
                    output_strat = line_node.output.outputStrategy{k};
                    strat = RoutingStrategy.fromText(output_strat{2});
                    switch strat
                        case RoutingStrategy.DISABLED
                            pynodes{i}.setRouting(pyclasses{k}, L.RoutingStrategy.DISABLED);
                        case RoutingStrategy.RAND
                            pynodes{i}.setRouting(pyclasses{k}, L.RoutingStrategy.RAND);
                            if ~useLinkMethod
                                for j = find(connections(i, :))
                                    if m2p(j) >= 0
                                        pynet.addLink(pynodes{i}, pynodes{j});
                                    end
                                end
                            else
                                % RAND's destinations ARE the connection matrix
                                derivedRouting(end+1,:) = [i, k];
                                PYLINE.set_derived_routing(rm, pyclasses, pynodes, sn, connections, m2p, i, k);
                            end
                        case RoutingStrategy.PROB
                            pynodes{i}.setRouting(pyclasses{k}, L.RoutingStrategy.PROB);
                            if length(output_strat) >= 3
                                probs = output_strat{3};
                                for j = 1:length(probs)
                                    dest_idx = probs{j}{1}.index;
                                    if connections(i, dest_idx) ~= 0 && m2p(dest_idx) >= 0
                                        if useLinkMethod
                                            rm.set(pyclasses{k}, pyclasses{k}, pynodes{i}, pynodes{dest_idx}, probs{j}{2});
                                        else
                                            pynodes{i}.setProbRouting(pyclasses{k}, pynodes{dest_idx}, probs{j}{2});
                                        end
                                    end
                                end
                            end
                        case RoutingStrategy.RROBIN
                            if useLinkMethod
                                line_error('LINE:unsupported:RoutingStrategy_RROBIN', 'PYLINE', 'RROBIN cannot be used together with the link() command.');
                            end
                            pynodes{i}.setRouting(pyclasses{k}, L.RoutingStrategy.RROBIN);
                            for j = find(connections(i, :))
                                if m2p(j) >= 0
                                    pynet.addLink(pynodes{i}, pynodes{j});
                                end
                            end
                        case RoutingStrategy.JSQ
                            pynodes{i}.setRouting(pyclasses{k}, L.RoutingStrategy.JSQ);
                            if ~useLinkMethod
                                for j = find(connections(i, :))
                                    if m2p(j) >= 0
                                        pynet.addLink(pynodes{i}, pynodes{j});
                                    end
                                end
                            else
                                derivedRouting(end+1,:) = [i, k];
                                PYLINE.set_derived_routing(rm, pyclasses, pynodes, sn, connections, m2p, i, k);
                            end
                        case RoutingStrategy.WRROBIN
                            if useLinkMethod
                                line_error('LINE:unsupported:RoutingStrategy_RROBIN', 'PYLINE', 'WRROBIN cannot be used together with the link() command.');
                            end
                            for j = find(connections(i, :))
                                if m2p(j) >= 0
                                    pynet.addLink(pynodes{i}, pynodes{j});
                                end
                            end
                            % output_strat{3} = list of {targetNode, weight} pairs
                            for j = 1:length(output_strat{3})
                                tgt = output_strat{3}{j}{1};
                                weight = output_strat{3}{j}{2};
                                pynodes{i}.setRouting(pyclasses{k}, L.RoutingStrategy.WRROBIN, pynodes{tgt.index}, weight);
                            end
                        case RoutingStrategy.SQ
                            if length(output_strat) >= 3 && ~isempty(output_strat{3})
                                dparam = output_strat{3}{1};
                                pynodes{i}.setRouting(pyclasses{k}, L.RoutingStrategy.SQ, int32(dparam));
                            else
                                pynodes{i}.setRouting(pyclasses{k}, L.RoutingStrategy.SQ);
                            end
                            if ~useLinkMethod
                                for j = find(connections(i, :))
                                    if m2p(j) >= 0
                                        pynet.addLink(pynodes{i}, pynodes{j});
                                    end
                                end
                            else
                                derivedRouting(end+1,:) = [i, k];
                                PYLINE.set_derived_routing(rm, pyclasses, pynodes, sn, connections, m2p, i, k);
                            end
                        case RoutingStrategy.SDR
                            % Krzesinski state-dependent routing: the native
                            % side takes the whole subnetwork in one call, so
                            % the declared branch topology is translated from
                            % MATLAB node objects to the native nodes. Branch
                            % index 1 is the complement M-V and crosses as an
                            % empty list, keeping the paper's own numbering.
                            % See _kb/16-state-dependent-routing.md
                            if useLinkMethod
                                line_error('LINE:unsupported:RoutingStrategy_SDR', 'PYLINE', 'State-dependent routing cannot be used together with the link() command.');
                            end
                            for j = find(connections(i, :))
                                if m2p(j) >= 0
                                    pynet.addLink(pynodes{i}, pynodes{j});
                                end
                            end
                            decl = output_strat{3}{1};
                            B = numel(decl.branch);
                            brCell = cell(1, B);
                            brCell{1} = py.list(cell(1, 0)); % the complement M-V
                            for b = 2:B
                                nb = numel(decl.branch{b});
                                centers = cell(1, nb);
                                for q = 1:nb
                                    cidx = decl.branch{b}{q}.index;
                                    % A center absent from the native model would
                                    % otherwise cross as an empty cell and be read
                                    % as a DIFFERENT branch, silently.
                                    if m2p(cidx) < 0
                                        line_error('LINE:input:Model', 'PYLINE', sprintf('Node ''%s'' takes part in state-dependent routing but is not present in the native model.', decl.branch{b}{q}.getName()));
                                    end
                                    centers{q} = pynodes{cidx};
                                end
                                brCell{b} = py.list(centers);
                            end
                            if m2p(decl.departure.index) < 0
                                line_error('LINE:input:Model', 'PYLINE', sprintf('The departure center ''%s'' of the state-dependent routing is not present in the native model.', decl.departure.getName()));
                            end
                            % level carries one entry per branch INDEX, the
                            % unused index 1 included, so it is the same length
                            % as branches on both sides.
                            pynodes{i}.set_state_dep_routing(pyclasses{k}, ...
                                pynodes{decl.departure.index}, ...
                                py.list(brCell), ...
                                py.list(num2cell(int32(decl.level(:)'))), ...
                                py.list(num2cell(double(decl.C(:)'))), ...
                                PYLINE.from_line_matrix(decl.d));
                        otherwise
                            line_error('LINE:unsupported:Backend', 'PYLINE', sprintf('PYLINE (lang=python) does not support the ''%s'' routing strategy.', output_strat{2}));
                    end
                end
            end

            if useLinkMethod
                pynet.link(rm);
                PYLINE.redeclare_derived_routing(pynodes, pyclasses, line_nodes, derivedRouting, L);
            end

        end

        %% ---- JSON model bridge (advanced Network features, Environment) ----

        function pynet = from_line_via_json(model)
            % FROM_LINE_VIA_JSON  Bridge a model through the canonical line-model
            % JSON schema: MATLAB linemodel_save -> temp .json -> native
            % load_model. Used for models whose element-by-element construction
            % is impractical over py.* (Cache, SPN Place/Transition, Environment).
            PYLINE.assertPythonReady();
            L = py.importlib.import_module('line_solver');
            jsonfile = [tempname, '.json'];
            linemodel_save(model, jsonfile);
            cleanup = onCleanup(@() PYLINE.tryDelete(jsonfile)); %#ok<NASGU>
            pynet = L.load_model(jsonfile);
        end

        %% ---- LayeredNetwork (LQN) ----

        function pynet = from_line_layered_network(model)
            % FROM_LINE_LAYERED_NETWORK  LINE LayeredNetwork -> native LQN.
            % Bridged through the canonical LQN XML interchange format: the
            % element-by-element LQN graph (processors/tasks/entries/activities/
            % calls/precedences) is large and error-prone to marshal over py.*,
            % whereas writeXML/parseXML is a faithful, well-established round-trip.
            PYLINE.assertPythonReady();
            L = py.importlib.import_module('line_solver');
            xmlfile = [tempname, '.lqnx'];
            model.writeXML(xmlfile);
            cleanup = onCleanup(@() PYLINE.tryDelete(xmlfile));
            pynet = L.LayeredNetwork.parseXML(xmlfile);
            PYLINE.restoreNonRefThinkTimes(model, pynet);
        end

        function restoreNonRefThinkTimes(model, pynet)
            % RESTORENONREFTHINKTIMES  Reapply the one piece of LINE state that
            % the .lqnx interchange cannot carry. lqns rejects think-time on a
            % non-reference task, so writeXML omits it there; LINE nonetheless
            % gives such a think time to the task's callers as a delay, and
            % without this the bridged model would be a DIFFERENT model (the
            % layer of the called task loses its delay, which moves that layer's
            % throughput and every quantity derived from it).
            pytasks = cell(py.list(pynet.tasks));
            byName = configureDictionary('string', 'cell');
            for k = 1:numel(pytasks)
                byName{char(pytasks{k}.name)} = pytasks{k};
            end
            for t = 1:numel(model.tasks)
                task = model.tasks{t};
                if SchedStrategy.fromText(task.scheduling) == SchedStrategy.REF
                    continue
                end
                if isempty(task.thinkTimeMean) || task.thinkTimeMean <= 0
                    continue
                end
                if isKey(byName, task.name)
                    pytask = byName{task.name};
                    pytask.set_think_time(task.thinkTimeMean);
                end
            end
        end

        function tryDelete(f)
            % TRYDELETE  Best-effort temp-file removal.
            if exist(f, 'file')
                delete(f);
            end
        end

    end
end
