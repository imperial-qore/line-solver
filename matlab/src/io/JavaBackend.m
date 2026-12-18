classdef JavaBackend < LineBackend
    % JAVABACKEND  lang='java': the JAR solver of the same name, in process via JLINE.
    %
    % RES = JavaBackend().getAvg(SOLVER, OPTIONS, Name, Value, ...) converts the
    % model with LINE2JLINE, builds JLINE.<Solver>(jmodel, OPTIONS), reads the
    % unfiltered average table and returns the standard result, with the JLINE
    % objects attached as RES.jsolver and RES.jmodel for any solver-specific
    % read-back. Name-value options, all off by default:
    %
    %   'Prepare'       @(jsolver) called before the solve (e.g. a warm start)
    %   'Cache'         'none' | 'full' | 'hitclass' | 'hitclass+extras': copy
    %                   cache results back onto the MATLAB Cache nodes. 'full'
    %                   carries hit, miss, delayed-hit, per-list hit, item and
    %                   residence results; 'hitclass' carries hit and miss only,
    %                   zeroed outside the node's hit classes, as the MATLAB
    %                   analyzers report them; 'hitclass+extras' is 'hitclass'
    %                   plus the four retrieval-cache results
    %   'RefreshStruct' refresh the MATLAB struct after the solve. It is also
    %                   refreshed whenever cache results were copied back
    %   'SysMetrics'    read CN/XN from getAvgSysRespT/getAvgSysTput
    %   'ConfInt'       read the per-station confidence half-widths into RES.CI
    %   'Tic'           a tic value: report toc(Tic) as the runtime instead of
    %                   the JAR's own result.runtime
    %   'LogNormConst'  value stored as Prob.logNormConstAggr (RES.lG)
    %
    % RES = JavaBackend().getAvgObj(SOLVER) is the other java entry point: the
    % one @NetworkSolver/getAvg (and so getAvgTable) uses, which solves through
    % the JLINE solver object SOLVER keeps in SOLVER.obj instead of building a
    % fresh one, so the JAR-side state that object carries (the fork-join warm
    % start) survives across solves. The remaining methods are the getters
    % lang='java' answers through LineBackend.serve.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties (Constant)
        lang = 'java';
        dispatchEarly = false;
        servesGetAvg = true;
    end

    methods
        function ssaTranAvg(~, solver)
            options = LineBackend.budgetOptions(solver.options);
            js = JLINE.SolverSSA(LINE2JLINE(solver.model), options);
            jsOptions = js.getOptions();
            jsOptions.timespan = options.timespan(:)';
            if ~isempty(options.timestep)
                jsOptions.timestep = java.lang.Double(options.timestep);
            end
            if isfield(options, 'events') && ~isempty(options.events) && isfinite(options.events) && options.events > 0
                jsOptions.events = int32(options.events);
            end
            js.getTranAvg();
            res = js.getResults();
            sn = solver.getStruct();
            Q = cell(sn.nstations, sn.nclasses);
            U = Q;
            T = Q;
            for i = 1:sn.nstations
                for r = 1:sn.nclasses
                    Q{i,r} = JLINE.from_jline_matrix(res.QNt(i,r));
                    U{i,r} = JLINE.from_jline_matrix(res.UNt(i,r));
                    T{i,r} = JLINE.from_jline_matrix(res.TNt(i,r));
                end
            end
            solver.setTranAvgResults(Q, U, {}, T, {}, {}, res.runtime);
        end

        function res = getAvg(~, solver, options, varargin)
            p = inputParser;
            p.addParameter('Prepare', []);
            p.addParameter('Cache', 'none');
            p.addParameter('RefreshStruct', false);
            p.addParameter('SysMetrics', false);
            p.addParameter('ConfInt', false);
            p.addParameter('Tic', []);
            p.addParameter('LogNormConst', []);
            p.parse(varargin{:});
            opt = p.Results;

            jmodel = LINE2JLINE(solver.model);
            M = jmodel.getNumberOfStations;
            R = jmodel.getNumberOfClasses;
            ctor = JavaBackend.jlineConstructor(solver.name);
            try
                jsolver = JLINE.(ctor)(jmodel, LineBackend.budgetOptions(options));
            catch ME
                line_error_rethrow_foreign(ME); % a jline.io.LineException keeps its vocabulary id
            end
            if ~isempty(opt.Prepare)
                opt.Prepare(jsolver);
            end
            % getAvgTable(true) is the UNFILTERED grid, and the reshape below needs it:
            % the no-argument getter DROPS every (station,class) cell whose six metrics
            % are all zero, so on a model with a disabled pair it returns fewer than M*R
            % entries and reshape(...,R,M) errors out. MATLAB applies its own filter when
            % the table is PRINTED, so the bridge must carry the whole grid, zeros included.
            try
                [QN,UN,RN,WN,AN,TN] = JLINE.arrayListToResults(jsolver.getAvgTable(true));
            catch ME
                line_error_rethrow_foreign(ME);
            end
            if isempty(opt.Tic)
                runtime = jsolver.result.runtime;
            else
                runtime = toc(opt.Tic);
            end
            if opt.SysMetrics
                CN = JLINE.from_jline_matrix(jsolver.getAvgSysRespT());
                XN = JLINE.from_jline_matrix(jsolver.getAvgSysTput());
            else
                CN = [];
                XN = [];
            end
            res = LineBackend.avgResult(reshape(QN',R,M)', reshape(UN',R,M)', ...
                reshape(RN',R,M)', reshape(TN',R,M)', reshape(AN',R,M)', ...
                reshape(WN',R,M)', CN, XN, runtime, ...
                LineBackend.resolvedMethod(options.method, char(jsolver.result.method)), NaN);
            res.bannerPrinted = true; % the JAR solver prints its own banner
            res.timedOut = logical(jsolver.result.timedOut);
            res.lG = opt.LogNormConst;
            if opt.ConfInt
                res.CI = JavaBackend.readConfInt(jsolver.result, M, R);
            end

            copied = JavaBackend.copyCacheResults(solver.model, jmodel, opt.Cache);
            if opt.RefreshStruct || copied
                solver.model.refreshStruct(true);
            end
            res.jsolver = jsolver;
            res.jmodel = jmodel;
        end
    end

    methods
        function res = getAvgObj(~, solver)
            % RES = GETAVGOBJ(SELF, SOLVER) steady-state averages from the JLINE
            % solver object SOLVER.obj, rebuilt over a fresh Java model on every
            % call. RES is the standard result with the JAR's own method and
            % runtime and iter=1; RES.regions holds the Finite Capacity Region
            % rows (fields Q,U,R,W,T,A, one F-by-R matrix each) that SolverJMT
            % appends as pseudo-stations M+1..M+F, and is empty otherwise.
            sn = solver.model.getStruct();
            % Force fresh Java model conversion each time to ensure current state.
            % Only re-create the Java model if the model is not already Java-native
            if ~solver.model.isJavaNative()
                solver.model.obj = [];
                solver.setLang();
            end
            % Carry this solver's verbosity into the JAR object rather than forcing STD:
            % a layer solve asked to stay quiet (SolverLN, options.verbose=false) would
            % otherwise print one progress line per layer per iteration.
            switch solver.options.verbose
                case VerboseLevel.SILENT
                    solver.obj.getOptions.verbose = jline.VerboseLevel.SILENT;
                case VerboseLevel.DEBUG
                    solver.obj.getOptions.verbose = jline.VerboseLevel.DEBUG;
                otherwise
                    solver.obj.getOptions.verbose = jline.VerboseLevel.STD;
            end
            % Carry the JLINE-side fork-join (MMT) iterate across the model rebuild so
            % layers warm-start as in lang='matlab'. see _kb/05-solvers-overview.md
            isMVA = isa(solver,'SolverMVA');
            if isMVA && solver.options.config.fj_warmstart && ~isempty(solver.fjForkLambda)
                solver.obj.setForkWarmStart(JLINE.from_line_matrix(solver.fjForkLambda));
            end
            budget = LineBackend.budgetOptions(struct('timeout', solver.options.timeout));
            solver.obj.getOptions.timeout = budget.timeout;
            try
                jres = solver.obj.getAvg();
            catch ME
                line_error_rethrow_foreign(ME); % a jline.io.LineException keeps its vocabulary id
            end
            if isMVA && solver.model.hasFork
                solver.fjForkLambda = JLINE.from_jline_matrix(solver.obj.getForkWarmStart());
            end
            res = LineBackend.avgResult(JLINE.from_jline_matrix(jres.QN), ...
                JLINE.from_jline_matrix(jres.UN), JLINE.from_jline_matrix(jres.RN), ...
                JLINE.from_jline_matrix(jres.TN), JLINE.from_jline_matrix(jres.AN), ...
                JLINE.from_jline_matrix(jres.WN), [], [], jres.runtime, jres.method, 1);
            res.bannerPrinted = true; % the JAR solver prints its own banner, as in getAvg
            res.timedOut = logical(jres.timedOut);
            if JavaBackend.copyCacheResults(solver.model, solver.model.obj, 'hitclass+extras')
                solver.model.refreshStruct(true);
            end
            % Finite Capacity Region (FCR) metrics, appended by the caller as
            % pseudo-stations M+1..M+F (JMT only). see _kb/06-solver-catalog.md
            res.regions = [];
            if sn.nregions > 0 && strcmp(solver.name,'SolverJMT')
                jnode = solver.obj.getAvgNode();
                rows = sn.nnodes + (1:sn.nregions);
                names = {'Q','U','R','W','T','A'};
                for i = 1:numel(names)
                    X = JLINE.from_jline_matrix(jnode.([names{i} 'N']));
                    res.regions.(names{i}) = X(rows,:);
                end
            end
        end

        %% SolverJMT

        function Pr = jmtGetProbAggr(~, solver, node, varargin)
            % The JAR's own log-based estimator; see jmtGetProbSysAggr for why the model
            % is rebuilt first and why the state crosses with the model. A state named in
            % the CALL is passed through, since the JAR's getProbAggr(Node, Matrix) takes
            % one.
            JavaBackend.refreshModelObj(solver);
            jnode = solver.model.obj.getNodeByIndex(node.index - 1);
            if ~isempty(varargin) && ~isempty(varargin{1})
                Pr = double(solver.obj.getProbAggr(jnode, JLINE.from_line_matrix(varargin{1})));
            else
                Pr = double(solver.obj.getProbAggr(jnode));
            end
        end

        function probSysStateAggr = jmtGetProbSysAggr(~, solver)
            % The JAR's OWN log-based estimator, which is the same estimator the MATLAB
            % getter builds: jline SolverJMT does its own linkAndLog, runs jsim, parses the
            % per-node CSVs back into a trajectory and weighs the time the declared state is
            % held. setLang builds that solver on solver.obj, and the state crosses WITH THE
            % MODEL (line_to_jline copies each node's state), which is what the JAR matches
            % against. The model is rebuilt first for the same reason getAvgObj rebuilds it:
            % these getters are called after setState, so a stale Java copy would be matched
            % against the wrong state.
            JavaBackend.refreshModelObj(solver);
            probSysStateAggr = double(solver.obj.getProbSysAggr().getScalarProbability());
        end

        function stationStateAggr = jmtSampleAggr(~, solver, node, numEvents, markActivePassive)
            % The JAR's own trajectory: jline SolverJMT.sampleAggr links and logs a copy of the
            % model, runs jsim and parses the per-node CSVs (arrivals, departures) back, as the
            % MATLAB method does, and reports the six-column event matrix
            % [t, node, code, class, jobId, phase] that convertSampleResult turns into Event
            % objects. The state is the same (samples x classes) matrix MATLAB returns.
            if nargin < 4 || isempty(numEvents)
                numEvents = -1; % MATLAB: no explicit budget, the JAR falls back to options.samples
            end
            if nargin < 5 || isempty(markActivePassive)
                markActivePassive = false;
            end
            JavaBackend.refreshModelObj(solver);
            jnode = solver.model.obj.getNodeByIndex(node.index - 1);
            jres = solver.obj.sampleAggr(jnode, int32(numEvents), false);
            stationStateAggr = JLINE.convertSampleResult(jres);
            stationStateAggr.handle = node;
            stationStateAggr.isaggregate = true;
            stationStateAggr = rmfield(stationStateAggr, {'nodeIndex', 'numEvents'});
            if markActivePassive
                stationStateAggr.event = JavaBackend.markActivePassiveEvents(stationStateAggr.event, stationStateAggr.t);
            end
        end

        function sysStateAggr = jmtSampleSysAggr(~, solver, numEvents, markActivePassive)
            % SolverJMT.sampleSysAggr of the JAR (same linkAndLog/jsim/CSV route). Its state is one
            % station-major block (samples x stations*classes); MATLAB returns one cell per station,
            % with Inf for a Source, so it is split here. The time grid is the JAR's: the initial
            % state at 0 and then every epoch at which a logged station changed, which is the union
            % MATLAB builds station by station.
            if nargin < 3 || isempty(numEvents)
                numEvents = solver.options.samples;
            end
            if nargin < 4 || isempty(markActivePassive)
                markActivePassive = false;
            end
            JavaBackend.refreshModelObj(solver);
            sn = solver.getStruct();
            jres = solver.obj.sampleSysAggr(int64(numEvents), false);
            if isempty(jres)
                line_error('LINE:unsupported:Backend', solver.name, ...
                    'sampleSysAggr: the JAR run logged no event, so no trajectory can be returned');
            end
            res = JLINE.convertSampleResult(jres);
            sysStateAggr = struct();
            sysStateAggr.handle = solver.model.stations';
            sysStateAggr.t = res.t;
            blocks = cell(1, sn.nstations);
            for i = 1:sn.nstations
                if sn.nodetype(sn.stationToNode(i)) == NodeType.Source
                    blocks{i} = Inf;
                else
                    blocks{i} = res.state(:, (i-1)*sn.nclasses + (1:sn.nclasses));
                end
            end
            sysStateAggr.state = blocks;
            sysStateAggr.event = res.event;
            if isempty(sysStateAggr.event)
                sysStateAggr.event = cell(0,1);
            end
            sysStateAggr.isaggregate = true;
            if markActivePassive
                sysStateAggr.event = JavaBackend.markActivePassiveEvents(sysStateAggr.event, sysStateAggr.t);
            end
        end

        function apevent = markActivePassiveEvents(event, t)
            % The markActivePassive view of an event list, as @SolverJMT/sampleAggr and
            % sampleSysAggr build it: one {active, passive} struct per epoch after the first,
            % an ARV event being the passive side and any other the active one.
            apevent = cell(1, length(t)-1);
            for ti = 1:length(apevent)
                apevent{ti} = struct('active',[],'passive',[]);
            end
            % apevent{k} is the interval (t(k), t(k+1)] and holds the event stamped
            % t(k+1); an event stamped t(1) closes no interval and falls away.
            for e = 1:length(event)
                ti = find(event{e}.t == t(2:end), 1, 'first');
                if ~isempty(ti)
                    switch event{e}.event
                        case EventType.ARV
                            apevent{ti}.passive = event{e};
                        otherwise
                            apevent{ti}.active = event{e};
                    end
                end
            end
            apevent = apevent';
        end

        %% SolverCTMC

        function S = sample(~, solver, node, numEvents)
            % The JAR's SolverCTMC.sample: ONE marked path of the CTMC, started
            % from the initial state and drawn from java.util.Random(options.seed),
            % sliced to the node's phase-detailed block, as sample.m slices
            % sampleSys. The layout is sample.m's: handle, t, state, a 1-by-K
            % event cell of Event objects and isaggregate=false. The events are
            % those of the whole system path (sample.m keeps them all, its node
            % filter is commented out); the JAR's per-node result carries them
            % without their EventType, so they are read from sampleSys, which
            % redraws the SAME path from the same seed.
            numEvents = JavaBackend.ctmcNumEvents(solver, numEvents);
            JavaBackend.refreshModelObj(solver);
            jnode = solver.model.obj.getNodeByIndex(node.index - 1);
            jres = solver.obj.sample(jnode, int32(numEvents));
            S = JavaBackend.ctmcNodeSample(solver, node, jres, numEvents, false);
        end

        function S = sampleAggr(~, solver, node, numEvents)
            % SolverCTMC.sampleAggr of the JAR: sample collapsed to per-class job
            % counts by ToMarginal.toMarginal, the twin of the State.toMarginal
            % call in sampleAggr.m.
            numEvents = JavaBackend.ctmcNumEvents(solver, numEvents);
            JavaBackend.refreshModelObj(solver);
            jnode = solver.model.obj.getNodeByIndex(node.index - 1);
            jres = solver.obj.sampleAggr(jnode, int32(numEvents));
            S = JavaBackend.ctmcNodeSample(solver, node, jres, numEvents, true);
        end

        function S = sampleSys(~, solver, numEvents)
            % SolverCTMC.sampleSys of the JAR. Its state is ONE joint matrix,
            % stateful node after stateful node; sampleSys.m returns one cell per
            % stateful node, so it is split at the widths of the JAR's own local
            % state spaces.
            JavaBackend.ctmcRefuseChain(solver, 'sampleSys');
            numEvents = JavaBackend.ctmcNumEvents(solver, numEvents);
            JavaBackend.refreshModelObj(solver);
            jres = solver.obj.sampleSys(int32(numEvents));
            jlss = solver.obj.getStateSpace().localStateSpace;
            widths = zeros(1, jlss.size());
            for isf = 1:jlss.size()
                widths(isf) = jlss.get(isf-1).getNumCols();
            end
            S = JavaBackend.ctmcSysSample(solver, jres, widths, false);
        end

        function S = sampleSysAggr(~, solver, numEvents)
            % SolverCTMC.sampleSysAggr of the JAR: each stateful node's block
            % collapsed to its R per-class counts, so the joint matrix splits into
            % blocks of R columns, as sampleSysAggr.m returns them.
            JavaBackend.ctmcRefuseChain(solver, 'sampleSysAggr');
            numEvents = JavaBackend.ctmcNumEvents(solver, numEvents);
            JavaBackend.refreshModelObj(solver);
            jres = solver.obj.sampleSysAggr(int32(numEvents));
            nsf = length(solver.model.getStatefulNodes());
            R = solver.model.getNumberOfClasses();
            S = JavaBackend.ctmcSysSample(solver, jres, R*ones(1, nsf), true);
        end

        %% SolverLN

        function [QN,UN,RN,TN,AN,WN] = lnGetEnsembleAvg(~, solver)
            % The JAR SolverLN built in the SolverLN constructor owns the
            % layer ensemble in this mode.
            [QN,UN,RN,WN,AN,TN] = JLINE.arrayListToResults(solver.obj.getEnsembleAvg());
        end

        function [SensTable, sens] = lnGetSensitivityTable(~, solver, varargin)
            % Delegate to the JAR SolverLN and marshal its
            % LayeredNetworkSensitivityTable back into the same MATLAB table and
            % UserData that the native branch returns.
            opt = JavaBackend.parseSensOptions(varargin{:});
            step = opt.step;
            if isempty(step)
                step = NaN; % NaN selects the JAR-side default, as in the Java signature
            end
            jt = solver.obj.getSensitivityTable(opt.method, step, opt.scheme);

            Layer    = JavaBackend.stringList(jt.getLayerNames());
            Station  = JavaBackend.stringList(jt.getStationNames());
            JobClass = JavaBackend.stringList(jt.getClassNames());
            dTput  = JavaBackend.doubleList(jt.getDTput());
            dRespT = JavaBackend.doubleList(jt.getDRespT());
            dQLen  = JavaBackend.doubleList(jt.getDQLen());
            dUtil  = JavaBackend.doubleList(jt.getDUtil());

            SensTable = table(Layer, Station, JobClass, dTput, dRespT, dQLen, dUtil, ...
                'VariableNames', {'Layer', 'Station', 'JobClass', 'dTput_dRate', ...
                'dRespT_dRate', 'dQLen_dRate', 'dUtil_dRate'});

            layerMethods = JavaBackend.stringList(jt.getLayerMethods())';
            jsens = jt.getLayerSens();
            sens = cell(1, numel(layerMethods));
            for e = 1:numel(sens)
                sens{e} = JavaBackend.sensStruct(jsens.get(e-1));
            end
            SensTable.Properties.UserData = struct('method', char(jt.getMethod()), ...
                'layerMethods', {layerMethods});
        end
    end

    methods (Static, Access = private)
        function refreshModelObj(solver)
            % Rebuild the Java model, and the solver object over it, unless the
            % model is Java-native.
            if ~solver.model.isJavaNative()
                solver.model.obj = [];
                solver.setLang();
            end
        end

        function numEvents = ctmcNumEvents(solver, numEvents)
            % The event budget of a CTMC sample getter: options.samples when the
            % call names none.
            if isempty(numEvents)
                numEvents = solver.options.samples;
            end
        end

        function ctmcRefuseChain(solver, getter)
            % A chain given directly to SolverCTMC is not a Network, so there is
            % no Java model to sample.
            if ismethod(solver, 'isChainSolver') && solver.isChainSolver()
                line_error('LINE:unsupported:Backend', solver.name, sprintf(['%s: lang=''java'' samples ' ...
                    'a Network; a chain given directly to SolverCTMC has no Java model.'], getter));
            end
        end

        function events = ctmcEvents(jev)
            % The 1-by-K Event cell of a CTMC sample path from the JAR's event
            % matrix [t, node, code, class] (0-based node and class; the code is
            % the wire code, which IS the MATLAB EventType value).
            events = {};
            if isempty(jev)
                return
            end
            E = JLINE.from_jline_matrix(jev);
            events = cell(1, size(E,1));
            for k = 1:size(E,1)
                events{k} = Event(E(k,3), E(k,2)+1, E(k,4)+1, NaN, [], E(k,1));
            end
        end

        function S = ctmcNodeSample(solver, node, jres, numEvents, isaggregate)
            % sample.m / sampleAggr.m layout of the JAR's per-node CTMC result.
            if isempty(jres)
                line_error('LINE:unsupported:Backend', solver.name, ...
                    'sample: the JAR returned no trajectory');
            end
            S = struct();
            S.handle = node;
            S.t = JLINE.from_jline_matrix(jres.t);
            S.state = JLINE.from_jline_matrix(jres.state);
            S.event = JavaBackend.ctmcEvents(solver.obj.sampleSys(int32(numEvents)).event);
            S.isaggregate = isaggregate;
        end

        function S = ctmcSysSample(solver, jres, widths, isaggregate)
            % sampleSys.m / sampleSysAggr.m layout of the JAR's joint CTMC result:
            % the joint state is cut into one block per stateful node at WIDTHS.
            if isempty(jres) || isempty(jres.state)
                line_error('LINE:unsupported:Backend', solver.name, ...
                    'sampleSys: the JAR returned no trajectory');
            end
            joint = JLINE.from_jline_matrix(jres.state);
            if size(joint,2) ~= sum(widths)
                line_error('LINE:internal:Invariant', solver.name, sprintf(['sampleSys: the JAR state has %d ' ...
                    'columns, the stateful node blocks %d'], size(joint,2), sum(widths)));
            end
            S = struct();
            S.handle = solver.model.getStatefulNodes()';
            S.t = JLINE.from_jline_matrix(jres.t);
            S.state = cell(1, length(widths));
            cols = cumsum([0, widths]);
            for isf = 1:length(widths)
                S.state{isf} = joint(:, cols(isf)+1:cols(isf+1));
            end
            S.event = JavaBackend.ctmcEvents(jres.event);
            S.isaggregate = isaggregate;
        end

        function opt = parseSensOptions(varargin)
            % Same name-value contract as @NetworkSolver/getSensitivityTable,
            % parsed here because the bridge needs the values rather than passing
            % varargin straight through.
            opt = struct('method', 'auto', 'step', [], 'scheme', 'forward');
            if mod(numel(varargin), 2) ~= 0
                line_error('LINE:input:Argument', 'getSensitivityTable', 'Options must be given as name-value pairs.');
            end
            for a = 1:2:numel(varargin)
                name = lower(varargin{a});
                if ~isfield(opt, name)
                    line_error('LINE:input:Option', 'getSensitivityTable', sprintf('Unknown option ''%s''.', varargin{a}));
                end
                opt.(name) = varargin{a+1};
            end
            if ischar(opt.method), opt.method = lower(opt.method); end
            if ischar(opt.scheme), opt.scheme = lower(opt.scheme); end
            if ~ismember(opt.method, {'auto', 'exact', 'fd'})
                line_error('LINE:input:Argument', 'getSensitivityTable', 'The method must be one of ''auto'', ''exact'', ''fd''.');
            end
            if ~ismember(opt.scheme, {'forward', 'central'})
                line_error('LINE:input:Argument', 'getSensitivityTable', 'The scheme must be ''forward'' or ''central''.');
            end
        end

        function c = stringList(jlist)
            % java.util.List<String> -> column cell of char. A null entry (a
            % layer with no solver) becomes '' so that cellfun(@isempty) tests and
            % strcmp summaries behave as on the native branch.
            n = jlist.size();
            c = cell(n, 1);
            for i = 1:n
                e = jlist.get(i-1);
                if isempty(e)
                    c{i} = '';
                else
                    c{i} = char(e);
                end
            end
        end

        function v = doubleList(jlist)
            % java.util.List<Double> -> column double vector.
            n = jlist.size();
            v = zeros(n, 1);
            for i = 1:n
                v(i) = double(jlist.get(i-1));
            end
        end

        function s = sensStruct(jsens)
            % jline.io.Ret.pfqnSens -> the pfqn_sens struct that the native
            % MATLAB branch returns as its second output. Empty for a layer that
            % took the finite-difference branch, which carries no analytic Jacobian.
            if isempty(jsens)
                s = [];
                return
            end
            s = struct();
            s.X = JLINE.from_jline_matrix(jsens.X);
            s.Q = JLINE.from_jline_matrix(jsens.Q);
            s.U = JLINE.from_jline_matrix(jsens.U);
            s.R = JLINE.from_jline_matrix(jsens.R);
            s.dX = JLINE.from_jline_matrix(jsens.dX);
            s.dQ = JavaBackend.matrixArray3(jsens.dQ);
            s.dU = JavaBackend.matrixArray3(jsens.dU);
            s.dR = JavaBackend.matrixArray3(jsens.dR);
            % The JAR keeps the parameter descriptors as three parallel int arrays
            % with type 0 = L / 1 = Z and station -1 for Z; pfqn_sens.m returns
            % one 1 x P struct array with .type 'L'/'Z', .station (0 for Z) and
            % .class. Convert, so that a caller reading sens{e}.params(p) does not
            % have to know which backend ran.
            jType = double(jsens.paramType(:))';
            jStation = double(jsens.paramStation(:))';
            jClass = double(jsens.paramClass(:))';
            P = numel(jType);
            params = struct('type', cell(1, P), 'station', cell(1, P), 'class', cell(1, P));
            for p = 1:P
                if jType(p) == 0
                    params(p).type = 'L';
                    params(p).station = jStation(p) + 1;   % 0-based station -> 1-based
                else
                    params(p).type = 'Z';
                    params(p).station = 0;
                end
                params(p).class = jClass(p) + 1;           % 0-based class -> 1-based
            end
            s.params = params;
            if ~isempty(jsens.QVar)
                s.QVar = JLINE.from_jline_matrix(jsens.QVar);
            end
            if ~isempty(jsens.QTotVar)
                s.QTotVar = JLINE.from_jline_matrix(jsens.QTotVar);
            end
            s.QCovAsym = double(jsens.QCovAsym);
            if ~isempty(jsens.QCov)
                % QCov[i][r] is an M x R matrix of Cov[n(i,r),n(j,s)]; pfqn_sens.m
                % returns the same content as one M x R x M x R array, so index it
                % that way here.
                M = numel(jsens.QCov);
                firstRow = jsens.QCov(1);
                Rn = size(JLINE.from_jline_matrix(firstRow(1)), 2);
                s.QCov = zeros(M, Rn, M, Rn);
                for i = 1:M
                    row = jsens.QCov(i);
                    for r = 1:Rn
                        s.QCov(i, r, :, :) = JLINE.from_jline_matrix(row(r));
                    end
                end
            end
        end

        function A = matrixArray3(jarr)
            % Matrix[] of P entries, each M x R -> M x R x P array, matching the
            % shape pfqn_sens returns in MATLAB (dQ(ist,c,p)).
            P = numel(jarr);
            if P == 0
                A = [];
                return
            end
            first = JLINE.from_jline_matrix(jarr(1));
            A = zeros(size(first, 1), size(first, 2), P);
            A(:, :, 1) = first;
            for p = 2:P
                A(:, :, p) = JLINE.from_jline_matrix(jarr(p));
            end
        end

        function ctor = jlineConstructor(name)
            % JLINE factory for a MATLAB solver name; two JAR classes differ.
            switch name
                case {'SolverAUTO','SolverAuto'}
                    ctor = 'SolverAuto';
                case {'SolverFLD','SolverFluid'}
                    ctor = 'SolverFluid';
                otherwise
                    ctor = name;
            end
            if ~any(strcmp(methods('JLINE'), ctor))
                line_error('LINE:unsupported:Backend', mfilename, sprintf('lang=''java'' has no JLINE.%s for %s.', ctor, name));
            end
        end

        function copied = copyCacheResults(model, jmodel, mode)
            % Copy cache results from the JAR nodes; true when any were copied.
            copied = false;
            if strcmp(mode, 'none')
                return
            end
            % A JNetwork has no MATLAB node list: its nodes ARE the JAR nodes
            % that already hold these results, so there is nothing to copy back.
            % Reading model.nodes on it threw for every lang='java' solve.
            if isa(model, 'JNetwork')
                return
            end
            for ind = 1:numel(model.nodes)
                if ~isa(model.nodes{ind}, 'Cache')
                    continue
                end
                copied = true;
                node = model.nodes{ind};
                jnode = jmodel.getNodeByIndex(ind-1);
                switch mode
                    case 'full'
                        node.setResultHitProb(JLINE.from_jline_matrix(jnode.getHitRatio()));
                        node.setResultMissProb(JLINE.from_jline_matrix(jnode.getMissRatio()));
                        JavaBackend.copyCacheExtras(node, jnode);
                    case {'hitclass', 'hitclass+extras'}
                        hitRatioVec = JLINE.from_jline_matrix(jnode.getHitRatio());
                        missRatioVec = JLINE.from_jline_matrix(jnode.getMissRatio());
                        hitClass = node.getHitClass;
                        nk = length(hitClass);
                        hitprob = zeros(1, nk);
                        missprob = zeros(1, nk);
                        for k = 1:nk
                            if hitClass(k) > 0 && k <= length(hitRatioVec)
                                hitprob(k) = hitRatioVec(k);
                                missprob(k) = missRatioVec(k);
                            end
                        end
                        node.setResultHitProb(hitprob);
                        node.setResultMissProb(missprob);
                        if strcmp(mode, 'hitclass+extras')
                            JavaBackend.copyCacheExtras(node, jnode);
                        end
                    otherwise
                        line_error('LINE:input:Argument', mfilename, sprintf('Unknown Cache mode ''%s''.', mode));
                end
            end
        end

        function copyCacheExtras(node, jnode)
            % Retrieval-cache extras (delayed-hit ratio, per-list hit ratio and
            % expected latency) so getAvgCacheTable matches the native path.
            % Empty for plain caches.
            node.setResultDelayedHitProb(JLINE.from_jline_matrix(jnode.getDelayedHitRatio()));
            node.setResultHitProbList(JLINE.from_jline_matrix(jnode.getHitRatioByList()));
            node.setResultItemProb(JLINE.from_jline_matrix(jnode.getItemProb()));
            node.setResultResidT(JLINE.from_jline_matrix(jnode.getResidT()));
        end

        function CI = readConfInt(jres, M, R)
            % M-by-R half-widths from the JAR result; [] where it has none.
            isValidMatrix = @(x) ~isempty(x) && isa(x, 'jline.util.matrix.Matrix');
            names = {'Q','U','R','T','A','W'};
            CI = struct();
            for i = 1:numel(names)
                x = jres.([names{i} 'NCI']);
                if isValidMatrix(x)
                    CI.(names{i}) = reshape(JLINE.from_jline_matrix(x)', R, M)';
                else
                    CI.(names{i}) = [];
                end
            end
        end
    end
end
