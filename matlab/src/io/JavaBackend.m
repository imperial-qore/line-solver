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

        function varargout = jmtSampleAggr(~, solver, varargin)
            % THE TRAJECTORY, NOT THE PROBABILITY. getProbAggr IS served (see
            % jmtGetProbAggr). What has no twin is sampleAggr's RETURN VALUE, a
            % MATLAB struct whose .state is one cell per class and whose .event
            % carries Event objects; jline's SampleResult keeps the state as one
            % matrix and reports no events at all ("Event processing is
            % unavailable from JMT output"), so a marshalled struct would be
            % missing the field callers index and silently shaped like the real
            % thing.
            JLINE.javaUnsupported(solver.name, 'sampleAggr (event trace)', ...
                ['jline SampleResult carries no per-event data and shapes the state as one matrix ' ...
                'rather than one cell per class; getProbAggr IS served over the bridge']);
        end

        function varargout = jmtSampleSysAggr(~, solver, varargin)
            % SAME AS jmtSampleAggr: getProbSysAggr IS served, the raw trajectory
            % is not. jline's SampleResult holds the whole system state in one
            % station-major matrix and carries no event column, while
            % sampleSysAggr returns one cell per station plus an event list.
            JLINE.javaUnsupported(solver.name, 'sampleSysAggr (event trace)', ...
                ['jline SampleResult carries no per-event data and shapes the system state as one ' ...
                'station-major matrix rather than one cell per station; getProbSysAggr IS served ' ...
                'over the bridge']);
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
