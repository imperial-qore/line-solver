classdef Result
    % Native solves and their results back into MATLAB (averages, transient,
    % state probabilities, LN and ENV ensembles). Part of the PYLINE facade.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)

        function [QNt, UNt, TNt] = tranAvg(solverName, model, options)
            % [QNT, UNT, TNT] = TRANAVG(SOLVERNAME, MODEL, OPTIONS)
            % The transient means from the native getTranAvg(), in the contract
            % of self.result.Tran.Avg: (nstations x nclasses) cells whose entries
            % are [value, t] two-column matrices.
            %
            % THAT IS THE RESULT TABLE, NOT THE GETTER'S ANSWER, exactly as in
            % CPPLINE.tranAvg: getTranAvg returns a metricVal struct per cell and
            % builds it in @NetworkSolver/getTranAvg from these tables, so the
            % callers store what comes back and delegate there. One wrapping
            % implementation, not a native one and a bridge one that can differ
            % on the disabled case.
            %
            % A DISABLED PAIR STAYS EMPTY. The native getter returns None for a
            % (station, class) it has no series for, and filling it with zeros
            % here would report an idle station where there is no measurement.
            PYLINE.assertPythonReady();
            L = py.importlib.import_module('line_solver');
            pynet = PYLINE.line_to_pyline(model);
            pysolver = PYLINE.Solver(solverName, pynet, options, L);
            res = cell(pysolver.getTranAvg());
            QNt = PYLINE.tranGrid(res{1});
            UNt = PYLINE.tranGrid(res{2});
            TNt = PYLINE.tranGrid(res{3});
        end

        function G = tranGrid(pygrid)
            % G = TRANGRID(PYGRID)
            % One [M][K] nested list of native TranResult(t, metric) objects as
            % an (M x K) cell of [value, t] matrices.
            rows = cell(py.list(pygrid));
            G = cell(numel(rows), 0);
            for i = 1:numel(rows)
                cols = cell(py.list(rows{i}));
                if i == 1
                    G = cell(numel(rows), numel(cols));
                end
                for r = 1:numel(cols)
                    cell_ir = cols{r};
                    if isa(cell_ir, 'py.NoneType')
                        continue
                    end
                    t = PYLINE.pySeries(cell_ir.t);
                    v = PYLINE.pySeries(cell_ir.metric);
                    n = min(numel(t), numel(v));
                    G{i, r} = [v(1:n).', t(1:n).'];
                end
            end
        end

        function [QN, UN, RN, TN, AN, WN, runtime, method, timedOut, CI] = getAvg(solverName, model, options)
            % GETAVG  Build the native model+solver, run getAvg(), marshal back.
            % METHOD is the method the native solver reports in its result
            % (a dict for SolverMVA, an object elsewhere), empty if none.
            % CI is the struct of M-by-R half-widths (fields Q,U,R,T,A,W) the
            % native simulator formed under options.confint, [] when confint is
            % off or the solver formed none; see PYLINE.readConfInt.
            % Guarded import: line_to_pyline below calls assertPythonReady, but
            % this line runs FIRST, so an unconfigured pyenv escaped as a raw
            % MATLAB:Python:PyException instead of the classified message. That
            % is not cosmetic -- the parity harness reads the message to tell a
            % missing environment (a named SKIP) from a wrong answer (a FAIL),
            % so every [M2P] row on a host without the native package was scored
            % as a failure of the solver under test.
            PYLINE.assertPythonReady();
            L = py.importlib.import_module('line_solver');
            Tstart = tic;
            pynet = PYLINE.line_to_pyline(model);
            pysolver = PYLINE.Solver(solverName, pynet, options, L);
            res = cell(pysolver.getAvg());
            % Native getAvg() returns (Q,U,R,T,A,W) as (M x R) numpy arrays.
            QN = PYLINE.from_pyline_matrix(res{1});
            UN = PYLINE.from_pyline_matrix(res{2});
            RN = PYLINE.from_pyline_matrix(res{3});
            TN = PYLINE.from_pyline_matrix(res{4});
            AN = PYLINE.from_pyline_matrix(res{5});
            WN = PYLINE.from_pyline_matrix(res{6});
            PYLINE.restoreCacheResults(model, pynet);
            % THE TWO CODEBASES DISAGREE ON WHAT THE 5th OUTPUT IS. MATLAB's AN
            % is the OFFERED arrival rate; native python's getAvg returns the
            % CARRIED rate and sets A = T outright (solvers/base.py getAvg),
            % recomputing the offered rate only when it builds the table. Passed
            % through unchanged, every station here would report ArvR = Tput --
            % on a closed 2-station cycle that swaps the two stations' arrival
            % rates, which is wrong in MATLAB's contract even though python's own
            % table is right. Translate on MATLAB's side, with MATLAB's own
            % routing-based derivation, so lang='python' answers the question
            % lang='matlab' was asked.
            % TN stands in for the throughput handles: sn_get_arvr_from_tput
            % only tests them for emptiness before deriving AN from the routing
            % matrix, and this path holds the throughputs themselves, not the
            % solver's handle objects.
            %
            % A SIMULATOR IS THE EXCEPTION: JMT MEASURES the arrival rate. Its
            % JSIM document declares an 'Arrival Rate' measure per station-class
            % and both codebases parse it (MATLAB getResults.m, native
            % _parse_jsim_results), so lang='matlab' reports the SIMULATED rate
            % while the routing derivation above reports a flow-balance estimate
            % of it. The two agree only up to simulation noise, which broke the
            % cross-codebase JMT invariant at fixed seed and sample count (1e-4
            % to 1e-3 on closed and open multiclass models, against 1e-13 on
            % every other metric). Native getAvg() drops the measure by setting
            % A = T like every other solver, so read it off the solver instead.
            % NaN means "JMT reported no such measure", which MATLAB's own
            % zero-initialized result store reports as 0.
            if strcmp(solverName, 'SolverJMT')
                AJMT = PYLINE.from_pyline_matrix(pysolver.getAvgArvR());
                if ~isempty(AJMT)
                    AJMT(isnan(AJMT)) = 0;
                    AN = AJMT;
                end
                % A FINITE-CAPACITY REGION IS NOT A STATION, so getAvg() does not
                % return it: its rows live past the last station, which is where
                % getAvgNode reads them from to fill the FCR pseudo-node. Without
                % them getAvgNodeTable finds every FCR metric zero and filters the
                % node out (fcr_mm1waitq[M2P], 'row FCR1 missing'). getAvgFcr
                % stacks Q,U,R,W,A,T, each (nregions x nclasses).
                FCR = PYLINE.from_pyline_matrix(pysolver.getAvgFcr());
                snm = model.getStruct();
                F = 0;
                if isfield(snm, 'nregions') && ~isempty(snm.nregions)
                    F = double(snm.nregions);
                end
                if F > 0 && size(FCR, 1) == 6 * F
                    QN = [QN; FCR(1:F, :)];
                    UN = [UN; FCR(F+1:2*F, :)];
                    RN = [RN; FCR(2*F+1:3*F, :)];
                    WN = [WN; FCR(3*F+1:4*F, :)];
                    AN = [AN; FCR(4*F+1:5*F, :)];
                    TN = [TN; FCR(5*F+1:6*F, :)];
                end
            elseif ~isempty(TN)
                AN = sn_get_arvr_from_tput(model.getStruct(), TN, TN);
            end
            runtime = toc(Tstart);
            method = '';
            pyres = py.builtins.getattr(pysolver, 'result', py.None);
            if isa(pyres, 'py.dict')
                pym = pyres.get('method');
            else
                pym = py.builtins.getattr(pyres, 'method', py.None);
            end
            if isa(pym, 'py.str')
                method = char(pym);
            end
            % TIMEDOUT: the native solver stopped on its options.timeout and
            % returned the interim solution (NetworkSolver.timed_out).
            timedOut = logical(py.builtins.bool(py.builtins.getattr(pysolver, 'timed_out', false)));
            CI = [];
            if isfield(options, 'confint') && ~isempty(options.confint) ...
                    && Solver.parseConfInt(options.confint)
                CI = PYLINE.readConfInt(pyres, strcmp(solverName, 'SolverJMT'));
            end
        end

        function CI = readConfInt(pyres, noMeasureIsZero)
            % CI = READCONFINT(PYRES, NOMEASUREISZERO) the half-widths the native
            % result carries as QNCI, UNCI, RNCI, TNCI, ANCI, WNCI (SolverSSA's
            % batch means, SolverJMT's interval bounds), in the struct
            % LineBackend.store hands to setAvgResultsCI, so getAvgTable prints
            % them as it does for a lang='matlab' solve. A metric the result does
            % not carry is [] (native JMT forms no WNCI, and MATLAB's JMT never
            % fills its WCI either). NOMEASUREISZERO maps NaN to 0 for JMT, whose
            % NaN means "no such measure in the JSIM document" and whose MATLAB
            % getResults leaves that entry at its zero initialization, as getAvg
            % does for JMT's arrival rates above. CI is [] when the result carries
            % no interval at all (a solver that forms none).
            CI = [];
            if isa(pyres, 'py.NoneType') || isa(pyres, 'py.dict')
                return
            end
            names = {'Q','U','R','T','A','W'};
            ci = struct();
            found = false;
            for i = 1:numel(names)
                x = py.builtins.getattr(pyres, [names{i} 'NCI'], py.None);
                if isa(x, 'py.NoneType')
                    ci.(names{i}) = [];
                else
                    X = PYLINE.from_pyline_matrix(x);
                    if noMeasureIsZero
                        X(isnan(X)) = 0;
                    end
                    ci.(names{i}) = X;
                    found = true;
                end
            end
            if found
                CI = ci;
            end
        end

        function p = stateProb(solverName, model, options, kind, node)
            % P = STATEPROB(SOLVERNAME, MODEL, OPTIONS, KIND, NODE)
            % One of the four state-probability getters, answered natively.
            % KIND is 'prob', 'probAggr', 'probSys' or 'probSysAggr'; NODE is
            % read by the first two and ignored by the other two.
            %
            % THE STATE CROSSES WITH THE MODEL, NOT WITH THE CALL. getNetwork
            % above sends every station's per-class marginal through
            % initFromMarginal, and that is exactly what these getters match
            % against, so nothing extra has to be marshalled here. A state named
            % in the CALL is a different question and the callers keep it native.
            %
            % Not a sample-path getter: those four also return the event trace
            % and are answered by SAMPLEPATH below. These four read only the
            % state and the time it held, which the native engine measures
            % directly.
            PYLINE.assertPythonReady();
            L = py.importlib.import_module('line_solver');
            pynet = PYLINE.line_to_pyline(model);
            pysolver = PYLINE.Solver(solverName, pynet, options, L);
            switch kind
                case {'prob', 'probAggr'}
                    sn = model.getStruct();
                    if isnumeric(node)
                        ind = node;
                    else
                        ind = node.index;
                    end
                    % The native getters take a 0-based STATION index; a node
                    % index would name a different station wherever a non-station
                    % node comes first.
                    ist = double(sn.nodeToStation(ind));
                    if strcmp(kind, 'prob')
                        p = double(pysolver.getProb(int32(ist - 1)));
                    else
                        p = double(pysolver.getProbAggr(int32(ist - 1)));
                    end
                case 'probSys'
                    p = double(pysolver.getProbSys());
                case 'probSysAggr'
                    p = double(pysolver.getProbSysAggr());
                otherwise
                    line_error('LINE:input:Argument', 'PYLINE', sprintf( ...
                        'unknown state probability kind ''%s''', kind));
            end
        end

        function S = samplePath(solverName, model, options, kind, node, numEvents)
            % S = SAMPLEPATH(SOLVERNAME, MODEL, OPTIONS, KIND, NODE, NUMEVENTS)
            % One of the four SolverSSA sample-path getters, answered natively.
            % KIND is 'sample', 'sampleAggr', 'sampleSys' or 'sampleSysAggr';
            % NODE is read by the first two and ignored by the other two.
            %
            % S is the sample* contract (_kb/07): handle, t, state (the node's
            % block, or a cell of one block per stateful node), event and
            % isaggregate. The native engine names each event by its EventType
            % NAME, which is mapped back by name, and its node and class
            % indices are already 1-based. The native job id -1 and phase 0
            % ("not applicable") are MATLAB's NaN.
            PYLINE.assertPythonReady();
            L = py.importlib.import_module('line_solver');
            pynet = PYLINE.line_to_pyline(model);
            pysolver = PYLINE.Solver(solverName, pynet, options, L);
            n = int32(round(numEvents));
            switch kind
                case {'sample', 'sampleAggr'}
                    if isnumeric(node)
                        ind = node;
                    else
                        ind = node.index;
                    end
                    % an int is read natively as the 1-based NODE index
                    if strcmp(kind, 'sample')
                        p = pysolver.sample(int32(ind), n);
                    else
                        p = pysolver.sampleAggr(int32(ind), n);
                    end
                    S = struct();
                    S.handle = node;
                    S.t = double(py.numpy.ravel(p.t));
                    S.state = double(py.numpy.atleast_2d(p.state));
                case {'sampleSys', 'sampleSysAggr'}
                    if strcmp(kind, 'sampleSys')
                        p = pysolver.sampleSys(n);
                    else
                        p = pysolver.sampleSysAggr(n);
                    end
                    S = struct();
                    S.handle = model.getStatefulNodes';
                    S.t = double(py.numpy.ravel(p.t));
                    blocks = cell(p.state);
                    if numel(blocks) ~= numel(S.handle)
                        line_error('LINE:external:Python', 'PYLINE', sprintf( ...
                            ['the native sample path has %d stateful blocks, the model %d ' ...
                            'stateful nodes'], numel(blocks), numel(S.handle)));
                    end
                    S.state = cellfun(@(b) double(py.numpy.atleast_2d(b)), blocks, ...
                        'UniformOutput', false);
                otherwise
                    line_error('LINE:input:Argument', 'PYLINE', sprintf( ...
                        'unknown sample path kind ''%s''', kind));
            end
            S.t = S.t(:);
            pyev = cell(p.event);
            S.event = cell(1, numel(pyev));
            for e = 1:numel(pyev)
                pe = pyev{e};
                ev = Event(EventType.(char(pe.event)), double(pe.node), double(pe.class_idx));
                ev.t = double(pe.t);
                job = double(pe.job);
                if job < 0
                    job = NaN;
                end
                ev.job = job;
                ph = double(pe.phase);
                if ph <= 0
                    ph = NaN;
                end
                ev.phase = ph;
                S.event{e} = ev;
            end
            S.isaggregate = logical(p.isaggregate);
        end

        function restoreCacheResults(model, pynet)
            % RESTORECACHERESULTS  Copy each Cache node's solved hit/miss split
            % back from the native model onto the LINE node.
            %
            % A cache's hit and miss probabilities are a SOLVER RESULT, not model
            % state: the analyzer computes them and writes them onto the node,
            % and getAvgNode then rebuilds the hit-class and miss-class node
            % throughputs from them (sn_get_node_tput_from_tput). Solving in the
            % native engine leaves the LINE node's copy empty, so that
            % reconstruction silently falls back to the nodevisits split, which
            % is the 0.5/0.5 guess link() laid down before any cache was
            % analysed: on cache_replc_fifo (5 items, capacity 2) the hit and
            % miss throughputs came back 0.5/0.5 instead of 0.4/0.6. getHitRatio
            % on the LINE node returned nothing for the same reason.
            %
            % The struct is then refreshed HARD, because the visits that carry
            % the hit and miss classes are derived from the split: without it a
            % Router downstream of the cache still saw the 0.5/0.5 routing
            % (cache_replc_routing Router ArvR 1/1 instead of 0.8/1.2, and the
            % residence times scaled by the same ratio). Every MATLAB solver
            % that writes a hit probability does the same, see
            % SolverNC/runAnalyzer.m (refreshChains / refreshStruct(true)).
            if ~isa(model, 'Network')
                return
            end
            nodes = model.getNodes;
            restored = false;
            pysn = pynet.getStruct();
            pynodes = cell(py.list(pynet.getNodes()));
            byName = configureDictionary('string', 'cell');
            for k = 1:numel(pynodes)
                byName{char(pynodes{k}.getName())} = pynodes{k};
            end
            for ind = 1:numel(nodes)
                if ~isa(nodes{ind}, 'Cache')
                    continue
                end
                key = nodes{ind}.getName;
                if ~isKey(byName, key)
                    continue
                end
                pynode = byName{key};
                % THE SPLIT IS READ FROM THE STRUCT FIRST. Every native solver
                % writes sn.nodeparam[i].actualhitprob, but only some also write
                % it onto the node object (SolverSSA writes the node in its table
                % builder, not in runAnalyzer, so after a plain getAvg the node
                % is still empty while the struct already holds the simulated
                % 0.394). NaN entries are kept: they mean "this class does not
                % read the cache", and sn_get_node_tput_from_tput tests for them.
                [hit, miss, dhit, residt] = PYLINE.cacheSplitFromStruct(pysn, ind - 1);
                if isempty(hit)
                    hit = PYLINE.from_pyline_matrix(pynode.getHitRatio());
                    miss = PYLINE.from_pyline_matrix(pynode.getMissRatio());
                end
                % THE DELAYED-HIT SHARE AND THE RETRIEVAL LATENCY COME FROM THE
                % STRUCT FOR THE SAME REASON as the hit/miss split, and reading
                % them from the node alone silently dropped both: the native SSA
                % writes actualdelayedhitprob/actualresidt on sn.nodeparam and
                % never on the node, so getAvgCacheTable computed its then ArvR
                % = arvr*(missprob+delayedprob) (ArvR is the total read rate since
                % 2026-10-17) with delayedprob = 0 and reported retrieval_simple
                % SSA ArvR 0.47165 (the bare miss share) where the same engine
                % run natively reported 0.56387.
                if isempty(dhit)
                    dhit = PYLINE.from_pyline_matrix(pynode.get_delayed_hit_ratio());
                end
                if isempty(residt)
                    residt = PYLINE.from_pyline_matrix(pynode.get_residt());
                end
                % ABSENT MUST CLEAR, NOT KEEP. Every one of the six results is
                % written on every solve, empty included, exactly as the
                % lang='java' path does (SolverMVA/runAnalyzer.m:68-75). Writing
                % only the non-empty ones leaves the PREVIOUS solver's value on
                % the node, and an example that runs LDES then MVA then reports
                % one table built from both: on retrieval_simple the MVA row
                % carried its own hit/miss beside LDES's delayed-hit 0.091368 and
                % LDES's latency 0.49958, so the three probabilities summed to
                % 1.09 and the then ArvR = arvr*(missprob+delayedprob) matched no solver.
                if isempty(hit)
                    hit = [];
                    miss = [];
                elseif isempty(miss)
                    miss = 1 - hit;
                end
                nodes{ind}.setResultHitProb(hit(:)');
                nodes{ind}.setResultMissProb(miss(:)');
                nodes{ind}.setResultDelayedHitProb(PYLINE.asRow(dhit));
                nodes{ind}.setResultHitProbList( ...
                    PYLINE.from_pyline_matrix(pynode.get_hit_ratio_by_list()));
                nodes{ind}.setResultItemProb( ...
                    PYLINE.from_pyline_matrix(pynode.get_item_prob()));
                nodes{ind}.setResultResidT(PYLINE.asRow(residt));
                restored = restored || ~isempty(hit);
            end
            if restored
                model.refreshStruct(true);
            end
        end

        function [hit, miss, dhit, residt] = cacheSplitFromStruct(pysn, nodeIndex0)
            % CACHESPLITFROMSTRUCT  sn.nodeparam[i].actualhitprob /
            % actualmissprob / actualdelayedhitprob / actualresidt of the native
            % struct, each [] when this solver wrote it nowhere.
            [hit, miss, dhit, residt] = deal([]);
            entry = py.dict(pysn.nodeparam).get(py.int(nodeIndex0));
            if isa(entry, 'py.NoneType')
                return
            end
            hit = PYLINE.from_pyline_matrix(py.getattr(entry, 'actualhitprob', py.None));
            miss = PYLINE.from_pyline_matrix(py.getattr(entry, 'actualmissprob', py.None));
            dhit = PYLINE.from_pyline_matrix(py.getattr(entry, 'actualdelayedhitprob', py.None));
            residt = PYLINE.from_pyline_matrix(py.getattr(entry, 'actualresidt', py.None));
        end

        function [QN, UN, RN, TN, AN, WN, runtime] = getEnsembleAvg(model, options, elemNames, layerSolverName)
            % GETENSEMBLEAVG  Build the native LQN + SolverLN, run
            % get_ensemble_avg(), marshal the per-element metric vectors back.
            % Native get_ensemble_avg() returns (Q,U,R,T,A,W) as column vectors
            % positionally aligned with the NATIVE LQN element index, and the
            % native struct keeps a leading index-0 placeholder (empty name).
            %
            % THE TWO ELEMENT ORDERS ARE NOT THE SAME ORDER. MATLAB indexes the
            % activities in CREATION order, while the .lqnx interchange this
            % bridge goes through writes them grouped per task, so parseXML
            % rebuilds them in DOCUMENT order. On lcq_threehosts, which creates
            % A2 before A1, MATLAB's names run [... A2 A1 Ac Ac_hit Ac_miss] and
            % the native ones [... A1 Ac Ac_hit Ac_miss A2]: a positional copy
            % rotated the whole activity block by one and reported Ac_hit's
            % answer under Ac. Marshal by NAME, so the two orders never have to
            % agree. elemNames is self.lqn.names; a numeric argument is still
            % accepted and means "positional, nElem elements".
            PYLINE.assertPythonReady();
            L = py.importlib.import_module('line_solver');
            Tstart = tic;
            if nargin < 4
                layerSolverName = '';
            end
            pynet = PYLINE.from_line_layered_network(model);
            pysolver = PYLINE.SolverLN(pynet, options, L, layerSolverName);
            res = cell(pysolver.get_ensemble_avg());
            if isnumeric(elemNames)
                pyNames = {};
                mlNames = {};
                nElem = elemNames;
            else
                pyNames = PYLINE.pyNameList(pynet.getStruct().names);
                mlNames = cellstr(elemNames(:));
                nElem = numel(mlNames);
            end
            out = cell(1, 6);
            for k = 1:6
                out{k} = PYLINE.alignLNVector(PYLINE.from_pyline_matrix(res{k}), ...
                    nElem, pyNames, mlNames);
            end
            [QN, UN, RN, TN, AN, WN] = deal(out{:});
            runtime = toc(Tstart);
        end

        function [QNt, UNt, TNt] = getLNTranAvg(model, options, layerSolverName)
            % [QNT, UNT, TNT] = GETLNTRANAVG(MODEL, OPTIONS, LAYERSOLVERNAME)
            % The layered transient from the native SolverLN.getTranAvg, in the
            % answer form of MATLAB SolverLN.getTranAvg: a block-diagonal
            % (M x K) cell over the layer networks, where layer e owns a
            % disjoint block of rows (its stations) and columns (its classes).
            % An in-block cell is the metricVal struct (handle, t, metric,
            % isaggregate) @NetworkSolver/getTranAvg builds, or NaN where the
            % layer has no series; an off-block cell is [], as the MATLAB
            % block concatenation leaves it. options.timespan and
            % options.config.ln_transient (and its _iter_max/_tol/_channels)
            % cross through parseSolverOptions.
            %
            % THE BLOCKS ARE PLACED BY NAME, NOT BY POSITION. The model crosses
            % as .lqnx, which lists tasks grouped per processor, so the native
            % layers are built in DOCUMENT order while MATLAB's follow creation
            % order (the same trap getEnsembleAvg marshals around). Each native
            % layer is matched to the MATLAB layer of the same name, and its
            % stations and classes to theirs, so a reordering moves a block
            % rather than reporting one layer's series under another's handle.
            % The handles are the MATLAB layer networks' own station and class
            % objects, which is what callers of the MATLAB answer index into.
            PYLINE.assertPythonReady();
            L = py.importlib.import_module('line_solver');
            if nargin < 3
                layerSolverName = '';
            end
            pynet = PYLINE.from_line_layered_network(model);
            pysolver = PYLINE.SolverLN(pynet, options, L, layerSolverName);
            res = cell(pysolver.getTranAvg());
            pyGrids = {cell(py.list(res{1})), cell(py.list(res{2})), cell(py.list(res{3}))};

            % Native layer blocks: name, offsets, station and class names.
            pyEns = cell(py.list(pysolver.ensemble));
            nPy = numel(pyEns);
            pyLayerNames = cell(1, nPy);
            pyStat = cell(1, nPy); pyCls = cell(1, nPy);
            pyRoff = zeros(1, nPy); pyCoff = zeros(1, nPy);
            r0 = 0; c0 = 0;
            for p = 1:nPy
                pyLayerNames{p} = char(pyEns{p}.get_name());
                st = cell(py.list(pyEns{p}.get_stations()));
                cl = cell(py.list(pyEns{p}.get_classes()));
                pyStat{p} = cellfun(@(x) char(x.get_name()), st, 'UniformOutput', false);
                pyCls{p} = cellfun(@(x) char(x.get_name()), cl, 'UniformOutput', false);
                pyRoff(p) = r0; pyCoff(p) = c0;
                r0 = r0 + numel(st); c0 = c0 + numel(cl);
            end
            if numel(pyGrids{1}) ~= r0
                line_error('LINE:external:Python', 'PYLINE', sprintf(['PYLINE (lang=python) LQN transient has %d rows, ' ...
                    'but the native layers carry %d stations.'], numel(pyGrids{1}), r0));
            end

            % MATLAB layer networks, built structurally (no solve) when the
            % model has none yet: under lang='python' the SolverLN constructor
            % builds no layers. The struct form pins lang='matlab', so an
            % ambient LINEDefaultLang cannot route this construction back here.
            if isempty(model.ensemble)
                lnopt = SolverLN.defaultOptions;
                lnopt.lang = 'matlab';
                lnopt.verbose = VerboseLevel.SILENT;
                SolverLN(model, lnopt); %#ok<NASGU> constructing builds model.ensemble
            end
            ens = model.ensemble;
            [Roff, Coff, Msz, Ksz] = model.layerBlocks;
            M = sum(Msz); K = sum(Ksz);
            if numel(ens) ~= nPy
                line_error('LINE:external:Python', 'PYLINE', sprintf(['PYLINE (lang=python) native SolverLN built %d layers, ' ...
                    'MATLAB builds %d.'], nPy, numel(ens)));
            end
            out = {cell(M, K), cell(M, K), cell(M, K)};
            mlLayerNames = cellfun(@(n) n.getName(), ens, 'UniformOutput', false);
            layerMap = PYLINE.lnNameMap(mlLayerNames, pyLayerNames, 'layer', 'the LQN');
            for e = 1:numel(ens)
                p = layerMap(e);
                lname = mlLayerNames{e};
                statMap = PYLINE.lnNameMap(cellfun(@(x) x.name, ens{e}.stations, 'UniformOutput', false), ...
                    pyStat{p}, 'station', lname);
                clsMap = PYLINE.lnNameMap(cellfun(@(x) x.name, ens{e}.classes, 'UniformOutput', false), ...
                    pyCls{p}, 'class', lname);
                for i = 1:Msz(e)
                    ist = statMap(i);
                    for r = 1:Ksz(e)
                        pr = clsMap(r);
                        for k = 1:3
                            row = cell(py.list(pyGrids{k}{pyRoff(p) + ist}));
                            val = row{pyCoff(p) + pr};
                            if isa(val, 'py.NoneType')
                                out{k}{Roff(e) + i, Coff(e) + r} = NaN;
                                continue
                            end
                            t = PYLINE.pySeries(val.t);
                            v = PYLINE.pySeries(val.metric);
                            n = min(numel(t), numel(v));
                            metricVal = struct();
                            metricVal.handle = {ens{e}.stations{i}, ens{e}.classes{r}};
                            metricVal.t = t(1:n).';
                            metricVal.metric = v(1:n).';
                            metricVal.isaggregate = true;
                            out{k}{Roff(e) + i, Coff(e) + r} = metricVal;
                        end
                    end
                end
            end
            [QNt, UNt, TNt] = deal(out{:});
        end

        function map = lnNameMap(mlNames, pyNames, what, where)
            % MAP = LNNAMEMAP(MLNAMES, PYNAMES, WHAT, WHERE)
            % Position in PYNAMES of each MATLAB layer, station or class name.
            % MATLAB tags the layer networks' names with the element kind
            % ('P:P1' for a processor layer or station, 'T:T2' a task, 'R:T1'
            % a reference-task class) and the native ones carry the bare
            % element name ('P1'), so a name with no exact native match is
            % matched with that tag removed. A processor and a task may share
            % a bare name, so a bare name matching several native entries is
            % resolved by occurrence: the k-th MATLAB entry with that bare name
            % takes the k-th native one, both sides listing processors first.
            bare = regexprep(mlNames, '^[A-Za-z]+:', '');
            map = zeros(1, numel(mlNames));
            for j = 1:numel(mlNames)
                hit = find(strcmp(pyNames, mlNames{j}));
                if numel(hit) ~= 1
                    hit = find(strcmp(pyNames, bare{j}));
                    occ = nnz(strcmp(bare(1:j), bare{j}));
                    if numel(hit) >= occ && occ >= 1 && numel(hit) == nnz(strcmp(bare, bare{j}))
                        hit = hit(occ);
                    else
                        line_error('LINE:external:Python', 'PYLINE', sprintf(['PYLINE (lang=python) MATLAB %s ''%s'' of %s ' ...
                            'has no unique native counterpart (native names: %s).'], what, mlNames{j}, where, ...
                            strjoin(pyNames, ', ')));
                    end
                end
                map(j) = hit;
            end
        end

        function [SensTable, sens] = getLNSensitivityTable(model, options, varargin)
            % GETLNSENSITIVITYTABLE  Build the native LQN + SolverLN and marshal
            % get_sensitivity_table() back into the MATLAB layer-wise table.
            % The native call runs the fixed-point loop itself when the layers
            % have not been solved, so the layer derivatives are taken at the
            % converged parameterization (see solver_ln.py getSensitivityTable).
            %
            % The name-value options are those of
            % @NetworkSolver/getSensitivityTable ('method', 'step', 'scheme');
            % an empty step forwards as None, which selects the native default.
            PYLINE.assertPythonReady();
            L = py.importlib.import_module('line_solver');
            pynet = PYLINE.from_line_layered_network(model);
            pysolver = PYLINE.SolverLN(pynet, options, L);

            method = 'auto'; step = []; scheme = 'forward';
            for a = 1:2:numel(varargin)
                switch lower(varargin{a})
                    case 'method', method = lower(varargin{a+1});
                    case 'step',   step = varargin{a+1};
                    case 'scheme', scheme = lower(varargin{a+1});
                    otherwise
                        line_error('LINE:input:Option', 'PYLINE', sprintf('Unknown option ''%s''.', varargin{a}));
                end
            end
            if isempty(step)
                pystep = py.None;
            else
                pystep = step;
            end
            T = pysolver.getSensitivityTable(pyargs('method', method, ...
                'step', pystep, 'scheme', scheme));

            Layer    = PYLINE.pyStringColumn(T, 'Layer');
            Station  = PYLINE.pyStringColumn(T, 'Station');
            JobClass = PYLINE.pyStringColumn(T, 'JobClass');
            dTput  = PYLINE.pyNumericColumn(T, 'dTput_dRate');
            dRespT = PYLINE.pyNumericColumn(T, 'dRespT_dRate');
            dQLen  = PYLINE.pyNumericColumn(T, 'dQLen_dRate');
            dUtil  = PYLINE.pyNumericColumn(T, 'dUtil_dRate');

            SensTable = table(Layer, Station, JobClass, dTput, dRespT, dQLen, dUtil, ...
                'VariableNames', {'Layer', 'Station', 'JobClass', 'dTput_dRate', ...
                'dRespT_dRate', 'dQLen_dRate', 'dUtil_dRate'});

            attrs = T.attrs;
            summary = char(attrs.get('method'));
            pyMethods = cell(py.list(attrs.get('layer_methods')));
            methods = cell(1, numel(pyMethods));
            for e = 1:numel(pyMethods)
                if isa(pyMethods{e}, 'py.NoneType')
                    methods{e} = '';
                else
                    methods{e} = char(pyMethods{e});
                end
            end
            SensTable.Properties.UserData = struct('method', summary, ...
                'layerMethods', {methods});

            pySens = cell(py.list(attrs.get('sens')));
            sens = cell(1, numel(pySens));
            for e = 1:numel(pySens)
                sens{e} = PYLINE.pySensStruct(pySens{e});
            end
        end

        function s = pySensStruct(pyobj)
            % PYSENSSTRUCT  native pfqn_sens result -> the MATLAB pfqn_sens
            % struct returned as the second output of getSensitivityTable.
            % Empty for a layer that took the finite-difference branch, which
            % carries no analytic Jacobian.
            if isempty(pyobj) || isa(pyobj, 'py.NoneType')
                s = [];
                return
            end
            s = struct();
            fields = {'X','Q','U','R','dX','dQ','dU','dR','QCov','QVar', ...
                'QTotVar','QCovAsym'};
            for k = 1:numel(fields)
                f = fields{k};
                if ~py.hasattr(pyobj, f)
                    continue
                end
                val = py.getattr(pyobj, f);
                if isa(val, 'py.NoneType')
                    continue
                end
                s.(f) = PYLINE.from_pyline_matrix(val);
            end
            if isfield(s, 'QCovAsym')
                s.QCovAsym = double(s.QCovAsym);
            end
            % Native params is a list of dicts with 0-based station/jobclass
            % (station -1 for a think-time parameter); pfqn_sens.m returns a
            % 1 x P struct array with 1-based .station (0 for Z) and .class.
            if py.hasattr(pyobj, 'params')
                pyParams = cell(py.list(py.getattr(pyobj, 'params')));
                P = numel(pyParams);
                params = struct('type', cell(1, P), 'station', cell(1, P), ...
                    'class', cell(1, P));
                for p = 1:P
                    d = pyParams{p};
                    params(p).type = char(d.get('type'));
                    st = double(d.get('station'));
                    if st < 0
                        params(p).station = 0;
                    else
                        params(p).station = st + 1;
                    end
                    params(p).class = double(d.get('jobclass')) + 1;
                end
                s.params = params;
            end
        end

        function [QN, UN, TN, runtime] = getEnvAvg(model, options, stageSolverName, stageOptions)
            % GETENVAVG  Build a native Environment (via JSON) + SolverENV and
            % marshal the environment-weighted (Q,U,T) metrics back.
            %
            % STAGESOLVERNAME is the MATLAB class of the stage solvers the
            % caller built (SolverENV holds one instance per stage) and
            % STAGEOPTIONS is that solver's own options struct. Both must be
            % forwarded: the stage solver is what decides the cost and the
            % accuracy of the whole ensemble, and substituting one here makes
            % lang='python' answer a different question from lang='matlab'.
            % Hardcoding SolverCTMC once turned the MVA random-environment
            % image of a two-class open FCFS model (mapEnvApprox, gallery
            % mmap1_multiclass) into a truncated CTMC at the default cutoff,
            % which exhausted the host. Dropping the stage options is just as
            % destructive on the other side: a stage FLD built here without the
            % caller's timespan integrates an UNSTABLE down-stage to the default
            % horizon instead of to 1e3, and renv_node_breakdown came back with
            % QLen 475.78 against MATLAB's 0.462.
            PYLINE.assertPythonReady();
            L = py.importlib.import_module('line_solver');
            Tstart = tic;
            penv = PYLINE.from_line_via_json(model);
            if nargin < 3 || isempty(stageSolverName)
                stageSolverName = 'SolverCTMC';
            end
            if nargin < 4
                stageOptions = struct();
            end
            stageSolverName = PYLINE.canonicalSolverName(stageSolverName);
            isCTMCStage = strcmp(stageSolverName, 'SolverCTMC');
            if isfield(options, 'method') && ~isempty(options.method)
                method = char(options.method);
            elseif isCTMCStage
                method = 'statevec'; % the documented bit-identical env analyzer
            else
                method = 'default';
            end
            % A CTMC stage needs a FINITE transient horizon; when the caller
            % pinned none, the ensemble's own timespan supplies it.
            if isCTMCStage && ~(isfield(stageOptions, 'timespan') ...
                    && numel(stageOptions.timespan) == 2 && isfinite(stageOptions.timespan(2)))
                Tend = 100;
                if isfield(options, 'timespan') && numel(options.timespan) == 2 && isfinite(options.timespan(2))
                    Tend = options.timespan(2);
                end
                stageOptions.timespan = [0, Tend];
            end
            % One native stage solver per stage model, built through the same
            % option marshalling every other bridged solver uses, so the method
            % and the timespan the caller pinned reach the stage.
            pstages = cell(py.list(penv.ensemble));
            psolvers = cell(1, numel(pstages));
            for e = 1:numel(pstages)
                psolvers{e} = PYLINE.Solver(stageSolverName, pstages{e}, stageOptions, L);
            end
            % The ENV fixed point stops where the CALLER's tolerance says it
            % does: the native default is iter_tol 1e-4, and an example pinning
            % 0.05 or 0.01 stops at a visibly different iterate.
            envArgs = {'method', method};
            if isfield(options, 'iter_max') && ~isempty(options.iter_max)
                envArgs = [envArgs, {'iter_max', int32(options.iter_max)}];
            end
            if isfield(options, 'iter_tol') && ~isempty(options.iter_tol)
                envArgs = [envArgs, {'iter_tol', double(options.iter_tol)}];
            end
            envArgs = [envArgs, {'verbose', false}];
            psolver = L.SolverENV(penv, py.list(psolvers), py.dict(pyargs(envArgs{:})));
            % getAvg returns (Q,U,R,T,A,W): throughput is the FOURTH output and
            % R is NaN throughout, exactly as in MATLAB SolverENV.getAvg. Taking
            % res{3} handed the caller NaN in place of every throughput.
            res = cell(psolver.getAvg());
            QN = PYLINE.from_pyline_matrix(res{1});
            UN = PYLINE.from_pyline_matrix(res{2});
            TN = PYLINE.from_pyline_matrix(res{4});
            runtime = toc(Tstart);
        end

        function v = trimLNVector(v, nElem)
            % TRIMLNVECTOR  Align a native LQN metric vector to nElem MATLAB
            % elements: drop the leading index-0 placeholder when present.
            v = v(:);
            if numel(v) == nElem + 1
                v = v(2:end);
            elseif numel(v) ~= nElem
                line_error('LINE:external:Python', 'PYLINE', sprintf('PYLINE (lang=python) LQN result length (%d) does not match the expected element count (%d or %d).', numel(v), nElem, nElem+1));
            end
        end

        function out = alignLNVector(v, nElem, pyNames, mlNames)
            % ALIGNLNVECTOR  One native LQN metric vector in MATLAB's element
            % order. With names on both sides the values are looked up BY NAME;
            % with none (a numeric nElem was passed) it falls back to dropping
            % the index-0 placeholder positionally.
            v = v(:);
            if isempty(pyNames) || isempty(mlNames)
                out = PYLINE.trimLNVector(v, nElem);
                return
            end
            if numel(pyNames) ~= numel(v)
                line_error('LINE:external:Python', 'PYLINE', sprintf('PYLINE (lang=python) LQN result length (%d) does not match the native element-name count (%d).', numel(v), numel(pyNames)));
            end
            pos = configureDictionary('string', 'double');
            for k = 1:numel(pyNames)
                if ~isempty(pyNames{k})
                    pos(pyNames{k}) = k;
                end
            end
            out = zeros(nElem, 1);
            for e = 1:nElem
                if ~isKey(pos, mlNames{e})
                    line_error('LINE:external:Python', 'PYLINE', sprintf('PYLINE (lang=python) LQN element ''%s'' is absent from the native model.', mlNames{e}));
                end
                out(e) = v(pos(mlNames{e}));
            end
        end

    end
end
