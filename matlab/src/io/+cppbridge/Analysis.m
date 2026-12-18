classdef Analysis
    % One request per line-cli analysis (avg, prob, tran, cdf, sample, gen,
    % reward, ...) plus the Environment and LayeredNetwork paths. Part of the
    % CPPLINE facade.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)

        %% ---- average table ------------------------------------------------

        function [QN, UN, RN, TN, AN, WN, runtime, method] = getAvg(solverName, model, options)
            % [QN,UN,RN,TN,AN,WN,RUNTIME,METHOD] = GETAVG(SOLVERNAME, MODEL, OPTIONS)
            % Run the C++ avg analysis and reduce it to (nstations x nclasses)
            % matrices in the MATLAB struct's own indexing. METHOD is the method
            % line-cli reports having run, empty when it names none.
            Tstart = tic;
            results = CPPLINE.solveViaCpp(solverName, model, options, 'avg');
            sn = model.getStruct();
            [QN, UN, RN, TN, AN, WN] = CPPLINE.avgMatrices(results, sn);
            CPPLINE.restoreCacheResults(results, model);
            runtime = toc(Tstart);
            method = '';
            if isfield(results, 'method')
                method = char(results.method);
            end
        end

        function p = probAggr(solverName, model, options, flags)
            % P = PROBAGGR(SOLVERNAME, MODEL, OPTIONS, FLAGS)
            % The -a prob payload as a struct with the fields the four
            % probability getters read: ProbSys, ProbSysAggr and the per-station
            % Prob / ProbAggr vectors, in station order.
            %
            % ALL FOUR COME OFF ONE SOLVE, which is why they share one helper:
            % the CLI computes the stationary law once and reports every view of
            % it, so a getter that ran its own process would pay for the chain
            % again to read another column of the same answer.
            %
            % `-s mva` emits no `ProbSys` / `Prob`: the binomial fit of Schmidt
            % (1997) is an AGGREGATE law with no detailed counterpart, so those
            % fields come back empty and the detailed getters refuse rather than
            % quoting the aggregate. `-s nc` does emit both, from solver_nc_marg
            % and solver_nc_joint, which carry the class-within-chain split the
            % aggregate pair sums out.
            % FLAGS is `getProb`'s second argument on the wire: --node and
            % --state name one node's encoded row, which the arms that accept it
            % substitute for that node's declared state before evaluating.
            if nargin < 4
                flags = {};
            end
            payload = CPPLINE.analysisViaCpp(solverName, model, options, 'prob', flags);
            p = struct('ProbSys', [], 'ProbSysAggr', [], 'Prob', [], 'ProbAggr', []);
            if isfield(payload, 'ProbSys')
                p.ProbSys = CPPLINE.jsonNumericScalar(payload.ProbSys);
            end
            if isfield(payload, 'ProbSysAggr')
                p.ProbSysAggr = CPPLINE.jsonNumericScalar(payload.ProbSysAggr);
            end
            if isfield(payload, 'Prob')
                p.Prob = CPPLINE.jsonNumericList(payload.Prob);
            end
            if isfield(payload, 'ProbAggr')
                p.ProbAggr = CPPLINE.jsonNumericList(payload.ProbAggr);
            end
        end

        function [Pi_t, SS] = tranProb(solverName, model, options, nodeIndex, aggregate)
            % [PI_T, SS] = TRANPROB(SOLVERNAME, MODEL, OPTIONS, NODEINDEX, AGGREGATE)
            % The four getTranProb* answers from -a tranprob: PI_T is [t, pi(t)]
            % and SS is the labelling of the columns of pi(t).
            %
            % PI_T IS THE SAME OBJECT IN ALL FOUR. Every one of the reference
            % getters takes the transient analyzer's DETAILED law and differs
            % only in which labelling it returns beside it, so the aggregate
            % ones read `labelsAggr` and NOT `pitAggr` -- that is the law over
            % aggregate states, a different quantity that would sum to one just
            % as convincingly under the wrong name.
            %
            % SCOPE IS THE --node FLAG: without it the labels span the system,
            % with it they are that node's block, which is the slice the node
            % getters cut out of SS themselves.
            tspan = [];
            if isstruct(options) && isfield(options, 'timespan')
                tspan = options.timespan;
            end
            if numel(tspan) ~= 2 || ~isfinite(tspan(2))
                line_error('LINE:input:Option', 'CPPLINE', sprintf(['getTranProb* in %s requires a finite ' ...
                    'timespan T, e.g. %s(model, ''timespan'', [0, T]).'], ...
                    char(solverName), char(solverName)));
            end
            flags = {'--tspan', sprintf('%.17g:%.17g', tspan(1), tspan(2))};
            if ~isempty(nodeIndex)
                flags = [flags, {'--node', sprintf('%d', round(nodeIndex))}];
            end
            flags = [flags, CPPLINE.jmtReplicationFlags(solverName, options)];
            payload = CPPLINE.analysisViaCpp(solverName, model, options, 'tranprob', flags);
            t = CPPLINE.jsonNumericList(payload.t)';
            Pi_t = [t, CPPLINE.rowsToMatrix(payload.pit)];
            if aggregate
                SS = CPPLINE.rowsToMatrix(payload.labelsAggr);
            else
                SS = CPPLINE.rowsToMatrix(payload.labels);
            end
        end

        function S = samplePath(solverName, model, options, numEvents, nodeIndex)
            % S = SAMPLEPATH(SOLVERNAME, MODEL, OPTIONS, NUMEVENTS, NODEINDEX)
            % The -a sample payload, decoded into the pieces the four sample
            % getters read: the epoch of each step, the system state in both
            % views, the node's own two views, and the synchronization that
            % fired.
            %
            % ONE WALK ANSWERS ALL FOUR, as with probAggr. A trajectory is not a
            % mean: two walks of the same chain are two different answers, so a
            % getter that ran its own process would report a trace that never
            % lines up with the one its sibling reported.
            %
            % THE STATE SPACE COMES BACK WITH IT (`space`, `NodeWidths`), and
            % the visited rows are indices into THAT enumeration. Resolving them
            % against a state space built here instead would pair two orderings
            % that have no reason to agree, and the mismatch would read as a
            % trajectory rather than as an error.
            if nargin < 5
                nodeIndex = [];
            end
            flags = {'--events', sprintf('%d', round(numEvents))};
            % optionFlags already forwards the seed for the simulator tokens
            % (ssa, jmt), so it is added here only for the others: line-cli
            % refuses it on every CTMC analysis but this one, so it cannot be
            % forwarded by token, and a second --seed would be a duplicate.
            if ~any(strcmp(CPPLINE.solverToken(solverName), {'ssa', 'jmt'})) && ...
                    isstruct(options) && isfield(options, 'seed') && ...
                    ~isempty(options.seed) && options.seed > 0
                flags = [flags, {'--seed', sprintf('%d', round(options.seed))}];
            end
            if ~isempty(nodeIndex)
                flags = [flags, {'--node', sprintf('%d', round(nodeIndex))}];
            end
            payload = CPPLINE.analysisViaCpp(solverName, model, options, 'sample', flags);
            S = struct('t', [], 'sysState', [], 'nodeWidths', [], ...
                'sysAggr', [], 'nodeState', [], 'nodeAggr', [], 'event', []);
            if isfield(payload, 't')
                S.t = CPPLINE.jsonNumericList(payload.t)';
            end
            if isfield(payload, 'NodeWidths')
                S.nodeWidths = CPPLINE.jsonNumericList(payload.NodeWidths);
            end
            % `state` IS THE TRAJECTORY IN BOTH SPELLINGS. The CTMC sampler
            % walks an enumerated chain and names the rows it visited, so its
            % `state` is a vector of indices into the `space` that travels with
            % it; the SSA sampler has no enumeration to index and sends the
            % visited encodings themselves. Either way what this returns is the
            % system state at each epoch.
            if isfield(payload, 'space')
                space = CPPLINE.rowsToMatrix(payload.space);
                idx = CPPLINE.jsonNumericList(payload.state) + 1;  % indexBase 0
                S.sysState = space(idx, :);
            elseif isfield(payload, 'state')
                S.sysState = CPPLINE.rowsToMatrix(payload.state);
            end
            if isfield(payload, 'sysAggr')
                S.sysAggr = CPPLINE.rowsToMatrix(payload.sysAggr);
            end
            if isfield(payload, 'nodeState')
                S.nodeState = CPPLINE.rowsToMatrix(payload.nodeState);
            end
            if isfield(payload, 'nodeAggr')
                S.nodeAggr = CPPLINE.rowsToMatrix(payload.nodeAggr);
            end
            if isfield(payload, 'event')
                S.event = CPPLINE.sampleEventIndices(payload.event);
            end
        end

        function S = jmtSamplePath(solverName, model, options, numEvents, nodeIndex)
            % S = JMTSAMPLEPATH(SOLVERNAME, MODEL, OPTIONS, NUMEVENTS, NODEINDEX)
            % The `-s jmt -a sample` payload: line-cli writes a Logger on every station, runs JSIM and reads the
            % per-node CSV logs back (`jmt_sample_aggr`, `jmt_sample_sys_aggr`), so the trace is JMT's own. With
            % NODEINDEX it is that station's per-class job count; without it, every station's, station-major.
            % `--events` is a TRUNCATION of the run JMT produced, as in the MATLAB wrapper.
            % The seed is not added here: optionFlags forwards it for the jmt token.
            flags = {'--events', sprintf('%d', round(numEvents))};
            if ~isempty(nodeIndex)
                flags = [flags, {'--node', sprintf('%d', round(nodeIndex))}];
            end
            payload = CPPLINE.analysisViaCpp(solverName, model, options, 'sample', flags);
            S = struct('t', CPPLINE.jsonNumericList(payload.t)', 'state', CPPLINE.rowsToMatrix(payload.state));
        end

        function S = nodeSamplePath(solverName, model, options, node, numEvents, aggregate)
            % S = NODESAMPLEPATH(SOLVERNAME, MODEL, OPTIONS, NODE, NUMEVENTS, AGGREGATE)
            % One node's sample path in the contract of @@SolverCTMC/sample and
            % sampleAggr: handle, t, state, event, isaggregate.
            %
            % BOTH VIEWS COME OFF THE WIRE (`nodeState`, `nodeAggr`). The
            % aggregate one is the port's own marginal_of rather than a
            % State.toMarginal applied here, so the reported counts are the
            % engine's reading of its own states.
            ind = node;
            if isa(node, 'Node')
                ind = node.index;
            end
            P = CPPLINE.samplePath(solverName, model, options, numEvents, ind);
            sn = model.getStruct();
            S = struct();
            S.handle = node;
            S.t = P.t(:);
            if aggregate
                S.state = P.nodeAggr;
            else
                S.state = P.nodeState;
            end
            S.event = CPPLINE.syncEvents(sn, P.event, S.t);
            S.isaggregate = aggregate;
        end

        function S = sysSamplePath(solverName, model, options, numEvents, aggregate)
            % S = SYSSAMPLEPATH(SOLVERNAME, MODEL, OPTIONS, NUMEVENTS, AGGREGATE)
            % The system sample path in the contract of @@SolverCTMC/sampleSys
            % and sampleSysAggr: state is a CELL PER STATEFUL NODE.
            %
            % The blocks are cut out of the wire's own `space` with its own
            % `NodeWidths` -- the local-space widths, which is the padding rule
            % sampleSys uses and sample.m does not.
            %
            % THE AGGREGATE IS TAKEN HERE, with State.toMarginal, and not read
            % off the payload's `sysAggr`: that matrix is (nstations x nclasses)
            % in station order with Sources dropped, while this getter's
            % contract is one entry per STATEFUL node. The two index different
            % things, so quoting one under the other's name would misattribute
            % whole columns. What the engine decided -- which state, at what
            % epoch -- is what P carries; only the aggregation is done here, by
            % the same function the native getter calls.
            P = CPPLINE.samplePath(solverName, model, options, numEvents);
            sn = model.getStruct();
            S = struct();
            S.handle = model.getStatefulNodes';
            S.t = P.t(:);
            nst = cumsum([1, P.nodeWidths]);
            S.state = cell(1, numel(P.nodeWidths));
            for isf = 1:numel(P.nodeWidths)
                block = P.sysState(:, nst(isf):(nst(isf+1)-1));
                if aggregate
                    [~, block] = State.toMarginal(sn, sn.statefulToNode(isf), block);
                end
                S.state{isf} = block;
            end
            S.event = CPPLINE.syncEvents(sn, P.event, S.t);
            S.isaggregate = aggregate;
        end

        function [Pn, lPn] = probSysMarg(solverName, model, options, nvec, engine)
            % [PN, LPN] = PROBSYSMARG(SOLVERNAME, MODEL, OPTIONS, NVEC, ENGINE)
            % getProbSysMarg: the joint law of the per-station TOTALS, read at
            % NVEC out of the whole lattice -a sysmarg reports.
            %
            % LPN IS log(PN) HERE and not an independently accumulated log: the
            % port's solver_nc_jointmarg returns the probability alone, where
            % the reference also carries the logarithm through. On a population
            % whose probability underflows, this reports -Inf where the native
            % getter still has a finite log.
            sn = model.getStruct();
            if numel(nvec) ~= sn.nstations
                line_error('LINE:input:Argument', 'CPPLINE', sprintf(['getProbSysMarg takes one job count per ' ...
                    'station: %d given for %d stations.'], numel(nvec), sn.nstations));
            end
            flags = {};
            if nargin >= 5 && ~isempty(engine) && ~strcmpi(char(engine), 'exact')
                flags = {'--perm-engine', lower(char(engine))};
            end
            payload = CPPLINE.analysisViaCpp(solverName, model, options, 'sysmarg', flags);
            entries = payload.states;
            if isstruct(entries)
                entries = num2cell(entries);
            end
            want = round(nvec(:)');
            for k = 1:numel(entries)
                if isequal(round(CPPLINE.jsonNumericList(entries{k}.n)), want)
                    Pn = CPPLINE.jsonNumericScalar(entries{k}.P);
                    lPn = log(Pn);
                    return
                end
            end
            line_error('LINE:external:Cpp', 'CPPLINE', sprintf(['line-cli''s -a sysmarg lattice carries no state ' ...
                '[%s]; it sweeps every per-station total summing to the closed population.'], ...
                strjoin(arrayfun(@(v) sprintf('%d', v), want, 'UniformOutput', false), ' ')));
        end

        function [joint, marginal] = mamProb(solverName, model, options, nodeIndex)
            % [JOINT, MARGINAL] = MAMPROB(SOLVERNAME, MODEL, OPTIONS, NODEINDEX)
            % The queue-length law of ONE node under -s mam -a prob: JOINT is
            % the (level x phase) table getProb returns and MARGINAL{r} is the
            % per-class vector getProbMarg returns.
            %
            % BOTH COME OFF ONE SOLVE, because they are two views of the same
            % QBD law and the arm reports them together. The multi-queue refusal
            % is the REFERENCE'S, raised there rather than here, so the two
            % backends decline the same models for the same stated reason.
            flags = {'--node', sprintf('%d', round(nodeIndex))};
            % An open model's level axis is unbounded and the table has to stop
            % somewhere; the cutoff is the caller's, as it is natively.
            if isstruct(options) && isfield(options, 'cutoff') && ~isempty(options.cutoff)
                c = max(options.cutoff(:));
                if isfinite(c) && c > 0
                    flags = [flags, {'--cutoff', CPPLINE.num2arg(c)}];
                end
            end
            payload = CPPLINE.analysisViaCpp(solverName, model, options, 'prob', flags);
            joint = CPPLINE.rowsToMatrix(payload.joint);
            entries = payload.marginal;
            if isstruct(entries)
                entries = num2cell(entries);
            end
            marginal = cell(1, numel(entries));
            for k = 1:numel(entries)
                marginal{double(entries{k}.jobclass) + 1} = ...
                    CPPLINE.jsonNumericList(entries{k}.P);
            end
        end

        function lG = normConstAggr(solverName, model, options)
            % LG = NORMCONSTAGGR(SOLVERNAME, MODEL, OPTIONS)
            % getProbNormConstAggr: log G, from -a normconst.
            payload = CPPLINE.analysisViaCpp(solverName, model, options, 'normconst');
            if ~isfield(payload, 'logNormConstAggr')
                line_error('LINE:external:Cpp', 'CPPLINE', 'line-cli''s -a normconst answer carries no logNormConstAggr.');
            end
            lG = CPPLINE.jsonNumericScalar(payload.logNormConstAggr);
        end

        function [Pmarg, logPmarg] = probMarg(solverName, model, options, ist, jobclass, state_m)
            % [PMARG, LOGPMARG] = PROBMARG(SOLVERNAME, MODEL, OPTIONS, IST, JOBCLASS, STATE_M)
            % getProbMarg's curve from -a marg, for the station IST.
            %
            % THE TWO SOLVERS ANSWER DIFFERENT QUESTIONS UNDER ONE NAME, which
            % is why the payload key differs and this reads both: SolverMVA's
            % getProbMarg is P(n jobs OF CLASS r), so its curves are keyed by
            % (station, class) and it takes --class and --marg-states; SolverNC's
            % is P(n jobs IN TOTAL at the station), so its curves are keyed by
            % station alone and neither flag applies. Reporting one under the
            % other's name would swap a per-class law for a total-occupancy one.
            sn = model.getStruct();
            if ist < 1 || ist > sn.nstations
                line_error('LINE:input:Argument', 'CPPLINE', sprintf('station index %d is outside 1..%d.', ist, sn.nstations));
            end
            flags = {'--node', sprintf('%d', sn.stationToNode(ist))};
            if nargin >= 5 && ~isempty(jobclass)
                flags = [flags, {'--class', sprintf('%d', round(jobclass))}];
            end
            if nargin >= 6 && ~isempty(state_m)
                flags = [flags, {'--marg-states', strjoin(arrayfun(@(v) sprintf('%d', ...
                    round(v)), state_m(:)', 'UniformOutput', false), ',')}];
            end
            payload = CPPLINE.analysisViaCpp(solverName, model, options, 'marg', flags);
            entries = {};
            if isfield(payload, 'marginal')
                entries = payload.marginal;
            elseif isfield(payload, 'curves')
                entries = payload.curves;
            end
            if isstruct(entries)
                entries = num2cell(entries);
            end
            Pmarg = [];
            logPmarg = [];
            for k = 1:numel(entries)
                e = entries{k};
                % `station` is 0-based on the wire; --node already narrowed the
                % answer, so the first entry is the one asked for, but the index
                % is checked rather than assumed.
                if double(e.station) + 1 ~= ist
                    continue
                end
                Pmarg = CPPLINE.jsonNumericList(e.P);
                logPmarg = CPPLINE.jsonNumericList(e.logP);
                return
            end
            line_error('LINE:external:Cpp', 'CPPLINE', sprintf(['line-cli''s -a marg answer carries no curve for ' ...
                'station %d.'], ist));
        end

        % REFUSESTATEDEPENDENT IS GONE, and its absence is the point. It stood
        % for "this getter has no line-cli analysis to delegate to", and its 23
        % call sites across SolverCTMC, SolverSSA, SolverMVA, SolverNC and
        % SolverMAM were checked one by one against what the CLI dispatches
        % today: every one of them had an arm waiting (-a sample, -a tranprob,
        % -a prob, -a marg, -a sysmarg, -a normconst). A blanket refusal helper
        % is what let those claims decay unnoticed, so a getter that genuinely
        % cannot be served now calls cppUnsupported with ITS OWN reason, which
        % names the thing that is missing and can therefore be rechecked.

        function assertSingleState(solverName, method, model)
            % ASSERTSINGLESTATE(SOLVERNAME, METHOD, MODEL)
            % Refuse a state-dependent analysis whose initial state the wire
            % cannot carry.
            %
            % THE SINGLE STATE NOW TRAVELS. linemodel_save emits the
            % (stateSpace, statePrior) pair for every stateful node carrying a
            % state, INCLUDING the one-row space with prior [1] that setState
            % and initFromMarginal leave, and the C++ network_reader stores it;
            % analyzer_detail::default_init_state takes that row in preference
            % to the default marking, and api::sn_declared_marginal decodes it
            % for the -a prob arms. So -a prob, the transient arms and a sampled
            % trajectory all start where the caller put the jobs, and this used
            % to refuse them all -- unconditionally, because MATLAB has no
            % marker telling a setState apart from an initDefault. That marker
            % is no longer needed: the two are now sent alike, and where the
            % state IS the default the C++ reconstructs the same row.
            %
            % A DISTRIBUTION OVER SEVERAL ROWS used to be refused on the arms that
            % seed one state; it now resolves to one row (see below).
            %
            % THE TRANSIENT ARMS WEIGH THE WHOLE SUPPORT.
            % solver_ctmc_transient_analyzer seeds init_state_distribution, the
            % product of the declared per-node priors over the enumerated space,
            % and integrates ONCE from that mixture, which IS the reference's
            % weighted sum over the support. -a tran, -a tranprob and
            % -a tranreward therefore take a mixture and are not gated here.
            % See _kb/07-cross-language-parity.md.
            % A PRIOR OVER SEVERAL ROWS IS NO LONGER REFUSED: default_init_state and
            % sn_declared_marginal take the FIRST ROW OF MAXIMAL PRIOR, which is what
            % SolverCTMC.runAnalyzer does at steady state (maxpos(prior)). The function stays
            % so its call sites keep one place to say which arms seed a single state.
            if nargin < 3 || isempty(model) %#ok<INUSD>
                return
            end
        end

        function RD = cdfRespT(solverName, model, options)
            % RD = CDFRESPT(SOLVERNAME, MODEL, OPTIONS)
            % The per-station, per-class response-time CDF from -a cdf, in
            % @SolverCTMC/getCdfRespT's own contract: an (nstations x nclasses)
            % cell whose entries are [F(t), t] two-column matrices.
            %
            % This is the EXACT tagged-chain law, the same quantity the MATLAB
            % getter builds, so the two are comparable value for value. A
            % (station, class) pair the tagged chain never visits carries no
            % curve on the wire and stays [] here, which is how the MATLAB getter
            % also leaves it.
            payload = CPPLINE.analysisViaCpp(solverName, model, options, 'cdf');
            sn = model.getStruct();
            RD = cell(sn.nstations, sn.nclasses);
            if ~isfield(payload, 'respt')
                return
            end
            entries = payload.respt;
            if isstruct(entries)
                entries = num2cell(entries);
            end
            for k = 1:numel(entries)
                e = entries{k};
                % indexBase is 0 on the wire against the tables' 1-based columns
                ist = double(e.station) + 1;
                r = double(e.jobclass) + 1;
                t = double(e.t(:));
                F = double(e.F(:));
                if numel(t) ~= numel(F)
                    line_error('LINE:external:Cpp', 'CPPLINE', sprintf(['line-cli sent %d abscissae and %d CDF ' ...
                        'values for station %d class %d; a curve must have one of each.'], ...
                        numel(t), numel(F), ist, r));
                end
                RD{ist, r} = [F, t];
            end
        end

        function [RD, out] = cdfFirstPassT(solverName, model, options, Arows, Brows, Crows, tset)
            % [RD, OUT] = CDFFIRSTPASST(SOLVERNAME, MODEL, OPTIONS, AROWS, BROWS, CROWS, TSET)
            % The state-set first passage law from -a firstpasst, in
            % @SolverCTMC/getCdfFirstPassT's own contract: RD an [n x 2] matrix
            % of [F(t), t], OUT carrying tset, the density, reachprob and
            % tabooprob. AROWS/BROWS/CROWS are STATE ROWS (already resolved by
            % the caller against its own space); an empty AROWS selects the
            % conditional stationary law, an empty CROWS names no taboo set and
            % an empty TSET keeps the engine's default horizon.
            flags = {};
            if ~isempty(Arows)
                flags{end+1} = '--passage-from'; %#ok<AGROW>
                flags{end+1} = CPPLINE.passageSetSpec(Arows); %#ok<AGROW>
            end
            flags{end+1} = '--passage-into';
            flags{end+1} = CPPLINE.passageSetSpec(Brows);
            if nargin >= 6 && ~isempty(Crows)
                flags{end+1} = '--passage-taboo'; %#ok<AGROW>
                flags{end+1} = CPPLINE.passageSetSpec(Crows); %#ok<AGROW>
            end
            if nargin >= 7 && ~isempty(tset)
                flags{end+1} = '--passage-tset'; %#ok<AGROW>
                flags{end+1} = strjoin(arrayfun(@(v) sprintf('%.17g', v), tset(:)', 'UniformOutput', false), ','); %#ok<AGROW>
            end
            config = options.config;
            if isfield(config,'passage_method') && ~isempty(config.passage_method)
                flags{end+1} = '--passage-method'; %#ok<AGROW>
                flags{end+1} = char(config.passage_method); %#ok<AGROW>
            end
            payload = CPPLINE.analysisViaCpp(solverName, model, options, 'firstpasst', flags);
            % a tset holding Inf comes back as the string 'Infinity', so t may be a cell
            t = CPPLINE.jsonNumericList(payload.t)';
            F = double(payload.F(:));
            if numel(t) ~= numel(F)
                line_error('LINE:external:Cpp', 'CPPLINE', sprintf(['line-cli sent %d abscissae and %d CDF values ' ...
                    'for the first passage; a curve must have one of each.'], numel(t), numel(F)));
            end
            RD = [F, t];
            out = struct();
            out.tset = t;
            out.density = double(payload.f(:));
            out.reachprob = double(payload.reachprob);
            out.tabooprob = double(payload.tabooprob);
        end

        function [m, mall, p] = firstPassTMoments(solverName, model, options, Arows, Brows, nmax, Crows)
            % [M, MALL, P] = FIRSTPASSTMOMENTS(SOLVERNAME, MODEL, OPTIONS, AROWS, BROWS, NMAX, CROWS)
            % The state-set first passage MOMENTS from -a firstpasstmom, in
            % @SolverCTMC/getFirstPassTMoments's own contract: M the (1 x NMAX)
            % moment vector, MALL the (nstates x NMAX) per-source matrix and P
            % the per-source probability of entering B before the taboo set.
            % AROWS/BROWS/CROWS are STATE ROWS, as in CDFFIRSTPASST.
            %
            % No --passage-method here, and that is not an omission: the moments
            % come from one linear solve per order and invert no transform, so
            % there is no inversion for the flag to select. line-cli refuses it
            % on this arm for the same reason.
            flags = {};
            if ~isempty(Arows)
                flags{end+1} = '--passage-from'; %#ok<AGROW>
                flags{end+1} = CPPLINE.passageSetSpec(Arows); %#ok<AGROW>
            end
            flags{end+1} = '--passage-into';
            flags{end+1} = CPPLINE.passageSetSpec(Brows);
            flags{end+1} = '--passage-orders';
            flags{end+1} = num2str(round(nmax));
            if nargin >= 7 && ~isempty(Crows)
                flags{end+1} = '--passage-taboo';
                flags{end+1} = CPPLINE.passageSetSpec(Crows);
            end
            payload = CPPLINE.analysisViaCpp(solverName, model, options, 'firstpasstmom', flags);
            % An undefined conditional moment crosses as JSON null, which must read back as
            % NaN, not as the 0 that CPPLINE.jsonNumericList gives a null.
            m = local_null_nan(payload.m, 1);
            mall = [];
            if isfield(payload, 'mall') && ~isempty(payload.mall)
                rows = payload.mall;
                if iscell(rows)
                    mall = zeros(numel(rows), numel(m));
                    for i = 1:numel(rows)
                        mall(i,:) = local_null_nan(rows{i}, numel(m));
                    end
                else
                    mall = double(rows);
                end
            end
            p = double(payload.p(:));
        end

        function [J, rhs, vars, equilibria] = jacobian(solverName, model, options, wantEquilibria)
            % [J, RHS, VARS, EQUILIBRIA] = JACOBIAN(SOLVERNAME, MODEL, OPTIONS, WANTEQUILIBRIA)
            % The SYMBOLIC drift Jacobian from -a jacobian, in
            % @SolverFLD/getJacobian's own contract.
            %
            % This is symbolic on both sides, which is why it can be bridged at
            % all: line-cli's arm builds the drift with fluid_symodes and
            % differentiates it through the SAME symbolic backend the MATLAB
            % getter reaches through SAGE, so the entries are expressions and
            % not a numeric evaluation of them.
            %
            % EQUILIBRIA are only computed when asked for -- solving the system
            % is the expensive part -- so WANTEQUILIBRIA carries the CALLER's
            % nargout, not this function's: called as [J,rhs,vars,eq] = ...,
            % nargout here is always 4 and would ask for them every time.
            % hasEquilibria on the wire separates "asked and there are none"
            % from "never asked", so an empty list is never silently reported as
            % "this system has none".
            flags = {};
            if nargin >= 4 && wantEquilibria
                flags = {'--equilibria'};
            end
            options = CPPLINE.pnormMethod(options);
            p = CPPLINE.analysisViaCpp(solverName, model, options, 'jacobian', flags);
            J = {};
            if isfield(p, 'jacobian')
                J = SAGE.asCellMatrix(p.jacobian);
            end
            rhs = {};
            if isfield(p, 'rhs')
                rhs = CPPLINE.jsonStringList(p.rhs);
            end
            vars = {};
            if isfield(p, 'vars')
                vars = CPPLINE.jsonStringList(p.vars);
            end
            equilibria = {};
            if isfield(p, 'equilibria')
                equilibria = p.equilibria;
            end
        end

        function [t, QVart, Sigmat, QCovt] = tranAvgVar(solverName, model, options)
            % [T, QVART, SIGMAT] = TRANAVGVAR(SOLVERNAME, MODEL, OPTIONS)
            % The transient second moments from -a tranvar, in
            % @SolverFLD/getTranAvgVar's contract: T the abscissae, QVART an
            % (nstations x nclasses) cell of variance series, and SIGMAT the
            % (dim x dim x numel(t)) covariance trajectory.
            %
            % THE HORIZON IS ALREADY RESOLVED by the caller, which applies the
            % same slowest-rate rule the native path uses for an unbounded
            % timespan; this only transmits it. line-cli enforces the kp
            % precondition on its own side, so both agree that the other fluid
            % methods integrate the mean alone.
            tspan = options.timespan;
            payload = CPPLINE.analysisViaCpp(solverName, model, options, 'tranvar', ...
                {'--tspan', sprintf('%.17g:%.17g', tspan(1), tspan(2))});
            sn = model.getStruct();
            t = [];
            if isfield(payload, 't')
                t = CPPLINE.jsonNumericList(payload.t)';
            end
            QVart = cell(sn.nstations, sn.nclasses);
            if isfield(payload, 'curves')
                entries = payload.curves;
                if isstruct(entries)
                    entries = num2cell(entries);
                end
                for k = 1:numel(entries)
                    e = entries{k};
                    QVart{double(e.station) + 1, double(e.jobclass) + 1} = ...
                        CPPLINE.jsonNumericList(e.QVar)';
                end
            end
            % Sigma arrives as one matrix PER TIME POINT; the getter's contract
            % is (dim, dim, numel(t)), so TIME HAS TO BECOME THE THIRD INDEX.
            % jsondecode collapses the rectangular stack into a numeric array
            % whose FIRST index is time, and num2cell(S,[1 2]) then slices it
            % along the wrong pair: it cuts the (nt x dim) planes and returned a
            % (nt x dim x dim) array, so a caller reading Sigmat(:,:,k) got a
            % time series where a covariance matrix was promised.
            Sigmat = [];
            if isfield(payload, 'Sigma')
                S = payload.Sigma;
                if iscell(S)
                    for n = 1:numel(S)
                        B = CPPLINE.rowsToMatrix(S{n});
                        if n == 1
                            Sigmat = zeros(size(B, 1), size(B, 2), numel(S));
                        end
                        Sigmat(:, :, n) = B; %#ok<AGROW>
                    end
                else
                    A = double(S);
                    nt = numel(t);
                    if nt > 0 && size(A, 1) == nt && mod(numel(A), nt) == 0
                        % dim is recovered from the element count because
                        % jsondecode drops a trailing singleton dimension, which
                        % is what a one-state system sends.
                        dim = round(sqrt(numel(A) / nt));
                        Sigmat = permute(reshape(A, nt, dim, dim), [2 3 1]);
                    else
                        % A single time point arrives already squeezed to the
                        % (dim x dim) block, which is (dim x dim x 1).
                        Sigmat = A;
                    end
                end
            end
            % QCov is Sigma aggregated onto station-class pairs, one (M*K x M*K)
            % matrix per time point, IR = (R-1)*M + I as in getTranAvgVar's QCOVT.
            % It is decoded exactly as Sigma is: time has to become the third index.
            QCovt = [];
            if isfield(payload, 'QCov')
                S = payload.QCov;
                if iscell(S)
                    for n = 1:numel(S)
                        B = CPPLINE.rowsToMatrix(S{n});
                        if n == 1
                            QCovt = zeros(size(B, 1), size(B, 2), numel(S));
                        end
                        QCovt(:, :, n) = B; %#ok<AGROW>
                    end
                else
                    A = double(S);
                    nt = numel(t);
                    if nt > 1 && ndims(A) == 3
                        dim = round(sqrt(numel(A) / nt));
                        QCovt = permute(reshape(A, nt, dim, dim), [2 3 1]);
                    else
                        QCovt = A;
                    end
                end
            end
        end

        function aoiResults = aoiResults(solverName, model, options)
            % AOIRESULTS = AOIRESULTS(SOLVERNAME, MODEL, OPTIONS)
            % The -a aoi payload in solver_mfq_aoi's OWN struct shape, the one
            % @SolverFLD/getAvgAoI and getCdfAoI already read out of
            % self.result.solverSpecific.aoiResults.
            %
            % Returning THAT struct rather than the finished answers is what
            % keeps the port whole: both getters then run their existing bodies,
            % so the summary table and the survival-function algebra have one
            % implementation instead of a MATLAB one and a bridge one that can
            % round differently. The (g,A,h) triples ride along for exactly this
            % reason -- getCdfAoI takes a caller's own t_values, and a fixed grid
            % could not answer that.
            p = CPPLINE.analysisViaCpp(solverName, model, options, 'aoi');
            aoiResults = struct();
            aoiResults.AoI_mean = CPPLINE.jsonScalar(p, 'AoIMean');
            aoiResults.AoI_var = CPPLINE.jsonScalar(p, 'AoIVar');
            aoiResults.PAoI_mean = CPPLINE.jsonScalar(p, 'PAoIMean');
            aoiResults.PAoI_var = CPPLINE.jsonScalar(p, 'PAoIVar');
            aoiResults.systemType = p.systemType;
            aoiResults.preemption = CPPLINE.jsonScalar(p, 'preemption');
            % g is a ROW and h a COLUMN: getCdfAoI evaluates
            % g * expm(A t) / A * h, so the orientations are load-bearing and
            % not a style choice. jsonNumericList answers a row either way.
            aoiResults.AoI_g = CPPLINE.jsonNumericList(p.AoI_g);
            aoiResults.AoI_h = CPPLINE.jsonNumericList(p.AoI_h)';
            aoiResults.AoI_A = CPPLINE.rowsToMatrix(p.AoI_A);
            aoiResults.PAoI_g = CPPLINE.jsonNumericList(p.PAoI_g);
            aoiResults.PAoI_h = CPPLINE.jsonNumericList(p.PAoI_h)';
            aoiResults.PAoI_A = CPPLINE.rowsToMatrix(p.PAoI_A);
        end

        function [QNt, UNt, TNt] = tranAvg(solverName, model, options)
            % [QNT, UNT, TNT] = TRANAVG(SOLVERNAME, MODEL, OPTIONS)
            % The transient means from -a tran, in the contract of
            % self.result.Tran.Avg: (nstations x nclasses) cells whose entries
            % are [value, t] two-column matrices.
            %
            % THAT IS THE RESULT TABLE, NOT THE GETTER'S ANSWER. getTranAvg
            % returns a metricVal STRUCT per cell (handle, t, metric,
            % isaggregate) and NaN where a handle is disabled, and it builds
            % those in @NetworkSolver/getTranAvg from exactly these tables. The
            % callers therefore store what comes back and delegate there, so the
            % wrapping has one implementation rather than a native one and a
            % bridge one that can disagree on the disabled case.
            %
            % THE HORIZON IS THE CALLER'S, not this bridge's. line-cli refuses
            % -a tran without --tspan rather than inventing one, so the timespan
            % is read from options here and a model asked for a transient
            % without one is refused on this side, where the option can be named.
            tspan = [];
            if isfield(options, 'timespan')
                tspan = options.timespan;
            end
            if numel(tspan) ~= 2 || ~all(isfinite(tspan)) || ~(tspan(1) < tspan(2))
                line_error('LINE:input:Option', 'CPPLINE', ['a transient analysis needs a finite horizon: set ' ...
                    'options.timespan = [t0 t1] with t0 < t1 (for example ' ...
                    'SolverFluid(model, ''timespan'', [0 50])).']);
            end
            flags = {'--tspan', sprintf('%.17g:%.17g', tspan(1), tspan(2))};
            flags = [flags, CPPLINE.jmtReplicationFlags(solverName, options)];
            if strcmpi(solverName, 'SSA')
                if isfield(options, 'events') && ~isempty(options.events) && isfinite(options.events) && options.events > 0
                    options.samples = options.events;
                end
                if isfield(options.config, 'nreplicas') && ~isempty(options.config.nreplicas)
                    flags = [flags, {'--ssa-replications', CPPLINE.num2arg(options.config.nreplicas)}];
                    options.config = rmfield(options.config, 'nreplicas');
                end
                if ~isempty(options.timestep) && isfinite(options.timestep) && options.timestep > 0
                    flags = [flags, {'--timestep', CPPLINE.num2arg(options.timestep)}];
                end
                options.confint = false;
            end
            payload = CPPLINE.analysisViaCpp(solverName, model, options, 'tran', flags);
            sn = model.getStruct();
            QNt = cell(sn.nstations, sn.nclasses);
            UNt = cell(sn.nstations, sn.nclasses);
            TNt = cell(sn.nstations, sn.nclasses);
            if ~isfield(payload, 'curves')
                return
            end
            entries = payload.curves;
            if isstruct(entries)
                entries = num2cell(entries);
            end
            for k = 1:numel(entries)
                e = entries{k};
                ist = double(e.station) + 1;  % indexBase is 0 on the wire
                r = double(e.jobclass) + 1;
                t = double(e.t(:));
                QNt{ist, r} = [double(e.QLen(:)), t];
                UNt{ist, r} = [double(e.Util(:)), t];
                TNt{ist, r} = [double(e.Tput(:)), t];
            end
        end

        function RD = mamCdfRespT(solverName, model, options)
            % RD = MAMCDFRESPT(SOLVERNAME, MODEL, OPTIONS)
            % The MAM response-time CDF from -a cdf, in solver_mam_passage_time's
            % own contract: an (nstations x nclasses) cell whose QUEUE row holds
            % [F(t), t] and whose Source row stays [].
            %
            % The wire entries carry a class and NO station, and that is not an
            % omission: solver_mam_passage_time covers exactly two stations, a
            % Source and one queue, so the station is determined by the model
            % rather than by the class. This resolves it the same way, and errors
            % if the model is not of that shape rather than guessing a row.
            payload = CPPLINE.analysisViaCpp(solverName, model, options, 'cdf');
            sn = model.getStruct();
            RD = cell(sn.nstations, sn.nclasses);
            if ~isfield(payload, 'respt')
                return
            end
            % solver_mam_passage_time's OWN rule for idx_q, not a re-derivation:
            % it takes the queue as the station scheduling FCFS, HOL, FCFSPRPRIO
            % or PS, and the arrival as the EXT one.
            queueRow = find(ismember(sn.sched, [SchedStrategy.FCFS, SchedStrategy.HOL, ...
                SchedStrategy.FCFSPRPRIO, SchedStrategy.PS]));
            if numel(queueRow) ~= 1
                line_error('LINE:unsupported:Backend', 'CPPLINE', sprintf(['the C++ MAM response-time law is defined for a ' ...
                    'Source and ONE queue, and this model has %d stations scheduling FCFS, HOL, ' ...
                    'FCFSPRPRIO or PS, so the curve line-cli sent could not be placed.'], ...
                    numel(queueRow)));
            end
            entries = payload.respt;
            if isstruct(entries)
                entries = num2cell(entries);
            end
            for k = 1:numel(entries)
                e = entries{k};
                r = double(e.jobclass) + 1;  % indexBase is 0 on the wire
                t = double(e.t(:));
                F = double(e.F(:));
                if numel(t) ~= numel(F)
                    line_error('LINE:external:Cpp', 'CPPLINE', sprintf(['line-cli sent %d abscissae and %d CDF ' ...
                        'values for class %d; a curve must have one of each.'], ...
                        numel(t), numel(F), r));
                end
                RD{queueRow, r} = [F, t];
            end
        end

        function RD = cdfSysRespT(solverName, model, options)
            % RD = CDFSYSRESPT(SOLVERNAME, MODEL, OPTIONS)
            % The PER-CHAIN system response-time CDF, in @SolverCTMC's
            % getCdfSysRespT contract: a (1 x nchains) cell of [F(t), t]. The
            % ROW shape is that getter's, not a convention: it builds
            % cell(1, nchains) and callers index it linearly.
            %
            % It rides in the SAME -a cdf payload as the per-station curves,
            % under 'sysrespt', because line-cli's solve_ctmc_cdf computes both
            % from one tagged-chain solve. Asking for it separately would solve
            % the chain twice and report the second one.
            payload = CPPLINE.analysisViaCpp(solverName, model, options, 'cdf');
            sn = model.getStruct();
            RD = cell(1, sn.nchains);
            if ~isfield(payload, 'sysrespt')
                return
            end
            entries = payload.sysrespt;
            if isstruct(entries)
                entries = num2cell(entries);
            end
            for k = 1:numel(entries)
                e = entries{k};
                c = double(e.chain) + 1;  % indexBase is 0 on the wire
                t = double(e.t(:));
                F = double(e.F(:));
                if numel(t) ~= numel(F)
                    line_error('LINE:external:Cpp', 'CPPLINE', sprintf(['line-cli sent %d abscissae and %d CDF ' ...
                        'values for chain %d; a curve must have one of each.'], ...
                        numel(t), numel(F), c));
                end
                RD{c} = [F, t];
            end
        end

        function [R, names] = avgReward(solverName, model, options)
            % [R, NAMES] = AVGREWARD(SOLVERNAME, MODEL, OPTIONS)
            % The steady-state expectation of every declared reward, from
            % -a reward, in @SolverCTMC/getAvgReward's contract.
            %
            % The serializability precondition is shared with getTranReward;
            % see unbridgeableRewards for why a dropped reward must stop the
            % -a reward route rather than shorten its answer, and rewardsLocally
            % for the route it takes instead.
            if ~isempty(CPPLINE.unbridgeableRewards(model))
                [R, names] = CPPLINE.avgRewardLocally(solverName, model, options);
                return
            end
            payload = CPPLINE.analysisViaCpp(solverName, model, options, 'reward');
            R = [];
            names = {};
            if isfield(payload, 'E')
                R = CPPLINE.jsonNumericList(payload.E)';
            end
            if isfield(payload, 'Reward')
                names = CPPLINE.jsonStringList(payload.Reward)';
            end
            [ord, ok] = CPPLINE.rewardWireOrder(model, names);
            if ok
                R = R(ord);
                names = names(ord);
            end
        end

        function [Rt, t, names] = tranReward(solverName, model, options, rewardName)
            % [RT, T, NAMES] = TRANREWARD(SOLVERNAME, MODEL, OPTIONS, REWARDNAME)
            % The transient expectation of every declared reward, from
            % -a tranreward, in @SolverCTMC/getTranReward's contract: RT a
            % (nrewards x 1) cell of time series, T the shared abscissae, NAMES
            % the matching (nrewards x 1) cell. A named reward returns that one
            % alone, as the native getter does.
            %
            % The serializability precondition and the wire-order correction are
            % the SAME as getAvgReward's, and are shared rather than restated:
            % a bare function handle still has no serializable form here, and
            % the wire still sorts by name where the model declares in its own
            % order.
            tspan = [];
            if isfield(options, 'timespan')
                tspan = options.timespan;
            end
            if numel(tspan) ~= 2 || ~all(isfinite(tspan)) || ~(tspan(1) < tspan(2))
                line_error('LINE:input:Option', 'CPPLINE', ['a transient reward needs a finite horizon: set ' ...
                    'options.timespan = [t0 t1] with t0 < t1.']);
            end
            if ~isempty(CPPLINE.unbridgeableRewards(model))
                [Rt, t, names] = CPPLINE.tranRewardLocally(solverName, model, options, tspan);
                if nargin >= 4 && ~isempty(rewardName)
                    idx = find(strcmp(names, rewardName), 1);
                    if isempty(idx)
                        line_error('LINE:input:Argument', 'CPPLINE', sprintf(['reward ''%s'' is not declared on this ' ...
                            'model; the declared rewards are %s.'], rewardName, ...
                            strjoin(names', ', ')));
                    end
                    Rt = Rt{idx};
                    names = names{idx};
                end
                return
            end
            payload = CPPLINE.analysisViaCpp(solverName, model, options, 'tranreward', ...
                {'--tspan', sprintf('%.17g:%.17g', tspan(1), tspan(2))});
            t = [];
            if isfield(payload, 't')
                t = CPPLINE.jsonNumericList(payload.t)';
            end
            names = {};
            if isfield(payload, 'Reward')
                names = CPPLINE.jsonStringList(payload.Reward)';
            end
            % EACH ENTRY IS A metricVal STRUCT, not the bare series: the native
            % getter returns .t, .metric and .name per reward and its callers
            % plot Rt{r}.metric against Rt{r}.t, so handing back a column vector
            % would break every one of them at the dot rather than in the
            % numbers. The name travels INSIDE the struct so the wire-order
            % correction below permutes the two together by construction.
            Rt = cell(numel(names), 1);
            if isfield(payload, 'E')
                E = payload.E;
                if ~iscell(E)
                    E = num2cell(E, 2);
                end
                for i = 1:min(numel(E), numel(names))
                    metricVal = struct();
                    metricVal.t = t;
                    metricVal.metric = CPPLINE.jsonNumericList(E{i})';
                    metricVal.name = names{i};
                    Rt{i} = metricVal;
                end
            end
            [ord, ok] = CPPLINE.rewardWireOrder(model, names);
            if ok
                Rt = Rt(ord);
                names = names(ord);
            end
            if nargin >= 4 && ~isempty(rewardName)
                idx = find(strcmp(names, rewardName), 1);
                if isempty(idx)
                    line_error('LINE:input:Argument', 'CPPLINE', sprintf(['reward ''%s'' is not declared on this ' ...
                        'model; line-cli answered for %s.'], rewardName, strjoin(names', ', ')));
                end
                Rt = Rt{idx};
                names = names{idx};
            end
        end

        function unbridgeable = unbridgeableRewards(model)
            % UNBRIDGEABLE = UNBRIDGEABLEREWARDS(MODEL)
            % The declared rewards that no wire format can carry, by name.
            %
            % A REWARD THE WRITER DROPS MUST STOP THE -a reward ROUTE, NOT
            % SHORTEN ITS ANSWER. linemodel_save omits a reward whose descriptor
            % is absent or Custom -- a bare function handle has no serializable
            % form -- and only warns. Taking that route anyway hands line-cli the
            % SURVIVING rewards, whose shorter vector the caller then pairs with
            % its own full declaration list; where every reward is a handle it
            % hands over none and line-cli exits 2. This list is what sends the
            % solve down rewardsLocally instead, and is shared by the
            % steady-state and the transient arm so the two cannot disagree
            % about which model is bridgeable.
            unbridgeable = {};
            if isprop(model,'sn') && isfield(model.sn,'reward')
                for i = 1:numel(model.sn.reward)
                    rw = model.sn.reward{i};
                    d = [];
                    if isfield(rw,'descriptor'), d = rw.descriptor; end
                    if isempty(d) || ~isa(d,'RewardDescriptor') || strcmp(d.kind,'Custom') ...
                            || isempty(d.node)
                        unbridgeable{end+1} = rw.name; %#ok<AGROW>
                    end
                end
            end
        end

        function [R, names] = rewardMatrixOver(model, spaceAggr)
            % [R, NAMES] = REWARDMATRIXOVER(MODEL, SPACEAGGR)
            % The (nrewards x nstates) matrix of the declared rewards evaluated
            % on the rows of SPACEAGGR, and their names in DECLARATION order.
            %
            % The reward map is a function of the AGGREGATE state row and of
            % nothing else, so the same evaluation serves whichever engine
            % enumerated the space. This is solver_ctmc_reward's inner loop,
            % kept identical down to the two calling conventions it accepts, so
            % a handle answers the same number under lang='cpp' as it does
            % natively -- the only thing that differs is which engine built the
            % space and the law it is weighted against.
            sn = model.getStruct(true);
            nodeToStationMap = configureDictionary('int32', 'int32');
            classToIndexMap = configureDictionary('int32', 'int32');
            for ind = 1:sn.nnodes
                if sn.isstation(ind)
                    nodeToStationMap(int32(ind)) = sn.nodeToStation(ind);
                end
            end
            for r = 1:sn.nclasses
                classToIndexMap(int32(r)) = r;
            end
            nRewards = numel(sn.reward);
            nstates = size(spaceAggr, 1);
            R = zeros(nRewards, nstates);
            names = cell(nRewards, 1);
            for r = 1:nRewards
                names{r} = sn.reward{r}.name;
                rewardFn = sn.reward{r}.fn;
                for s = 1:nstates
                    stateRow = spaceAggr(s, :);
                    rewardState = RewardState(stateRow, sn, nodeToStationMap, classToIndexMap);
                    try
                        R(r, s) = rewardFn(rewardState);
                    catch ME
                        try
                            R(r, s) = rewardFn(stateRow, sn);
                        catch
                            rethrow(ME);
                        end
                    end
                end
            end
        end

        function [R, names] = avgRewardLocally(solverName, model, options)
            % [R, NAMES] = AVGREWARDLOCALLY(SOLVERNAME, MODEL, OPTIONS)
            % E[r] for rewards no wire format can carry, against the C++ law.
            %
            % A FUNCTION HANDLE CANNOT CROSS THE WIRE, and there is nothing to
            % serialize it into -- but the reward is a function OF THE
            % STATIONARY LAW, and that law is line-cli's: pi and the aggregated
            % state space arrive through CPPLINE.generator. Applying the
            % caller's own handle to them therefore still answers under
            % lang='cpp': the engine that computed the chain, its stationary
            % distribution and its enumeration is the C++ one, and this method
            % only evaluates a map that no wire format can express. Refusing
            % instead left rewardModel_aggregation, rewardModel_mm1k and
            % rewardModel_multiclass -- whose rewards are handles -- unsolvable.
            %
            % EVERY reward is evaluated here, not just the unbridgeable ones:
            % -a reward answers for the serializable subset only, and splicing
            % two vectors computed over the same law adds nothing but a pairing
            % that can rotate.
            g = CPPLINE.generator(solverName, model, options);
            if isempty(g.pi) || isempty(g.spaceAggr)
                line_error('LINE:external:Cpp', 'CPPLINE', ['line-cli returned no stationary law for this model, ' ...
                    'so the reward(s) defined by a bare function handle cannot be evaluated ' ...
                    'against it.']);
            end
            if size(g.spaceAggr, 1) ~= numel(g.pi)
                line_error('LINE:external:Cpp', 'CPPLINE', sprintf(['line-cli returned a %d-entry stationary law ' ...
                    'over a %d-row aggregated state space; a reward cannot be paired with ' ...
                    'it.'], numel(g.pi), size(g.spaceAggr, 1)));
            end
            [Rmat, names] = CPPLINE.rewardMatrixOver(model, g.spaceAggr);
            R = Rmat * g.pi(:);
        end

        function [Rt, t, names] = tranRewardLocally(solverName, model, options, tspan)
            % [RT, T, NAMES] = TRANREWARDLOCALLY(SOLVERNAME, MODEL, OPTIONS, TSPAN)
            % E[r(X(t))] for rewards no wire format can carry, against the C++
            % transient law.
            %
            % The twin of avgRewardLocally, over pi(t) instead of pi: -a
            % tranprob integrates the forward equation ONCE from the model's own
            % initial distribution and returns the trajectory beside the
            % AGGREGATED labels its columns are indexed by, which is exactly the
            % pair the reward map needs.
            payload = CPPLINE.analysisViaCpp(solverName, model, options, 'tranprob', ...
                {'--tspan', sprintf('%.17g:%.17g', tspan(1), tspan(2))});
            t = [];
            if isfield(payload, 't')
                t = CPPLINE.jsonNumericList(payload.t)';
            end
            pit = [];
            if isfield(payload, 'pitAggr')
                pit = CPPLINE.rowsToMatrix(payload.pitAggr);
            end
            spaceAggr = [];
            if isfield(payload, 'labelsAggr')
                spaceAggr = CPPLINE.rowsToMatrix(payload.labelsAggr);
            end
            if isempty(t) || isempty(pit) || isempty(spaceAggr)
                line_error('LINE:external:Cpp', 'CPPLINE', ['line-cli returned no transient law for this model, ' ...
                    'so the reward(s) defined by a bare function handle cannot be evaluated ' ...
                    'against it.']);
            end
            if size(pit, 2) ~= size(spaceAggr, 1)
                line_error('LINE:external:Cpp', 'CPPLINE', sprintf(['line-cli returned a %d-column transient law ' ...
                    'over a %d-row aggregated state space; a reward cannot be paired with ' ...
                    'it.'], size(pit, 2), size(spaceAggr, 1)));
            end
            [Rmat, names] = CPPLINE.rewardMatrixOver(model, spaceAggr);
            E = pit * Rmat';   % (ntimes x nrewards)
            Rt = cell(numel(names), 1);
            for i = 1:numel(names)
                metricVal = struct();
                metricVal.t = t;
                metricVal.metric = E(:, i);
                metricVal.name = names{i};
                Rt{i} = metricVal;
            end
        end

        function [order, ok] = rewardWireOrder(model, names)
            % [ORDER, OK] = REWARDWIREORDER(MODEL, NAMES)
            % The permutation taking line-cli's answer back into DECLARATION
            % order.
            %
            % THE WIRE SORTS THE REWARDS; THE MODEL DOES NOT. linemodel_save
            % emits them in NAME order so the three writers byte-match, so
            % line-cli answers in that order while the native getter answers in
            % DECLARATION order. A caller pairing the values with its own
            % declaration list then reads every reward under the wrong name --
            % on rewardModel_templates a three-way rotation, not a numeric error.
            order = [];
            ok = false;
            if isempty(names) || ~isprop(model,'sn') || ~isfield(model.sn,'reward')
                return
            end
            if numel(model.sn.reward) ~= numel(names)
                return
            end
            order = zeros(numel(names),1);
            for i = 1:numel(model.sn.reward)
                pos = find(strcmp(names, model.sn.reward{i}.name), 1);
                if isempty(pos)
                    order = [];
                    return
                end
                order(i) = pos;
            end
            ok = true;
        end

        function g = generator(solverName, model, options)
            % G = GENERATOR(SOLVERNAME, MODEL, OPTIONS)
            % The CTMC generator, state spaces and stationary law, as a struct
            % with fields infGen, space, spaceAggr, pi and eventFilt.
            %
            % TWO INVOCATIONS, ONE PER GETTER: -a gen is getGenerator and
            % -a states is getStateSpace, and line-cli keeps them apart because
            % they are different getters. The bridge asks for both and CHECKS
            % THAT THEY AGREE on the state count before pairing Q with pi. An
            % unchecked pairing is the one way this goes wrong in silence: a Q
            % from one enumeration indexed by another's states is not a chain,
            % and every consumer reading a row of the space would read the wrong
            % state rather than get an error.
            gen = CPPLINE.analysisViaCpp(solverName, model, options, 'gen');
            st = CPPLINE.analysisViaCpp(solverName, model, options, 'states');
            n = 0;
            if isfield(gen, 'size')
                n = double(gen.size);
            end
            space = [];
            if isfield(st, 'space')
                space = double(st.space);
            end
            if size(space, 1) ~= n
                line_error('LINE:external:Cpp', 'CPPLINE', sprintf(['line-cli returned a %d-state generator and a ' ...
                    '%d-row state space for the same model; they cannot be paired.'], ...
                    n, size(space, 1)));
            end
            g.infGen = CPPLINE.denseFromTriplets(gen, n);
            g.space = space;
            g.spaceAggr = [];
            if isfield(st, 'spaceAggr')
                g.spaceAggr = double(st.spaceAggr);
            end
            g.pi = [];
            if isfield(st, 'pi')
                g.pi = CPPLINE.jsonNumericList(st.pi)';
            end
            % PER-STATEFUL-NODE COLUMN WIDTHS of the flat space (`-a states`,
            % key NodeWidths). They are what makes a flat row decodable, and
            % they are what GETSTATESPACE slices its second output by, exactly
            % as the native tail does. Absent from an older line-cli, in which
            % case the slicing is refused by name rather than guessed.
            g.nodeWidths = [];
            if isfield(st, 'NodeWidths')
                g.nodeWidths = CPPLINE.jsonNumericList(st.NodeWidths);
            end
            g.eventFilt = {};
            if isfield(gen, 'sync')
                sync = gen.sync;
                if isstruct(sync)
                    sync = num2cell(sync);
                end
                g.eventFilt = cell(1, numel(sync));
                for k = 1:numel(sync)
                    g.eventFilt{k} = CPPLINE.denseFromTriplets(sync{k}, n);
                end
            end
            % Derived START/PREEMPT filtrations, sent as their own keys: they
            % ride on the same arcs as the synchronizations above, so they are
            % kept out of eventFilt (which callers sum as D1). Absent from an
            % older line-cli, in which case the accessors report that this
            % generator carries none rather than reporting zeros as measured.
            g.auxFilt = [];
            if isfield(gen, 'startFilt') || isfield(gen, 'preemptFilt')
                g.auxFilt.start = CPPLINE.auxFiltFromPayload(gen, 'startFilt', n);
                g.auxFilt.preempt = CPPLINE.auxFiltFromPayload(gen, 'preemptFilt', n);
            end
        end

        function doc = exportODEs(solverName, model, options, notation)
            % DOC = EXPORTODES(SOLVERNAME, MODEL, OPTIONS, NOTATION)
            % The LaTeX document of the fluid drift, from -a odes. NOTATION is
            % 'scalar' or 'matrix' and REACHES the C++ exporter, so 'matrix'
            % returns the matrix document and not the scalar one under another
            % name.
            if nargin < 4 || isempty(notation)
                notation = 'scalar';
            end
            payload = CPPLINE.analysisViaCpp(solverName, model, options, 'odes', ...
                {'--notation', char(notation)});
            if ~isfield(payload, 'latex')
                line_error('LINE:external:Cpp', 'CPPLINE', 'line-cli''s -a odes payload carries no ''latex'' field.');
            end
            doc = char(payload.latex);
        end

        %% ---- random environment (Environment) -----------------------------

        function [QN, UN, TN, runtime] = getEnvAvg(env, refModel, options)
            % [QN,UN,TN,RUNTIME] = GETENVAVG(ENV, REFMODEL, OPTIONS)
            % Delegate a random-environment solve to line-cli's -s env arm.
            % ENV is the Environment, REFMODEL the stage model whose station and
            % class indexing the returned matrices carry.
            %
            % RN and AN are NOT returned: @SolverENV/getEnsembleAvg defines them
            % as NaN because the environment analyzer computes no response time,
            % and the CLI emits nan for the same reason.
            Tstart = tic;
            binary = CPPLINE.findLineCli();

            tmpDir = tempname;
            if ~mkdir(tmpDir)
                line_error('LINE:external:FileSystem', 'CPPLINE', sprintf('could not create the temporary directory ''%s''.', tmpDir));
            end
            cleaner = onCleanup(@() CPPLINE.rmdirQuiet(tmpDir)); %#ok<NASGU>
            modelPath = fullfile(tmpDir, 'model.json');
            linemodel_save(env, modelPath);
            if exist(modelPath, 'file') ~= 2
                line_error('LINE:internal:Invariant', 'CPPLINE', 'linemodel_save did not write a model.json for the C++ environment solver.');
            end

            args = {'-f', modelPath, '-i', 'json', '-s', 'env', '-a', 'avg', '-o', 'json'};
            if isstruct(options) && isfield(options, 'method') && ~isempty(options.method) && ...
                    ~strcmp(char(options.method), 'default')
                args = [args, {'--method', char(options.method)}];
            end
            if isstruct(options) && isfield(options, 'arith') && ~isempty(options.arith) && ...
                    ~strcmpi(char(options.arith), 'double')
                args = [args, {'--arith', char(options.arith)}];
            end
            % THE STAGE HORIZON, which @SolverENV passes in options.stagetimespan
            % because it lives on the STAGE SOLVER and not on the ensemble. Left
            % unstated the engine integrates to its own default 100, so the exit
            % averages are a different quadrature -- 6e-3 relative on
            % renv_twostages_repairmen, whose stages ask for [0,1e3].
            % WHICH SOLVER RUNS EACH STAGE. model.json carries the stage
            % Networks and the transition process, and the ensemble's solver
            % choice lives on the SolverENV; the engine defaults to the fluid
            % transient, so an ensemble built on SolverCTMC stages had to be
            % refused outright until this crossed. A cutoff travels with it,
            % since an open stage's chain has to be truncated somewhere.
            if isstruct(options) && isfield(options, 'stagesolver') && ...
                    ~isempty(options.stagesolver)
                args = [args, {'--stage-solver', char(options.stagesolver)}];
                if isfield(options, 'stagecutoff') && ~isempty(options.stagecutoff) && ...
                        isfinite(options.stagecutoff)
                    args = [args, {'--cutoff', sprintf('%d', round(options.stagecutoff))}];
                end
            end
            if isstruct(options) && isfield(options, 'stagetimespan')
                ts = options.stagetimespan;
                if numel(ts) >= 2 && all(isfinite(ts(1:2))) && ts(2) > ts(1)
                    args = [args, {'--tspan', sprintf('%.17g:%.17g', ts(1), ts(2))}];
                end
            end
            % THE OUTER FIXED POINT'S STOPPING RULE. Where it stops is part of
            % the answer: renv_fourstages_repairmen states iter_tol=0.05, which
            % stops after 4 sweeps at Queue1 Tput 1.00048, while the engine's own
            % 1e-4 takes 7 and lands on 1.00001, a 4.7e-4 miss on a 3e-4
            % allowance. Both are always resolved here, so both always cross.
            if isstruct(options) && isfield(options, 'iter_tol') && ~isempty(options.iter_tol)
                args = [args, {'--iter_tol', sprintf('%.17g', options.iter_tol)}];
            end
            if isstruct(options) && isfield(options, 'iter_max') && ~isempty(options.iter_max) && ...
                    isfinite(options.iter_max) && options.iter_max > 0
                args = [args, {'--iter_max', sprintf('%d', round(options.iter_max))}];
            end
            % THE CTMC STAGES' TRANSIENT INTEGRATOR, sent only when every stage
            % states stiff=false (the engine default is stiff): on
            % renv_threestages_repairmen the stiff path moves Queue2 Tput from
            % 1.474747 to 1.474214.
            if isstruct(options) && isfield(options, 'stagestiff') && ~isempty(options.stagestiff) && ...
                    ~options.stagestiff
                args = [args, {'--stiff', 'false'}];
            end
            args = [args, CPPLINE.configFlags(options, 'ENV', {})];
            results = CPPLINE.runLineCli(binary, args);
            sn = refModel.getStruct();
            [QN, UN, ~, TN] = CPPLINE.avgMatrices(results, sn);
            runtime = toc(Tstart);
        end

        %% ---- LayeredNetwork (LQN) ----------------------------------------

        function [QN, UN, RN, TN, AN, WN, runtime] = getEnsembleAvg(solver, options)
            % [QN,UN,RN,TN,AN,WN,RUNTIME] = GETENSEMBLEAVG(SOLVER, OPTIONS)
            % Delegate a layered getEnsembleAvg() to line-cli, returning the
            % per-LQN-element metric column vectors the MATLAB SolverLN uses.
            %
            % ONE subprocess solves the whole ensemble: letting the MATLAB fixed
            % point run and dispatching each layer separately would spawn one
            % process per layer per iteration.
            Tstart = tic;
            results = CPPLINE.solveLqnViaCpp(solver, options);
            lqn = solver.lqn;
            nidx = numel(lqn.names);
            QN = nan(nidx, 1); UN = nan(nidx, 1); RN = nan(nidx, 1);
            TN = nan(nidx, 1); AN = nan(nidx, 1); WN = nan(nidx, 1);

            if ~isstruct(results) || ~isfield(results, 'rows')
                line_error('LINE:external:Cpp', 'CPPLINE', 'line-cli did not return a layered AvgTable.');
            end
            rows = results.rows;
            if isstruct(rows)
                rows = num2cell(rows);
            end

            % ROWS ARE REORDERED INTO LQN INDEX ORDER, KEYED BY NAME. The two
            % orders are NOT the same: line-cli indexes the elements as the
            % .lqnx declares them, which groups tasks under their processor,
            % while the MATLAB struct numbers tasks in declaration order. On a
            % model whose tasks are declared in one order and hosted in another
            % the two tables carry the same numbers against different rows.
            idxOfName = configureDictionary('string', 'double');
            for idx = 1:nidx
                idxOfName(string(lqn.names{idx})) = idx;
            end
            for k = 1:numel(rows)
                r = rows{k};
                nm = string(r.node);
                if ~isKey(idxOfName, nm)
                    continue
                end
                idx = idxOfName(nm);
                QN(idx) = CPPLINE.jsonScalar(r, 'QLen');
                UN(idx) = CPPLINE.jsonScalar(r, 'Util');
                RN(idx) = CPPLINE.jsonScalar(r, 'RespT');
                WN(idx) = CPPLINE.jsonScalar(r, 'ResidT');
                TN(idx) = CPPLINE.jsonScalar(r, 'Tput');
                % AN stays NaN: the C++ layered result has no arrival-rate
                % vector, and neither does the MATLAB layered table, so the two
                % agree by construction rather than by omission.
            end
            runtime = toc(Tstart);
        end

        function [SensTable, sens] = lnSensTable(solver, options, callArgs)
            % [SENSTABLE, SENS] = LNSENSTABLE(SOLVER, OPTIONS, CALLARGS)
            % The -s ln -a sens table as getSensitivityTable returns it: Layer, Station,
            % JobClass, dTput_dRate, dRespT_dRate, dQLen_dRate, dUtil_dRate. CALLARGS is the
            % getter's name-value list ('method', 'step', 'scheme'); SENS is empty, the
            % per-layer second outputs having no wire form. SOLVER is the SolverLN.
            flags = {};
            for k = 1:2:numel(callArgs)
                key = lower(char(string(callArgs{k})));
                val = callArgs{k+1};
                switch key
                    case 'method'
                        if ~strcmpi(char(string(val)), 'auto')
                            flags = [flags, {'--sens-method', char(string(val))}]; %#ok<AGROW>
                        end
                    case 'scheme'
                        if ~strcmpi(char(string(val)), 'forward')
                            flags = [flags, {'--sens-scheme', char(string(val))}]; %#ok<AGROW>
                        end
                    case 'step'
                        if ~isempty(val)
                            flags = [flags, {'--sens-step', sprintf('%.17g', val)}]; %#ok<AGROW>
                        end
                end
            end
            results = CPPLINE.solveLqnViaCpp(solver, options, 'sens', flags);
            if ~isstruct(results) || ~isfield(results, 'rows')
                line_error('LINE:external:Cpp', 'CPPLINE', 'line-cli did not return a layered sensitivity table.');
            end
            rows = results.rows;
            if isstruct(rows)
                rows = num2cell(rows);
            end
            n = numel(rows);
            Layer = strings(n, 1); Station = strings(n, 1); JobClass = strings(n, 1);
            dT = nan(n, 1); dR = nan(n, 1); dQ = nan(n, 1); dU = nan(n, 1);
            for k = 1:n
                r = rows{k};
                Layer(k) = string(r.Layer); Station(k) = string(r.Station);
                JobClass(k) = string(r.JobClass);
                dT(k) = CPPLINE.jsonScalar(r, 'dTput_dRate');
                dR(k) = CPPLINE.jsonScalar(r, 'dRespT_dRate');
                dQ(k) = CPPLINE.jsonScalar(r, 'dQLen_dRate');
                dU(k) = CPPLINE.jsonScalar(r, 'dUtil_dRate');
            end
            SensTable = table(Layer, Station, JobClass, dT, dR, dQ, dU, 'VariableNames', ...
                {'Layer','Station','JobClass','dTput_dRate','dRespT_dRate','dQLen_dRate','dUtil_dRate'});
            sens = {};
        end

        function results = solveLqnViaCpp(solver, options, analysis, extraArgs)
            % RESULTS = SOLVELQNVIACPP(SOLVER, OPTIONS)
            % Serialize the SolverLN's LayeredNetwork, run line-cli on it and
            % return the parsed object. The wire format is .lqnx unless that
            % would drop a non-reference task's think time, in which case the
            % model.json interchange carries it instead -- see lqnxLossyTasks.
            if nargin < 3 || isempty(analysis)
                analysis = 'avg';
            end
            if nargin < 4
                extraArgs = {};
            end
            binary = CPPLINE.findLineCli();
            model = solver.model;
            lossy = CPPLINE.lqnxLossyTasks(solver);
            [layerSolver, layerProbe] = CPPLINE.lnLayerSolver(solver);

            arith = '';
            if isstruct(options) && isfield(options, 'arith') && ~isempty(options.arith)
                arith = char(options.arith);
            end
            if ~isempty(arith) && ~strcmpi(arith, 'double') && strcmp(layerSolver, 'fluid')
                % line-cli refuses this itself; naming it here says which of the
                % two settings has to change.
                line_error('LINE:unsupported:Backend', 'CPPLINE', sprintf(['the C++ fluid layer solver is ' ...
                    'double-precision only; arith=''%s'' cannot be combined with Fluid ' ...
                    'layers.'], arith));
            end

            tmpDir = tempname;
            if ~mkdir(tmpDir)
                line_error('LINE:external:FileSystem', 'CPPLINE', sprintf('could not create the temporary directory ''%s''.', tmpDir));
            end
            cleaner = onCleanup(@() CPPLINE.rmdirQuiet(tmpDir)); %#ok<NASGU>
            if isempty(lossy)
                modelPath = fullfile(tmpDir, 'model.lqnx');
                model.writeXML(modelPath);
                if exist(modelPath, 'file') ~= 2
                    line_error('LINE:internal:Invariant', 'CPPLINE', 'writeXML did not write a model.lqnx for the C++ layered solver.');
                end
                fmtArgs = {'-i', 'lqnx'};
            else
                % No -i: line-cli takes the layered path off the document's own
                % type, and naming -i json would send it to the Network reader.
                modelPath = fullfile(tmpDir, 'model.json');
                linemodel_save(model, modelPath);
                if exist(modelPath, 'file') ~= 2
                    line_error('LINE:internal:Invariant', 'CPPLINE', 'linemodel_save did not write a model.json for the C++ layered solver.');
                end
                fmtArgs = {};
            end

            % -s ln and -s ln.mva are the same engine in line-cli (the layer
            % solver comes from --layer-solver, not from the token), so the
            % token stays 'ln' and the layer engine is stated once, explicitly.
            args = [{'-f', modelPath}, fmtArgs, {'-s', 'ln', '-a', analysis, '-o', 'json', ...
                '--layer-solver', layerSolver}, extraArgs];
            if ~isempty(arith) && ~strcmpi(arith, 'double')
                args = [args, {'--arith', arith}];
            end
            args = [args, CPPLINE.lnKnobs(options)];
            if any(strcmp(layerSolver, {'ssa', 'ldes', 'jmt'}))
                % A SIMULATED layer has a run length and a stream. The run length
                % is the FACTORY's (the layer solver's own options.samples), the
                % stream is SolverLN's: pre() reseeds each stochastic layer from
                % options.seed, and line-cli applies the same schedule to ldes/jmt.
                if ~isempty(layerProbe) && isprop(layerProbe, 'options') && ...
                        isfield(layerProbe.options, 'samples') && ~isempty(layerProbe.options.samples) && ...
                        isfinite(layerProbe.options.samples) && layerProbe.options.samples > 0
                    args = [args, {'--samples', sprintf('%d', round(layerProbe.options.samples))}];
                end
                if isstruct(options) && isfield(options, 'seed') && ~isempty(options.seed) && options.seed > 0
                    args = [args, {'--seed', sprintf('%d', round(options.seed))}];
                end
            end
            results = CPPLINE.runLineCli(binary, args);
        end

        function [layerSolver, probe] = lnLayerSolver(solver)
            % [LAYERSOLVER, PROBE] = LNLAYERSOLVER(SOLVER)
            % Resolve --layer-solver from the layer solver the MATLAB SolverLN
            % was built with, refusing anything the port has no layer engine
            % for. The layer solver is what the fixed point is a fixed point
            % of, so substituting MVA for a CTMC layer answers a different
            % question. NC, SSA, MAM, CTMC, LDES and JMT layers ARE carried
            % (solve_layer_nc, _ssa, _mam, _ctmc, _ldes, _jmt in solver_ln.h);
            % refusing NC/SSA here was a stale claim that left lqn_twotasks and
            % lqn_ofbiz with no table at all. PROBE is the factory's solver on a
            % probe network, whose options carry a simulated layer's run length.
            layerSolver = 'mva';
            name = '';
            probe = [];
            if isprop(solver, 'solverFactory') && ~isempty(solver.solverFactory) && ...
                    isa(solver.solverFactory, 'function_handle')
                probe = solver.solverFactory(CPPLINE.probeNetwork());
                name = class(probe);
            end
            if isempty(name)
                % No factory recorded: the MATLAB default layer engine is MVA.
                return
            end
            short = upper(name);
            if strncmp(short, 'SOLVER', 6)
                short = short(7:end);
            end
            switch short
                case 'MVA'
                    layerSolver = 'mva';
                case {'FLD', 'FLUID'}
                    layerSolver = 'fluid';
                case {'NC', 'COMOM'}
                    layerSolver = 'nc';
                case 'SSA'
                    layerSolver = 'ssa';
                case 'MAM'
                    layerSolver = 'mam';
                case 'CTMC'
                    layerSolver = 'ctmc';
                case 'LDES'
                    layerSolver = 'ldes';
                case 'JMT'
                    layerSolver = 'jmt';
                otherwise
                    line_error('LINE:unsupported:Backend', 'CPPLINE', sprintf(['lang=''cpp'' runs the LQN layers under ' ...
                        'SolverMVA, SolverNC, SolverFluid, SolverSSA, SolverMAM, SolverCTMC, SolverLDES or SolverJMT; this SolverLN builds ' ...
                        'a ''%s'' layer solver, which the C++ port has no layered engine ' ...
                        'for. Solve it with lang=''matlab'', or build the SolverLN with one ' ...
                        'of those layer factories.'], name));
            end
        end

        function offenders = lqnxLossyTasks(solver)
            % OFFENDERS = LQNXLOSSYTASKS(SOLVER)
            % Name the tasks whose think time an .lqnx serialization of this
            % model would drop, i.e. the non-reference ones that carry one.
            %
            % The lqnx schema accepts think time on a REFERENCE task only, and
            % writeXML reports the loss and writes the file anyway (lqns would
            % reject it otherwise). LINE nonetheless gives a non-reference
            % task's think time to its callers as a delay, so a model carrying
            % one solves to DIFFERENT numbers through that transport: on
            % gallery_lqn_basic, T3's think time caps its throughput at
            % multiplicity/think = 25/4 and drops it from 66.4 to 6.22. A
            % non-empty return therefore does not refuse the solve -- it routes
            % it through linemodel_save, whose reader takes think time on any
            % task.
            model = solver.model;
            offenders = {};
            for t = 1:numel(model.tasks)
                task = model.tasks{t};
                if SchedStrategy.fromText(task.scheduling) == SchedStrategy.REF
                    continue
                end
                if ~isempty(task.thinkTimeMean) && task.thinkTimeMean > 0
                    offenders{end+1} = task.name; %#ok<AGROW>
                end
            end
        end

    end
end

function x = local_null_nan(v, n)
% A jsondecode'd numeric array as a row, a JSON null (an empty cell entry, or a whole
% null row) read as NaN; N is the width a whole null row stands for.
if isempty(v)
    x = NaN(1, n);
elseif iscell(v)
    x = NaN(1, numel(v));
    for k = 1:numel(v)
        if ~isempty(v{k})
            x(k) = double(v{k}(1));
        end
    end
else
    x = double(v(:)');
end
end
