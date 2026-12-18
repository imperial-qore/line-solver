classdef CppBackend < LineBackend
    % CPPBACKEND  lang='cpp': the C++ line-cli, as a subprocess via CPPLINE.
    %
    % getAvg serves the steady-state averages from runAnalyzerPreamble. Every
    % other method is a getter served through LineBackend.serve: the method list
    % below IS what lang='cpp' answers beyond the averages, and a method that
    % only calls CPPLINE.cppUnsupported is a getter the port refuses by name
    % rather than one it leaves to MATLAB. A getter with no method here runs its
    % MATLAB body under lang='cpp'.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties (Constant)
        lang = 'cpp';
        dispatchEarly = true;
        servesGetAvg = false;
    end

    methods
        function res = getAvg(~, solver, options, varargin)
            % RES = GETAVG(SELF, SOLVER, OPTIONS) solve with line-cli -s <solver>;
            % per-chain metrics are not carried.
            token = CPPLINE.solverToken(solver.name);
            if strcmp(token, 'nc') && ~isempty(CppBackend.highvarFlags(options))
                % SolverNC's options.config.highvar travels as line-cli --highvar,
                % which is the CALL's own flag here (the config schema places no
                % cpp flag for it, so CPPLINE.configFlags does not send it).
                Tstart = tic;
                results = CPPLINE.solveViaCpp(solver.name, solver.model, options, 'avg', ...
                    CppBackend.highvarFlags(options));
                sn = solver.model.getStruct();
                [QN,UN,RN,TN,AN,WN] = CPPLINE.avgMatrices(results, sn);
                CPPLINE.restoreCacheResults(results, solver.model);
                runtime = toc(Tstart);
                method = '';
                if isfield(results, 'method')
                    method = char(results.method);
                end
                res = LineBackend.avgResult(QN,UN,RN,TN,AN,WN,[],[],runtime, ...
                    LineBackend.resolvedMethod(options.method, method),NaN);
                return
            end
            if ~strcmp(token, 'ssa')
                [QN,UN,RN,TN,AN,WN,runtime,method] = CPPLINE.getAvg(solver.name, solver.model, options);
                res = LineBackend.avgResult(QN,UN,RN,TN,AN,WN,[],[],runtime, ...
                    LineBackend.resolvedMethod(options.method, method),NaN);
                return
            end
            % SolverSSA: the same steps as CPPLINE.getAvg, keeping the payload so
            % that its batch-means `CI` block (sent when options.confint asks for
            % it) reaches setAvgResultsCI, as the native runAnalyzer stores QNCI..WNCI.
            Tstart = tic;
            results = CPPLINE.solveViaCpp(solver.name, solver.model, options, 'avg');
            sn = solver.model.getStruct();
            [QN,UN,RN,TN,AN,WN] = CPPLINE.avgMatrices(results, sn);
            CPPLINE.restoreCacheResults(results, solver.model);
            runtime = toc(Tstart);
            method = '';
            if isfield(results, 'method')
                method = char(results.method);
            end
            res = LineBackend.avgResult(QN,UN,RN,TN,AN,WN,[],[],runtime, ...
                LineBackend.resolvedMethod(options.method, method),NaN);
            confintEnabled = false;
            if isfield(options, 'confint') && ~isempty(options.confint)
                confintEnabled = Solver.parseConfInt(options.confint);
            end
            if confintEnabled && isfield(results.avg, 'CI')
                res.CI = CppBackend.ssaAvgCI(results.avg.CI, sn);
            end
        end

        %% Shared by every solver that reaches them

        function getTranAvg(~, solver)
            % Store the transient tables of `-s <solver> -a tran` where the
            % native path stores its own; @NetworkSolver/getTranAvg then wraps
            % them into metricVal structs, so the wrapping has ONE
            % implementation whichever engine produced the series.
            %
            % `-s ctmc -a tran` is the transient MEANS, computed by the same
            % analyzer that produces the occupancy and reported beside it since
            % 2026-08-11. A state PRIOR over several rows is not refused either:
            % solver_ctmc_transient_analyzer seeds
            % analyzer_detail::init_state_distribution, the product of the
            % declared per-node priors over the enumerated space, and integrates
            % ONCE from that mixture -- which is the reference's weighted sum over
            % the support, since every quantity it reports is linear in pi(t) and
            % pi(t) in pi(0). See CPPLINE.assertSingleState for the arms that do
            % still seed one state. The fluid port integrates the same ODE system
            % over the same horizon, and the MAM port runs the same ldqbd
            % Taylor-series analysis held to the same single-class precondition.
            [Qcpp, Ucpp, Tcpp] = CPPLINE.tranAvg(solver.name, solver.model, solver.options);
            empt = cell(size(Qcpp));
            solver.setTranAvgResults(Qcpp, Ucpp, empt, Tcpp, empt, empt, 0);
        end

        function RD = getCdfRespT(~, solver)
            % The response-time law from `-a cdf`: CTMC's tagged-chain law, and the fluid
            % passage-time law as an APH fit to the passage time LSODA integrates. Each is
            % the quantity the MATLAB getter builds, so the two are comparable curve for
            % curve; recomputing it there would report a MATLAB integration as a C++ one.
            RD = CPPLINE.cdfRespT(solver.name, solver.model, solver.options);
        end

        function lNormConst = getProbNormConstAggr(~, solver)
            lNormConst = CPPLINE.normConstAggr(solver.name, solver.model, solver.options);
        end

        function Pn = getProbSys(~, solver)
            % -a prob; a state prior over several rows is refused by name.
            CPPLINE.assertSingleState(solver.name, 'getProbSys', solver.model);
            Pn = CPPLINE.probAggr(solver.name, solver.model, solver.options).ProbSys;
        end

        function Pn = getProbSysAggr(~, solver)
            % -a prob; a state prior over several rows is refused by name.
            CPPLINE.assertSingleState(solver.name, 'getProbSysAggr', solver.model);
            Pn = CPPLINE.probAggr(solver.name, solver.model, solver.options).ProbSysAggr;
        end

        function S = sample(~, solver, node, numEvents)
            % The trajectory is the C++ engine's; a markActivePassive
            % rearrangement of the event cell applies to it unchanged.
            S = CPPLINE.nodeSamplePath(solver.name, solver.model, solver.options, node, numEvents, false);
        end

        function S = sampleAggr(~, solver, node, numEvents)
            S = CPPLINE.nodeSamplePath(solver.name, solver.model, solver.options, node, numEvents, true);
        end

        function S = sampleSys(~, solver, numEvents)
            % A chain given directly to SolverCTMC is not a Network, so
            % linemodel_save has nothing to write for it; only the network case
            % routes.
            CppBackend.refuseChain(solver, 'sampleSys');
            S = CPPLINE.sysSamplePath(solver.name, solver.model, solver.options, numEvents, false);
        end

        function S = sampleSysAggr(~, solver, numEvents)
            S = CPPLINE.sysSamplePath(solver.name, solver.model, solver.options, numEvents, true);
        end

        % SolverSSA asks for the ssa-prefixed names (as for ssaGetProb*), so a
        % backend can serve SSA's sample paths without also claiming CTMC's;
        % here both solvers go to the same line-cli sampler.

        function S = ssaSample(self, solver, node, numEvents)
            S = self.sample(solver, node, numEvents);
        end

        function S = ssaSampleAggr(self, solver, node, numEvents)
            if nargin < 4
                numEvents = solver.options.samples;
            end
            S = self.sampleAggr(solver, node, numEvents);
        end

        function S = ssaSampleSys(self, solver, numEvents)
            S = self.sampleSys(solver, numEvents);
        end

        function S = ssaSampleSysAggr(self, solver, numEvents)
            S = self.sampleSysAggr(solver, numEvents);
        end

        %% SolverCTMC

        function [R, names] = ctmcGetAvgReward(~, solver)
            % -a reward. Only a reward built from a Reward.* template crosses the wire; a
            % bare function handle has no serializable form and linemodel_save refuses to
            % emit one, naming it.
            [R, names] = CPPLINE.avgReward(solver.name, solver.model, solver.options);
            solver.result.Reward.steadyState = R;
            solver.result.Reward.names = names;
        end

        function [Rt, t, names] = ctmcGetTranReward(~, solver, rewardName)
            % -a tranreward, which integrates E[r(X(t))] over the same horizon on the same
            % generator.
            [Rt, t, names] = CPPLINE.tranReward(solver.name, solver.model, solver.options, rewardName);
        end

        function RD = ctmcGetCdfSysRespT(~, solver)
            % The per-chain system law, computed in the SAME -a cdf payload as the
            % per-station curves (solve_ctmc_cdf calls both solver_ctmc_cdf_respt and
            % solver_ctmc_cdf_sys_respt off one tagged-chain solve).
            RD = CPPLINE.cdfSysRespT(solver.name, solver.model, solver.options);
        end

        function [RD, out] = ctmcGetCdfFirstPassT(~, solver, resolve, tset)
            % -a firstpasst. The state sets cross the boundary as STATE ROWS, not
            % row indices: the C++ engine does not purge vanishing states, so the
            % two enumerations need not agree row for row, while a state row
            % resolves by content in either space. RESOLVE(n) returns the A, B and
            % taboo C row indices against an n-state space, as the getter
            % resolves them; TSET is the caller's grid, empty for the default.
            T0 = tic;
            space = solver.getStateSpace();
            n = size(space,1);
            [Aidx, Bidx, Cidx] = resolve(n);
            [RD, out] = CPPLINE.cdfFirstPassT(solver.name, solver.model, solver.options, ...
                space(Aidx,:), space(Bidx,:), space(Cidx,:), tset);
            out.source = Aidx;
            out.target = Bidx;
            out.taboo = Cidx;
            out.runtime = toc(T0);
        end

        function [m, mall, p] = ctmcGetFirstPassTMoments(~, solver, resolve, nmax)
            % -a firstpasstmom, with the state sets sent as STATE ROWS for the
            % reason given in ctmcGetCdfFirstPassT.
            space = solver.getStateSpace();
            n = size(space, 1);
            [Aidx, Bidx, Cidx] = resolve(n);
            if isempty(Bidx)
                line_error('LINE:input:Argument', 'getFirstPassTMoments', 'The target state set B is empty: a first passage time into no state is undefined.');
            end
            [m, mall, p] = CPPLINE.firstPassTMoments(solver.name, solver.model, solver.options, ...
                space(Aidx, :), space(Bidx, :), nmax, space(Cidx, :));
        end

        function [infGen, eventFilt, ev] = ctmcGetGenerator(~, solver)
            % -a gen plus -a states, never the MATLAB state-space generator: returning
            % MATLAB's chain here would label a MATLAB enumeration as a C++ one, and every
            % CTMC getter reads it.
            if isempty(solver.result) || ~isfield(solver.result,'infGen')
                g = CPPLINE.generator(solver.name, solver.model, solver.options);
                solver.result.infGen = g.infGen;
                solver.result.space = g.space;
                solver.result.spaceAggr = g.spaceAggr;
                % The C++ sends a state as its per-node block widths and not the
                % split matrices; slicing the space here would be this bridge
                % deciding what a node's block is, so the local spaces are left
                % unset rather than guessed.
                solver.result.nodeSpace = {};
                solver.result.eventFilt = g.eventFilt;
                % Present only when the C++ CLI sent the derived filtrations; left
                % empty otherwise, so the accessors say they are unavailable
                % rather than reporting an all-zero rate as if it had been measured.
                if isfield(g,'auxFilt') && ~isempty(g.auxFilt)
                    solver.result.auxFilt = g.auxFilt;
                end
                solver.result.pi = g.pi;
            end
            infGen = solver.result.infGen;
            eventFilt = solver.result.eventFilt;
            % The filtration is returned in the CLI's synchronization order.
            % Handing back sn.sync alongside it is only correct if the two
            % enumerate the same events, so the counts are CHECKED: a mismatched
            % pairing would label one engine's filtration matrix with another
            % engine's event descriptor.
            ev = solver.getStruct.sync;
            if numel(ev) ~= numel(eventFilt)
                line_error('LINE:external:Cpp', 'getGenerator', sprintf(['line-cli returned %d event filtration matrices ' ...
                    'where the MATLAB struct declares %d synchronizations; the two event ' ...
                    'enumerations cannot be paired. Use lang=''matlab'' for getGenerator on ' ...
                    'this model.'], numel(eventFilt), numel(ev)));
            end
        end

        function [stateSpace, localStateSpace] = ctmcGetStateSpace(~, solver, nout)
            % -a states. The PER-NODE COLUMN WIDTHS ride with it (key NodeWidths), so the
            % second output is sliced off the flat space exactly as the native getter slices
            % it: one column block per stateful node, every row kept. Returning {stateSpace}
            % instead -- one cell holding the whole space -- handed a caller indexing it per
            % node the GLOBAL space for every node, and any caller reaching past the first
            % cell (tut03_repairmen does) died on "Index exceeds the number of array
            % elements". NOUT is the getter's nargout: only a caller asking for the local
            % spaces needs the widths.
            g = CppBackend.storeGenerator(solver);
            stateSpace = g.space;
            if nout > 1 && isempty(g.nodeWidths)
                line_error('LINE:external:Cpp', 'getStateSpace', ['line-cli returned this state space without NodeWidths, so its ' ...
                    'per-node local spaces cannot be sliced from it. Rebuild common/line-cli from this tree.']);
            end
            if ~isempty(g.nodeWidths) && sum(g.nodeWidths) ~= size(stateSpace, 2)
                line_error('LINE:external:Cpp', 'getStateSpace', sprintf(['line-cli returned NodeWidths summing to %d for a state ' ...
                    'space %d columns wide; the two describe different enumerations.'], ...
                    sum(g.nodeWidths), size(stateSpace, 2)));
            end
            localStateSpace = cell(1, numel(g.nodeWidths));
            shift = 1;
            for i = 1:numel(g.nodeWidths)
                localStateSpace{i} = stateSpace(:, shift:(shift + g.nodeWidths(i) - 1));
                shift = shift + g.nodeWidths(i);
            end
        end

        function stateSpaceAggr = ctmcGetStateSpaceAggr(~, solver)
            % The aggregate space off the same -a states payload the space and the
            % stationary law come from, so the three are one enumeration.
            g = CppBackend.storeGenerator(solver);
            stateSpaceAggr = g.spaceAggr;
        end

        function Pnir = ctmcGetProb(~, solver, node, varargin)
            % The Prob column of -a prob, the DETAILED marginal (phases and buffer
            % arrangement included) of the state the model carries; a state prior over
            % several rows is refused by name (CPPLINE.assertSingleState). A STATE NAMED IN
            % THE CALL is refused too: `-a prob` takes no per-call state, so serving one
            % would mean writing it onto the caller's model first.
            CppBackend.refuseCallState(solver, 'getProb(node, state)', varargin, ...
                'the marginal at the state', 'one');
            CPPLINE.assertSingleState(solver.name, 'getProb', solver.model);
            if ~isnumeric(node), istc = node.index; else, istc = node; end
            Pnir = CPPLINE.probEntry(CPPLINE.probAggr(solver.name, solver.model, solver.options), ...
                'Prob', istc, solver.name, 'getProb');
        end

        function Pnir = ctmcGetProbAggr(~, solver, ist)
            % -a prob; a state prior over several rows is refused by name.
            CPPLINE.assertSingleState(solver.name, 'getProbAggr', solver.model);
            if ~isnumeric(ist), istc = ist.index; else, istc = ist; end
            Pnir = CPPLINE.probEntry(CPPLINE.probAggr(solver.name, solver.model, solver.options), ...
                'ProbAggr', istc, solver.name, 'getProbAggr');
        end

        function [Pi_t, SSnode] = ctmcGetTranProb(~, solver, node)
            [Pi_t, SSnode] = CPPLINE.tranProb(solver.name, solver.model, solver.options, node.index, false);
        end

        function [Pi_t, SSnode_a] = ctmcGetTranProbAggr(~, solver, node)
            [Pi_t, SSnode_a] = CPPLINE.tranProb(solver.name, solver.model, solver.options, node.index, true);
        end

        function [Pi_t, SSsys] = ctmcGetTranProbSys(~, solver)
            % A CHAIN HAS NO MODEL TO SERIALIZE: isChainSolver means the caller
            % handed SolverCTMC a bare generator rather than a Network, and
            % linemodel_save has nothing to write for it.
            CppBackend.refuseChain(solver, 'getTranProbSys');
            [Pi_t, SSsys] = CPPLINE.tranProb(solver.name, solver.model, solver.options, [], false);
        end

        function [Pi_t, SSsysa] = ctmcGetTranProbSysAggr(~, solver)
            [Pi_t, SSsysa] = CPPLINE.tranProb(solver.name, solver.model, solver.options, [], true);
        end

        function varargout = ctmcGetSensitivity(~, solver, varargin)
            CPPLINE.cppUnsupported(solver.name, 'getSensitivity', ...
                ['the sensitivities would have to be differentiated here, from another ' ...
                'engine''s solves, which is the one thing lang=''cpp'' may not do']);
        end

        function varargout = ctmcGetSensitivityRanking(~, solver, varargin)
            CPPLINE.cppUnsupported(solver.name, 'getSensitivityRanking', ...
                ['it ranks the sensitivities getSensitivity produces, which lang=''cpp'' ' ...
                'does not serve']);
        end

        function varargout = ctmcGetSymbolicGenerator(~, solver, varargin)
            CPPLINE.cppUnsupported(solver.name, 'getSymbolicGenerator', ...
                ['the C++ port has no symbolic arithmetic backend; --arith exact is rational and not symbolic']);
        end

        function varargout = ctmcGetSymbolicSolution(~, solver, varargin)
            CPPLINE.cppUnsupported(solver.name, 'getSymbolicSolution', ...
                ['the C++ port has no symbolic arithmetic backend; --arith exact is rational and not symbolic']);
        end

        %% SolverSSA

        function Prob = ssaGetProb(~, solver, node, varargin)
            % The Prob column of -a prob, the DETAILED marginal at the state the
            % model carries.
            % A state named in the call travels as --node/--state, which `-s ssa -a prob`
            % substitutes for that node's declared row, as the native getProb does.
            CPPLINE.assertSingleState(solver.name, 'getProb', solver.model);
            istc = CppBackend.nodeStation(solver, node); % the native reads nodeToStateful(node.index)
            Prob = CPPLINE.probEntry(CPPLINE.probAggr(solver.name, solver.model, solver.options, ...
                CppBackend.callStateFlags(node, varargin)), 'Prob', istc, solver.name, 'getProb');
        end

        function ProbAggr = ssaGetProbAggr(~, solver, node, varargin)
            % -a prob, the simulated occupancy of the state the model carries.
            % A state named in the call is getProbAggr's PER-CLASS count, which the
            % native matches against the node's columns of sampleSysAggr; it
            % travels as --node/--state-aggr, not as --state (the ENCODED row).
            CPPLINE.assertSingleState(solver.name, 'getProbAggr', solver.model);
            istc = CppBackend.nodeStation(solver, node); % the native reads nodeToStateful(node.index)
            ProbAggr = CPPLINE.probEntry(CPPLINE.probAggr(solver.name, solver.model, solver.options, ...
                CppBackend.callStateFlags(node, varargin, '--state-aggr')), 'ProbAggr', istc, solver.name, 'getProbAggr');
        end

        function Pn = ssaGetProbSys(self, solver)
            Pn = self.getProbSys(solver);
        end

        function Pn = ssaGetProbSysAggr(self, solver)
            Pn = self.getProbSysAggr(solver);
        end

        function varargout = ssaGetCdfRespT(~, solver, varargin)
            CPPLINE.cppUnsupported(solver.name, 'getCdfRespT', ...
                ['SolverSSA records no per-job response times on either side, so an empirical CDF ' ...
                'would be an inherited exponential fit carrying no tail information while looking ' ...
                'measured; line-cli refuses -s ssa -a cdf for the same reason. Use SolverJMT for a ' ...
                'measured CDF, SolverFLD or SolverMAM for an analytical one']);
        end

        %% SolverNC

        function Pnir = ncGetProb(~, solver, node, varargin)
            % The state, when one is given, crosses as --node/--state and is
            % decoded there with the port's to_marginal, which is the reference's
            % own `sn.state{ist} = state` followed by State.toMarginal. Without
            % one the model's declared state stands, and that already travels in
            % model.json.
            sn = solver.getStruct;
            if isa(node,'Node')
                ind = node.index;
            else
                ind = sn.stationToNode(node);
            end
            ist = sn.nodeToStation(ind);
            given = [];
            if ~isempty(varargin)
                given = varargin{1};
            end
            p = CPPLINE.probAggr(solver.name, solver.model, solver.options, CPPLINE.stateFlags(ind, given));
            % THIS GETTER RETURNS A LOG, and the name does not say so. Both
            % references agree on it: solver_nc_marg's first output is `lPr` and
            % the native path returns it unexponentiated, as does SolverNC.java
            % (`Pnir = ret.lPr; return Pnir.get(ist)`). The wire keeps `Prob` a
            % probability, because that key means the same thing under every -s,
            % so the logarithm is taken HERE rather than the CLI reporting a log
            % under a name that says probability everywhere else.
            Pnir = log(CPPLINE.probEntry(p, 'Prob', ist, solver.name, 'getProb'));
        end

        function Pnir = ncGetProbAggr(~, solver, node, varargin)
            % ONLY FOR THE MODEL'S OWN STATE. `-a prob` reports every station's marginal at
            % the state model.json carries; a state_a named in the CALL would have to be
            % written onto the node first, which would edit the caller's model to ask a
            % question about it, so it is refused by name.
            CppBackend.refuseCallState(solver, 'getProbAggr(node, state_a)', varargin, ...
                'every station''s marginal at the state', 'state_a');
            CPPLINE.assertSingleState(solver.name, 'getProbAggr', solver.model);
            sncpp = solver.model.getStruct();
            Pnir = CPPLINE.probEntry(CPPLINE.probAggr(solver.name, solver.model, solver.options), ...
                'ProbAggr', sncpp.nodeToStation(node.index), solver.name, 'getProbAggr');
        end

        function [Pmarg, logPmarg] = ncGetProbMarg(~, solver, node)
            if isa(node, 'Node')
                sn = solver.getStruct;
                istCpp = sn.nodeToStation(node.index);
            else
                istCpp = node;
            end
            [Pmarg, logPmarg] = CPPLINE.probMarg(solver.name, solver.model, solver.options, istCpp);
        end

        function [Pn, lPn] = ncGetProbSysMarg(~, solver, nvec, engine)
            [Pn, lPn] = CPPLINE.probSysMarg(solver.name, solver.model, solver.options, nvec, engine);
            solver.lastPermEngine = lower(char(engine));
        end

        function Pn = ncGetProbSys(~, solver)
            p = CPPLINE.probAggr(solver.name, solver.model, solver.options);
            if isempty(p.ProbSys)
                CPPLINE.cppUnsupported(solver.name, 'getProbSys', ...
                    'line-cli''s -a prob answer for this solver carries no ProbSys value');
            end
            Pn = p.ProbSys;
        end

        function Pn = ncGetProbSysAggr(self, solver)
            Pn = self.getProbSysAggr(solver);
        end

        function RD = ncGetCdfRespT(~, solver)
            % The sojourn law from line-cli (-s nc -a cdf), on the same logarithmic time
            % grid the MATLAB getter uses. A model with NO FCFS station carries no
            % tagged-job law at all, and the MATLAB getter then returns {} rather than a grid
            % of empties. line-cli warns and sends no curve, which the shared reader turns
            % into an (nstations x nclasses) cell of empties, so the shape is restated here:
            % a caller testing isempty(RD) would otherwise read "no law" as "a law
            % everywhere, all of it missing".
            RD = CPPLINE.cdfRespT(solver.name, solver.model, solver.options);
            if all(cellfun(@isempty, RD(:)))
                RD = {};
            end
        end

        %% SolverMVA

        function [Pnir, logPnir] = mvaGetProbAggr(~, solver, ist)
            p = CPPLINE.probAggr(solver.name, solver.model, solver.options);
            Pnir = CPPLINE.probEntry(p, 'ProbAggr', ist, solver.name, 'getProbAggr');
            logPnir = log(Pnir);
        end

        function [Pnir, logPn] = mvaGetProbSysAggr(~, solver)
            p = CPPLINE.probAggr(solver.name, solver.model, solver.options);
            if isempty(p.ProbSysAggr)
                CPPLINE.cppUnsupported(solver.name, 'getProbSysAggr', ...
                    'line-cli''s -a prob answer for this solver carries no ProbSysAggr value');
            end
            Pnir = p.ProbSysAggr;
            logPn = log(Pnir);
        end

        function [Pmarg, logPmarg] = mvaGetProbMarg(~, solver, ist, jobclass, state_m)
            [Pmarg, logPmarg] = CPPLINE.probMarg(solver.name, solver.model, solver.options, ...
                ist, jobclass, state_m);
        end

        %% SolverMAM

        function mamGetTranAvg(self, solver)
            % MAM keeps its own entry rather than the shared getTranAvg, since
            % under any other lang its transient is the MATLAB ldqbd analysis.
            self.getTranAvg(solver);
        end

        function RD = mamGetCdfRespT(~, solver)
            % -s mam -a cdf, the same MMAPPH1-family passage-time analysis
            % solver_mam_passage_time runs.
            RD = CPPLINE.mamCdfRespT(solver.name, solver.model, solver.options);
        end

        function Pstate = mamGetProb(~, solver, node, state)
            Pstate = CPPLINE.mamProb(solver.name, solver.model, solver.options, node);
            if ~isempty(state)
                if isstruct(state)
                    level = state.level;
                    phase = state.phase;
                elseif length(state) >= 2
                    level = state(1);
                    phase = state(2);
                else
                    level = state(1);
                    phase = 1;
                end
                if level + 1 > size(Pstate, 1) || phase > size(Pstate, 2) || level < 0 || phase < 1
                    Pstate = 0.0;
                else
                    Pstate = Pstate(level + 1, phase);
                end
            end
        end

        function [Pmarg, logPmarg] = mamGetProbMarg(~, solver, ist, jobclass, state_m)
            sn = solver.getStruct;
            [~, marginal] = CPPLINE.mamProb(solver.name, solver.model, solver.options, ...
                sn.stationToNode(ist));
            Pmarg = marginal{jobclass};
            logPmarg = log(Pmarg);
            logPmarg(Pmarg == 0) = -Inf;
            if ~isempty(state_m)
                if max(state_m) > length(Pmarg) - 1
                    line_error('LINE:input:Argument', 'getProbMarg','Requested state exceeds maximum population for this class.');
                end
                Pmarg = Pmarg(state_m + 1);
                logPmarg = logPmarg(state_m + 1);
            end
        end

        %% SolverFLD

        function fldLoadAoI(~, solver)
            % Fill aoiResults from line-cli (-s fluid -a aoi, the same
            % solve_mfq_aoi analysis); the getter then builds its answer from
            % them in one place. The payload carries the (g,A,h) triples, not
            % just a curve, so a caller-supplied t_values is still honoured.
            solver.result.solverSpecific.aoiResults = ...
                CPPLINE.aoiResults(solver.name, solver.model, solver.options);
        end

        function [Pnir, logPnir] = fldGetProbAggr(~, solver, varargin)
            % -a prob, the probability that a station holds the marginal population of the
            % state the model carries; a prior over several rows is refused by name.
            CPPLINE.assertSingleState(solver.name, 'getProbAggr', solver.model);
            if isempty(varargin)
                line_error('LINE:input:Argument', 'getProbAggr','getProbAggr requires to pass a parameter the station of interest.');
            end
            ist = varargin{1};
            if ~isnumeric(ist), istc = ist.index; else, istc = ist; end
            Pnir = CPPLINE.probEntry(CPPLINE.probAggr(solver.name, solver.model, solver.options), ...
                'ProbAggr', istc, solver.name, 'getProbAggr');
            logPnir = log(Pnir);
        end

        function [t, QVart, Sigmat, QCovt] = fldGetTranAvgVar(~, solver, options)
            % -s fluid -a tranvar, the same kp fluid AND diffusion limits over the horizon
            % the getter resolved. OPTIONS are those RESOLVED options, so both paths use the
            % same slowest-rate rule when the caller left the timespan unbounded. QCOVT is
            % the station-class aggregation line-cli reports as QCov.
            [t, QVart, Sigmat, QCovt] = CPPLINE.tranAvgVar(solver.name, solver.model, options);
        end

        function [tex, sys] = fldExportODEs(~, solver, filename, notation)
            % -a odes, with --notation reaching the C++ exporter so 'matrix' returns the
            % matrix document and not the scalar one under another name. SYS is the
            % structural description solver_fluid_symodes builds on the MATLAB side; the CLI
            % sends the document only, so SYS is empty rather than reconstructed from
            % another engine's numbers.
            tex = CPPLINE.exportODEs(solver.name, solver.model, solver.options, notation);
            sys = struct([]);
            if ~isempty(filename)
                fid = fopen(filename, 'w');
                if fid < 0
                    line_error('LINE:external:FileSystem', 'exportODEs', sprintf('could not open ''%s'' for writing.', filename));
                end
                fprintf(fid, '%s', tex);
                fclose(fid);
            end
        end

        function [J, rhs, vars, equilibria] = fldGetJacobian(~, solver, wantEquilibria)
            % -s fluid -a jacobian. Both sides are SYMBOLIC and reach the same
            % computer-algebra backend: the C++ arm builds the drift with fluid_symodes and
            % differentiates it there, as the MATLAB SAGE call does, so the entries are
            % expressions on both paths. The equilibria only when the caller asks.
            [J, rhs, vars, equilibria] = CPPLINE.jacobian(solver.name, solver.model, solver.options, wantEquilibria);
        end

        function varargout = fldGetCdfPT(~, solver, varargin)
            CPPLINE.cppUnsupported(solver.name, 'getCdfPT', ...
                ['the C++ fluid port carries no passage-time law']);
        end

        function varargout = fldGetCdfPassT(~, solver, varargin)
            CPPLINE.cppUnsupported(solver.name, 'getCdfPassT', ...
                ['the C++ fluid port carries no passage-time law']);
        end

        function varargout = fldGetTranCdfPassT(~, solver, varargin)
            CPPLINE.cppUnsupported(solver.name, 'getTranCdfPassT', ...
                ['the C++ fluid port carries no transient passage-time law']);
        end

        function varargout = fldGetSymbolicDrift(~, solver, varargin)
            CPPLINE.cppUnsupported(solver.name, 'getSymbolicDrift', ...
                ['the C++ port has no symbolic arithmetic backend']);
        end

        %% SolverJMT

        function Pr = jmtGetProbAggr(~, solver, node, varargin)
            % `-s jmt -a prob`, which weighs ONE instrumented run: line-cli logs every
            % station, resamples the traces onto a common grid and reports the time each
            % station's declared per-class counts are held for. That is the same estimator
            % the MATLAB getter builds out of sampleAggr, and it is the C++ engine that ran
            % the simulation, so the number is line-cli's and not MATLAB's. A state prior
            % over several rows is refused by name (CPPLINE.assertSingleState).
            CPPLINE.assertSingleState(solver.name, 'getProbAggr', solver.model);
            sn = solver.getStruct;
            ist = sn.nodeToStation(node.index);
            flags = {};
            if ~isempty(varargin) && ~isempty(varargin{1})
                state_a = varargin{1};
                % `--node` names the station whose declared counts `--state`
                % replaces; every other station keeps its own, as the
                % reference's substitution into sn.state{isf} does.
                flags = [{'--node', num2str(node.index)}, {'--state', ...
                    strjoin(arrayfun(@(v) num2str(v), state_a(:)', 'UniformOutput', false), ',')}];
            end
            payload = CPPLINE.analysisViaCpp(solver.name, solver.model, solver.options, 'prob', flags);
            p = struct('ProbSys', [], 'ProbSysAggr', [], 'Prob', [], 'ProbAggr', []);
            if isfield(payload, 'ProbAggr')
                p.ProbAggr = CPPLINE.jsonNumericList(payload.ProbAggr);
            end
            Pr = CPPLINE.probEntry(p, 'ProbAggr', ist, solver.name, 'getProbAggr');
        end

        function probSysStateAggr = jmtGetProbSysAggr(~, solver)
            CPPLINE.assertSingleState(solver.name, 'getProbSysAggr', solver.model);
            payload = CPPLINE.analysisViaCpp(solver.name, solver.model, solver.options, 'prob');
            if ~isfield(payload, 'ProbSysAggr')
                CPPLINE.cppUnsupported(solver.name, 'getProbSysAggr', ...
                    'line-cli''s -a prob answer for this solver carries no ProbSysAggr field');
            end
            probSysStateAggr = CPPLINE.jsonNumericScalar(payload.ProbSysAggr);
            % The reference warns when the state never occurred, because on a
            % simulation a zero is far more often the run length than the model;
            % line-cli reports that fact beside the number, so the warning can be
            % the same one.
            if isfield(payload, 'SysStateSeen') && ~payload.SysStateSeen
                line_warning('getProbSysAggr','The state was not seen during the simulation.\n');
            end
        end

        function S = jmtSampleAggr(~, solver, node, numEvents, markActivePassive)
            % `-s jmt -a sample --node N`: line-cli drives JSIM with a Logger on every station and reads the
            % per-node CSV logs back, as linkAndLog does. The payload's `eventLog` carries the logged arrivals
            % and departures, which become the Event objects JMTIO.parseLogs builds.
            % WITHOUT A COUNT NO --events IS SENT: @SolverJMT/sampleAggr then runs with maxEvents = -1 and
            % truncates to 1 + options.samples rows afterwards, which line-cli does on its own when --events
            % is absent. Sending options.samples as --events would instead cap the JSIM run at
            % samples*nnodes*nclasses events, a different run.
            if nargin < 5 || isempty(markActivePassive)
                markActivePassive = false;
            end
            ind = node;
            if isa(node, 'Node')
                ind = node.index;
            end
            payload = CppBackend.jmtSamplePayload(solver, numEvents, ind);
            S = struct();
            S.handle = node;
            S.t = CPPLINE.jsonNumericList(payload.t)';
            S.state = CPPLINE.rowsToMatrix(payload.state);
            S.event = CppBackend.jmtEventList(payload, max([S.t; 0]));
            S.isaggregate = true;
            if markActivePassive
                S.event = JavaBackend.markActivePassiveEvents(S.event, S.t);
            end
        end

        function S = jmtSampleSysAggr(~, solver, numEvents, markActivePassive)
            % `-s jmt -a sample` without --node: every station's per-class count, station-major, cut here
            % into the one (T x K) block per station that sampleSysAggr returns. A SOURCE's block is [Inf],
            % as @SolverJMT/sampleSysAggr and JavaBackend return it: a Source is not logged, and the
            % zero columns the station-major wire carries in its place are no count of anything.
            if nargin < 3 || isempty(numEvents)
                numEvents = solver.options.samples; % @SolverJMT/sampleSysAggr, nargin < 2
            end
            if nargin < 4 || isempty(markActivePassive)
                markActivePassive = false;
            end
            payload = CppBackend.jmtSamplePayload(solver, numEvents, []);
            P = CPPLINE.rowsToMatrix(payload.state);
            sn = solver.getStruct();
            K = sn.nclasses;
            S = struct();
            S.handle = solver.model.stations';
            S.t = CPPLINE.jsonNumericList(payload.t)';
            S.state = cell(1, sn.nstations);
            for i = 1:sn.nstations
                if sn.nodetype(sn.stationToNode(i)) == NodeType.Source
                    S.state{i} = Inf;
                else
                    S.state{i} = P(:, (i-1)*K+1:i*K);
                end
            end
            S.event = CppBackend.jmtEventList(payload, max([S.t; 0]));
            S.isaggregate = true;
            if markActivePassive
                S.event = JavaBackend.markActivePassiveEvents(S.event, S.t);
            end
        end

        %% SolverLN and SolverENV

        function [QN,UN,RN,TN,AN,WN] = lnGetEnsembleAvg(~, solver)
            % ONE line-cli process solves the whole layered ensemble.
            [QN,UN,RN,TN,AN,WN] = CPPLINE.getEnsembleAvg(solver, solver.options);
        end

        function [SensTable, sens] = lnGetSensitivityTable(~, solver, varargin)
            % -s ln -a sens: the per-layer table under a leading Layer column. The
            % optional arguments are getSensitivityTable's (method, step, scheme) and
            % travel as --sens-method / --sens-step / --sens-scheme. The per-layer second
            % outputs have no wire form, so SENS is empty.
            [SensTable, sens] = CPPLINE.lnSensTable(solver, solver.options, varargin);
        end

        function [QN, UN, TN] = envGetAvg(~, solver)
            % THE STAGE SOLVER IS NOT IN THE MODEL: model.json carries the stage
            % Networks and the transition process, and the ensemble's solver
            % choice lives on the SolverENV object. An engine that defaulted to
            % the fluid transient therefore answered a DIFFERENT model in silence
            % -- on renv_threestages_repairmen, whose stages are SolverCTMC, that
            % returned Queue1 throughput 1.5577 against the 1.3333 the CTMC
            % stages give. line-cli takes --stage-solver, and its mean-field
            % coupling runs the enumerated CTMC as well as the fluid transient,
            % so CPPLINE.getEnvAvg names the ensemble's own. A MIXED ensemble is
            % refused: one coupling runs one stage solver, so sending the first
            % stage's name would answer for the rest under it.
            solver.assertOneStageHorizon_('cpp');
            stageClass = '';
            if ~isempty(solver.solvers) && ~isempty(solver.solvers{1})
                stageClass = class(solver.solvers{1});
            end
            % isa on the BASE class. Fluid is the only solver with a three
            % level chain, FLD < SolverFluid < SolverFLD, so naming the middle
            % one silently excludes a plain SolverFLD stage.
            stageTok = '';
            allSame = true;
            for si = 1:numel(solver.solvers)
                if isempty(solver.solvers{si}), continue; end
                if isa(solver.solvers{si},'SolverFLD')
                    tok = 'fluid';
                elseif isa(solver.solvers{si},'SolverCTMC')
                    tok = 'ctmc';
                elseif isa(solver.solvers{si},'SolverMVA')
                    tok = 'mva'; % 'avg'/'dec' only; line-cli's mean-field coupling refuses it as methodRefusal does
                elseif isa(solver.solvers{si},'SolverNC')
                    tok = 'nc';
                else
                    tok = '';
                end
                if isempty(tok) || (~isempty(stageTok) && ~strcmp(tok, stageTok))
                    allSame = false;
                    break
                end
                stageTok = tok;
            end
            if ~allSame || isempty(stageTok)
                line_error('LINE:unsupported:Backend', 'SolverENV', sprintf(['SolverENV does not support ' ...
                    'lang=''cpp'' with %s stages: the C++ ENV engine solves every ' ...
                    'stage by the fluid transient, the enumerated CTMC, MVA or NC, and one ' ...
                    'coupling runs one stage solver. Use lang=''matlab'' or ' ...
                    'lang=''python'' for an ensemble built on another stage solver.'], ...
                    stageClass));
            end
            % The horizon the STAGE transients are integrated over travels with
            % the request, RESOLVED as in PythonBackend.envGetAvg; see
            % CPPLINE.getEnvAvg.
            cppOptions = solver.options;
            stageTs = solver.stageHorizon_(1);
            if numel(stageTs) >= 2
                cppOptions.stagetimespan = stageTs;
            end
            % WHICH SOLVER RUNS EACH STAGE, which model.json does not carry.
            cppOptions.stagesolver = stageTok;
            if strcmp(stageTok,'ctmc') && ~isempty(solver.solvers{1}) && ...
                    isfield(solver.solvers{1}.options,'cutoff') && ...
                    isfinite(solver.solvers{1}.options.cutoff)
                cppOptions.stagecutoff = solver.solvers{1}.options.cutoff;
            end
            % The stage integrator, when every stage states stiff=false.
            nonStiff = true; anyStage = false;
            for si = 1:numel(solver.solvers)
                if isempty(solver.solvers{si}), continue; end
                anyStage = true;
                so = solver.solvers{si}.options;
                if ~(isfield(so,'stiff') && ~isempty(so.stiff) && ~so.stiff)
                    nonStiff = false;
                end
            end
            if anyStage && nonStiff
                cppOptions.stagestiff = false;
            end
            [QN, UN, TN] = CPPLINE.getEnvAvg(solver.envObj, solver.ensemble{1}, cppOptions);
        end
    end

    methods (Static, Access = private)
        function f = highvarFlags(options)
            % F = HIGHVARFLAGS(OPTIONS)
            % {'--highvar', V} for an options.config.highvar other than 'interp'
            % (line-cli's SolverNC default, so it needs no flag), {} otherwise, and
            % {} as well once the config schema places a cpp flag for the key,
            % since CPPLINE.configFlags then forwards it and a second copy would
            % repeat the flag.
            f = {};
            if ~isstruct(options) || ~isfield(options, 'config') || ~isstruct(options.config) || ...
                    ~isfield(options.config, 'highvar') || isempty(options.config.highvar) || ...
                    strcmp(char(options.config.highvar), 'interp')
                return
            end
            schema = lineConfigSchema();
            if isKey(schema, 'highvar') && lineConfigPlaced(schema('highvar').cpp)
                return
            end
            f = {'--highvar', char(options.config.highvar)};
        end

        function g = storeGenerator(solver)
            % -a states, stored where the native getters keep the CTMC.
            g = CPPLINE.generator(solver.name, solver.model, solver.options);
            solver.result.space = g.space;
            solver.result.spaceAggr = g.spaceAggr;
            solver.result.infGen = g.infGen;
            solver.result.eventFilt = g.eventFilt;
            solver.result.pi = g.pi;
        end

        function refuseChain(solver, getter)
            % A chain given directly to SolverCTMC is not a Network, so there is
            % no model.json for line-cli to read.
            if ismethod(solver, 'isChainSolver') && solver.isChainSolver()
                CPPLINE.cppUnsupported(solver.name, getter, ...
                    ['a chain given directly to SolverCTMC is not a Network, so there is no ' ...
                    'model.json for line-cli to read']);
            end
        end

        function flags = callStateFlags(node, extra, stateFlag)
            % FLAGS = CALLSTATEFLAGS(NODE, EXTRA): the --node/--state pair for a state
            % named in the call (EXTRA{1}), empty when the call names none.
            % FLAGS = CALLSTATEFLAGS(NODE, EXTRA, STATEFLAG) names the state flag,
            % e.g. '--state-aggr' for a per-class count.
            if nargin < 3, stateFlag = '--state'; end
            flags = {};
            if isempty(extra) || isempty(extra{1})
                return
            end
            if ~isnumeric(node), ind = node.index; else, ind = node; end
            st = extra{1};
            flags = {'--node', num2str(ind), stateFlag, ...
                strjoin(arrayfun(@(v) num2str(v), st(:)', 'UniformOutput', false), ',')};
        end

        function CI = ssaAvgCI(block, sn)
            % CI = SSAAVGCI(BLOCK, SN): the `-s ssa` payload's CI block as the
            % struct LineBackend.store hands to setAvgResultsCI (fields Q,U,R,T,A,W,
            % each nstations x nclasses half-widths). The block's rows are in the
            % C++ struct's station order and are placed here BY NAME, as
            % avgMatrices places the table rows.
            M = sn.nstations;
            K = sn.nclasses;
            stations = CPPLINE.jsonStringList(block.Station);
            jobclasses = CPPLINE.jsonStringList(block.JobClass);
            rowOf = zeros(1, numel(stations));
            for i = 1:numel(stations)
                ind = find(strcmp(sn.nodenames, stations{i}), 1);
                if ~isempty(ind) && sn.nodeToStation(ind) >= 1
                    rowOf(i) = sn.nodeToStation(ind);
                end
            end
            colOf = zeros(1, numel(jobclasses));
            for c = 1:numel(jobclasses)
                r = find(strcmp(sn.classnames, jobclasses{c}), 1);
                if ~isempty(r)
                    colOf(c) = r;
                end
            end
            keys = {'QNCI','Q'; 'UNCI','U'; 'RNCI','R'; 'TNCI','T'; 'ANCI','A'; 'WNCI','W'};
            CI = struct();
            for k = 1:size(keys, 1)
                X = zeros(M, K);
                if isfield(block, keys{k,1})
                    W = CPPLINE.rowsToMatrix(block.(keys{k,1}));
                    for i = 1:min(size(W,1), numel(rowOf))
                        if rowOf(i) == 0, continue; end
                        for c = 1:min(size(W,2), numel(colOf))
                            if colOf(c) == 0, continue; end
                            X(rowOf(i), colOf(c)) = W(i, c);
                        end
                    end
                end
                CI.(keys{k,2}) = X;
            end
        end

        function payload = jmtSamplePayload(solver, numEvents, nodeIndex)
            % PAYLOAD = JMTSAMPLEPAYLOAD(SOLVER, NUMEVENTS, NODEINDEX): the `-s jmt -a sample`
            % payload. --events is sent only for a positive count, so an empty NUMEVENTS leaves
            % line-cli's own default (an unbounded run truncated to 1 + --samples rows).
            flags = {};
            if ~isempty(numEvents) && numEvents > 0
                flags = {'--events', sprintf('%d', round(numEvents))};
            end
            if ~isempty(nodeIndex)
                flags = [flags, {'--node', sprintf('%d', round(nodeIndex))}];
            end
            payload = CPPLINE.analysisViaCpp(solver.name, solver.model, solver.options, 'sample', flags);
        end

        function event = jmtEventList(payload, tmax)
            % EVENT = JMTEVENTLIST(PAYLOAD, TMAX): the payload's `eventLog` (0-based node and class)
            % as the column cell of Event(type, node, class, NaN, [], t, job) that JMTIO.parseLogs
            % builds, sorted by time and cut at TMAX as @SolverJMT/sampleAggr cuts it.
            event = cell(0, 1);
            if ~isfield(payload, 'eventLog') || isempty(payload.eventLog)
                CPPLINE.cppUnsupported('SolverJMT', 'sample', ...
                    'this line-cli predates the eventLog block of -s jmt -a sample, so no event list can be returned');
            end
            L = payload.eventLog;
            t = CPPLINE.jsonNumericList(L.t);
            if isempty(t)
                return
            end
            nd = CPPLINE.jsonNumericList(L.node);
            cl = CPPLINE.jsonNumericList(L.class);
            jb = CPPLINE.jsonNumericList(L.job);
            ty = cellstr(L.type);
            keep = find(t <= tmax);
            [~, I] = sort(t(keep));
            keep = keep(I);
            event = cell(numel(keep), 1);
            for k = 1:numel(keep)
                e = keep(k);
                if strcmp(ty{e}, 'ARV')
                    et = EventType.ARV;
                else
                    et = EventType.DEP;
                end
                event{k} = Event(et, nd(e)+1, cl(e)+1, NaN, [], t(e), jb(e));
            end
        end

        function refuseCallState(solver, getter, extra, subject, argname)
            % line-cli reports SUBJECT the model carries and takes no per-call
            % state, so a state named in the call (EXTRA non-empty) is refused.
            if isempty(extra)
                return
            end
            CPPLINE.cppUnsupported(solver.name, getter, ...
                ['line-cli reports ' subject ' the model carries and takes no per-call ' ...
                'state, so answering a named ' argname ' would mean writing it onto the ' ...
                'caller''s model first']);
        end

        function ist = nodeStation(solver, node)
            if ~isnumeric(node), ind = node.index; else, ind = node; end
            sn = solver.getStruct;
            ist = sn.nodeToStation(ind);
        end
    end
end
