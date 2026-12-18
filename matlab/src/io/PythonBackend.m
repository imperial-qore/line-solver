classdef PythonBackend < LineBackend
    % PYTHONBACKEND  lang='python': the native line_solver, in process via PYLINE.
    %
    % getAvg serves the steady-state averages from runAnalyzerPreamble; the other
    % methods are the getters lang='python' answers through LineBackend.serve.
    % A getter with no method here runs its MATLAB body under lang='python'.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties (Constant)
        lang = 'python';
        dispatchEarly = true;
        servesGetAvg = false;
    end

    methods
        function res = getAvg(~, solver, options, varargin)
            % RES = GETAVG(SELF, SOLVER, OPTIONS) solve with the native python
            % solver of the same name; per-chain metrics are not carried, the
            % confidence-interval half-widths are (options.confint).
            try
                [QN,UN,RN,TN,AN,WN,runtime,method,timedOut,CI] = PYLINE.getAvg(solver.name, solver.model, options);
            catch ME
                line_error_rethrow_foreign(ME); % a native LineError keeps its vocabulary id
            end
            res = LineBackend.avgResult(QN,UN,RN,TN,AN,WN,[],[],runtime, ...
                LineBackend.resolvedMethod(options.method, method),NaN);
            res.bannerPrinted = true; % the native python solver prints its own banner
            res.timedOut = timedOut;
            % options.confint: the half-widths the native simulator formed
            % (SolverSSA, SolverJMT), stored by LineBackend.store through
            % setAvgResultsCI where the lang='matlab' solve puts them.
            res.CI = CI;
        end

        function getTranAvg(~, solver)
            % The averages are delegated in runAnalyzerPreamble, so the transient
            % tables are never populated by the solve; the native getTranAvg fills
            % them here. PYLINE.tranAvg returns the result-table form and
            % @NetworkSolver/getTranAvg does the metricVal wrapping.
            [Qpy, Upy, Tpy] = PYLINE.tranAvg(solver.name, solver.model, solver.options);
            empt = cell(size(Qpy));
            solver.setTranAvgResults(Qpy, Upy, empt, Tpy, empt, empt, 0);
        end

        %% SolverSSA
        % These answer from the native solver's own measured occupancy: the
        % fraction of simulated time the run spent in the state. The state
        % crosses WITH THE MODEL (PYLINE.getNetwork sends each station's marginal
        % through initFromMarginal), which is what the native getter matches
        % against, so a state named in the CALL is a different question and is
        % refused. See PYLINE.stateProb.

        function Prob = ssaGetProb(~, solver, node, varargin)
            PythonBackend.refuseCallState(solver, 'getProb(node, state)', varargin);
            Prob = PYLINE.stateProb(solver.name, solver.model, solver.options, 'prob', node);
        end

        function ProbAggr = ssaGetProbAggr(~, solver, node, varargin)
            PythonBackend.refuseCallState(solver, 'getProbAggr(node, state)', varargin);
            ProbAggr = PYLINE.stateProb(solver.name, solver.model, solver.options, 'probAggr', node);
        end

        function probSys = ssaGetProbSys(~, solver)
            probSys = PYLINE.stateProb(solver.name, solver.model, solver.options, 'probSys');
        end

        function ProbSysAggr = ssaGetProbSysAggr(~, solver)
            ProbSysAggr = PYLINE.stateProb(solver.name, solver.model, solver.options, 'probSysAggr');
        end

        % The four sample-path getters run the native serial engine, which
        % records the system path and its event log (active then passive half
        % of each fired synchronization, then the step's PREEMPT and START tags,
        % PHASE and DROP refined from the successor state), the same sample*
        % contract as ssa_sample_path. See PYLINE.samplePath.

        function S = ssaSample(~, solver, node, numEvents)
            S = PYLINE.samplePath(solver.name, solver.model, solver.options, 'sample', node, numEvents);
        end

        function S = ssaSampleAggr(~, solver, node, numEvents)
            if nargin < 4
                numEvents = solver.options.samples;
            end
            S = PYLINE.samplePath(solver.name, solver.model, solver.options, 'sampleAggr', node, numEvents);
        end

        function S = ssaSampleSys(~, solver, numEvents)
            S = PYLINE.samplePath(solver.name, solver.model, solver.options, 'sampleSys', [], numEvents);
        end

        function S = ssaSampleSysAggr(~, solver, numEvents)
            S = PYLINE.samplePath(solver.name, solver.model, solver.options, 'sampleSysAggr', [], numEvents);
        end

        %% SolverLN and SolverENV

        function [QN,UN,RN,TN,AN,WN] = lnGetEnsembleAvg(~, solver)
            % The layer solver this ensemble was built with decides the bridge's
            % layer-solver class; see PYLINE.SolverLN. Under lang='python' no
            % layer is constructed, so the class is read off the factory the same
            % way CPPLINE.lnLayerSolver reads it.
            layerSolverName = PYLINE.lnLayerSolverName(solver);
            [QN,UN,RN,TN,AN,WN] = PYLINE.getEnsembleAvg(solver.model, solver.options, ...
                solver.lqn.names, layerSolverName);
        end

        function [QNt, UNt, TNt] = lnGetTranAvg(~, solver)
            % The native SolverLN runs the whole layered transient, coupled or
            % decoupled per options.config.ln_transient, over options.timespan.
            % Under lang='python' no MATLAB layer is built, so the MATLAB
            % getTranAvgCoupled/Decoupled have nothing to run on. The layer
            % solver class is resolved as for lnGetEnsembleAvg.
            layerSolverName = PYLINE.lnLayerSolverName(solver);
            [QNt, UNt, TNt] = PYLINE.getLNTranAvg(solver.model, solver.options, layerSolverName);
        end

        function [SensTable, sens] = lnGetSensitivityTable(~, solver, varargin)
            [SensTable, sens] = PYLINE.getLNSensitivityTable(solver.model, solver.options, varargin{:});
        end

        function [QN, UN, TN] = envGetAvg(~, solver)
            % The stage solvers this ensemble was built with decide the bridge's
            % stage-solver class AND its options; see PYLINE.getEnvAvg. The
            % forwarded horizon is the RESOLVED one, so the engine integrates the
            % interval the native path does instead of dropping a non-finite value
            % and falling back to its own default of 100. On
            % renv_fourstages_repairmen that was 30 against 100 -- a different
            % question asked of each codebase, and most of what the example's
            % parity slack used to measure. stageOptions is a struct COPY, so
            % this states the horizon without leaving it on the stage solver.
            solver.assertOneStageHorizon_('python');
            stageSolverName = '';
            stageOptions = struct();
            if ~isempty(solver.solvers) && ~isempty(solver.solvers{1})
                stageSolverName = class(solver.solvers{1});
                if isprop(solver.solvers{1}, 'options') && isstruct(solver.solvers{1}.options)
                    stageOptions = solver.solvers{1}.options;
                    stageTs = solver.stageHorizon_(1);
                    if numel(stageTs) >= 2
                        stageOptions.timespan = stageTs;
                    end
                end
            end
            [QN, UN, TN] = PYLINE.getEnvAvg(solver.envObj, solver.options, stageSolverName, stageOptions);
        end
    end

    methods (Static, Access = private)
        function refuseCallState(solver, getter, extra)
            if ~isempty(extra)
                PYLINE.pyUnsupported(solver.name, getter, ...
                    ['the native getter matches the state the MODEL carries, which is what crosses ' ...
                    'the bridge, and takes no per-call state']);
            end
        end
    end
end
