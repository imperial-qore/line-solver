classdef (Abstract) LineBackend
    % LINEBACKEND  One interface over the engines a MATLAB solver can delegate to.
    %
    % options.lang selects where a solve runs. 'matlab' is the solver's own
    % analyzer; every other value names a backend that solves the model elsewhere
    % and hands back ONE standard result struct (LineBackend.avgResult), which
    % LineBackend.store writes into the solver. Before this class each
    % runAnalyzer carried its own copy of the bridge call, the M-by-R reshape and
    % the result bookkeeping for every language it delegated to.
    %
    %   be = LineBackend.forLang(options.lang);   % [] for lang='matlab'
    %   res = be.getAvg(solver, options, ...);
    %   LineBackend.store(solver, res);
    %
    % Backends: JavaBackend (JLINE, in process), PythonBackend (PYLINE, native
    % line_solver in process), CppBackend (CPPLINE, line-cli subprocess).
    %
    % Every OTHER engine-specific answer -- transient tables, probabilities,
    % sample paths, generators, CDFs, the layered (SolverLN) and random
    % environment (SolverENV) ensembles -- is a named method of the backend and is
    % reached through ONE call at the head of the getter:
    %
    %   [served, out1, out2] = LineBackend.serve(solver, 'ctmcGetTranProb', node);
    %   if served, return; end
    %
    % SERVE calls the backend method of that name when the solver's backend
    % defines it, and reports served=false otherwise, in which case the getter
    % runs its own MATLAB code exactly as under lang='matlab' and SERVE warns the
    % user that the requested engine did not answer. What a backend
    % does not define is therefore the MATLAB answer, and what it defines either
    % answers or refuses by name. Method names carry the solver family as a
    % prefix (ctmc, ssa, nc, mva, mam, fld, jmt, ln, env) because one getter means
    % different things on different solvers; unprefixed names (getTranAvg) are
    % shared by every solver that reaches them. The list of methods a backend
    % defines is the list of getters it serves.
    %
    % WHERE a backend is dispatched is part of its contract, not a detail:
    % python and cpp are served in runAnalyzerPreamble, ahead of the MATLAB-side
    % gates, because the delegate applies its own (DISPATCHEARLY true). java is
    % served from each solver's own lang switch, after those gates, because
    % several solvers resolve or refuse the method there first and the JAR
    % result must answer the same question (SolverBA, SolverFLD, SolverSSA).
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties (Abstract, Constant)
        lang            % the options.lang value this backend serves
        dispatchEarly   % true when runAnalyzerPreamble serves it
        servesGetAvg    % true when @NetworkSolver/getAvg asks the backend
                        % directly (getAvgObj), bypassing runAnalyzer
    end

    methods (Abstract)
        % RES = GETAVG(SELF, SOLVER, OPTIONS, VARARGIN)
        % Solve SOLVER.model for the steady-state averages and return the
        % standard result struct; nothing is written into SOLVER.
        res = getAvg(self, solver, options, varargin)
    end

    methods (Static)
        function be = forLang(lang)
            % BE = FORLANG(LANG) backend serving LANG, or [] for 'matlab'.
            switch lang
                case 'matlab'
                    be = [];
                case 'java'
                    be = JavaBackend();
                case 'python'
                    be = PythonBackend();
                case 'cpp'
                    be = CppBackend();
                otherwise
                    line_error('LINE:input:Option', mfilename, sprintf(['Unknown options.lang ''%s''; ' ...
                        'expected ''matlab'', ''java'', ''python'' or ''cpp''.'], char(lang)));
            end
        end

        function be = forSolver(solver)
            % BE = FORSOLVER(SOLVER) backend serving SOLVER, or [] when the
            % solver answers natively. A solver whose engine is not chosen by
            % options.lang (SolverLDES, SolverLN) defines lineBackend() itself.
            if ismethod(solver, 'lineBackend')
                be = solver.lineBackend();
                return
            end
            be = [];
            if isprop(solver, 'model') && isa(solver.model, 'Composition')
                % A LAL composition is only ever solved natively; a requested
                % non-native lang is refused by the solver's LAL runner
                % (LINE:unsupported:Language), never forwarded to a backend.
                return
            end
            if isstruct(solver.options) && isfield(solver.options,'lang') ...
                    && ~isempty(solver.options.lang)
                be = LineBackend.forLang(solver.options.lang);
            end
        end

        function [served, varargout] = serve(solver, method, varargin)
            % [SERVED, OUT1, ...] = SERVE(SOLVER, METHOD, ARGS...) call
            % BE.METHOD(SOLVER, ARGS...) on the solver's backend when it defines
            % METHOD. When it does not, SERVED is false, every output is [] and
            % a warning tells the user that the MATLAB implementation answers.
            % The outputs requested here are the ones the backend method must
            % produce, so a getter asks for its full output list.
            varargout = cell(1, max(nargout-1, 0));
            served = false;
            be = LineBackend.forSolver(solver);
            if isempty(be)
                return
            end
            if ~ismethod(be, method)
                % The caller asked for another engine and is about to get the
                % MATLAB answer instead; say so rather than let it pass as the
                % requested engine's. ONE warning per user call: a MATLAB
                % fallback that reaches further getters (CTMC sampleSysAggr ->
                % getGenerator, getStateSpace) is the same fallback, so they stay
                % quiet while an outer one is open. The outer one is open for as
                % long as its getter's workspace lives, which is what the guard
                % planted there measures: its onCleanup closes the scope when the
                % getter returns or throws.
                if LineBackend.fallbackDepth(0) == 0
                    getter = regexprep(method, '^(ctmc|ssa|nc|mva|mam|fld|jmt|ln|env)([GS])', '${lower($2)}');
                    line_warning(mfilename, ['lang=''%s'' does not serve %s.%s; it is answered ' ...
                        'by the MATLAB implementation instead.'], be.lang, solver.name, getter);
                end
                LineBackend.fallbackDepth(1);
                try
                    assignin('caller', 'lineBackendFallbackGuard__', ...
                        onCleanup(@() LineBackend.fallbackDepth(-1)));
                catch
                    % A caller whose workspace takes no new variables (one with
                    % nested functions) cannot hold the guard; close the scope
                    % now, so the only cost is that nested fallbacks warn too.
                    LineBackend.fallbackDepth(-1);
                end
                return
            end
            try
                if isempty(varargout)
                    be.(method)(solver, varargin{:});
                else
                    [varargout{:}] = be.(method)(solver, varargin{:});
                end
            catch ME
                line_error_rethrow_foreign(ME); % a foreign LINE failure keeps its vocabulary id
            end
            served = true;
        end

        function d = fallbackDepth(delta)
            % D = FALLBACKDEPTH(DELTA) number of MATLAB fallbacks currently open
            % (see SERVE), after adding DELTA.
            persistent depth
            if isempty(depth)
                depth = 0;
            end
            depth = max(depth + delta, 0);
            d = depth;
        end

        function res = avgResult(QN,UN,RN,TN,AN,WN,CN,XN,runtime,method,iter)
            % RES = AVGRESULT(QN,UN,RN,TN,AN,WN,CN,XN,RUNTIME,METHOD,ITER)
            % The standard steady-state result. Station metrics are M-by-R,
            % CN/XN are per chain or empty. Optional fields, empty when unset:
            % lG (stored as Prob.logNormConstAggr) and CI (struct Q,U,R,T,A,W of
            % M-by-R half-widths, stored through setAvgResultsCI).
            res = struct('QN',QN,'UN',UN,'RN',RN,'TN',TN,'AN',AN,'WN',WN, ...
                'CN',CN,'XN',XN,'runtime',runtime,'method',method,'iter',iter, ...
                'lG',[],'CI',[],'bannerPrinted',false,'timedOut',false);
        end

        function options = budgetOptions(options)
            % OPTIONS = BUDGETOPTIONS(OPTIONS) hand a delegated engine what is
            % LEFT of the armed wall-clock budget (lineTimeoutArm) as its
            % options.timeout, so a solve nested in a composite or retried by
            % AUTO does not restart the clock on the other side of the bridge.
            remaining = lineTimeoutRemaining();
            if isfinite(remaining)
                options.timeout = max(remaining, 1e-3);
            end
        end

        function method = resolvedMethod(requested, resolved)
            % METHOD = RESOLVEDMETHOD(REQUESTED, RESOLVED) the banner label of a
            % delegated solve: 'default/<resolved>' when 'default' was resolved by
            % the engine, the engine's own name otherwise, REQUESTED if it named none.
            if isempty(resolved)
                method = requested;
            elseif strcmp(requested,'default') && ~strcmp(resolved,'default') && ~startsWith(resolved,'default/')
                method = ['default/', resolved];
            else
                method = resolved;
            end
        end

        function setVerbose(solver, verbose)
            % SETVERBOSE(SOLVER, VERBOSE) restore SOLVER.options.verbose.
            solver.options.verbose = verbose;
        end

        function store(solver, res)
            % STORE(SOLVER, RES) write the standard result into SOLVER.
            % A delegated engine that printed its own banner (the JAR and native
            % python do, with their own env) must not get a second one from here.
            if isfield(res,'bannerPrinted') && res.bannerPrinted
                verbose = solver.options.verbose;
                solver.options.verbose = false;
                restoreVerbose = onCleanup(@() LineBackend.setVerbose(solver, verbose));
            end
            solver.setAvgResults(res.QN,res.UN,res.RN,res.TN,res.AN,res.WN, ...
                res.CN,res.XN,res.runtime,res.method,res.iter);
            if isfield(res,'bannerPrinted') && res.bannerPrinted
                clear restoreVerbose;
            end
            if ~isempty(res.CI)
                solver.setAvgResultsCI(res.CI.Q,res.CI.U,res.CI.R,res.CI.T, ...
                    res.CI.A,res.CI.W,[],[]);
            end
            if ~isempty(res.lG)
                solver.result.Prob.logNormConstAggr = res.lG;
            end
            % The engine stopped on the budget it was handed and returned its
            % interim solution: trip this session's frame too, so an enclosing
            % composite (AUTO, LN, ENV) sees the stop, and flag the averages.
            if isfield(res,'timedOut') && res.timedOut
                lineTimeoutTrip();
                solver.result.Avg.timedOut = true;
                line_warning(mfilename, ['%s stopped early on the wall-clock time budget (options.timeout=%gs); ' ...
                    'the returned metrics are the interim solution.\n'], solver.getName(), solver.options.timeout);
            end
        end
    end
end
