classdef Solver < handle
    % Abstract base class for all LINE model solution algorithms
    %
    % Provides common interface and infrastructure for queueing network analysis.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties (Constant)
        VERBOSE_SILENT = 0;
        VERBOSE_STD = 1;
        VERBOSE_DEBUG = 2;
    end

    properties (Hidden, Access = public)
        enableChecks;
    end

    properties (Access = public)
        options; % Data structure with solver options
        name; % Solver name
        model; % Model to be solved
        result; % last result
        obj;
    end

    methods (Hidden)
        %Constructor
        function self = Solver(model, name, options)
            % SELF = SOLVER(MODEL, NAME, OPTIONS)
            if nargin<3 %~exist('options','var')
                options = self.defaultOptions;
            end
            self.model = model; % passed by reference for cache update
            self.name = name;
            self.options = options;
            self.enableChecks = true;
        end
    end

    methods (Abstract)
        sn = getStruct(self);
        runtime = runAnalyzer(self, options)% generic method to run the solver
        bool = supports(self,model);
    end


    methods
        function model = getModel(self)
            model = self.model;
        end

        function self = setChecks(self, bool)
            self.enableChecks = bool;
        end
        function out = getName(self)
            % OUT = GETNAME()
            % Get solver name
            out = self.name;
        end
        function results = getResults(self)
            % RESULTS = GETRESULTS()
            % Return results data structure
            results = self.result;
        end

        function bool = hasResults(self)
            % BOOL = HASRESULTS()
            % Check if the model has been solved
            bool = ~isempty(self.result);
        end

        function bool = isStochastic(self)
            % BOOL = ISSTOCHASTIC()
            % True if the solver, with its currently configured method,
            % returns stochastic estimates (i.e., results depend on the
            % random seed, as in simulation or Monte Carlo integration).
            % A solver run with method 'default' may resolve the actual
            % method only at runtime; once results are available, the
            % classification therefore uses the method recorded in
            % result.Avg.method (e.g. 'default/imci' when the NC default
            % path resolved to Monte Carlo integration).
            method = self.options.method;
            if ~isempty(self.result) && isfield(self.result,'Avg') && ...
                    isfield(self.result.Avg,'method') && ~isempty(self.result.Avg.method) && ...
                    ischar(self.result.Avg.method)
                method = self.result.Avg.method;
            end
            bool = self.isStochasticMethod(method);
        end

        function bool = isStochasticMethod(self, method) %#ok<INUSD>
            % BOOL = ISSTOCHASTICMETHOD(METHOD)
            % Classify a (possibly runtime-resolved) method name of this
            % solver as stochastic. Deterministic by default; subclasses
            % with simulation-based or sampling-based methods override this.
            bool = false;
        end

        function options = getOptions(self)
            % OPTIONS = GETOPTIONS()
            % Return options data structure
            options = self.options;
        end

        function reset(self)
            % RESET()
            % Dispose previously stored results
            self.result = [];
            Solver.resetRandomGeneratorSeed(self.options.seed);
        end

        function self = setOptions(self, options)
            % SELF = SETOPTIONS(OPTIONS)
            % Set a new options data structure, refusing a config key the
            % target lang would silently ignore (lineConfigValidate).
            % A handle, so the defaults (and SolverOptions' randi seed draw) are built only if needed.
            lineConfigValidate(options, @() self.defaultOptions, self.name);
            self.options = options;
        end

    end

    methods (Static)

        function resetRandomGeneratorSeed(seed)
            % RESETRANDOMGENERATORSEED(SEED)
            % Assign a new seed to the random number generator
            warning('off','MATLAB:RandStream:ActivatingLegacyGenerators');
            warning('off','MATLAB:RandStream:ReadingInactiveLegacyGeneratorState');
            rng(seed,'twister');
        end

        function bool = isJavaAvailable()
            % BOOL = ISJAVAAVAILABLE()
            % Check if a Java runtime is reachable, either on the PATH or
            % through JAVA_HOME/LINE_JAVA or the JRE bundled with MATLAB.
            bool = ~isempty(line_java_exe());
        end

        function [optList, allOpt] = listValidOptions()
            % OPTLIST = LISTVALIDOPTIONS()
            % List valid fields for options data structure
            optList = {'cache','cutoff','force','init_sol','iter_max','iter_tol','lang','tol', ...
                'keep','method','odesolvers','samples','seed','stiff', 'timespan','timestep','timeout','verbose','config.multiserver','config.fork_join','fork_join','confint','level'};
            %,'amva.aql','aql','amva.qdaql','qdaql','brute','jmva.ls','jmt.jmva.ls'
            allOpt = {'cache','cutoff','force','init_sol','iter_max','iter_tol','lang','tol', ...
                'keep','method','odesolvers','samples','seed','stiff', 'timespan','timestep','timeout','verbose','config.multiserver','config.fork_join','fork_join','confint','level', ...
                'default','exact','auto','heur','tree','sim','fast','accurate','bound',... % SolverAUTO selection method names
                'ctmc','mva','mva.exact','mva.amva','mva.qna','sqni','mva.sqni',...
                'amva','amva.bs','amva.qd','bs','qd','amva.qli','qli','amva.fli','fli','amva.lin','lin','amva.qdlin','qdlin',...
                'ssa','ssa.parallel','serial','para','pana','parallel','nrm',...
                'jmt','jsim','jmva','jmva.amva','jmva.mva','jmva.recal','jmva.mom','jmva.comom','jmva.chow','jmva.bs','jmva.aql','jmva.lin','jmva.dmlin','jmt.jsim',...
                'jmt.jmva','jmt.jmva.mva','jmt.jmva.amva','jmt.jmva.recal','jmt.jmva.comom','jmt.jmva.chow','jmt.jmva.bs','jmt.jmva.aql','jmt.jmva.lin','jmt.jmva.dmlin',...
                'ca','comom','comomld','gm','propfair','recal','kt','bkt','lekt', 'rd', 'nrp', 'nrl', 'nre', 'enum', ...
                'nc.brute','nc.ca','nc.comom','nc.comomld','nc.gm','nc.propfair','nc.recal','nc.kt', 'nc.rd', 'nc.nr.probit', 'nc.nr.logit', ...
                'fluid','fld','matrix','softmin','statedep','closing','diffusion','kp','fld.softmin','fld.statedep','fld.closing','fld.matrix','fld.diffusion',...
                'nc','nc.exact','nc.imci','ls','nc.ls','nc.cub','cub','le','nc.le','ble','nc.ble','aghq','nc.aghq','mcmc','nc.mcmc','nc.pana','pana','nc.panald','panald','nc.mmint2','mmint2','nc.gleint','gleint','mam','dec.source','dec.mmap',...
                'mmk','gimc','mg1kk','ddckk','mmckk','gigk', 'gigk.kingman_approx', ...
                'mm1','mg1','gm1','gig1','gim1','gig1.kingman','gig1.gelenbe','gig1.heyman','gig1.kimura','gig1.allen','gig1.kobayashi','gig1.klb','gig1.marchal',...
                'aba.upper','aba.lower','gb.upper','gb.lower','sb.upper','sb.lower','bjb.upper','bjb.lower','pb.upper','pb.lower','mw.upper','mw.lower', ...
                'pbh.upper','pbh.lower','bjbh.upper','bjbh.lower','cub.upper','cub.lower'};
        end

        function bool = isValidOption(optName)
            % BOOL = ISVALIDOPTION(OPTNAME)
            % Check if the given option exists for the solver
            [~,allOpts] = Solver.listValidOptions();
            bool = any(cell2mat(findstring(optName, allOpts))==1);
        end

        function options = defaultOptions()
            % OPTIONS = DEFAULTOPTIONS()
            % Return default options
            options = lineDefaults;
        end

        function [enabled, level] = parseConfInt(confint)
            % [ENABLED, LEVEL] = PARSECONFINT(CONFINT)
            % Parse confidence interval option value
            % Returns enabled (true/false) and confidence level (0.0-1.0)
            if islogical(confint)
                enabled = confint;
                level = 0.95;  % default 95% confidence
            elseif isnumeric(confint) && confint > 0 && confint < 1
                enabled = true;
                level = confint;
            elseif isnumeric(confint) && confint == 0
                enabled = false;
                level = 0.95;
            else
                enabled = false;
                level = 0.95;
            end
        end

        function options = mergeOptions(userOptions, defaultOptions)
            % OPTIONS = MERGEOPTIONS(USEROPTIONS, DEFAULTOPTIONS)
            % Overlay a caller-supplied options struct on the solver defaults so
            % that a struct built by hand inherits every field it omits.
            % Caller-supplied fields always win; struct-valued fields present in
            % both (config, odesolvers) are merged by the same rule one level
            % down, so a partial config does not discard the rest of it.
            options = defaultOptions;
            if ~isstruct(userOptions)
                options = userOptions;
                return
            end
            fn = fieldnames(userOptions);
            for i = 1:numel(fn)
                f = fn{i};
                if isfield(defaultOptions, f) && isstruct(userOptions.(f)) && ...
                        isstruct(defaultOptions.(f)) && isscalar(userOptions.(f)) && ...
                        isscalar(defaultOptions.(f))
                    options.(f) = Solver.mergeOptions(userOptions.(f), defaultOptions.(f));
                else
                    options.(f) = userOptions.(f);
                end
            end
        end

        function options = parseOptions(varargin, defaultOptions)
            % OPTIONS = PARSEOPTIONS(VARARGIN, DEFAULTOPTIONS)
            % Parse option parameters into options data structure
            if isempty(varargin)
                options = defaultOptions;
            elseif isstruct(varargin{1})
                options = Solver.mergeOptions(varargin{1}, defaultOptions);
            elseif ischar(varargin{1})
                if length(varargin)>1 && isstruct(varargin{2}) % options struct after method field
                    options = Solver.mergeOptions(varargin{2}, defaultOptions);
                    varargin(2) = [];
                elseif isscalar(varargin)
                    options = defaultOptions;
                    options.method = varargin{1};
                else
                    options = defaultOptions;
                end
                [optList, allOpt] = Solver.listValidOptions();
                allMethodsList = setdiff(allOpt, optList);
                % A leading name followed by name/value pairs is the method, whether or not the list above knows it:
                % SolverAUTO(model,'ldes','seed',5) otherwise dropped 'ldes' silently and ran the default selection.
                % A REMOVED option name ('console', 'replication') in the leading
                % position is NOT taken as the method: it stays in varargin so
                % the loop below refuses it by name. Taking it as the method
                % stripped it before that check, and SolverJMT(model,
                % 'replication','timespan',[0 10]) then ran instead of refusing.
                isRemovedName = ischar(varargin{1}) && any(strcmpi(varargin{1}, {'console','replication'}));
                if mod(numel(varargin),2) == 1 && ~any(strcmp(varargin{1}, optList)) && ~isRemovedName
                    options.method = varargin{1};
                    varargin(1) = [];
                end
                while ~isempty(varargin)
                    % REMOVED OPTIONS ARE NAMED, NOT IGNORED. An unknown option
                    % is dropped silently below (the warning is commented out),
                    % so a caller carrying 'console',true from before the console
                    % became VerboseLevel.DEBUG would lose the NAME, leave the
                    % VALUE to be read as the next option name, and fail
                    % somewhere unrelated. Say what replaced it instead.
                    if ischar(varargin{1}) && strcmpi(varargin{1},'console')
                        line_error('LINE:input:Option', mfilename, ['The ''console'' option was removed: the solver console IS ' ...
                            'VerboseLevel.DEBUG. Use ''verbose'',VerboseLevel.DEBUG for one run, or ' ...
                            'line_verbosity(VerboseLevel.DEBUG) for the session.']);
                    end
                    if ischar(varargin{1}) && strcmpi(varargin{1},'replication')
                        line_error('LINE:unsupported:Method', mfilename, ['The SolverJMT ''replication'' method was removed: a finite ' ...
                            'timespan under the default method runs the transient ensemble, sized by ' ...
                            '''config.replications'' (default 10).']);
                    end
                    if Solver.isValidOption(varargin{1}) || startsWith(varargin{1},'config.')
                        switch varargin{1}
                            case allMethodsList
                                options.method = varargin{1};
                                varargin(1) = [];
                            otherwise
                                switch varargin{1}
                                    case 'fork_join'
                                        options.config.fork_join = varargin{2};
                                    case 'verbose'
                                        % Convert string verbose level to VerboseLevel constant
                                        if ischar(varargin{2}) || isstring(varargin{2})
                                            switch upper(char(varargin{2}))
                                                case 'SILENT'
                                                    options.verbose = VerboseLevel.SILENT;
                                                case 'STD'
                                                    options.verbose = VerboseLevel.STD;
                                                case 'DEBUG'
                                                    options.verbose = VerboseLevel.DEBUG;
                                                otherwise
                                                    options.verbose = varargin{2};
                                            end
                                        else
                                            options.verbose = varargin{2};
                                        end
                                    otherwise
                                        if startsWith(varargin{1},'config.')
                                            % Any 'config.X' sets options.config.X; lineConfigValidate below vets X.
                                            options.config.(varargin{1}(8:end)) = varargin{2};
                                        else
                                            options.(varargin{1}) = varargin{2};
                                        end
                                end
                                varargin(1) = [];
                                varargin(1) = [];
                        end
                    elseif ischar(varargin{1}) && isfield(defaultOptions, varargin{1}) && numel(varargin) >= 2
                        % a field this solver's own defaults carry (e.g. an LDES-only option)
                        options.(varargin{1}) = varargin{2};
                        varargin(1:2) = [];
                    else
                        % An unknown name used to be dropped ALONE, so a typo ('sample' for 'samples') ran on the
                        % default and its value was then read as the next option name. Refuse it instead.
                        if ischar(varargin{1}) || isstring(varargin{1})
                            line_error('LINE:input:Option', mfilename, sprintf(['Unknown solver option ''%s''. Valid options are: %s, ' ...
                                'plus any ''config.<key>'' listed in doc/line-config.schema.json.'], char(varargin{1}), strjoin(optList, ', ')));
                        else
                            line_error('LINE:input:Option', mfilename, 'Solver options must be given as name/value pairs.');
                        end
                    end
                end
            else
                line_error('LINE:input:Argument', mfilename,'Invalid parameter.');
            end
            % Every input form ends here: refuse a config key the target lang would silently ignore.
            lineConfigValidate(options, defaultOptions, '');
        end

    end
end
