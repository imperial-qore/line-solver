classdef LINE < SolverAuto
%{
%{
 % @class LINE
 % @brief Main entry point for the LINE solver.
 % @details Provides a unified interface to access various solvers (CTMC, MVA, SSA, JMT, Fluid, NC, MAM).
 % Can also be used to load models from files.
%}
%}
    % Alias for SolverAuto
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods
        %Constructor
        function self = LINE(model, varargin)
%{
%{
 % @brief Constructor for the LINE solver wrapper.
 % @param model The network model (Network or LayeredNetwork).
 % @param varargin Optional arguments passed to SolverAuto.
 % @return self Instance of the LINE solver.
%}
%}
            % SELF = LINE(MODEL, VARARGIN)
            self@SolverAuto(model, varargin{:});
        end
    end

    methods (Static)
        function result = load(varargin)
%{
%{
 % @brief Factory method to load models or instantiate solvers.
 % @details
 % Usage 1: Load a model from file.
 %    model = LINE.load(filename)
 %    model = LINE.load(filename, verbose)
 % Supported formats: .jsim, .jsimg, .jsimw (JMT), .jmva (JMVA), .xml/lqn/lqnx (LQN XML or SRVN text), .in (SRVN), .mat (MATLAB).
 %
 % Usage 2: Instantiate a solver with a specific method.
 %    solver = LINE.load(method, model, options...)
 %
 % @param varargin Arguments for loading a model or creating a solver.
 % @return result Loaded model object or Solver instance.
%}
%}
            % RESULT = LOAD(...)
            % Flexible loading method that handles both solver and model loading
            %
            % Usage 1: Load a model from file
            %   model = LINE.load(filename)
            %   model = LINE.load(filename, verbose)
            %
            % Usage 2: Load a solver with chosen method (legacy)
            %   solver = LINE.load(method, model, options...)

            % Check if this is model loading (1-2 args with first arg as string filename)
            if nargin >= 1 && nargin <= 2 && ischar(varargin{1}) && contains(varargin{1}, '.')
                % Check if this is actually a filename with a supported extension
                [~, ~, ext] = fileparts(varargin{1});
                supported_extensions = {'.jsim', '.jsimg', '.jsimw', '.jmva', '.xml', '.lqn', '.lqnx', '.in', '.mat'};

                if ismember(lower(ext), supported_extensions)
                    filename = varargin{1};
                    verbose = false;
                    if nargin == 2
                        verbose = varargin{2};
                    end

                    % Determine file format and load accordingly
                    switch lower(ext)
                    case {'.jsim', '.jsimg', '.jsimw'}
                        % Load JSIM/JMT model
                        result = JSIM2LINE(filename);
                    case {'.jmva'}
                        % Load JMVA model
                        result = JMVA2LINE(filename);
                    case '.in'
                        % SRVN text (the LQNS .in grammar); its errors already carry a LINE id
                        result = LayeredNetwork.parseSRVN(filename, verbose);
                    case {'.xml', '.lqn', '.lqnx'}
                        % Try to load as LQN model: SRVN text when the file does not open with '<'
                        if exist(filename, 'file') == 2 && srvn_is_file(filename)
                            result = LayeredNetwork.parseSRVN(filename, verbose);
                            return;
                        end
                        try
                            result = LQN2MATLAB(filename);
                        catch ME
                            % keep the parser's reason: a broken LQN file is not an unsupported format
                            error('LINE:input:Format', 'Could not load %s as an LQN XML model (the only XML format supported): %s', filename, ME.message);
                        end
                    case '.mat'
                        % Load MATLAB saved model
                        data = load(filename);
                        if isfield(data, 'model')
                            result = data.model;
                        elseif isfield(data, 'network')
                            result = data.network;
                        else
                            % Find first Network object in the file
                            fields = fieldnames(data);
                            found = false;
                            for i = 1:length(fields)
                                if isa(data.(fields{i}), 'Network')
                                    result = data.(fields{i});
                                    found = true;
                                    break;
                                end
                            end
                            if ~found
                                error('LINE:input:Format', 'No Network model found in MAT file.');
                            end
                        end

                        if verbose
                            fprintf('Loaded model "%s" from %s\n', result.name, filename);
                        end
                    otherwise
                        error('LINE:unsupported:Format', 'Unsupported file format: %s', ext);
                    end

                    return;
                end
                % If we get here, the string contains a dot but is not a supported file format
                % Continue to solver loading logic below
            end

            % Otherwise, this is solver loading (legacy behavior)
            if nargin < 2
                error('LINE:input:Argument', 'Solver loading requires at least method and model arguments.');
            end

            chosenmethod = varargin{1};
            model = varargin{2};
            options_args = varargin(3:end);

            options = Solver.parseOptions(options_args, Solver.defaultOptions);
            options.method = chosenmethod;
            switch options.method
                case {'default','auto'}
                    if strcmp(options.method,'auto'), options.method='default'; end
                    result = LINE(model, options);
                case {'ctmc'}
                    options.method = 'default';
                    result = SolverCTMC(model, options);
                case {'mva','mva.exact','amva','mva.amva','qna','mva.qna','sqrt','mva.sqrt' ...
                        'amva.qd','mva.amva.qd', ...
                        'amva.bs','mva.amva.bs', ...
                        'amva.qli','mva.amva.qli', ...
                        'amva.fli','mva.amva.fli', ...
                        'amva.lin','mva.amva.lin', ...
                        'mm1','mmk','mg1','gm1','gig1','gim1','gimc','gig1.kingman', ...
                        'gigk', 'gigk.kingman_approx', ...
                        'gig1.gelenbe','gig1.heyman','gig1.kimura','gig1.allen','gig1.kobayashi','gig1.klb','gig1.marchal'}
                        %'amva.aql','mva.amva.aql', ...
                        %'amva.qdaql','mva.amva.qdaql', ...
                    if strcmp(options.method,'mva'), options.method='default'; end
                    options.method = erase(options.method,'mva.');
                    result = SolverMVA(model, options);
                case {'aba.upper','aba.lower','bjb.upper','bjb.lower','gb.upper','gb.lower', ...
                        'pb.upper','pb.lower','sb.upper','sb.lower','mw.upper','mw.lower', ...
                        'pbh.upper','pbh.lower','bjbh.upper','bjbh.lower', ...
                        'cbh.upper','cbh.lower','ssd.upper','ssd.lower', ...
                        'cub.upper','mbjb.lower','sib.upper','sib.lower', ...
                        'scb.upper','scb.lower','ldac.lower', ...
                        'kriz.upper','kriz.lower','ibjb.upper','ibjb.lower', ...
                        'ldsy.upper','ldsy.lower', ...
                        'qr','lr', ...
                        'qrf.mmi','qrf.mem','qrf.bethe','qrf.mmi.ld','qrf.mmi.linear', ...
                        'qrf.bas.mmi','qrf.bas.mem','qrf.bas.bethe','qrf.bas','qrf.rsrd', ...
                        'ba.default'}
                    % Bound analysis (incl. QRF LP-based reduction bounds)
                    % lives in SolverBA (moved out of SolverMVA and SolverCTMC)
                    options.method = erase(options.method,'ba.');
                    result = SolverBA(model, options);
                case {'nrm','ssa','ssa.serial','ssa.parallel','serial','parallel'}
                    if strcmp(options.method,'ssa'), options.method='default'; end
                    options.method = erase(options.method,'ssa.');
                    result = SolverSSA(model, options);
                case {'jmt','jsim','jmva','jmva.mva','jmva.recal','jmva.comom','jmva.chow','jmva.bs','jmva.aql','jmva.lin','jmva.dmlin',... %,'jmva.ls','jmt.jmva.ls'
                        'jmt.jsim','jmt.jmva','jmt.jmva.mva','jmt.jmva.amva','jmva.amva','jmt.jmva.recal','jmt.jmva.comom','jmt.jmva.chow','jmt.jmva.bs','jmt.jmva.aql','jmt.jmva.lin','jmt.jmva.dmlin'}
                    if strcmp(options.method,'jmt'), options.method='default'; end
                    options.method = erase(options.method,'jmt.');
                    result = SolverJMT(model, options);
                case {'fluid','fld','fld.softmin','fld.statedep','fld.closing'}
                    if any(strcmp(options.method,{'fluid','fld'})), options.method='default'; end
                    options.method = erase(options.method,'fld.');
                    result = SolverFluid(model, options);
                case {'nc','nc.exact','nc.imci','nc.ls','comom','comomld','cub','ls','nc.le','le','nc.ble','ble','mmint2','nc.pana','nc.panald','panald','nc.mmint2','nc.kt','nc.bkt','bkt','nc.lekt','lekt','nc.deterministic','nc.sampling','nc.propfair','nc.comom','nc.comomld','nc.cub','nc.brute','nc.ca','nc.rd', 'nc.nr.probit', 'nc.nr.logit','nc.gm'}
                    if strcmp(options.method,'nc'), options.method='default'; end
                    options.method = erase(options.method,'nc.');
                    result = SolverNC(model, options);
                case {'mam','mam.dec.source','mam.dec.mmap','mam.dec.poisson'}
                    if strcmp(options.method,'mam'), options.method='default'; end
                    options.method = erase(options.method,'mam.');
                    result = SolverMAM(model, options);
                case {'ag','ag.inap','ag.inaprc','ag.inapinf','inap','inaprc','inapinf'}
                    if strcmp(options.method,'ag'), options.method='default'; end
                    options.method = erase(options.method,'ag.');
                    result = SolverAG(model, options);
                otherwise
                    % The SolverAUTO selection intents ('default','heur','sim',
                    % 'fast','accurate','bound',...) land here and are answered by
                    % the auto solver. An UNRECOGNISED name must not: without this
                    % gate the branch accepted any string and silently returned a
                    % full answer from the auto solver, so 'nc.bogus' and a removed
                    % name such as 'nc.mom' looked like supported methods. The list
                    % is the same cross-solver vocabulary the JAR LINE.load gates on.
                    if strcmp(options.method,'auto'), options.method='default'; end
                    [~, allOpt] = Solver.listValidOptions();
                    if ~any(strcmp(options.method, allOpt))
                        error('LINE:unsupported:Method', 'The ''%s'' method is unsupported by this solver.', options.method);
                    end
                    result = LINE(model, options);
            end
        end
    end
end
