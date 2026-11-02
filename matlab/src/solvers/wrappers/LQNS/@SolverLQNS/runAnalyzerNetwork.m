function [runtime, analyzer] = runAnalyzerNetwork(self, options)
% [RUNTIME, ANALYZER] = RUNANALYZERNETWORK(OPTIONS)
% The qns methods: solve a flat Network with qnsolver, or with lqns through
% QN2LQN when the model is closed and not product-form.

T0=tic;
if nargin<2
    options = self.getOptions;
end

QN = []; UN = [];
RN = []; TN = [];
CN = []; XN = [];
lG = NaN;

% The shared gate subsumes the coarse supports(self.model) test (through
% supportsModelMethod) and additionally reports which features are unsupported;
% a separate coarse check here would fire first and name nothing. It also
% validates options.method, as in the other solvers.
verboseGuard = self.runAnalyzerChecks(options); %#ok<NASGU> restores the caller verbosity on return

Solver.resetRandomGeneratorSeed(options.seed);

sn = getStruct(self); % doesn't need initial state
% The gate's own sentence for a caller running with enableChecks off: neither
% path can keep a self-looping job on its server (qns_immfeed_refusal).
immfeedReason = qns_immfeed_refusal(sn);
if ~isempty(immfeedReason)
    line_error('LINE:unsupported:Structure', mfilename, immfeedReason);
end
line_ack('QNS', options.verbose);

line_debug(options, 'QNS: starting (method=%s, multiserver=%s)', options.method, options.config.multiserver);

method = options.method;
% 'qns.<name>' selects the multiserver approximation <name>; 'default' and
% 'qns' leave it to the default. The engine below speaks the bare name.
options.method = SolverLQNS.qnsMultiserver(method);

switch options.method
    case 'conway'
        options.config.multiserver = 'conway';
    case 'rolia'
        options.config.multiserver = 'rolia';
    case 'zhou'
        options.config.multiserver = 'zhou';
    case 'suri'
        options.config.multiserver = 'suri';
    case 'reiser'
        options.config.multiserver = 'reiser';
    case 'schmidt'
        options.config.multiserver = 'schmidt';
    case 'default'
        options.config.multiserver = 'rolia';
end

if self.model.hasProductFormSolution() || self.model.hasOpenClasses()
    % Use qnsolver directly for product-form networks or open networks
    % (QN2LQN does not support Source/Sink nodes for open networks)
    line_debug(options, 'QNS: product-form or open model, routing to qns_analyzer');
    [QN,UN,RN,TN,CN,XN,runtime,actualMethod] = solver_qns_analyzer(sn, options);
else
    line_debug(options, 'QNS: non-product-form closed model, converting to LQN and using SolverLQNS');
    lqnmodel=QN2LQN(self.model);
    lqn = lqnmodel.getStruct;
    tic;
    lqnsoptions = SolverLQNS.defaultOptions;
    lqnsoptions.verbose = false;
    actualMethod = options.method; % Track the actual method for LQNS path
    switch options.method
        case 'conway'
            lqnsoptions.config.multiserver = 'conway';
            actualMethod = 'conway';
        case 'rolia'
            lqnsoptions.config.multiserver = 'rolia';
            actualMethod = 'rolia';
        case 'zhou'
            lqnsoptions.config.multiserver = 'zhou';
            actualMethod = 'zhou';
        case 'suri'
            lqnsoptions.config.multiserver = 'suri';
            actualMethod = 'suri';
        case 'reiser'
            lqnsoptions.config.multiserver = 'reiser';
            actualMethod = 'reiser';
        case 'schmidt'
            lqnsoptions.config.multiserver = 'schmidt';
            actualMethod = 'schmidt';
        case 'default'
            actualMethod = 'rolia'; % Default is rolia for LQNS
    end
    AvgTable = SolverLQNS(lqnmodel,lqnsoptions).getAvgTable;
    runtime=toc;
    QN = zeros(sn.nstations, sn.nclasses); UN = QN; RN = QN; WN = QN; TN = QN;
    % QN2LQN creates the activity Q<node>_<class> only for a visited (node,
    % class), so its row is found by NAME: a positional index assumed one per
    % station and class and read a neighbour's row on any model with
    % unvisited pairs.
    for r=1:sn.nclasses
        for i=1:sn.nstations
            t = find(strcmp(lqn.names, sprintf('Q%d_%d', sn.stationToNode(i), r)), 1);
            if isempty(t)
                continue
            end
            QN(i,r) = AvgTable.QLen(t);
            % Convention crossing: SolverLQNS reports busy servers over the host
            % servers the work can reach (lsn_host_reach_mult), a Network station
            % reports the per-server fraction, and QN2LQN maps nservers to the host
            % multiplicity; so the busy count is restored and divided by nservers.
            if ~isinf(sn.nservers(i))
                UN(i,r) = AvgTable.Util(t)*lsn_host_reach_mult(lqn, t)/sn.nservers(i);
            else
                UN(i,r) = AvgTable.Util(t);
            end
            RN(i,r) = AvgTable.RespT(t);
            WN(i,r) = AvgTable.ResidT(t);
            TN(i,r) = AvgTable.Tput(t);
        end
    end
    XN=[];
    CN=[];
end

if nargout > 1
    analyzer = @(sn) solver_qns_analyzer(sn, options);
end

sn = self.getStruct;
T = getAvgTputHandles(self);
AN = sn_get_arvr_from_tput(sn, TN, T);

% Apply default(...) convention based on actual method used
if ~strcmp(actualMethod, 'default')
    actualMethod = ['qns.' actualMethod];
end
if strcmp(method, 'default')
    method = ['default/' actualMethod];
else
    method = actualMethod;
end

self.setAvgResults(QN,UN,RN,TN,AN,[],CN,XN,runtime,method);

runtime = toc(T0);
end