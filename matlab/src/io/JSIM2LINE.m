function model = JSIM2LINE(filename,modelName)
% MODEL = JSIM2LINE(FILENAME,MODELNAME)

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
T0=tic;
% import model
Pref.Str2Num = 'always';
xDoc = xml_read(filename,Pref);
try
    xDoc = xDoc.sim;
end

% create network
if nargin<2
    [~,modelName] = fileparts(xDoc.ATTRIBUTE.name);
end
model = Network(modelName);

% create stations
node_name = cellfun(@(x) x.name, {xDoc.node.ATTRIBUTE},'UniformOutput',false)';
% the document's names, '/' and '\' included: every reference INSIDE the
% document (connections, routing targets, referenceSource, preload
% stationName) is looked up here, never in the sanitized node_name, or a node
% such as "I/O 2" is not found (closed_2class_3stat_switch.jsimg failed so)
orig_node_name = node_name;
for i=1:length(node_name)
    node_name{i}=strrep(node_name{i},'/','_');
    node_name{i}=strrep(node_name{i},'\','_');
end

xsection = {xDoc.node.section};
strategy = cell(1,length(node_name));
xsection_par = {};
xsection_i = {};
xsection_javaClass = {};
sink_idx = -1;
source_idx = -1;

% Nodes are created in DOCUMENT ORDER, ClassSwitch nodes included. Creating
% the class-switch elements last (an idea left here as dead code until
% 2026-12-05) is not needed: a ClassSwitch is stateless and its matrix is
% bound by class position, so where it sits in the node list changes the
% node indices and nothing else. Measured: a closed Delay -> PS Queue ->
% ClassSwitch model written by QN2JSIMG and read back gives SolverMVA queue
% lengths identical to the original (max abs difference 0), and
% closed_2class_3stat_switch.jsimg gives the same SolverMVA table with its two
% ClassSwitch nodes listed first or last.
for i=1:length(node_name)
    xsection_i{i} = {xsection{i}};
    xsection_i{i} = xsection_i{i}{1}; %   input, service, and output sections of node i
    xsection_javaClass{i} = {xsection_i{i}.ATTRIBUTE};
    switch xsection_javaClass{i}{1}.className % input section
        case 'JobSink'
            node{i} = Sink(model, node_name{i});
            sink_idx = i;
        case 'RandomSource'
            node{i} = Source(model, node_name{i});
            source_idx = i;
            xrouting{i} = {xsection_i{i}(3).parameter.subParameter.ATTRIBUTE};
            nSources=1;
        case 'Join'
            forkMap=find(cellfun(@any,strfind(cellfun(@class,model.nodes,'UniformOutput',false),'Fork')));
            if length(forkMap)>1
                line_error('LINE:unsupported:Fork', mfilename,'JSIM2LINE supports at most a single fork-join pair.');
            end
            % node{[]} expands to NO argument, so an empty forkMap used to build
            % an unbound two-argument Join rather than failing here.
            if isempty(forkMap)
                line_error('LINE:input:Format', mfilename, sprintf(['JSIM2LINE: Join ''%s'' has no Fork to ' ...
                    'close in this document.'], node_name{i}));
            end
            node{i} = Join(model, node_name{i}, node{forkMap});
            xrouting{i} = {xsection_i{i}(3).parameter.subParameter.ATTRIBUTE};
        case 'Queue'
            switch xsection_javaClass{i}{3}.className
                case 'Fork'
                    node{i} = Fork(model, node_name{i});
                    node{i}.setTasksPerLink(xsection_i{i}(3).parameter(1).value); %jobsPerLink
                    xrouting{i} = {xsection_i{i}(3).parameter(4).subParameter.ATTRIBUTE};
                otherwise
                    switch xsection_javaClass{i}{2}.className
                        case 'ServiceTunnel'
                            node{i} = Router(model, node_name{i});
                            xrouting{i} = {xsection_i{i}(3).parameter.subParameter.ATTRIBUTE};
                        otherwise
                            xsection_par{i} = {xsection{i}.parameter};
                            xsection_i_par{i} = xsection_i{i}.parameter;

                            xsection_i_value{i} = {xsection_i_par{i}.value};
                            xsection_i_par_attr{i} = {xsection_i_par{i}.ATTRIBUTE};

                            xsection_i_subpar{i} = {xsection_i_par{i}.subParameter};
                            %if xsection_i_value{i}{1}==-1
                            %    node{i} = Router(model, node_name{i});
                            %else

                            xsvc{i} = {xsection_i{i}(2).parameter.subParameter};
                            xrouting{i} = {xsection_i{i}(3).parameter.subParameter.ATTRIBUTE};

                            %    xget_strategy{i} = {xsection_i_par{i}.ATTRIBUTE};
                            %     switch xget_strategy{i}{3}.name
                            %         case 'LCFSstrategy'
                            %             strategy{i} = SchedStrategy.LCFS;
                            %         case 'FCFSstrategy'
                            %             strategy{i} = SchedStrategy.FCFS;
                            %     end

                            xput_strategy{i} = xsection_i_par{i};
                            switch xput_strategy{i}(3).ATTRIBUTE.name
                                case 'retrialDistributions'
                                    % new XML format from 1.2.0
                                    %xretrial_strategy{i}= {xput_strategy{i}(4)};
                                    xput_strategy{i}= {xput_strategy{i}(5).subParameter.ATTRIBUTE};
                                otherwise
                                    xput_strategy{i}= {xput_strategy{i}(4).subParameter.ATTRIBUTE};
                            end
                            switch xput_strategy{i}{1}.name
                                case 'TailStrategy'
                                    strategy{i} = SchedStrategy.FCFS;
                                case 'TailStrategyPriority'
                                    strategy{i} = SchedStrategy.HOL;
                                case 'HeadStrategy'
                                    strategy{i} = SchedStrategy.LCFS;
                                case 'RandStrategy'
                                    strategy{i} = SchedStrategy.SIRO;
                                case 'SJFStrategy'
                                    strategy{i} = SchedStrategy.SJF;
                                case 'SEPTStrategy'
                                    strategy{i} = SchedStrategy.SEPT;
                                case 'LJFStrategy'
                                    strategy{i} = SchedStrategy.LJF;
                                case 'LEPTStrategy'
                                    strategy{i} = SchedStrategy.LEPT;
                            end

                            xsection_i_type{i} = {xsection{i}.ATTRIBUTE};
                            switch xsection_i_type{i}{2}.className
                                case 'Delay'
                                    node{i} = Delay(model, node_name{i});
                                    xcapacity = {xsection_i_par{i}.value};
                                    node{i}.setCapacity(xcapacity{1}); % buffer size
                                case 'Server'
                                    node{i} = Queue(model, node_name{i}, strategy{i});
                                    xcapacity = {xsection_i_par{i}.value};
                                    node{i}.setCapacity(xcapacity{1}); % buffer size
                                    xsection_par_val{i} = {xsection_par{end}{2}.value};
                                    node{i}.setNumServers(xsection_par_val{i}{1});
                                    switch SchedStrategy.toId(strategy{i})
                                        case SchedStrategy.SEPT
                                            schedparams{i} = NaN;
                                    end
                                case 'PSServer' % requires JMT >= 1.0.2
                                    strategy_i_sub={xsection_par{i}{2}.subParameter};
                                    strategy_i_sub4=strategy_i_sub{4}; strategy_i_sub4={strategy_i_sub4.ATTRIBUTE};
                                    strategy_i_sub5=strategy_i_sub{5};
                                    schedparams{i} = cell2mat({strategy_i_sub5.value});
                                    r=1; % we assume the strategies are identical across classes
                                    switch strategy_i_sub4{r}.name
                                        case 'EPSStrategy'
                                            strategy{i} = SchedStrategy.PS;
                                        case 'DPSStrategy'
                                            strategy{i} = SchedStrategy.DPS;
                                        case 'GPSStrategy'
                                            strategy{i} = SchedStrategy.GPS;
                                        case 'EPSStrategyPriority'
                                            strategy{i} = SchedStrategy.PSPRIO;
                                        case 'DPSStrategyPriority'
                                            strategy{i} = SchedStrategy.DPSPRIO;
                                        case 'GPSStrategyPriority'
                                            strategy{i} = SchedStrategy.GPSPRIO;
                                    end
                                    node{i} = Queue(model, node_name{i}, strategy{i});
                                    xcapacity = {xsection_i_par{i}.value};
                                    node{i}.setCapacity(xcapacity{1}); % buffer size
                                    xsection_par_val{i} = {xsection_par{end}{2}.value};
                                    node{i}.setNumServers(xsection_par_val{i}{1});
                                case 'ClassSwitch'
                                    strategy_i_sub={xsection_par{i}{2}.subParameter};
                                    strategy_i_sub1=strategy_i_sub{1}; strategy_i_sub1={strategy_i_sub1.subParameter};
                                    csMatrix = zeros(length(strategy_i_sub1));
                                    for r=1:length(strategy_i_sub1)
                                        csMatrix(r,:) = cell2mat({strategy_i_sub1{r}.value});
                                    end
                                    node{i} = ClassSwitch(model, node_name{i}, csMatrix);
                            end
                    end
            end
        case 'Storage'
            node{i} = Place(model, node_name{i});
        case 'Enabling'
            node{i} = Transition(model, node_name{i});
    end
end

% create classes
classes = {xDoc.userClass.ATTRIBUTE};
% JMT uses higher priority value = higher priority, LINE uses lower value = higher priority
% We need to invert priorities when importing from JMT
maxPrio = 0;
for r=1:length(classes)
    if classes{r}.priority > maxPrio
        maxPrio = classes{r}.priority;
    end
end
for r=1:length(classes)
    ref = findstring(orig_node_name,classes{r}.referenceSource);
    % Invert priority: JMT uses higher=higher, LINE uses lower=higher
    linePrio = maxPrio - classes{r}.priority;
    switch classes{r}.type
        case JobClassType.toText(JobClassType.CLOSED)
            jobclass{r} =  ClosedClass(model, classes{r}.name, classes{r}.customers, node{ref}, linePrio);
        case JobClassType.toText(JobClassType.OPEN)
            % sink and source have been created before
            jobclass{r} =  OpenClass(model, classes{r}.name, linePrio);
            if strcmpi(classes{r}.referenceSource,'StatelessClassSwitcher')
                sourceIdx = cellisa(node,'Source');
                node{sourceIdx}.setArrival(jobclass{r},Disabled.getInstance());
            end
    end
end


for i=1:length(node_name)
    xsection_i{i} = {xsection{i}};
    xsection_i{i} = xsection_i{i}{1}; %   input, service, and output sections of node i
    xsection_javaClass{i} = {xsection_i{i}.ATTRIBUTE};
    switch xsection_javaClass{i}{1}.className % input section

        case 'Storage'
            node{i}.init();
            if xsection_i{1,i}(1).parameter(1).value == -1
                node{i}.setCapacity(Inf);
            else
                node{i}.setCapacity(xsection_i{1,i}(1).parameter(1).value);
            end
            if isa(xsection_i{1, i}(1).parameter(2).refClass,'cell')
                nclasses = length(xsection_i{1, i}(1).parameter(2).refClass);
            else
                nclasses = 1;
            end
            for c=1:nclasses
                if xsection_i{1, i}(1).parameter(2).subParameter(c).value == -1
                    node{i}.setClassCapacity(c, Inf);
                else
                    node{i}.setClassCapacity(c, xsection_i{1, i}(1).parameter(2).subParameter(c).value);
                end
                switch xsection_i{1, i}(1).parameter(3).subParameter(c).value
                    case 'BAS blocking'
                        node{i}.setDropRule(c, DropStrategy.BAS);
                    case 'drop'
                        node{i}.setDropRule(c, DropStrategy.DROP);
                    case 'waiting queue'
                        node{i}.setDropRule(c, DropStrategy.WAITQ);
                end
            end
            node{i}.setState(0);

        case 'Enabling'
            % Enabling Section
            nmodes = length(xsection_i{1, i}(1).parameter(1).subParameter);
            for m=1:nmodes
                node{i}.setModeNames(m, xsection_i{1, i}(2).parameter(1).subParameter(m).value);
            end
            node{i}.init();
            for m=1:nmodes
                ninputs = length(xsection_i{1, i}(1).parameter(1).subParameter(m).subParameter.subParameter);
                for j=1:ninputs
                    refClasses = xsection_i{1, i}(1).parameter(1).subParameter(m).subParameter.subParameter(j).subParameter(2).refClass;
                    if isa(refClasses,'cell')
                        nclasses = length(refClasses);
                    else
                        nclasses = 1;
                    end
                    nodeName = xsection_i{1, i}(1).parameter(1).subParameter(m).subParameter.subParameter(j).subParameter(1).value;                    
                    targetNode = model.getNodeByName(nodeName);
                    for k=1:nclasses
                        enable = xsection_i{1, i}(1).parameter(1).subParameter(m).subParameter.subParameter(j).subParameter(2).subParameter(k).value;
                        if enable == -1
                            node{i}.setEnablingConditions(m,k,targetNode,Inf);
                        else
                            node{i}.setEnablingConditions(m,k,targetNode,enable);
                        end
                        inhibit = xsection_i{1, i}(1).parameter(2).subParameter(m).subParameter.subParameter(j).subParameter(2).subParameter(k).value;
                        if inhibit == -1 || inhibit == 0
                            % JMT encodes "no inhibitor arc" as 0 (see the
                            % Inf->0 mapping in saveInhibitingConditions.m); a
                            % threshold of 0 would otherwise inhibit at >=0
                            % tokens, i.e. always, deadlocking the transition.
                            node{i}.setInhibitingConditions(m,k,targetNode,Inf);
                        else
                            node{i}.setInhibitingConditions(m,k,targetNode,inhibit);
                        end
                    end
                end
            end
            % Timing Section
            for m=1:nmodes
                numOfServers = xsection_i{1, i}(2).parameter(2).subParameter(m).value;
                if numOfServers == -1
                    node{i}.setNumberOfServers(m, Inf);
                else
                    node{i}.setNumberOfServers(m, numOfServers);
                end
                timingSt = xsection_i{1, i}(2).parameter(3).subParameter(m).ATTRIBUTE.classPath;
                if strcmp(timingSt,'jmt.engine.NetStrategies.ServiceStrategies.ZeroServiceTimeStrategy')
                    node{i}.setTimingStrategy(m,TimingStrategy.IMMEDIATE);
                else
                    node{i}.setTimingStrategy(m,TimingStrategy.TIMED);
                    distribution = xsection_i{1, i}(2).parameter(3).subParameter(m).subParameter(1).ATTRIBUTE.name;
                    lambda = xsection_i{1, i}(2).parameter(3).subParameter(m).subParameter(2).subParameter(1).value;
                    switch distribution
                        case 'Exponential'
                            node{i}.setDistribution(m,Exp(lambda));
                        case 'Erlang'
                            lambda1 = xsection_i{1, i}(2).parameter(3).subParameter(m).subParameter(2).subParameter(2).value;
                            node{i}.setDistribution(m,Erlang(lambda, lambda1));
                        case 'Hyperexponential'
                            lambda1 = xsection_i{1, i}(2).parameter(3).subParameter(m).subParameter(2).subParameter(2).value;
                            lambda2 = xsection_i{1, i}(2).parameter(3).subParameter(m).subParameter(2).subParameter(3).value;
                            node{i}.setDistribution(m,HyperExp(lambda, lambda1, lambda2));
                        case 'Coxian'
                            lambda1 = xsection_i{1, i}(2).parameter(3).subParameter(m).subParameter(2).subParameter(2).value;
                            lambda2 = xsection_i{1, i}(2).parameter(3).subParameter(m).subParameter(2).subParameter(3).value;
                            node{i}.setDistribution(m,Coxian([lambda, lambda1], [lambda2,1]));
                        case 'Deterministic'
                            node{i}.setDistribution(m,Det(lambda));
                        case 'Pareto'
                            lambda1 = xsection_i{1, i}(2).parameter(3).subParameter(m).subParameter(2).subParameter(2).value;
                            node{i}.setDistribution(m,Pareto(lambda, lambda1));
                        case 'Gamma'
                            lambda1 = xsection_i{1, i}(2).parameter(3).subParameter(m).subParameter(2).subParameter(2).value;
                            node{i}.setDistribution(m,Gamma(lambda, lambda1));
                        case 'Uniform'
                            lambda1 = xsection_i{1, i}(2).parameter(3).subParameter(m).subParameter(2).subParameter(2).value;
                            node{i}.setDistribution(m,Uniform(lambda, lambda1));
                        case 'Replayer'
                            node{i}.setDistribution(m,Replayer(lambda));
                        case 'Trace'
                            node{i}.setDistribution(m,Trace(lambda));
                        case 'Weibull'
                            lambda1 = xsection_i{1, i}(2).parameter(3).subParameter(m).subParameter(2).subParameter(2).value;
                            node{i}.setDistribution(m,Weibull(lambda1, lambda)); % scale and shape are inverted in the constructor
                        case 'Lognormal'
                            lambda1 = xsection_i{1, i}(2).parameter(3).subParameter(m).subParameter(2).subParameter(2).value;
                            node{i}.setDistribution(m,Lognormal(lambda, lambda1));
                        otherwise
                            error('The model includes an arrival distribution not supported by the model-to-model transformation from JMT.')
                    end
                end
                firingPriorities = xsection_i{1, i}(2).parameter(4).subParameter(m).value;
                node{i}.setFiringPriorities(m, firingPriorities);
                firingWeights = xsection_i{1, i}(2).parameter(5).subParameter(m).value;
                node{i}.setFiringWeights(m, firingWeights);
            end
            % Firing Section
            for m=1:nmodes
                if isfield(xsection_i{1, i}(3).parameter(1).subParameter(m).subParameter,'CONTENT')
                    noutputs = 0;
                else
                    noutputs = length(xsection_i{1, i}(3).parameter(1).subParameter(m).subParameter.subParameter);
                end
                for j=1:noutputs
                    refClasses = xsection_i{1, i}(3).parameter(1).subParameter(m).subParameter.subParameter(j).subParameter(2).refClass;
                    if isa(refClasses, 'cell')
                        nclasses = length(refClasses);
                    else
                        nclasses = 1;
                    end
                    nodeName = xsection_i{1, i}(3).parameter(1).subParameter(m).subParameter.subParameter(j).subParameter(1).value;
                    for k=1:nclasses
                        outcome = xsection_i{1, i}(3).parameter(1).subParameter(m).subParameter.subParameter(j).subParameter(2).subParameter(k).value;
                        if outcome == -1
                            node{i}.setFiringOutcome(m,k,nodeName,Inf);
                        else
                            node{i}.setFiringOutcome(m,k,nodeName,outcome);
                        end
                    end
                end
            end
    end
end

schedparams = cell(1,length(node_name));
% set service distributions
for i=1:length(node_name)
    if isa(node{i},'Source')
        for r=1:length(classes)
            xsection_par{i} = {xsection{i}.parameter};
            xsection_i_par{i} = xsection_i{i}.parameter;
            xsection_i_subpar{i} = {xsection_i_par{i}.subParameter};
            xarv_statdistrib{i}{r}={xsection_i_subpar{i}{1}.subParameter};
            if isempty(xarv_statdistrib{i}{r}{r})
                node{i}.setArrival(jobclass{r}, Disabled.getInstance());
            else
                xarv_statdistrib{i}{r}={xarv_statdistrib{i}{r}{r}.ATTRIBUTE};
                xarv{i} = {xsection_i{i}(1).parameter.subParameter};
                xarv_sec{i} = {xarv{i}{1}.subParameter};
                switch xarv_statdistrib{i}{r}{1}.name
                    case 'Exponential'
                        par={xarv_sec{i}{r}.subParameter}; par=par{2};
                        node{i}.setArrival(jobclass{r}, Exp(par.value));
                    case 'Erlang'
                        par={xarv_sec{i}{r}.subParameter}; par=par{2};
                        node{i}.setArrival(jobclass{r}, Erlang(par(1).value,par(2).value));
                    case 'Hyperexponential'
                        par={xarv_sec{i}{r}.subParameter}; par=par{2};
                        node{i}.setArrival(jobclass{r}, HyperExp(par(1).value,par(2).value,par(3).value));
                    case 'Coxian'
                        par={xarv_sec{i}{r}.subParameter}; par=par{2};
                        node{i}.setArrival(jobclass{r}, Coxian([par(1).value,par(2).value],[par(3).value,1]));
                    case 'Deterministic'
                        par={xarv_sec{i}{r}.subParameter}; par=par{2};
                        node{i}.setArrival(jobclass{r}, Det(par.value));
                    case 'Pareto'
                        par={xarv_sec{i}{r}.subParameter}; par=par{2};
                        node{i}.setArrival(jobclass{r}, Pareto(par(1).value, par(2).value));
                    case 'Weibull'
                        par={xarv_sec{i}{r}.subParameter}; par=par{2};
                        node{i}.setArrival(jobclass{r}, Weibull(par(1).value, par(2).value));
                    case 'Lognormal'
                        par={xarv_sec{i}{r}.subParameter}; par=par{2};
                        node{i}.setArrival(jobclass{r}, Lognormal(par(1).value, par(2).value));
                    case 'Gamma'
                        par={xarv_sec{i}{r}.subParameter}; par=par{2};
                        node{i}.setArrival(jobclass{r}, Gamma(par(1).value, par(2).value));
                    case 'Uniform'
                        par={xarv_sec{i}{r}.subParameter}; par=par{2};
                        node{i}.setArrival(jobclass{r}, Uniform(par(1).value, par(2).value));
                    case 'Replayer'
                        par={xarv_sec{i}{r}.subParameter}; par=par{2};
                        node{i}.setArrival(jobclass{r}, Replayer(par.value));
                    case 'Trace'
                        par={xarv_sec{i}{r}.subParameter}; par=par{2};
                        node{i}.setArrival(jobclass{r}, Trace(par.value));
                    case 'Burst (MMPP2)'
                        par={xarv_sec{i}{r}.subParameter}; par=par{2};
                        node{i}.setArrival(jobclass{r}, MMPP2(par(1).value,par(2).value,par(3).value,par(4).value));                        
                    case 'Burst (MAP)'
                        par={xarv_sec{i}{r}.subParameter}; par=par{2};
                        pars = {par(1).subParameter.subParameter};
                        D0 = [];
                        for c=1:length(pars)
                            D0 = [D0; pars{c}.value];
                        end
                        pars = {par(2).subParameter.subParameter};
                        D1 = [];
                        for c=1:length(pars)
                            D1 = [D1; pars{c}.value];
                        end
                        ax = MAP(D0,D1);
                        node{i}.setArrival(jobclass{r}, ax);
                    case 'Phase-Type'
                        par={xarv_sec{i}{r}.subParameter}; par=par{2};
                        alpha = [par(1).subParameter.subParameter.value];
                        pars = {par(2).subParameter.subParameter};
                        T = [];
                        for c=1:length(pars)
                            T = [T; pars{c}.value];
                        end
                        if any(any(tril(T,-1))>0) % not APH, use general PH
                            ax = PH(alpha, T);
                        else % APH
                            ax = APH(alpha, T);
                        end
                        node{i}.setArrival(jobclass{r}, ax);
                    otherwise
                        line_warning(mfilename,'The model includes an arrival distribution (%s) not directly supported by the model-to-model transformation from JMT. Attempting APH moment-matching.', xarv_statdistrib{i}{r}{1}.name);
                        try
                            par={xarv_sec{i}{r}.subParameter}; par=par{2};
                            mean_val = 1/par(1).value; % JMT stores rate (lambda) as first parameter
                            if length(par) >= 2
                                scv_val = par(2).value^2; % JMT stores c (CoV) as second parameter
                                node{i}.setArrival(jobclass{r}, APH.fit(mean_val, scv_val));
                            else
                                node{i}.setArrival(jobclass{r}, Exp(par(1).value));
                            end
                        catch me
                            line_warning(mfilename,'APH moment-matching failed for arrival distribution %s: %s. Using Exp(1) as fallback.', xarv_statdistrib{i}{r}{1}.name, me.message);
                            node{i}.setArrival(jobclass{r}, Exp(1));
                        end
                end
            end
        end
    elseif isa(node{i},'Queue') || isa(node{i},'Delay') || isa(node{i},'DelayStation')
        if isempty(schedparams{i})
            switch SchedStrategy.toId(strategy{i})
                case {SchedStrategy.SEPT,SchedStrategy.LEPT}
                    schedparams{i} = NaN*ones(1,length(classes));
                otherwise
                    schedparams{i} = ones(1,length(classes));
            end
        end
        for r=1:length(classes)
            switch xsection_i_type{i}{2}.className
                case 'StatelessClassSwitcher'
                    % do nothing
                    continue
                case 'Delay'
                    xsvc_sec{i} = {xsvc{i}{1}.subParameter};
                otherwise
                    xsvc_sec{i} = {xsvc{i}{3}.subParameter};
            end
            if isempty(xsvc_sec{i}{r})
                xsvc_statdistrib{i}{r}={struct('name','Disabled')};
            else
                xsvc_statdistrib{i}{r}={xsvc_sec{i}{r}.ATTRIBUTE};
            end
            para_ir = schedparams{i}(r);
            switch xsvc_statdistrib{i}{r}{1}.name
                case 'Disabled'
                    node{i}.setService(jobclass{r}, Disabled.getInstance());
                case 'Replayer'
                    par={xsvc_sec{i}{r}.subParameter}; par=par{2};
                    node{i}.setService(jobclass{r}, Replayer(par.value), para_ir);
                case 'Trace'
                    par={xsvc_sec{i}{r}.subParameter}; par=par{2};
                    node{i}.setService(jobclass{r}, Trace(par.value), para_ir);
                case 'Exponential'
                    par={xsvc_sec{i}{r}.subParameter}; par=par{2};
                    node{i}.setService(jobclass{r}, Exp(par.value), para_ir);
                case 'Erlang'
                    par={xsvc_sec{i}{r}.subParameter}; par=par{2};
                    node{i}.setService(jobclass{r}, Erlang(par(1).value,par(2).value), para_ir);
                case 'Hyperexponential'
                    par={xsvc_sec{i}{r}.subParameter}; par=par{2};
                    node{i}.setService(jobclass{r}, HyperExp(par(1).value,par(2).value,par(3).value), para_ir);
                case 'Coxian'
                    par={xsvc_sec{i}{r}.subParameter}; par=par{2};
                    node{i}.setService(jobclass{r}, Coxian([par(1).value,par(2).value],[par(3).value,1]), para_ir);
                case 'Deterministic'
                    par={xsvc_sec{i}{r}.subParameter}; par=par{2};
                    node{i}.setService(jobclass{r}, Det(par.value));
                case 'Pareto'
                    par={xsvc_sec{i}{r}.subParameter}; par=par{2};
                    node{i}.setService(jobclass{r}, Pareto(par(1).value, par(2).value));
                case 'Weibull'
                    par={xsvc_sec{i}{r}.subParameter}; par=par{2};
                    node{i}.setService(jobclass{r}, Weibull(par(1).value, par(2).value));
                case 'Lognormal'
                    par={xsvc_sec{i}{r}.subParameter}; par=par{2};
                    node{i}.setService(jobclass{r}, Lognormal(par(1).value, par(2).value));
                case 'Gamma'
                    par={xsvc_sec{i}{r}.subParameter}; par=par{2};
                    node{i}.setService(jobclass{r}, Gamma(par(1).value, par(2).value));
                case 'Burst (MMPP2)'
                    par={xsvc_sec{i}{r}.subParameter}; par=par{2};
                    node{i}.setService(jobclass{r}, MMPP2(par(1).value,par(2).value,par(3).value,par(4).value));
                case 'Burst (MAP)'
                    par={xsvc_sec{i}{r}.subParameter}; par=par{2};
                    pars = {par(1).subParameter.subParameter};
                    D0 = [];
                    for c=1:length(pars)
                        D0 = [D0; pars{c}.value];
                    end
                    pars = {par(2).subParameter.subParameter};
                    D1 = [];
                    for c=1:length(pars)
                        D1 = [D1; pars{c}.value];
                    end
                    ax = MAP(D0,D1);
                    node{i}.setService(jobclass{r}, ax);
                case 'Phase-Type'
                    par={xsvc_sec{i}{r}.subParameter}; par=par{2};
                    alpha = [par(1).subParameter.subParameter.value];
                    pars = {par(2).subParameter.subParameter};
                    T = [];
                    for c=1:length(pars)
                        T = [T; pars{c}.value];
                    end
                    if any(any(tril(T,-1))>0) % not APH, use general PH
                        ax = PH(alpha, T);
                    else % APH
                        ax = APH(alpha, T);
                    end
                    node{i}.setService(jobclass{r}, ax);
                case 'Uniform'
                    par={xsvc_sec{i}{r}.subParameter}; par=par{2};
                    node{i}.setService(jobclass{r}, Uniform(par(1).value, par(2).value));
                otherwise
                    line_warning(mfilename,'The model includes a service distribution (%s) not directly supported by the model-to-model transformation from JMT. Attempting APH moment-matching.', xsvc_statdistrib{i}{r}{1}.name);
                    try
                        par={xsvc_sec{i}{r}.subParameter}; par=par{2};
                        mean_val = 1/par(1).value; % JMT stores rate (lambda) as first parameter
                        if length(par) >= 2
                            scv_val = par(2).value^2; % JMT stores c (CoV) as second parameter
                            node{i}.setService(jobclass{r}, APH.fit(mean_val, scv_val), para_ir);
                        else
                            node{i}.setService(jobclass{r}, Exp(par(1).value), para_ir);
                        end
                    catch me
                        line_warning(mfilename,'APH moment-matching failed for service distribution %s: %s. Using Exp(1) as fallback.', xsvc_statdistrib{i}{r}{1}.name, me.message);
                        node{i}.setService(jobclass{r}, Exp(1), para_ir);
                    end
            end
        end
        for c=1:length(xsection_i_par_attr{i})
            switch xsection_i_par_attr{i}{c}.name
                case 'size'
                    node{i}.input.setSize(xsection_i_value{i}{c}); % buffer size
            end
        end
    end
end

% create links
C = zeros(length(node_name)); % connection matrix
links = {xDoc.connection.ATTRIBUTE};
for l=1:length(links)
    source = findstring(orig_node_name,links{l}.source);
    target = findstring(orig_node_name,links{l}.target);
    %    model.addLink(station{source},station{target});
    C(source,target) = 1;
end

% assign routing probabilities
P = zeros(length(node_name)*length(classes));
for from=1:length(node_name)
    for target=1:length(node_name)
        if C(from,target)
            model.addLink(node{from},node{target});
        end
    end
end

for from=1:length(node_name)
    switch  class(node{from})
        case 'Place'
        case 'Transition'
        case 'Sink'
        otherwise
            for r=1:length(classes)
                switch xrouting{from}{r}.name
                    case 'Random'
                        node{from}.setRouting(jobclass{r},RoutingStrategy.RAND);
                        %                     targets = find(C(from,:));
                        %                     if isa(jobclass{r},'Class')
                        %                         targets = setdiff(targets, [sink_idx, source_idx]);
                        %                     end
                        %                     for target = targets(:)'
                        % %                        node{from}.setProbRouting(jobclass{r}, node{target}, 1 / length(targets));
                        %                        P((from-1)*length(classes)+r, (target-1)*length(classes)+r) = 1 / length(targets);
                        %                     end
                    case 'Probabilities'
                        node{from}.setRouting(jobclass{r},RoutingStrategy.PROB);
                        xroutprobarray = {xsection_i{from}(3).parameter.subParameter.subParameter};
                        xroutprob = {xroutprobarray{r}.subParameter}; xroutprob = xroutprob{1};
                        xroutprobdest = {xroutprob.subParameter};
                        for j=1:length(xroutprobdest)
                            xprob={xroutprobdest{j}.value};
                            target = findstring(orig_node_name,xprob{1});
                            prob = xprob{2};
                            node{from}.setProbRouting(jobclass{r}, node{target}, prob);
                            %                        P((from-1)*length(classes)+r, (target-1)*length(classes)+r) = prob;
                        end
                    case 'Power of k'
                        % see _kb/12-interfaces-and-docs.md (JSIM2LINE.m routing-strategy indexing)
                        k = 2;              % JMT default when <k> is absent
                        withMemory = false; % JMT default when <withMemory> is absent
                        xstrat = xsection_i{from}(3).parameter.subParameter(r);
                        if isfield(xstrat,'subParameter')
                            xpars = xstrat.subParameter;
                            for pj = 1:numel(xpars)
                                if ~isfield(xpars(pj),'ATTRIBUTE') || ~isfield(xpars(pj),'value')
                                    continue
                                end
                                switch xpars(pj).ATTRIBUTE.name
                                    case 'k'
                                        k = xpars(pj).value;
                                        if ischar(k)
                                            k = str2double(k);
                                        end
                                    case 'withMemory'
                                        % A LINE-written file parses as logical,
                                        % a hand-written or older JMT one as the
                                        % text 'true'/'false'.
                                        wm = xpars(pj).value;
                                        if ischar(wm)
                                            withMemory = strcmpi(strtrim(wm),'true');
                                        else
                                            withMemory = logical(wm);
                                        end
                                end
                            end
                        end
                        % JMT withMemory=true selects Anselmi & Dufour
                        % SQ(d,N), which LINE does not implement. The flag is
                        % dropped and the model is imported as plain SQ(d).
                        if withMemory
                            line_warning(mfilename, 'JMT <withMemory>=true ignored: LINE supports SQ(d) only, so the imported model will not match JMT.');
                        end
                        node{from}.setRouting(jobclass{r}, RoutingStrategy.SQ, k);
                    case 'Round Robin'
                        node{from}.setRouting(jobclass{r},RoutingStrategy.RROBIN);
                    case 'Weighted Round Robin'
                        node{from}.setRouting(jobclass{r},RoutingStrategy.WRROBIN);
                        xroutprobarray = {xsection_i{from}(3).parameter.subParameter.subParameter};
                        xroutprob = {xroutprobarray{r}.subParameter}; xroutprob = xroutprob{1};
                        xroutprobdest = {xroutprob.subParameter};
                        for j=1:length(xroutprobdest)
                            xprob={xroutprobdest{j}.value};
                            target = findstring(orig_node_name,xprob{1});
                            weight = xprob{2};
                            node{from}.setRouting(RoutingStrategy.WRROBIN, node{target}, jobclass{r}, weight);
                        end
                    case 'Join the Shortest Queue (JSQ)'
                        node{from}.setRouting(jobclass{r},RoutingStrategy.JSQ);
                    case 'Disabled'
                        node{from}.setRouting(jobclass{r},RoutingStrategy.DISABLED);
                end
            end
    end
end
%model.link(P);
%line_printf(['JMT2LINE parsing time: ',num2str(Ttot),' s\n']);

% Fork branches. With isSimplifiedFork=false JMT ignores the node-wide
% jobsPerLink and serves each branch from its OutPathEntry (an activation
% probability and a jobs-per-link distribution), which is what saveForkStrategy
% writes for a per-link or random fanout. Reading jobsPerLink alone imported
% open_1class_3stat_advfork.jsimg (jobsPerLink=3, branches of 2, 1 and 1 jobs) with
% three jobs on every link, an unstable model.
for from=1:length(node_name)
    if isa(node{from},'Fork')
        jsimImportForkBranches(node{from}, xsection_i{from}(3), jobclass, node, orig_node_name);
    end
end

% Finite capacity regions (JSIM <blockingRegion>), the inverse of the writer's
% region export. They used to be skipped, so open_2class_3stat_fcr.jsimg, whose
% region drops class 1 above 4 jobs, was imported unconstrained and unstable.
if isfield(xDoc,'blockingRegion')
    for g=1:numel(xDoc.blockingRegion)
        jsimImportRegion(model, jsimItem(xDoc.blockingRegion, g), jobclass, node, orig_node_name);
    end
end

if length(model.getIndexSourceStation)>1
    txt = sprintf('LINE supports JMT models with at most a single source node. You can refactor your JMT model in several ways:\n - If you are mapping in JMT each class to a different source, this is not required. You can instead assign the same reference station to each class and configure class routing in the routing panel of the source node.\n - In more general cases, you may follow these three steps:\n    (1) give a different name to each class of arrival, assigning these classes to a single source as reference station.\n    (2) put a class-switch node after the source to switch the new classes into the original classes they were in the model with multiple sources.\n    (3) configure the routing section of this class-switch node to set the same routing for the classes as they were in the original model.\n');
    error(txt);
end


% Preload
state = zeros(length(node),length(classes));
if isfield(xDoc,'preload') && ~isempty(xDoc.preload.stationPopulations)
    npreloadStates = length(xDoc.preload.stationPopulations);
    for st=1:npreloadStates
        nodeName = xDoc.preload.stationPopulations(st).ATTRIBUTE.stationName;
        ind = findstring(orig_node_name, nodeName);
        for r=1:length(xDoc.preload.stationPopulations(st).classPopulation)
            c = model.getClassIndex(xDoc.preload.stationPopulations(st).classPopulation(r).ATTRIBUTE.refClass);
            state(ind,c) = xDoc.preload.stationPopulations(st).classPopulation(r).ATTRIBUTE.population;
        end
        % A PLACE NEEDS NO SPECIAL CASE HERE. A multi-class preload used to be
        % refused as a "colored Petri net", but a Place has been per-class since
        % it was given Storage(classes)/Linkage(classes) and a per-class
        % classCap, the Enabling and Firing parsers above already read one arc
        % weight per refClass, and INITFROMMARGINAL sets a Place from the same
        % (node,class) row it sets every other stateful node from. The refusal
        % was left over from before that and only fired on the preload, so an
        % identical colored net WITHOUT a preload imported fine.
    end
end
try
    model.initFromMarginal(state);
catch
    % NAME WHAT ACTUALLY BROKE. The common cause is a preload above the
    % per-class capacity the SAME file declares: JMT does not cross-check the
    % two (it simply starts there and lets the drop rule stop the place from
    % growing), while LINE's state space cannot hold a marking above a
    % capacity, so State.isValid rejects it. Reporting that as a bare "failed
    % to initialize" left the model silently at the zero marking, which is a
    % different model from the one the file describes.
    over = '';
    snImp = model.getStruct();
    for ind = 1:size(state,1)
        ist = snImp.nodeToStation(ind);
        if ist > 0
            for r = 1:size(state,2)
                if state(ind,r) > snImp.classcap(ist,r)
                    over = sprintf('%s\n - ''%s'' preloads %g tokens of class ''%s'' but declares a capacity of %g for it', ...
                        over, snImp.nodenames{ind}, state(ind,r), snImp.classnames{r}, snImp.classcap(ist,r));
                end
            end
        end
    end
    if ~isempty(over)
        line_error('LINE:input:Format', mfilename, sprintf(['Import failed: the preload of this model lies outside the state space it declares:%s\n' ...
            'Raise the capacity or lower the preload so the two agree.'], over));
    end
    line_warning(mfilename,'Import failed to automatically initialize the model.\n');
end
Ttot=toc(T0);
end

function x = jsimItem(arr, k)
% X = JSIMITEM(ARR, K) the K-th element of an xml_read child list, which is a
% struct array or a cell array depending on the siblings' shapes.
if iscell(arr)
    x = arr{k};
else
    x = arr(k);
end
end

function n = jsimCount(s, field)
% N = JSIMCOUNT(S, FIELD) how many FIELD children S has.
if isstruct(s) && isfield(s, field) && ~isempty(s.(field))
    n = numel(s.(field));
else
    n = 0;
end
end

function v = jsimText(v)
% V = JSIMTEXT(V) a value as text: xml_read with Str2Num='always' turns a
% numeric-looking name or a true/false into a number or a logical.
if isnumeric(v) || islogical(v)
    if islogical(v)
        if v, v = 'true'; else, v = 'false'; end
    else
        v = num2str(v);
    end
end
end

function v = jsimNum(v)
% V = JSIMNUM(V) a value as a double.
if ischar(v) || isstring(v)
    v = str2double(v);
end
v = double(v);
end

function sub = jsimNamed(s, name)
% SUB = JSIMNAMED(S, NAME) the parameter/subParameter child of S whose
% name attribute is NAME, or [] when absent.
sub = [];
for field = {'parameter','subParameter'}
    for k=1:jsimCount(s, field{1})
        c = jsimItem(s.(field{1}), k);
        if isfield(c,'ATTRIBUTE') && isfield(c.ATTRIBUTE,'name') && strcmp(jsimText(c.ATTRIBUTE.name), name)
            sub = c;
            return
        end
    end
end
end

function jsimImportForkBranches(fork, section, jobclass, node, orig_node_name)
% JSIMIMPORTFORKBRANCHES per-branch fork strategy of a JSIM Fork section when
% isSimplifiedFork is false, the inverse of saveForkStrategy.
simp = jsimNamed(section, 'isSimplifiedFork');
strat = jsimNamed(section, 'ForkStrategy');
if isempty(simp) || isempty(strat) || ~isfield(simp,'value') || ~strcmpi(strtrim(jsimText(simp.value)),'false')
    return
end
refc = strat.refClass;
if ~iscell(refc)
    refc = {refc};
end
cls = []; dst = []; prb = []; pts = {}; wts = {};
for k=1:min(numel(refc), jsimCount(strat,'subParameter'))
    r = find(cellfun(@(jc) strcmp(jc.name, jsimText(refc{k})), jobclass), 1);
    if isempty(r)
        continue
    end
    cstrat = jsimItem(strat.subParameter, k);
    if jsimCount(cstrat,'subParameter') == 0
        continue
    end
    entryArray = jsimItem(cstrat.subParameter, 1);
    for e=1:jsimCount(entryArray,'subParameter')
        outPath = jsimItem(entryArray.subParameter, e);
        unitp = jsimNamed(outPath, 'outUnitProbability');
        jpl = jsimNamed(outPath, 'JobsPerLinkDis');
        if isempty(unitp) || isempty(jpl)
            continue
        end
        st = jsimNamed(unitp, 'stationName');
        pr = jsimNamed(unitp, 'probability');
        target = findstring(orig_node_name, jsimText(st.value));
        if target < 1
            continue
        end
        numbers = []; weights = [];
        for q=1:jsimCount(jpl,'subParameter')
            entry = jsimItem(jpl.subParameter, q);
            nn = jsimNamed(entry, 'numbers');
            ww = jsimNamed(entry, 'probability');
            if ~isempty(nn) && ~isempty(ww) && jsimNum(ww.value) > 0
                numbers(end+1) = jsimNum(nn.value); %#ok<AGROW>
                weights(end+1) = jsimNum(ww.value); %#ok<AGROW>
            end
        end
        if isempty(numbers)
            continue
        end
        cls(end+1) = r; dst(end+1) = target; prb(end+1) = jsimNum(pr.value); %#ok<AGROW>
        pts{end+1} = numbers; wts{end+1} = weights / sum(weights); %#ok<AGROW>
    end
end
if isempty(cls)
    return
end
% every branch certain with the same fixed count: the node-wide tasks per link
uniform = all(prb == 1) && all(cellfun(@numel, pts) == 1) && all(cellfun(@(x) x(1), pts) == pts{1}(1));
if uniform
    fork.setTasksPerLink(pts{1}(1));
    return
end
fork.setTasksPerLink(1);
for b=1:numel(cls)
    % The per-link overrides are keyed by the fork's PROB destinations
    % (refreshLocalVars builds fanOutLink from outputStrategy{r}{3}), so a fork
    % left RAND, as the routing pass leaves a 'Branch Probabilities' strategy,
    % silently drops them and is exported as a simplified fork. Every branch
    % is a certain link of the fork, hence probability 1, as link(P) writes it.
    fork.setProbRouting(jobclass{cls(b)}, node{dst(b)}, 1.0);
    if prb(b) ~= 1
        fork.setBranchProbability(jobclass{cls(b)}, node{dst(b)}, prb(b));
    end
    if numel(pts{b}) == 1
        fork.setTasksPerLink(jobclass{cls(b)}, pts{b}(1), node{dst(b)});
    else
        fork.setTasksPerLinkDistribution(jobclass{cls(b)}, DiscreteSampler(wts{b}, pts{b}), node{dst(b)});
    end
end
end

function jsimImportRegion(model, xreg, jobclass, node, orig_node_name)
% JSIMIMPORTREGION one finite capacity region from a JSIM <blockingRegion>.
% JMT writes -1 for an unbounded constraint, which is Region.UNBOUNDED; a class
% whose dropRules says true drops, any other waits in the region queue.
members = {};
for k=1:jsimCount(xreg,'regionNode')
    nm = jsimText(jsimItem(xreg.regionNode, k).ATTRIBUTE.nodeName);
    idx = findstring(orig_node_name, nm);
    if idx < 1
        line_error('LINE:input:Format', mfilename, sprintf(['JSIM2LINE: blocking region ''%s'' names node ''%s'', ' ...
            'which this document does not define.'], jsimText(xreg.ATTRIBUTE.name), nm));
    end
    members{end+1} = node{idx}; %#ok<AGROW>
end
if isempty(members)
    return
end
fcr = model.addRegion(members);
clsOf = @(name) find(cellfun(@(jc) strcmp(jc.name, jsimText(name)), jobclass), 1);
if jsimCount(xreg,'globalConstraint') > 0
    v = jsimNum(jsimItem(xreg.globalConstraint,1).ATTRIBUTE.maxJobs);
    if v >= 0, fcr.setGlobalMaxJobs(v); end
end
if jsimCount(xreg,'globalMemoryConstraint') > 0
    v = jsimNum(jsimItem(xreg.globalMemoryConstraint,1).ATTRIBUTE.maxMemory);
    if v >= 0, fcr.setGlobalMaxMemory(v); end
end
for k=1:jsimCount(xreg,'classConstraint')
    a = jsimItem(xreg.classConstraint,k).ATTRIBUTE;
    r = clsOf(a.jobClass); v = jsimNum(a.maxJobsPerClass);
    if ~isempty(r) && v >= 0, fcr.setClassMaxJobs(jobclass{r}, v); end
end
for k=1:jsimCount(xreg,'classMemoryConstraint')
    a = jsimItem(xreg.classMemoryConstraint,k).ATTRIBUTE;
    r = clsOf(a.jobClass); v = jsimNum(a.maxMemoryPerClass);
    if ~isempty(r) && v >= 0, fcr.setClassMaxMemory(jobclass{r}, v); end
end
for k=1:jsimCount(xreg,'dropRules')
    a = jsimItem(xreg.dropRules,k).ATTRIBUTE;
    r = clsOf(a.jobClass);
    if ~isempty(r), fcr.setDropRule(jobclass{r}, strcmpi(strtrim(jsimText(a.dropThisClass)),'true')); end
end
for k=1:jsimCount(xreg,'classSize')
    a = jsimItem(xreg.classSize,k).ATTRIBUTE;
    r = clsOf(a.jobClass);
    if ~isempty(r), fcr.setClassSize(jobclass{r}, jsimNum(a.size)); end
end
for k=1:jsimCount(xreg,'classWeight')
    a = jsimItem(xreg.classWeight,k).ATTRIBUTE;
    r = clsOf(a.jobClass);
    if ~isempty(r), fcr.setClassWeight(jobclass{r}, jsimNum(a.weight)); end
end
end
