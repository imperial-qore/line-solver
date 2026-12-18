classdef Result
    % JAR results back into MATLAB: the sn/lsn structs, average tables,
    % events and sample paths. Part of the JLINE facade.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)

        function lsn = from_jline_struct_layered(jlayerednetwork, jlsn)
            % JLINE indexes LayeredNetworkStruct elements from 0 and carries no
            % padding row or column; MATLAB indexes them from 1. This is the only
            % seam between the two conventions, so every element index crossing it
            % is shifted by one here: map keys are looked up at key-1, and index
            % VALUES (parent, callpair, tasksof/entriesof/actsof/callsof) come back
            % +1. Java's -1 "unset" parent becomes MATLAB's 0.
            % See _kb/04-networkstruct.md and _kb/07-cross-language-parity.md.
            lsn = LayeredNetworkStruct();
            lsn.nidx= jlsn.nidx;
            lsn.nhosts= jlsn.nhosts;
            lsn.ntasks= jlsn.ntasks;
            lsn.nentries= jlsn.nentries;
            lsn.nacts= jlsn.nacts;
            lsn.ncalls= jlsn.ncalls;
            lsn.hshift= jlsn.hshift;
            lsn.tshift= jlsn.tshift;
            lsn.eshift= jlsn.eshift;
            lsn.ashift= jlsn.ashift;
            lsn.cshift= jlsn.cshift;
            for h=1:jlsn.nhosts
                lsn.tasksof{h,1} = JLINE.shift_idx(JLINE.arraylist_to_matrix(jlsn.tasksof.get(uint32(h-1))))';
            end
            for t=1:jlsn.ntasks
                lsn.entriesof{lsn.tshift+t,1} = JLINE.shift_idx(JLINE.arraylist_to_matrix(jlsn.entriesof.get(uint32(jlsn.tshift+t-1))))';
            end
            for t=1:(jlsn.ntasks+jlsn.nentries)
                lsn.actsof{lsn.tshift+t,1} = JLINE.shift_idx(JLINE.arraylist_to_matrix(jlsn.actsof.get(uint32(jlsn.tshift+t-1))))';
            end
            for a=1:jlsn.nacts
                lsn.callsof{lsn.ashift+a,1} = JLINE.shift_idx(JLINE.arraylist_to_matrix(jlsn.callsof.get(uint32(jlsn.ashift+a-1))))';
            end
            for i = 1:jlsn.sched.size
                % A class's Constant properties do NOT accept dynamic field
                % access: SchedStrategy.(name) resolves the identifier
                % 'SchedStrategy.' as a class and errors whatever name holds.
                % Go through the same .name.toCharArray' + fromText pair the
                % flat sn.sched conversion below uses.
                jsched = jlsn.sched.get(uint32(i-1));
                lsn.sched(i,1) = SchedStrategy.fromText(jsched.name.toCharArray');
            end
            for i = 1:jlsn.names.size
                lsn.names{i,1} = jlsn.names.get(uint32(i-1));
                lsn.hashnames{i,1} = jlsn.hashnames.get(uint32(i-1));
            end
            lsn.mult = JLINE.from_jline_matrix(jlsn.mult);
            lsn.mult = lsn.mult(1:lsn.eshift)';
            lsn.maxmult = JLINE.from_jline_matrix(jlsn.maxmult);
            lsn.maxmult = lsn.maxmult(1:lsn.eshift)';

            lsn.repl = JLINE.from_jline_matrix(jlsn.repl)';
            lsn.type = JLINE.from_jline_matrix(jlsn.type)';
            % parent holds element indices: shift them, and map Java's -1 to 0
            lsn.parent = JLINE.shift_idx(JLINE.from_jline_matrix(jlsn.parent));
            lsn.nitems = JLINE.from_jline_matrix(jlsn.nitems);
            % Ensure proper column vector format matching MATLAB's (nhosts+ntasks+nentries) x 1
            if isrow(lsn.nitems)
                lsn.nitems = lsn.nitems';
            end
            % Ensure correct size
            expectedSize = lsn.nhosts + lsn.ntasks + lsn.nentries;
            if length(lsn.nitems) < expectedSize
                lsn.nitems(expectedSize,1) = 0;
            elseif length(lsn.nitems) > expectedSize
                lsn.nitems = lsn.nitems(1:expectedSize);
            end
            lsn.replacestrat = JLINE.from_jline_matrix(jlsn.replacestrat)';
            for i = 1:jlsn.callnames.size
                lsn.callnames{i,1} = jlsn.callnames.get(uint32(i-1));
                lsn.callhashnames{i,1} = jlsn.callhashnames.get(uint32(i-1));
            end
            for i = 1:jlsn.calltype.size % calltype may be made into a matrix in Java
                % CallType.(ct) is the same unsupported dynamic access as
                % SchedStrategy.(...) above; switch on the enum's own name
                ct = jlsn.calltype.get(uint32(i-1)).name.toCharArray';
                switch ct
                    case 'SYNC'
                        lsn.calltype(i) = CallType.SYNC;
                    case 'ASYNC'
                        lsn.calltype(i) = CallType.ASYNC;
                    case 'FWD'
                        lsn.calltype(i) = CallType.FWD;
                    otherwise
                        line_error('LINE:external:Java', 'JLINE', sprintf('Unknown call type %s in the Java LayeredNetworkStruct.', ct));
                end
            end
            lsn.calltype = sparse(lsn.calltype');
            % callpair rows are calls and its entries are element indices
            lsn.callpair = JLINE.shift_idx(JLINE.from_jline_matrix(jlsn.callpair));
            if isempty(lsn.callpair)
                lsn.callpair=[];
            end
            lsn.actpretype = sparse(JLINE.from_jline_matrix(jlsn.actpretype)');
            lsn.actposttype = sparse(JLINE.from_jline_matrix(jlsn.actposttype)');
            lsn.graph = JLINE.from_jline_matrix(jlsn.graph);
            lsn.dag = JLINE.from_jline_matrix(jlsn.dag);
            lsn.taskgraph = sparse(JLINE.from_jline_matrix(jlsn.taskgraph));
            lsn.replygraph = logical(JLINE.from_jline_matrix(jlsn.replygraph));
            lsn.iscache = JLINE.from_jline_matrix(jlsn.iscache);
            % Ensure proper column vector format matching MATLAB's (nhosts+ntasks) x 1
            % The JAR row is 1 x nidx indexed by the GLOBAL element index, and
            % since b94cccb83 that index is 0-BASED: element 1 of the row is
            % host 1, not a pad. Dropping it, as the 1-based era required,
            % shifted every host/task left by one and reported the cache task
            % one slot early (lsnDebug: LINE [0 0 0 1] vs JLINE [0 0 1 0] on
            % lcq_singlehost). Hosts and tasks occupy the FIRST nhosts+ntasks
            % columns, so those are the ones to take.
            expectedCacheSize = lsn.nhosts + lsn.ntasks;
            if isrow(lsn.iscache)
                if length(lsn.iscache) > expectedCacheSize
                    lsn.iscache = lsn.iscache(1:expectedCacheSize)'; % drop the trailing element columns
                else
                    lsn.iscache = lsn.iscache'; % just transpose
                end
            end
            % Ensure correct size
            if length(lsn.iscache) < expectedCacheSize
                lsn.iscache(expectedCacheSize,1) = 0;
            elseif length(lsn.iscache) > expectedCacheSize
                lsn.iscache = lsn.iscache(1:expectedCacheSize);
            end
            lsn.iscaller = full(JLINE.from_jline_matrix(jlsn.iscaller));
            lsn.issynccaller = full(JLINE.from_jline_matrix(jlsn.issynccaller));
            lsn.isasynccaller = full(JLINE.from_jline_matrix(jlsn.isasynccaller));
            lsn.isref = JLINE.from_jline_matrix(jlsn.isref)';
        end

        function sn = from_jline_struct(jnetwork, jsn)
            % lst and rtfun are Java lambdas: they are carried back as MATLAB
            % handles that call the Java function (lst_handle_from_java,
            % rtfun_handle_from_java), so the struct stays tied to the JAR model.
            if nargin<2
                jsn = jnetwork.getStruct(false);
            end
            jclasses = jnetwork.getClasses();
            jnodes = jnetwork.getNodes();
            jstateful = jnetwork.getStatefulNodes();
            jstations = jnetwork.getStations();
            sn = NetworkStruct();

            sn.nnodes = jsn.nnodes;
            sn.nclasses = jsn.nclasses;
            sn.nclosedjobs = jsn.nclosedjobs;
            sn.nstations = jsn.nstations;
            sn.nstateful = jsn.nstateful;
            sn.nchains = jsn.nchains;

            % Finite capacity regions, laid out as MATLAB refreshRegions does.
            % Leaving nregions at the NetworkStruct default [] broke every
            % scalar test on it (e.g. oqnrc_scope_reason's `nregions == 0`
            % inside ||), so a JNetwork-built sn must carry it like any other.
            % DropStrategy ids agree across the two codebases (WAITQ=-1, DROP=1).
            F = double(jsn.nregions);
            sn.nregions = F;
            sn.region = cell(F, 1);
            sn.regionmaxmem = cell(F, 1);
            sn.regionmembers = cell(F, 1);
            sn.regionlincon = cell(F, 2);
            if F > 0
                sn.regionrule = JLINE.from_jline_matrix(jsn.regionrule);
                sn.regionweight = JLINE.from_jline_matrix(jsn.regionweight);
                sn.regionsz = JLINE.from_jline_matrix(jsn.regionsz);
                for f = 1:F
                    sn.region{f} = JLINE.from_jline_matrix(jsn.region.get(f-1));
                    sn.regionmaxmem{f} = JLINE.from_jline_matrix(jsn.regionmaxmem.get(f-1));
                    sn.regionmembers{f} = logical(JLINE.from_jline_matrix(jsn.regionmembers.get(f-1)));
                    if ~isempty(jsn.regionlincon) && jsn.regionlincon.containsKey(java.lang.Integer(f-1))
                        jlc = jsn.regionlincon.get(java.lang.Integer(f-1));
                        sn.regionlincon{f, 1} = JLINE.from_jline_matrix(jlc.get(0));
                        sn.regionlincon{f, 2} = JLINE.from_jline_matrix(jlc.get(1));
                    end
                end
            else
                sn.region = {};
                sn.regionrule = [];
                sn.regionweight = [];
                sn.regionsz = [];
                sn.regionlincon = {};
                sn.regionmaxmem = {};
                sn.regionmembers = {};
            end

            sn.refstat = JLINE.from_jline_matrix(jsn.refstat) + 1;
            sn.njobs = JLINE.from_jline_matrix(jsn.njobs);
            sn.nservers = JLINE.from_jline_matrix(jsn.nservers);
            sn.connmatrix = JLINE.from_jline_matrix(jsn.connmatrix);
            sn.scv = JLINE.from_jline_matrix(jsn.scv);
            sn.isstation = logical(JLINE.from_jline_matrix(jsn.isstation));
            sn.isstateful = logical(JLINE.from_jline_matrix(jsn.isstateful));
            sn.isstatedep = logical(JLINE.from_jline_matrix(jsn.isstatedep));
            sn.nodeToStateful = JLINE.from_jline_matrix(jsn.nodeToStateful)+1;
            sn.nodeToStateful(sn.nodeToStateful==0) = nan;
            sn.nodeToStation = JLINE.from_jline_matrix(jsn.nodeToStation)+1;
            sn.nodeToStation(sn.nodeToStation==0) = nan;
            sn.stationToNode = JLINE.from_jline_matrix(jsn.stationToNode)+1;
            sn.stationToNode(sn.stationToNode==0) = nan;
            sn.stationToStateful = JLINE.from_jline_matrix(jsn.stationToStateful)+1;
            sn.stationToStateful(sn.stationToStateful==0) = nan;
            sn.statefulToStation = JLINE.from_jline_matrix(jsn.statefulToStation)+1;
            sn.statefulToStation(sn.statefulToStation==0) = nan;
            sn.statefulToNode = JLINE.from_jline_matrix(jsn.statefulToNode)+1;
            sn.statefulToNode(sn.statefulToNode==0) = nan;
            sn.rates = JLINE.from_jline_matrix(jsn.rates);
            sn.fj = JLINE.from_jline_matrix(jsn.fj);
            sn.classprio = JLINE.from_jline_matrix(jsn.classprio);
            sn.classdeadline = JLINE.from_jline_matrix(jsn.classdeadline);
            sn.phases = JLINE.from_jline_matrix(jsn.phases);
            sn.phasessz = JLINE.from_jline_matrix(jsn.phasessz);
            sn.phaseshift = JLINE.from_jline_matrix(jsn.phaseshift);
            sn.schedparam = JLINE.from_jline_matrix(jsn.schedparam);
            sn.chains = logical(JLINE.from_jline_matrix(jsn.chains));
            sn.rt = JLINE.from_jline_matrix(jsn.rt);
            sn.nvars = JLINE.from_jline_matrix(jsn.nvars);
            sn.rtnodes = JLINE.from_jline_matrix(jsn.rtnodes);
            % Laplace-Stieltjes transforms, lst{i}{r}, [] where the JAR holds none
            sn.lst = cell(sn.nstations, 1);
            for i = 1:sn.nstations
                sn.lst{i,1} = cell(1, sn.nclasses);
                if ~isempty(jsn.lst)
                    jlst_i = jsn.lst.get(jstations.get(i-1));
                    for r = 1:sn.nclasses
                        if ~isempty(jlst_i)
                            sn.lst{i}{r} = JLINE.lst_handle_from_java(jlst_i.get(jclasses.get(r-1)));
                        end
                    end
                end
            end
            % State-dependent routing function rtfun(state_before, state_after)
            if ~isempty(jsn.rtfun)
                sn.rtfun = JLINE.rtfun_handle_from_java(jsn.rtfun, jnodes);
            end
            sn.csmask = logical(JLINE.from_jline_matrix(jsn.csmask));
            sn.isslc = logical(JLINE.from_jline_matrix(jsn.isslc));
            sn.cap = JLINE.from_jline_matrix(jsn.cap);
            sn.classcap = JLINE.from_jline_matrix(jsn.classcap);
            sn.refclass = JLINE.from_jline_matrix(jsn.refclass)+1;
            sn.lldscaling = JLINE.from_jline_matrix(jsn.lldscaling);

            if ~isempty(jsn.cdscaling) && jsn.cdscaling.size() > 0
                % Convert Java SerializableFunction to MATLAB function handles
                sn.cdscaling = cell(sn.nstations, 1);
                % Iterate through the map entries to handle null values properly
                entrySet = jsn.cdscaling.entrySet();
                entryIter = entrySet.iterator();
                stationFunMap = configureDictionary('string','cell');
                while entryIter.hasNext()
                    entry = entryIter.next();
                    stationName = char(entry.getKey().getName());
                    try
                        jfun = entry.getValue();
                        if ~isempty(jfun)
                            stationFunMap{stationName} = jfun;
                        end
                    catch
                        % getValue() returns null for default lambda functions
                        % Skip and use default value
                    end
                end
                % Assign functions to stations
                for i = 1:sn.nstations
                    jstation = jstations.get(i-1);
                    stationName = char(jstation.getName());
                    if isKey(stationFunMap, stationName)
                        jfun = stationFunMap{stationName};
                        % Create a MATLAB function handle that calls the Java apply() method
                        sn.cdscaling{i} = @(ni) JLINE.call_java_cdscaling(jfun, ni);
                    else
                        sn.cdscaling{i} = @(ni) 1;
                    end
                end
            else
                sn.cdscaling = cell(sn.nstations, 0);
            end

            % joint-dependence handles eta_i(n) (non-product-form), twin of the
            % cdscaling readback above.
            if isprop(jsn, 'jdscaling') && ~isempty(jsn.jdscaling) && jsn.jdscaling.size() > 0
                sn.jdscaling = cell(sn.nstations, 1);
                entrySet = jsn.jdscaling.entrySet();
                entryIter = entrySet.iterator();
                stationFunMap = configureDictionary('string','cell');
                while entryIter.hasNext()
                    entry = entryIter.next();
                    stationName = char(entry.getKey().getName());
                    try
                        jfun = entry.getValue();
                        if ~isempty(jfun)
                            stationFunMap{stationName} = jfun;
                        end
                    catch
                    end
                end
                for i = 1:sn.nstations
                    jstation = jstations.get(i-1);
                    stationName = char(jstation.getName());
                    if isKey(stationFunMap, stationName)
                        jfun = stationFunMap{stationName};
                        sn.jdscaling{i} = @(ni) JLINE.call_java_cdscaling(jfun, ni);
                    else
                        sn.jdscaling{i} = @(ni) 1;
                    end
                end
            else
                sn.jdscaling = cell(sn.nstations, 0);
            end

            if ~isempty(jsn.nodetype)
                sn.nodetype = zeros(sn.nnodes, 1);
                for i = 1:jsn.nodetype.size
                    nodetype = jsn.nodetype.get(i-1);
                    switch nodetype.name().toCharArray'
                        case 'Queue'
                            sn.nodetype(i) = NodeType.Queue;
                        case 'Delay'
                            sn.nodetype(i) = NodeType.Delay;
                        case 'Source'
                            sn.nodetype(i) = NodeType.Source;
                        case 'Sink'
                            sn.nodetype(i) = NodeType.Sink;
                        case 'Join'
                            sn.nodetype(i) = NodeType.Join;
                        case 'Fork'
                            sn.nodetype(i) = NodeType.Fork;
                        case 'ClassSwitch'
                            sn.nodetype(i) = NodeType.ClassSwitch;
                        case 'Logger'
                            sn.nodetype(i) = NodeType.Logger;
                        case 'Cache'
                            sn.nodetype(i) = NodeType.Cache;
                        case 'Place'
                            sn.nodetype(i) = NodeType.Place;
                        case 'Transition'
                            sn.nodetype(i) = NodeType.Transition;
                        case 'Router'
                            sn.nodetype(i) = NodeType.Router;
                    end
                end
            else
                sn.nodetype = [];
            end

            if ~isempty(jsn.classnames)
                for i = 1:jsn.classnames.size
                    sn.classnames(i,1) = jsn.classnames.get(i-1);
                end
            else
                sn.classnames = [];
            end

            if ~isempty(jsn.nodenames)
                for i = 1:jsn.nodenames.size
                    sn.nodenames(i,1) = jsn.nodenames.get(i-1);
                end
            else
                sn.nodenames = [];
            end

            if ~isempty(jsn.rtorig) && jsn.rtorig.size()>0
                sn.rtorig = cell(sn.nclasses, sn.nclasses);
                for r = 1:sn.nclasses
                    for s = 1:sn.nclasses
                        sn.rtorig{r,s} = JLINE.from_jline_matrix(jsn.rtorig.get(jclasses.get(r-1)).get(jclasses.get(s-1)));
                    end
                end
            else
                sn.rtorig = {};
            end

            if ~isempty(jsn.state)
                sn.state = cell(sn.nstateful, 1);
                for i = 1:sn.nstateful
                    sn.state{i} = JLINE.from_jline_matrix(jstateful.get(i-1).getState());
                end
            else
                sn.state = {};
            end

            if ~isempty(jsn.stateprior)
                sn.stateprior = cell(sn.nstateful, 1);
                for i = 1:sn.nstateful
                    sn.stateprior{i} = JLINE.from_jline_matrix(jstateful.get(i-1).getStatePrior());
                end
            else
                sn.stateprior = {};
            end

            if ~isempty(jsn.space)
                sn.space = cell(sn.nstateful, 1);
                for i = 1:sn.nstateful
                    sn.space{i} = JLINE.from_jline_matrix(jstateful.get(i-1).getStateSpace());
                end
            else
                sn.space = {};
            end

            if ~isempty(jsn.routing)
                sn.routing = zeros(sn.nnodes, sn.nclasses);
                for i = 1:sn.nnodes
                    for j = 1:sn.nclasses
                        routingStrategy = jsn.routing.get(jnodes.get(i-1)).get(jclasses.get(j-1));
                        switch routingStrategy.name().toCharArray'
                            case 'PROB'
                                sn.routing(i,j) = RoutingStrategy.PROB;
                            case 'RAND'
                                sn.routing(i,j) = RoutingStrategy.RAND;
                            case 'RROBIN'
                                sn.routing(i,j) = RoutingStrategy.RROBIN;
                            case 'WRROBIN'
                                sn.routing(i,j) = RoutingStrategy.WRROBIN;
                            case 'JSQ'
                                sn.routing(i,j) = RoutingStrategy.JSQ;
                            case 'DISABLED'
                                sn.routing(i,j) = RoutingStrategy.DISABLED;
                            case 'FIRING'
                                sn.routing(i,j) = RoutingStrategy.FIRING;
                            case 'SQ'
                                sn.routing(i,j) = RoutingStrategy.SQ;
                        end
                    end
                end
            else
                sn.routing = [];
            end

            if ~isempty(jsn.procid)
                sn.procid = nan(sn.nstations, sn.nclasses);  % Initialize with NaN to match MATLAB behavior
                for i = 1:sn.nstations
                    for j = 1:sn.nclasses
                        stationMap = jsn.procid.get(jstations.get(i-1));
                        if isempty(stationMap)
                            sn.procid(i,j) = ProcessType.DISABLED;
                            continue;
                        end
                        processType = stationMap.get(jclasses.get(j-1));
                        if isempty(processType)
                            sn.procid(i,j) = ProcessType.DISABLED;
                            continue;
                        end
                        switch processType.name.toCharArray'
                            case 'EXP'
                                sn.procid(i,j) = ProcessType.EXP;
                            case 'ERLANG'
                                sn.procid(i,j) = ProcessType.ERLANG;
                            case 'HYPEREXP'
                                sn.procid(i,j) = ProcessType.HYPEREXP;
                            case 'PH'
                                sn.procid(i,j) = ProcessType.PH;
                            case 'APH'
                                sn.procid(i,j) = ProcessType.APH;
                            case 'MAP'
                                sn.procid(i,j) = ProcessType.MAP;
                            case 'UNIFORM'
                                sn.procid(i,j) = ProcessType.UNIFORM;
                            case 'DET'
                                sn.procid(i,j) = ProcessType.DET;
                            case 'COXIAN'
                                sn.procid(i,j) = ProcessType.COXIAN;
                            case 'GAMMA'
                                sn.procid(i,j) = ProcessType.GAMMA;
                            case 'PARETO'
                                sn.procid(i,j) = ProcessType.PARETO;
                            case 'WEIBULL'
                                sn.procid(i,j) = ProcessType.WEIBULL;
                            case 'LOGNORMAL'
                                sn.procid(i,j) = ProcessType.LOGNORMAL;
                            case 'MMPP2'
                                sn.procid(i,j) = ProcessType.MMPP2;
                            case 'REPLAYER'
                                sn.procid(i,j) = ProcessType.REPLAYER;
                            case 'TRACE'
                                sn.procid(i,j) = ProcessType.TRACE;
                            case 'IMMEDIATE'
                                sn.procid(i,j) = ProcessType.IMMEDIATE;
                            case 'DISABLED'
                                sn.procid(i,j) = ProcessType.DISABLED;
                            case 'COX2'
                                sn.procid(i,j) = ProcessType.COX2;
                            case 'BMAP'
                                sn.procid(i,j) = ProcessType.BMAP;
                            case 'ME'
                                sn.procid(i,j) = ProcessType.ME;
                            case 'RAP'
                                sn.procid(i,j) = ProcessType.RAP;
                            case 'BINOMIAL'
                                sn.procid(i,j) = ProcessType.BINOMIAL;
                            case 'POISSON'
                                sn.procid(i,j) = ProcessType.POISSON;
                            case 'GEOMETRIC'
                                sn.procid(i,j) = ProcessType.GEOMETRIC;
                            case 'DUNIFORM'
                                sn.procid(i,j) = ProcessType.DUNIFORM;
                            case 'BERNOULLI'
                                sn.procid(i,j) = ProcessType.BERNOULLI;
                            case 'PRIOR'
                                sn.procid(i,j) = ProcessType.PRIOR;
                            otherwise
                                % Unknown ProcessType - default to DISABLED
                                sn.procid(i,j) = ProcessType.DISABLED;
                        end
                    end
                end
            else
                sn.procid = [];
            end

            if ~isempty(jsn.mu)
                sn.mu = cell(sn.nstations, 1);
                for i = 1:sn.nstations
                    sn.mu{i} = cell(1, sn.nclasses);
                    for j = 1:sn.nclasses
                        sn.mu{i}{j} = JLINE.from_jline_matrix(jsn.mu.get(jstations.get(i-1)).get(jclasses.get(j-1)));
                    end
                end
            else
                sn.mu = {};
            end

            if ~isempty(jsn.phi)
                sn.phi = cell(sn.nstations, 1);
                for i = 1:sn.nstations
                    sn.phi{i} = cell(1, sn.nclasses);
                    for j = 1:sn.nclasses
                        sn.phi{i}{j} = JLINE.from_jline_matrix(jsn.phi.get(jstations.get(i-1)).get(jclasses.get(j-1)));
                    end
                end
            else
                sn.phi = {};
            end

            if ~isempty(jsn.proc)
                sn.proc = cell(sn.nstations, 1);
                for i = 1:sn.nstations
                    sn.proc{i} = cell(1, sn.nclasses);
                    for j = 1:sn.nclasses
                        proc_i_j = jsn.proc.get(jstations.get(i-1)).get(jclasses.get(j-1));
                        sn.proc{i}{j} = cell(1, proc_i_j.size);
                        for k = 1:proc_i_j.size
                            sn.proc{i}{j}{k} = JLINE.from_jline_matrix(proc_i_j.get(uint32(k-1)));
                        end
                    end
                end
            else
                sn.proc = {};
            end

            if ~isempty(jsn.pie)
                sn.pie = cell(sn.nstations, 1);
                for i = 1:sn.nstations
                    sn.pie{i} = cell(1, sn.nclasses);
                    for j = 1:sn.nclasses
                        sn.pie{i}{j} = JLINE.from_jline_matrix(jsn.pie.get(jstations.get(i-1)).get(jclasses.get(j-1)));
                    end
                end
            else
                sn.pie = {};
            end

            if ~isempty(jsn.sched)
                sn.sched = zeros(sn.nstations, 1);
                for i = 1:sn.nstations
                    schedStrategy = jsn.sched.get(jstations.get(i-1));
                    switch schedStrategy.name.toCharArray'
                        case 'INF'
                            sn.sched(i) = SchedStrategy.INF;
                        case 'FCFS'
                            sn.sched(i) = SchedStrategy.FCFS;
                        case 'LCFS'
                            sn.sched(i) = SchedStrategy.LCFS;
                        case 'LCFSPR'
                            sn.sched(i) = SchedStrategy.LCFSPR;
                        case 'SIRO'
                            sn.sched(i) = SchedStrategy.SIRO;
                        case 'SJF'
                            sn.sched(i) = SchedStrategy.SJF;
                        case 'LJF'
                            sn.sched(i) = SchedStrategy.LJF;
                        case 'PS'
                            sn.sched(i) = SchedStrategy.PS;
                        case 'DPS'
                            sn.sched(i) = SchedStrategy.DPS;
                        case 'GPS'
                            sn.sched(i) = SchedStrategy.GPS;
                        case 'PSPRIO'
                            sn.sched(i) = SchedStrategy.PSPRIO;
                        case 'DPSPRIO'
                            sn.sched(i) = SchedStrategy.DPSPRIO;
                        case 'GPSPRIO'
                            sn.sched(i) = SchedStrategy.GPSPRIO;
                        case 'SEPT'
                            sn.sched(i) = SchedStrategy.SEPT;
                        case 'LEPT'
                            sn.sched(i) = SchedStrategy.LEPT;
                        case {'HOL', 'FCFSPRIO'}
                            sn.sched(i) = SchedStrategy.FCFSPRIO;
                        case 'FORK'
                            sn.sched(i) = SchedStrategy.FORK;
                        case 'EXT'
                            sn.sched(i) = SchedStrategy.EXT;
                        case 'REF'
                            sn.sched(i) = SchedStrategy.REF;
                    end
                end
            else
                sn.sched = [];
            end

            if ~isempty(jsn.inchain)
                sn.inchain = cell(1, sn.nchains);
                for i = 1:sn.nchains
                    sn.inchain{1,i} = JLINE.from_jline_matrix(jsn.inchain.get(uint32(i-1)))+1;
                end
            else
                sn.inchain = {};
            end

            if ~isempty(jsn.visits)
                sn.visits = cell(sn.nchains, 1);
                for i = 1:sn.nchains
                    sn.visits{i,1} = JLINE.from_jline_matrix(jsn.visits.get(uint32(i-1)));
                end
            else
                sn.visits = {};
            end

            if ~isempty(jsn.nodevisits)
                sn.nodevisits = cell(1, sn.nchains);
                for i = 1:sn.nchains
                    sn.nodevisits{1,i} = JLINE.from_jline_matrix(jsn.nodevisits.get(uint32(i-1)));
                end
            else
                sn.nodevisits = {};
            end

            if ~isempty(jsn.droprule)
                sn.droprule = zeros(sn.nstations, sn.nclasses);
                for i = 1:sn.nstations
                    for j = 1:sn.nclasses
                        dropStrategy = jsn.droprule.get(jstations.get(i-1)).get(jclasses.get(j-1));
                        switch dropStrategy.name.toCharArray'
                            case 'WaitingQueue'
                                sn.droprule(i,j) = DropStrategy.WAITQ;
                            case 'Drop'
                                sn.droprule(i,j) = DropStrategy.DROP;
                            case 'BlockingAfterService'
                                sn.droprule(i,j) = DropStrategy.BAS;
                        end
                    end
                end
            else
                sn.droprule = [];
            end

            if ~isempty(jsn.nodeparam)
                sn.nodeparam = cell(sn.nnodes, 1);

                for i = 1:sn.nnodes
                    jnode = jnodes.get(i-1);
                    jparam = jsn.nodeparam.get(jnode);

                    %if jparam.isEmpty
                    %    sn.nodeparam{i} = [];
                    %    continue;
                    %end

                    % StationNodeParam
                    if isa(jparam, 'jline.lang.nodeparam.StationNodeParam')
                        if ~isempty(jparam.fileName)
                            sn.nodeparam{i}.fileName = cell(1, sn.nclasses);
                            for r = 1:sn.nclasses
                                fname = jparam.fileName.get(r-1);
                                if ~isempty(fname)
                                    sn.nodeparam{i}.fileName{r} = char(fname);
                                end
                            end
                        end
                    end

                    % TransitionNodeParam
                    if isa(jparam, 'jline.lang.nodeparam.TransitionNodeParam')
                        if ~isempty(jparam.firingprocid)
                            % mode-indexed numeric ProcessType ids, as refreshPetriNetNodes
                            % builds it; Mode has no toString, so it cannot key a map
                            modeIdx = [];
                            procIds = [];
                            keys = jparam.firingprocid.keySet.iterator;
                            while keys.hasNext
                                key = keys.next;
                                proc = jparam.firingprocid.get(key);
                                modeIdx(end+1) = double(key.getIndex()); %#ok<AGROW>
                                procIds(end+1) = ProcessType.fromText(char( ...
                                    jline.lang.constant.ProcessType.toText(proc))); %#ok<AGROW>
                            end
                            fpid = -ones(1, max([modeIdx, 0]));
                            fpid(modeIdx) = procIds;
                            sn.nodeparam{i}.firingprocid = fpid;
                        end
                        if ~isempty(jparam.firingphases)
                            sn.nodeparam{i}.firingphases = JLINE.from_jline_matrix(jparam.firingphases);
                        end
                        if ~isempty(jparam.fireweight)
                            sn.nodeparam{i}.fireweight = JLINE.from_jline_matrix(jparam.fireweight);
                        end
                        nmodes = double(jparam.nmodes);
                        if nmodes == 0 && ~isempty(jparam.modenames)
                            nmodes = double(jparam.modenames.size());
                        end
                        sn.nodeparam{i}.nmodes = nmodes;
                        if ~isempty(jparam.modenames)
                            mn = cell(1, double(jparam.modenames.size()));
                            for m = 1:numel(mn)
                                mn{m} = char(jparam.modenames.get(m-1));
                            end
                            sn.nodeparam{i}.modenames = mn;
                        end
                        sn.nodeparam{i}.enabling = JLINE.from_jline_matrix_list(jparam.enabling);
                        sn.nodeparam{i}.inhibiting = JLINE.from_jline_matrix_list(jparam.inhibiting);
                        sn.nodeparam{i}.firing = JLINE.from_jline_matrix_list(jparam.firing);
                        if ~isempty(jparam.nmodeservers)
                            sn.nodeparam{i}.nmodeservers = JLINE.from_jline_matrix(jparam.nmodeservers);
                        end
                        if ~isempty(jparam.firingprio)
                            sn.nodeparam{i}.firingprio = JLINE.from_jline_matrix(jparam.firingprio);
                        end
                        if ~isempty(jparam.timing)
                            tm = zeros(1, double(jparam.timing.size()));
                            for m = 1:numel(tm)
                                if strcmp(char(jparam.timing.get(m-1).toString), 'IMMEDIATE')
                                    tm(m) = TimingStrategy.IMMEDIATE;
                                else
                                    tm(m) = TimingStrategy.TIMED;
                                end
                            end
                            sn.nodeparam{i}.timing = tm;
                        end
                        % mode-keyed maps: Mode.getIndex is the only stable key
                        if ~isempty(jparam.firingproc)
                            fproc = cell(1, nmodes);
                            it = jparam.firingproc.keySet.iterator;
                            while it.hasNext
                                key = it.next;
                                fproc{double(key.getIndex())} = ...
                                    JLINE.from_jline_matrixcell(jparam.firingproc.get(key));
                            end
                            sn.nodeparam{i}.firingproc = fproc;
                        end
                        if ~isempty(jparam.firingpie)
                            fpie = cell(1, nmodes);
                            it = jparam.firingpie.keySet.iterator;
                            while it.hasNext
                                key = it.next;
                                fpie{double(key.getIndex())} = ...
                                    JLINE.from_jline_matrix(jparam.firingpie.get(key));
                            end
                            sn.nodeparam{i}.firingpie = fpie;
                        end
                        % g_m(marking): the Java lambda cannot become a MATLAB
                        % handle, so wrap it and marshal the marking per call
                        fdep = cell(1, nmodes);
                        if ~isempty(jparam.firingdep)
                            for m = 1:min(nmodes, double(jparam.firingdep.size()))
                                jf = jparam.firingdep.get(m-1);
                                if ~isempty(jf)
                                    fdep{m} = @(M) double(jf.apply(JLINE.from_line_matrix(M)));
                                end
                            end
                        end
                        sn.nodeparam{i}.firingdep = fdep;
                    end

                    % JoinNodeParam
                    if isa(jparam, 'jline.lang.nodeparam.JoinNodeParam')
                        if ~isempty(jparam.joinStrategy)
                            sn.nodeparam{i}.joinStrategy = cell(1, sn.nclasses);
                            sn.nodeparam{i}.fanIn = cell(1, sn.nclasses);
                            for r = 1:sn.nclasses
                                jclass = jclasses.get(r-1);
                                joinStrategy = jparam.joinStrategy.get(jclass);
                                if ~isempty(joinStrategy)
                                    strategyStr = char(joinStrategy.name.toString);
                                    switch strategyStr
                                        case 'STD'
                                            sn.nodeparam{i}.joinStrategy{r} = JoinStrategy.STD;
                                        case 'PARTIAL'
                                            sn.nodeparam{i}.joinStrategy{r} = JoinStrategy.PARTIAL;
                                        otherwise
                                            sn.nodeparam{i}.joinStrategy{r} = strategyStr;
                                    end
                                    sn.nodeparam{i}.fanIn{r} = jparam.fanIn.get(jclass);
                                end
                            end
                        end
                    end

                    % RoutingNodeParam
                    if isa(jparam, 'jline.lang.nodeparam.RoutingNodeParam')
                        for r = 1:sn.nclasses
                            jclass = jclasses.get(r-1);

                            if ~isempty(jparam.weights) && jparam.weights.containsKey(jclass)
                                sn.nodeparam{i}.weights{r} = JLINE.from_jline_matrix(jparam.weights.get(jclass));
                            end

                            if ~isempty(jparam.outlinks) && jparam.outlinks.containsKey(jclass)
                                sn.nodeparam{i}.outlinks{r} = JLINE.from_jline_matrix(jparam.outlinks.get(jclass));
                            end
                        end
                    end

                    % ForkNodeParam
                    if isa(jparam, 'jline.lang.nodeparam.ForkNodeParam')
                        if ~isnan(jparam.fanOut)
                            sn.nodeparam{i}.fanOut = jparam.fanOut;
                        end
                    end

                    % CacheNodeParam
                    if isa(jparam, 'jline.lang.nodeparam.CacheNodeParam')
                        % nitems
                        if ~isnan(jparam.nitems)
                            sn.nodeparam{i}.nitems = jparam.nitems;
                        end

                        % accost
                        if ~isempty(jparam.accost)
                            % For Java 2D arrays (Matrix[][]), size(arr,2) returns 1 in MATLAB
                            % We need to get length of first row to get actual second dimension
                            K1 = size(jparam.accost, 1);
                            if K1 > 0
                                firstRow = jparam.accost(1);  % Get first row (Java array)
                                K2 = length(firstRow);
                            else
                                K2 = 0;
                            end
                            sn.nodeparam{i}.accost = cell(K1, K2);
                            for k1 = 1:K1
                                for k2 = 1:K2
                                    mat = jparam.accost(k1, k2); % MATLAB handles Java array indexing
                                    if ~isempty(mat)
                                        sn.nodeparam{i}.accost{k1, k2} = JLINE.from_jline_matrix(mat);
                                    end
                                end
                            end
                        end

                        % itemcap
                        if ~isempty(jparam.itemcap)
                            sn.nodeparam{i}.itemcap = JLINE.from_jline_matrix(jparam.itemcap);
                        end

                        % pread - convert from Java Map<Integer, List<Double>> to MATLAB cell array {R}
                        if ~isempty(jparam.pread)
                            nclasses = sn.nclasses;
                            sn.nodeparam{i}.pread = cell(1, nclasses);
                            for r = 1:nclasses
                                list = jparam.pread.get(int32(r-1)); % Java 0-based indexing
                                if ~isempty(list)
                                    values = zeros(1, list.size);
                                    for j = 1:list.size
                                        values(j) = list.get(j-1);
                                    end
                                    sn.nodeparam{i}.pread{r} = values;
                                else
                                    sn.nodeparam{i}.pread{r} = NaN;
                                end
                            end
                        end

                        % replacestrat
                        if ~isempty(jparam.replacestrat)
                            switch char(jparam.replacestrat)
                                case 'RR'
                                    sn.nodeparam{i}.replacestrat = ReplacementStrategy.RR;
                                case 'FIFO'
                                    sn.nodeparam{i}.replacestrat = ReplacementStrategy.FIFO;
                                case 'SFIFO'
                                    sn.nodeparam{i}.replacestrat = ReplacementStrategy.SFIFO;
                                case 'LRU'
                                    sn.nodeparam{i}.replacestrat = ReplacementStrategy.LRU;
                            end
                        end

                        % hitclass
                        if ~isempty(jparam.hitclass)
                            sn.nodeparam{i}.hitclass = 1+JLINE.from_jline_matrix(jparam.hitclass);
                        end
                        
                        % missclass
                        if ~isempty(jparam.missclass)
                            sn.nodeparam{i}.missclass =1+ JLINE.from_jline_matrix(jparam.missclass);
                        end

                        % actual hit/miss probabilities
                        if ~isempty(jparam.actualhitprob)
                            sn.nodeparam{i}.actualhitprob = JLINE.from_jline_matrix(jparam.actualhitprob);
                        end
                        if ~isempty(jparam.actualmissprob)
                            sn.nodeparam{i}.actualmissprob = JLINE.from_jline_matrix(jparam.actualmissprob);
                        end
                    end
                end
            else
                sn.nodeparam = {};
            end

            if ~isempty(jsn.sync)
                jsync = jsn.sync;
                sn.sync = cell(jsync.size, 1);
                for i = 1:jsync.size
                    jsync_i = jsync.get(uint32(i-1));
                    sn.sync{i,1} = struct('active',cell(1),'passive',cell(1));

                    jactive = jsync_i.active.get(uint32(0));
                    jpassive = jsync_i.passive.get(uint32(0));

                    % Assumes prob is a value, not a Java lambda function.
                    % The mapping is by NAME, once, for every member of the
                    % Java enum: the two hand-written switches this replaces
                    % listed only INIT/LOCAL/ARV/DEP/PHASE/READ/STAGE and left
                    % sn.sync{i}.active{1} UNASSIGNED for anything else, so a
                    % reneging, retrial, polling, breakdown or (now) tagged
                    % model crossed the bridge with a hole in its sync list.
                    sn.sync{i,1}.active{1} = JLINE.eventFromJava(jactive);
                    sn.sync{i,1}.passive{1} = JLINE.eventFromJava(jpassive);
                end
            else
                sn.sync = {};
            end
        end

        function h = lst_handle_from_java(jfun)
            % H = LST_HANDLE_FROM_JAVA(JFUN)
            % MATLAB handle s -> E[exp(-sS)] onto a Java SerializableFunction<Complex,Complex>.
            % It admits a complex argument and evaluates element by element, as the
            % MATLAB evalLST handles do for an array s. [] when the JAR holds no transform.
            if isempty(jfun)
                h = [];
                return;
            end
            h = @(s) reshape(arrayfun(@(z) JLINE.lst_eval_java(jfun, z), s), size(s));
        end

        function v = lst_eval_java(jfun, z)
            jz = javaObject('org.apache.commons.math3.complex.Complex', real(z), imag(z));
            jr = jfun.apply(jz);
            v = complex(double(jr.getReal()), double(jr.getImaginary()));
            if imag(v) == 0
                v = real(v);
            end
        end

        function h = rtfun_handle_from_java(jrtfun, jnodes)
            % H = RTFUN_HANDLE_FROM_JAVA(JRTFUN, JNODES)
            % MATLAB handle (state_before, state_after) -> stateful-lumped routing
            % matrix onto the JAR's Function<Pair<Map<Node,Matrix>,Map<Node,Matrix>>,Matrix>.
            % A state argument is a cell with one entry per node of the model, as in
            % MATLAB's refreshSync (cellzeros(nnodes,1,0,0)); entry k is the state of
            % node k and [] means no state.
            h = @(state_before, state_after) JLINE.from_jline_matrix(jrtfun.apply( ...
                javaObject('jline.util.Pair', JLINE.rtfun_state_map(state_before, jnodes), ...
                JLINE.rtfun_state_map(state_after, jnodes))));
        end

        function jmap = rtfun_state_map(state, jnodes)
            % java.util.HashMap<Node,Matrix> from a per-node cell of states
            jmap = java.util.HashMap();
            for k = 1:numel(state)
                if isempty(state{k})
                    jmat = javaObject('jline.util.matrix.Matrix', 0, 0);
                else
                    jmat = JLINE.from_line_matrix(state{k});
                end
                jmap.put(jnodes.get(k-1), jmat);
            end
        end

        function ev = eventFromJava(jev)
            % EV = EVENTFROMJAVA(JEV) build the MATLAB Event of a jline.lang.Event.
            %
            % The Java and MATLAB EventType numberings disagree (Java ordinals
            % start at INIT = 0, MATLAB at INIT = -1), so the two are matched by
            % NAME, as the rest of the codebase does. Every member of the Java
            % enum is listed: an unmapped one must raise rather than leave the
            % synchronization silently unassigned.
            nm = jev.getEvent.name.toCharArray';
            switch nm
                case 'INIT',    et = EventType.INIT;
                case 'LOCAL',   et = EventType.LOCAL;
                case 'ARV',     et = EventType.ARV;
                case 'DEP',     et = EventType.DEP;
                case 'PHASE',   et = EventType.PHASE;
                case 'READ',    et = EventType.READ;
                case 'STAGE',   et = EventType.STAGE;
                case 'ENABLE',  et = EventType.ENABLE;
                case 'FIRE',    et = EventType.FIRE;
                case 'PRE',     et = EventType.PRE;
                case 'POST',    et = EventType.POST;
                case 'RENEGE',  et = EventType.RENEGE;
                case 'RETRY',   et = EventType.RETRY;
                case 'SWITCH',  et = EventType.SWITCH;
                case 'FAILURE', et = EventType.FAILURE;
                case 'REPAIR',  et = EventType.REPAIR;
                case 'START',   et = EventType.START;
                case 'PREEMPT', et = EventType.PREEMPT;
                case 'DROP',    et = EventType.DROP;
                case 'SETUP',   et = EventType.SETUP;
                case 'DELAYOFF', et = EventType.DELAYOFF;
                otherwise
                    line_error('LINE:external:Java', 'JLINE', sprintf(['The JAR declares event type ''%s'', which this bridge cannot map ' ...
                        'to a MATLAB EventType. Add it to JLINE.eventFromJava rather than letting the ' ...
                        'synchronization cross unassigned.'], nm));
            end
            ev = Event(et, jev.getNode+1, jev.getJobClass+1, ...
                jev.getProb, JLINE.from_jline_matrix(jev.getState), ...
                jev.getT, jev.getJob);
        end

        function [QN,UN,RN,WN,AN,TN] = arrayListToResults(alist)
            switch class(alist)
                case 'jline.solvers.LayeredNetworkAvgTable'
                    QN = JLINE.arraylist_to_matrix(alist.getQLen());
                    UN = JLINE.arraylist_to_matrix(alist.getUtil());
                    RN = JLINE.arraylist_to_matrix(alist.getRespT());
                    WN = JLINE.arraylist_to_matrix(alist.getResidT());
                    AN = JLINE.arraylist_to_matrix(alist.getArvR());
                    TN = JLINE.arraylist_to_matrix(alist.getTput());
                otherwise
                    QN = JLINE.arraylist_to_matrix(alist.getQLen());
                    UN = JLINE.arraylist_to_matrix(alist.getUtil());
                    RN = JLINE.arraylist_to_matrix(alist.getRespT());
                    WN = JLINE.arraylist_to_matrix(alist.getResidT());
                    AN = JLINE.arraylist_to_matrix(alist.getArvR());
                    TN = JLINE.arraylist_to_matrix(alist.getTput());
            end
        end

        function result = convertSampleResult(jresult)
            % CONVERTSAMPLERESULT Convert a Java sample result to a MATLAB struct
            %
            % @brief Converts jline.io.Ret.SampleResult (SolverSSA/SolverCTMC/
            % SolverLDES sample*) or jline.solvers.ssa.SampleNodeState to the
            % struct the MATLAB sample* getters return.
            %
            % A SampleResult carries its events as a 6-column matrix
            % [t, node, code, class, jobId, phase] with 0-based node and class,
            % jobId -1 when untracked and phase 0 when not applicable; the code
            % is the wire code, which IS the MATLAB EventType value (2026-11-14).
            % A SampleNodeState carries jline.lang.Event objects, mapped by name.
            %
            % @param jresult Java SampleResult or SampleNodeState object
            % @return result struct with fields t, state, event, isaggregate
            %         (plus nodeIndex and numEvents for a SampleResult)

            result = struct();
            if ~isempty(jresult.t)
                result.t = JLINE.from_jline_matrix(jresult.t);
            else
                result.t = [];
            end
            result.event = {};
            if isa(jresult, 'jline.io.Ret$SampleResult')
                st = jresult.state;
                if isempty(st)
                    result.state = [];
                elseif isa(st, 'jline.util.matrix.Matrix')
                    result.state = JLINE.from_jline_matrix(st);
                else % List<Matrix>, one block per stateful node
                    result.state = cell(1, st.size);
                    for b = 1:st.size
                        result.state{b} = JLINE.from_jline_matrix(st.get(b-1));
                    end
                end
                if ~isempty(jresult.event)
                    E = JLINE.from_jline_matrix(jresult.event);
                    result.event = cell(size(E,1), 1);
                    for k = 1:size(E,1)
                        job = E(k,5); if job < 0, job = NaN; end
                        ph = E(k,6); if ph <= 0, ph = NaN; end
                        result.event{k} = Event(E(k,3), E(k,2)+1, E(k,4)+1, NaN, [], E(k,1), job, ph);
                    end
                end
                result.isaggregate = jresult.isAggregate;
                if isempty(jresult.nodeIndex)
                    result.nodeIndex = [];
                else
                    result.nodeIndex = double(jresult.nodeIndex) + 1;
                end
                result.numEvents = double(jresult.numEvents);
            else
                if ~isempty(jresult.state)
                    result.state = JLINE.from_jline_matrix(jresult.state);
                else
                    result.state = [];
                end
                if ~isempty(jresult.event)
                    result.event = cell(jresult.event.size, 1);
                    for k = 1:jresult.event.size
                        result.event{k} = JLINE.eventFromJava(jresult.event.get(k-1));
                    end
                end
                result.isaggregate = jresult.isaggregate;
            end
        end

    end
end
