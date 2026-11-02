classdef Layered
    % LayeredNetwork -> jline.lang.layered.LayeredNetwork. Part of the JLINE facade.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)

        function set_layered_rate_dependence(jelem, sn, eidx)
            % SET_LAYERED_RATE_DEPENDENCE(JELEM, SN, EIDX)
            %
            % Load dependence is a numeric vector and crosses to the JAR; the
            % class- and joint-dependent scalings are MATLAB function handles
            % with no Java counterpart, so they are refused rather than dropped.
            if isfield(sn,'lldscaling') && numel(sn.lldscaling)>=eidx && ~isempty(sn.lldscaling{eidx})
                alpha = sn.lldscaling{eidx};
                jalpha = javaObject('jline.util.matrix.Matrix', 1, numel(alpha));
                for jj = 1:numel(alpha)
                    jalpha.set(0, jj-1, alpha(jj));
                end
                jelem.setLoadDependence(jalpha);
            end
            hascd = isfield(sn,'cdscaling') && numel(sn.cdscaling)>=eidx && ~isempty(sn.cdscaling{eidx});
            hasjd = isfield(sn,'jdscaling') && numel(sn.jdscaling)>=eidx && ~isempty(sn.jdscaling{eidx});
            if hascd || hasjd
                line_error('LINE:unsupported:Backend', 'JLINE','Class- and joint-dependence on %s are MATLAB function handles and cannot be marshalled to the JAR; solve this model with lang=''matlab''.', sn.names{eidx});
            end
        end

        function set_layered_lincon(jelem, sn, eidx)
            % SET_LAYERED_LINCON(JELEM, SN, EIDX)
            %
            % Admission constraint A*n <= b of a Host or a Task. SN.LINCON holds
            % the resolved positional form, columns in the tasksof/entriesof order
            % that the JAR uses as well, so the named rows of ADDCONSTRAINT cross
            % already merged into A.
            if ~isfield(sn,'lincon') || size(sn.lincon,1) < eidx || isempty(sn.lincon{eidx,1})
                return
            end
            A = sn.lincon{eidx,1};
            b = sn.lincon{eidx,2};
            jA = javaObject('jline.util.matrix.Matrix', size(A,1), size(A,2));
            for ii = 1:size(A,1)
                for jj = 1:size(A,2)
                    jA.set(ii-1, jj-1, A(ii,jj));
                end
            end
            jb = javaObject('jline.util.matrix.Matrix', numel(b), 1);
            for ii = 1:numel(b)
                jb.set(ii-1, 0, b(ii));
            end
            jelem.setConstraint(jA, jb);
        end

        function set_layered_pools(jelem, sn, eidx)
            % SET_LAYERED_POOLS(JELEM, SN, EIDX)
            %
            % Heterogeneous server pools of a Host or a Task. SN.POOLS{EIDX}
            % holds the resolved compatibility matrix, columns in the
            % tasksof/entriesof order, so each pool crosses with its operands
            % BY NAME and the JAR resolves them again in its own getStruct.
            if ~isfield(sn,'pools') || numel(sn.pools) < eidx || isempty(sn.pools{eidx})
                return
            end
            pools = sn.pools{eidx};
            if eidx <= sn.nhosts
                ops = sn.tasksof{eidx};
            else
                ops = sn.entriesof{eidx};
            end
            for k = 1:numel(pools.names)
                jnames = java.util.ArrayList();
                for j = find(pools.compat(k,:) ~= 0)
                    jnames.add(java.lang.String(sn.names{ops(j)}));
                end
                jst = javaObject('jline.lang.constant.ServerType', pools.names{k}, ...
                    int32(pools.counts(k)), pools.rates(k), jnames);
                jelem.addServerType(jst);
            end
        end

        function model = from_line_layered_network(line_layered_network)
            sn = line_layered_network.getStruct;

            %% initialization
            model = javaObject('jline.lang.layered.LayeredNetwork', line_layered_network.getName);

            %% host processors
            P = cell(1,sn.nhosts);
            for h=1:sn.nhosts
                if isinf(sn.mult(h))
                    sn_mult_h = java.lang.Integer.MAX_VALUE;
                else
                    sn_mult_h = sn.mult(h);
                end
                switch sn.sched(h)
                    case SchedStrategy.REF
                        P{h} = javaObject('jline.lang.layered.Processor', model, sn.names{h}, sn_mult_h, jline.lang.constant.SchedStrategy.REF);
                    case SchedStrategy.INF
                        P{h} = javaObject('jline.lang.layered.Processor', model, sn.names{h}, sn_mult_h, jline.lang.constant.SchedStrategy.INF);
                    case SchedStrategy.FCFS
                        P{h} = javaObject('jline.lang.layered.Processor', model, sn.names{h}, sn_mult_h, jline.lang.constant.SchedStrategy.FCFS);
                    case SchedStrategy.LCFS
                        P{h} = javaObject('jline.lang.layered.Processor', model, sn.names{h}, sn_mult_h, jline.lang.constant.SchedStrategy.LCFS);
                    case SchedStrategy.SIRO
                        P{h} = javaObject('jline.lang.layered.Processor', model, sn.names{h}, sn_mult_h, jline.lang.constant.SchedStrategy.SIRO);
                    case SchedStrategy.SJF
                        P{h} = javaObject('jline.lang.layered.Processor', model, sn.names{h}, sn_mult_h, jline.lang.constant.SchedStrategy.SJF);
                    case SchedStrategy.LJF
                        P{h} = javaObject('jline.lang.layered.Processor', model, sn.names{h}, sn_mult_h, jline.lang.constant.SchedStrategy.LJF);
                    case SchedStrategy.PS
                        P{h} = javaObject('jline.lang.layered.Processor', model, sn.names{h}, sn_mult_h, jline.lang.constant.SchedStrategy.PS);
                    case SchedStrategy.DPS
                        P{h} = javaObject('jline.lang.layered.Processor', model, sn.names{h}, sn_mult_h, jline.lang.constant.SchedStrategy.DPS);
                    case SchedStrategy.GPS
                        P{h} = javaObject('jline.lang.layered.Processor', model, sn.names{h}, sn_mult_h, jline.lang.constant.SchedStrategy.GPS);
                    case SchedStrategy.SEPT
                        P{h} = javaObject('jline.lang.layered.Processor', model, sn.names{h}, sn_mult_h, jline.lang.constant.SchedStrategy.SEPT);
                    case SchedStrategy.LEPT
                        P{h} = javaObject('jline.lang.layered.Processor', model, sn.names{h}, sn_mult_h, jline.lang.constant.SchedStrategy.LEPT);
                    case {SchedStrategy.HOL, SchedStrategy.FCFSPRIO}
                        P{h} = javaObject('jline.lang.layered.Processor', model, sn.names{h}, sn_mult_h, jline.lang.constant.SchedStrategy.FCFSPRIO);
                    case SchedStrategy.FORK
                        P{h} = javaObject('jline.lang.layered.Processor', model, sn.names{h}, sn_mult_h, jline.lang.constant.SchedStrategy.FORK);
                    case SchedStrategy.EXT
                        P{h} = javaObject('jline.lang.layered.Processor', model, sn.names{h}, sn_mult_h, jline.lang.constant.SchedStrategy.EXT);
                    case SchedStrategy.LCFSPR
                        P{h} = javaObject('jline.lang.layered.Processor', model, sn.names{h}, sn_mult_h, jline.lang.constant.SchedStrategy.LCFSPR);
                    case SchedStrategy.LCFSPI
                        P{h} = javaObject('jline.lang.layered.Processor', model, sn.names{h}, sn_mult_h, jline.lang.constant.SchedStrategy.LCFSPI);
                    case SchedStrategy.LCFSPRIO
                        P{h} = javaObject('jline.lang.layered.Processor', model, sn.names{h}, sn_mult_h, jline.lang.constant.SchedStrategy.LCFSPRIO);
                    case SchedStrategy.LCFSPRPRIO
                        P{h} = javaObject('jline.lang.layered.Processor', model, sn.names{h}, sn_mult_h, jline.lang.constant.SchedStrategy.LCFSPRPRIO);
                    case SchedStrategy.LCFSPIPRIO
                        P{h} = javaObject('jline.lang.layered.Processor', model, sn.names{h}, sn_mult_h, jline.lang.constant.SchedStrategy.LCFSPIPRIO);
                    case SchedStrategy.PSPRIO % todo
                        P{h} = javaObject('jline.lang.layered.Processor', model, sn.names{h}, sn_mult_h, jline.lang.constant.SchedStrategy.PSPRIO);
                    case SchedStrategy.DPSPRIO % todo
                        P{h} = javaObject('jline.lang.layered.Processor', model, sn.names{h}, sn_mult_h, jline.lang.constant.SchedStrategy.DPSPRIO);
                    case SchedStrategy.GPSPRIO % todo
                        P{h} = javaObject('jline.lang.layered.Processor', model, sn.names{h}, sn_mult_h, jline.lang.constant.SchedStrategy.GPSPRIO);
                end
                if sn.repl(h)~=1
                    P{h}.setReplication(sn.repl(h));
                end
                JLINE.set_layered_rate_dependence(P{h}, sn, h);
                JLINE.set_layered_lincon(P{h}, sn, h);
                JLINE.set_layered_pools(P{h}, sn, h);
            end

            %% tasks
            T = cell(1,sn.ntasks);
            for t=1:sn.ntasks
                tidx = sn.tshift+t;
                if isinf(sn.mult(tidx))
                    sn_mult_tidx = java.lang.Integer.MAX_VALUE;
                else
                    sn_mult_tidx = sn.mult(tidx);
                end
                % Check if this is a CacheTask
                if sn.iscache(tidx)
                    % Get replacement strategy from ordinal
                    switch sn.replacestrat(tidx)
                        case ReplacementStrategy.RR
                            jReplacestrat = jline.lang.constant.ReplacementStrategy.RR;
                        case ReplacementStrategy.FIFO
                            jReplacestrat = jline.lang.constant.ReplacementStrategy.FIFO;
                        case ReplacementStrategy.SFIFO
                            jReplacestrat = jline.lang.constant.ReplacementStrategy.SFIFO;
                        case ReplacementStrategy.LRU
                            jReplacestrat = jline.lang.constant.ReplacementStrategy.LRU;
                        otherwise
                            jReplacestrat = jline.lang.constant.ReplacementStrategy.FIFO;
                    end
                    T{t} = javaObject('jline.lang.layered.CacheTask', model, sn.names{tidx}, sn.nitems(tidx), sn.itemcap{tidx}, jReplacestrat, sn_mult_tidx);
                    if isfield(sn,'hasretrieval') && numel(sn.hasretrieval)>=tidx && sn.hasretrieval(tidx)
                        T{t}.setRetrieval(true);
                    end
                elseif sn.hassetup(tidx)
                    % SetupTask (has setupTime/delayOffTime)
                    jSchedStrategy = JLINE.to_jline_sched_strategy(sn.sched(tidx));
                    T{t} = javaObject('jline.lang.layered.SetupTask', model, sn.names{tidx}, sn_mult_tidx, jSchedStrategy);
                else
                    jSchedStrategy = JLINE.to_jline_sched_strategy(sn.sched(tidx));
                    T{t} = javaObject('jline.lang.layered.Task', model, sn.names{tidx}, sn_mult_tidx, jSchedStrategy);
                end
                T{t}.on(P{sn.parent(tidx)});
                if sn.repl(tidx)~=1
                    T{t}.setReplication(sn.repl(tidx));
                end
                JLINE.set_layered_rate_dependence(T{t}, sn, tidx);
                JLINE.set_layered_lincon(T{t}, sn, tidx);
                JLINE.set_layered_pools(T{t}, sn, tidx);
                if ~isempty(sn.think{tidx}) && sn.think_type(tidx) ~= ProcessType.DISABLED
                    switch sn.think_type(tidx)
                        case ProcessType.IMMEDIATE
                            T{t}.setThinkTime(jline.lang.processes.Immediate);
                        case ProcessType.EXP
                            T{t}.setThinkTime(jline.lang.processes.Exp(1/sn.think_mean(tidx)));
                        case ProcessType.ERLANG
                            T{t}.setThinkTime(jline.lang.processes.Erlang.fitMeanAndSCV(sn.think_mean(tidx), sn.think_scv(tidx)));
                        case ProcessType.HYPEREXP
                            if ~isempty(sn.think_params{tidx}) && length(sn.think_params{tidx}) >= 3
                                T{t}.setThinkTime(jline.lang.processes.HyperExp(sn.think_params{tidx}(1), sn.think_params{tidx}(2), sn.think_params{tidx}(3)));
                            else
                                T{t}.setThinkTime(jline.lang.processes.HyperExp.fitMeanAndSCV(sn.think_mean(tidx), sn.think_scv(tidx)));
                            end
                        case ProcessType.COXIAN
                            T{t}.setThinkTime(jline.lang.processes.Coxian.fitMeanAndSCV(sn.think_mean(tidx), sn.think_scv(tidx)));
                        case ProcessType.APH
                            T{t}.setThinkTime(jline.lang.processes.APH.fitMeanAndSCV(sn.think_mean(tidx), sn.think_scv(tidx)));
                        case ProcessType.PH
                            if ~isempty(sn.think_proc{tidx})
                                proc = sn.think_proc{tidx};
                                T{t}.setThinkTime(jline.lang.processes.PH(JLINE.from_line_matrix(map_pie(proc)), JLINE.from_line_matrix(proc{1})));
                            else
                                T{t}.setThinkTime(jline.lang.processes.Exp(1/sn.think_mean(tidx)));
                            end
                        case ProcessType.MAP
                            if ~isempty(sn.think_proc{tidx})
                                proc = sn.think_proc{tidx};
                                T{t}.setThinkTime(jline.lang.processes.MAP(JLINE.from_line_matrix(proc{1}), JLINE.from_line_matrix(proc{2})));
                            else
                                T{t}.setThinkTime(jline.lang.processes.Exp(1/sn.think_mean(tidx)));
                            end
                        case ProcessType.DET
                            T{t}.setThinkTime(jline.lang.processes.Det(sn.think_mean(tidx)));
                        case ProcessType.UNIFORM
                            p = sn.think_params{tidx};
                            T{t}.setThinkTime(jline.lang.processes.Uniform(p(1), p(2)));
                        case ProcessType.GAMMA
                            p = sn.think_params{tidx};
                            T{t}.setThinkTime(jline.lang.processes.Gamma(p(1), p(2)));
                        case ProcessType.PARETO
                            p = sn.think_params{tidx};
                            T{t}.setThinkTime(jline.lang.processes.Pareto(p(1), p(2)));
                        case ProcessType.WEIBULL
                            p = sn.think_params{tidx};
                            T{t}.setThinkTime(jline.lang.processes.Weibull(p(1), p(2)));
                        case ProcessType.LOGNORMAL
                            p = sn.think_params{tidx};
                            T{t}.setThinkTime(jline.lang.processes.Lognormal(p(1), p(2)));
                        otherwise
                            line_error('LINE:unsupported:Backend', 'JLINE',sprintf('JLINE conversion does not support the %s distribution for task think time yet.',char(sn.think_type(tidx))));
                    end
                end
                % Setup time rebuilt from (type,mean,scv,params) -- see _kb/12-interfaces-and-docs.md
                if sn.hassetup(tidx) && ~isnan(sn.setuptime_mean(tidx)) && sn.setuptime_mean(tidx) > 1e-8
                    T{t}.setSetupTime(JLINE.from_line_lqn_dist(sn.setuptime_type(tidx), ...
                        sn.setuptime_mean(tidx), sn.setuptime_scv(tidx), ...
                        sn.setuptime_params{tidx}, sn.setuptime_proc{tidx}));
                end
                % Delay-off time
                if sn.hassetup(tidx) && ~isnan(sn.delayofftime_mean(tidx)) && sn.delayofftime_mean(tidx) > 1e-8
                    T{t}.setDelayOffTime(JLINE.from_line_lqn_dist(sn.delayofftime_type(tidx), ...
                        sn.delayofftime_mean(tidx), sn.delayofftime_scv(tidx), ...
                        sn.delayofftime_params{tidx}, sn.delayofftime_proc{tidx}));
                end
            end
            %% entries
            E = cell(1,sn.nentries);
            for e=1:sn.nentries
                eidx = sn.eshift+e;
                % Check if this is an ItemEntry (has nitems > 0)
                if sn.nitems(eidx) > 0
                    % ItemEntry requires cardinality and popularity distribution
                    if ~isempty(sn.itemproc) && ~isempty(sn.itemproc{eidx})
                        jPopularity = JLINE.from_line_distribution(sn.itemproc{eidx});
                    else
                        % Default to uniform distribution
                        jPopularity = javaObject('jline.lang.processes.DiscreteSampler', jline.util.matrix.Matrix.uniformDistribution(sn.nitems(eidx)));
                    end
                    E{e} = javaObject('jline.lang.layered.ItemEntry', model, sn.names{eidx}, sn.nitems(eidx), jPopularity);
                else
                    E{e} = javaObject('jline.lang.layered.Entry', model, sn.names{eidx});
                end
                E{e}.on(T{sn.parent(eidx)-sn.tshift});
                % Open arrival gated on arrival_mean, not arrival_type -- see _kb/12-interfaces-and-docs.md
                if ~isnan(sn.arrival_mean(eidx)) && sn.arrival_mean(eidx) > 0
                    E{e}.setArrival(JLINE.from_line_lqn_dist(sn.arrival_type(eidx), ...
                        sn.arrival_mean(eidx), sn.arrival_scv(eidx), ...
                        sn.arrival_params{eidx}, sn.arrival_proc{eidx}));
                end
            end

            %% activities
            A = cell(1,sn.nacts);
            for a=1:sn.nacts
                aidx = sn.ashift+a;
                tidx = sn.parent(aidx);
                onTask = tidx-sn.tshift;
                % Convert host demand from primitives to Java distribution
                switch sn.hostdem_type(aidx)
                    case ProcessType.IMMEDIATE
                        jHostDem = jline.lang.processes.Immediate;
                    case ProcessType.DISABLED
                        jHostDem = jline.lang.processes.Disabled;
                    case ProcessType.EXP
                        jHostDem = javaObject('jline.lang.processes.Exp', 1/sn.hostdem_mean(aidx));
                    case ProcessType.ERLANG
                        jHostDem = jline.lang.processes.Erlang.fitMeanAndSCV(sn.hostdem_mean(aidx), sn.hostdem_scv(aidx));
                    case ProcessType.HYPEREXP
                        if ~isempty(sn.hostdem_params{aidx}) && length(sn.hostdem_params{aidx}) >= 3
                            jHostDem = javaObject('jline.lang.processes.HyperExp', sn.hostdem_params{aidx}(1), sn.hostdem_params{aidx}(2), sn.hostdem_params{aidx}(3));
                        else
                            jHostDem = jline.lang.processes.HyperExp.fitMeanAndSCV(sn.hostdem_mean(aidx), sn.hostdem_scv(aidx));
                        end
                    case ProcessType.COXIAN
                        jHostDem = jline.lang.processes.Coxian.fitMeanAndSCV(sn.hostdem_mean(aidx), sn.hostdem_scv(aidx));
                    case ProcessType.APH
                        jHostDem = jline.lang.processes.APH.fitMeanAndSCV(sn.hostdem_mean(aidx), sn.hostdem_scv(aidx));
                    case ProcessType.PH
                        if ~isempty(sn.hostdem_proc{aidx})
                            proc = sn.hostdem_proc{aidx};
                            jHostDem = javaObject('jline.lang.processes.PH', JLINE.from_line_matrix(map_pie(proc)), JLINE.from_line_matrix(proc{1}));
                        else
                            jHostDem = javaObject('jline.lang.processes.Exp', 1/sn.hostdem_mean(aidx));
                        end
                    case ProcessType.MAP
                        if ~isempty(sn.hostdem_proc{aidx})
                            proc = sn.hostdem_proc{aidx};
                            jHostDem = javaObject('jline.lang.processes.MAP', JLINE.from_line_matrix(proc{1}), JLINE.from_line_matrix(proc{2}));
                        else
                            jHostDem = javaObject('jline.lang.processes.Exp', 1/sn.hostdem_mean(aidx));
                        end
                    case ProcessType.DET
                        jHostDem = javaObject('jline.lang.processes.Det', sn.hostdem_mean(aidx));
                    case ProcessType.UNIFORM
                        p = sn.hostdem_params{aidx};
                        jHostDem = javaObject('jline.lang.processes.Uniform', p(1), p(2));
                    case ProcessType.GAMMA
                        p = sn.hostdem_params{aidx};
                        jHostDem = javaObject('jline.lang.processes.Gamma', p(1), p(2));
                    case ProcessType.PARETO
                        p = sn.hostdem_params{aidx};
                        jHostDem = javaObject('jline.lang.processes.Pareto', p(1), p(2));
                    case ProcessType.WEIBULL
                        p = sn.hostdem_params{aidx};
                        jHostDem = javaObject('jline.lang.processes.Weibull', p(1), p(2));
                    case ProcessType.LOGNORMAL
                        p = sn.hostdem_params{aidx};
                        jHostDem = javaObject('jline.lang.processes.Lognormal', p(1), p(2));
                    otherwise
                        line_error('LINE:unsupported:Backend', 'JLINE',sprintf('JLINE conversion does not support the %s distribution for host demand yet.',char(sn.hostdem_type(aidx))));
                end
                A{a} = javaObject('jline.lang.layered.Activity', model, sn.names{aidx}, jHostDem);
                A{a}.on(T{onTask});

                boundTo = find(sn.graph((sn.eshift+1):(sn.eshift+sn.nentries),aidx));

                if ~isempty(boundTo)
                    A{a}.boundTo(E{boundTo});
                end

                if sn.sched(tidx) ~= SchedStrategy.REF % ref tasks don't reply
                    repliesTo = find(sn.replygraph(a,:)); % index of entry
                    if ~isempty(repliesTo)
                        if ~sn.isref(sn.parent(sn.eshift+repliesTo))
                            A{a}.repliesTo(E{repliesTo});
                        end
                    end
                end

                if ~isempty(sn.callpair)
                    cidxs = find(sn.callpair(:,1)==aidx);
                    calls = sn.callpair(:,2);
                    for c = cidxs(:)'
                        switch sn.calltype(c)
                            case CallType.SYNC
                                A{a}.synchCall(E{calls(c)-sn.eshift},sn.callproc_mean(c));
                            case CallType.ASYNC
                                A{a}.asynchCall(E{calls(c)-sn.eshift},sn.callproc_mean(c));
                        end
                    end
                end

                % Routed call groups: the member calls were issued above, so only the grouping
                for g = 1:numel(sn.callgroups)
                    grp = sn.callgroups{g};
                    if grp.caller ~= aidx
                        continue
                    end
                    if grp.strategy == RoutingStrategy.RROBIN
                        jstrat = jline.lang.constant.RoutingStrategy.RROBIN;
                    else
                        jstrat = jline.lang.constant.RoutingStrategy.JSQ;
                    end
                    dests = java.util.ArrayList();
                    for i = 1:numel(grp.targets)
                        dests.add(java.lang.String(sn.names{grp.targets(i)}));
                    end
                    A{a}.recordCallGroup(jstrat, dests);
                end

            end

            %% think times
            for h=1:sn.nhosts
                if ~isempty(sn.think{h}) && sn.think_type(h) ~= ProcessType.DISABLED
                    switch sn.think_type(h)
                        case ProcessType.IMMEDIATE
                            P{h}.setThinkTime(jline.lang.processes.Immediate);
                        case ProcessType.EXP
                            P{h}.setThinkTime(jline.lang.processes.Exp(1/sn.think_mean(h)));
                        case ProcessType.ERLANG
                            P{h}.setThinkTime(jline.lang.processes.Erlang.fitMeanAndSCV(sn.think_mean(h),sn.think_scv(h)));
                        case ProcessType.HYPEREXP
                            % For HyperExp, reconstruct from params if available, otherwise use fitMeanAndSCV
                            if ~isempty(sn.think_params{h}) && length(sn.think_params{h}) >= 3
                                P{h}.setThinkTime(jline.lang.processes.HyperExp(sn.think_params{h}(1), sn.think_params{h}(2), sn.think_params{h}(3)));
                            else
                                P{h}.setThinkTime(jline.lang.processes.HyperExp.fitMeanAndSCV(sn.think_mean(h), sn.think_scv(h)));
                            end
                        case ProcessType.COXIAN
                            % For Coxian, use fitMeanAndSCV
                            P{h}.setThinkTime(jline.lang.processes.Coxian.fitMeanAndSCV(sn.think_mean(h), sn.think_scv(h)));
                        case ProcessType.APH
                            % For APH, reconstruct from params if available
                            if ~isempty(sn.think_params{h})
                                P{h}.setThinkTime(jline.lang.processes.APH.fitMeanAndSCV(sn.think_mean(h), sn.think_scv(h)));
                            else
                                P{h}.setThinkTime(jline.lang.processes.Exp(1/sn.think_mean(h)));
                            end
                        case ProcessType.DET
                            P{h}.setThinkTime(jline.lang.processes.Det(sn.think_mean(h)));
                        case ProcessType.UNIFORM
                            p = sn.think_params{h};
                            P{h}.setThinkTime(jline.lang.processes.Uniform(p(1), p(2)));
                        case ProcessType.GAMMA
                            p = sn.think_params{h};
                            P{h}.setThinkTime(jline.lang.processes.Gamma(p(1), p(2)));
                        case ProcessType.PARETO
                            p = sn.think_params{h};
                            P{h}.setThinkTime(jline.lang.processes.Pareto(p(1), p(2)));
                        case ProcessType.WEIBULL
                            p = sn.think_params{h};
                            P{h}.setThinkTime(jline.lang.processes.Weibull(p(1), p(2)));
                        case ProcessType.LOGNORMAL
                            p = sn.think_params{h};
                            P{h}.setThinkTime(jline.lang.processes.Lognormal(p(1), p(2)));
                        otherwise
                            line_error('LINE:unsupported:Backend', 'JLINE',sprintf('JLINE conversion does not support the %s distribution yet.',char(sn.think_type(h))));
                    end
                end
            end

            %% Sequential precedences
            for ai = 1:sn.nacts
                aidx = sn.ashift + ai;
                tidx = sn.parent(aidx);
                % for all successors
                for bidx=find(sn.graph(aidx,:))
                    if bidx > sn.ashift % ignore precedence between entries and activities
                        % Serial pattern (SEQ)
                        if full(sn.actpretype(aidx)) == ActivityPrecedenceType.PRE_SEQ && full(sn.actposttype(bidx)) == ActivityPrecedenceType.POST_SEQ
                            T{tidx-sn.tshift}.addPrecedence(jline.lang.layered.ActivityPrecedence.Serial(sn.names{aidx}, sn.names{bidx}));
                        end
                    end
                end
            end

            %% Loop precedences (POST_LOOP)
            % sn.graph loop encoding -- see _kb/04-networkstruct.md
            processedLoops = false(1, sn.nacts);
            for ai = 1:sn.nacts
                aidx = sn.ashift + ai;
                tidx = sn.parent(aidx);
                % Check if this activity starts a loop (has a successor with POST_LOOP type)
                % and hasn't been processed as part of another loop
                if processedLoops(ai)
                    continue;
                end

                successors = find(sn.graph(aidx,:));
                for bidx = successors
                    if bidx > sn.ashift && full(sn.actposttype(bidx)) == ActivityPrecedenceType.POST_LOOP
                        % Skip if this loop body activity was already processed
                        if processedLoops(bidx - sn.ashift)
                            continue;
                        end
                        % Found start of a loop: aidx is the entry, bidx is first loop body activity
                        loopStart = bidx;
                        precActs = java.util.ArrayList();

                        % Follow the chain of POST_LOOP activities
                        curIdx = loopStart;
                        while true
                            precActs.add(sprintf("%s", sn.names{curIdx}));
                            processedLoops(curIdx - sn.ashift) = true;

                            % Find successors of current activity
                            curSuccessors = find(sn.graph(curIdx,:));
                            curSuccessors = curSuccessors(curSuccessors > sn.ashift);

                            % Check for loop termination: find the end activity
                            % End activity has weight = 1/counts (not the back-edge weight)
                            endIdx = 0;
                            nextIdx = 0;
                            for succIdx = curSuccessors
                                if full(sn.actposttype(succIdx)) == ActivityPrecedenceType.POST_LOOP
                                    if succIdx == loopStart
                                        % This is the back-edge, skip it
                                        continue;
                                    end
                                    weight = full(sn.graph(curIdx, succIdx));
                                    if weight > 0 && weight < 1
                                        % This is the end activity (weight = 1/counts)
                                        endIdx = succIdx;
                                    else
                                        % This is the next activity in the loop body (weight = 1.0)
                                        nextIdx = succIdx;
                                    end
                                end
                            end

                            if endIdx > 0
                                % Found end activity - calculate counts and output
                                weight = full(sn.graph(curIdx, endIdx));
                                if weight > 0
                                    counts = 1/weight;
                                else
                                    counts = 1; % Fallback to prevent division by zero
                                end
                                precActs.add(sprintf("%s", sn.names{endIdx}));
                                processedLoops(endIdx - sn.ashift) = true;

                                T{tidx-sn.tshift}.addPrecedence(jline.lang.layered.ActivityPrecedence.Loop(sn.names{aidx}, precActs, jline.util.matrix.Matrix(counts)));
                                break;
                            elseif nextIdx > 0
                                % Continue to next activity in loop body
                                curIdx = nextIdx;
                            else
                                % No more successors - shouldn't happen in valid loop
                                break;
                            end
                        end
                        break; % Only process one loop starting from this activity
                    end
                end
            end

            %% OrFork precedences (POST_OR)
            precMarker = 0;
            for ai = 1:sn.nacts
                probs = [];
                aidx = sn.ashift + ai;
                tidx = sn.parent(aidx);
                prob_ctr = 0;
                % for all successors
                for bidx=find(sn.graph(aidx,:))
                    if bidx > sn.ashift % ignore precedence between entries and activities
                        % Or pattern (POST_OR)
                        if full(sn.actposttype(bidx)) == ActivityPrecedenceType.POST_OR
                            if precMarker == 0 % start a new orjoin
                                precActs = java.util.ArrayList();
                                precMarker = aidx-sn.ashift;
                                precActs.add(sprintf("%s", sn.names{bidx}));
                                probs=full(sn.graph(aidx,bidx));
                            else
                                precActs.add(sprintf("%s", sn.names{bidx}));
                                probs(end+1)=full(sn.graph(aidx,bidx));
                            end
                        end
                    end
                end


                if precMarker > 0
                    probsMatrix = jline.util.matrix.Matrix(1,length(probs));
                    for i=1:length(probs)
                        probsMatrix.set(0,i-1,probs(i));
                    end
                    T{tidx-sn.tshift}.addPrecedence(jline.lang.layered.ActivityPrecedence.OrFork(sn.names{precMarker+sn.ashift}, precActs, probsMatrix));
                    precMarker = 0;
                end
            end

            %% AndFork precedences (POST_AND)
            precMarker = 0;
            postActs = '';
            for ai = 1:sn.nacts
                aidx = sn.ashift + ai;
                tidx = sn.parent(aidx);
                % for all successors
                for bidx=find(sn.graph(aidx,:))
                    if bidx > sn.ashift % ignore precedence between entries and activities
                        % Or pattern (POST_AND)
                        if full(sn.actposttype(bidx)) == ActivityPrecedenceType.POST_AND
                            if isempty(postActs)
                                postActs = java.util.ArrayList();
                                postActs.add(sprintf("%s", sn.names{bidx}));
                            else
                                postActs.add(sprintf("%s", sn.names{bidx}));
                            end

                            if precMarker == 0 % start a new orjoin
                                precMarker = aidx-sn.ashift;
                            end
                        end
                    end
                end
                if precMarker > 0
                    T{tidx-sn.tshift}.addPrecedence(jline.lang.layered.ActivityPrecedence.AndFork(sn.names{precMarker+sn.ashift}, postActs));
                    precMarker = 0;
                end
            end

            %% CacheAccess precedences (POST_CACHE)
            precMarker = 0;
            postActs = '';
            for ai = 1:sn.nacts
                aidx = sn.ashift + ai;
                tidx = sn.parent(aidx);
                % for all successors
                for bidx=find(sn.graph(aidx,:))
                    if bidx > sn.ashift % ignore precedence between entries and activities
                        % CacheAccess pattern (POST_CACHE)
                        if full(sn.actposttype(bidx)) == ActivityPrecedenceType.POST_CACHE
                            if isempty(postActs)
                                postActs = java.util.ArrayList();
                                postActs.add(sprintf("%s", sn.names{bidx}));
                            else
                                postActs.add(sprintf("%s", sn.names{bidx}));
                            end

                            if precMarker == 0 % start a new cache access
                                precMarker = aidx-sn.ashift;
                            end
                        end
                    end
                end
                if precMarker > 0
                    T{tidx-sn.tshift}.addPrecedence(jline.lang.layered.ActivityPrecedence.CacheAccess(sn.names{precMarker+sn.ashift}, postActs));
                    precMarker = 0;
                    postActs = '';
                end
            end

            %% OrJoin precedences (PRE_OR)
            precMarker = 0;
            for bi = sn.nacts:-1:1
                bidx = sn.ashift + bi;
                tidx = sn.parent(bidx);
                % for all predecessors
                for aidx=find(sn.graph(:,bidx))'
                    if aidx > sn.ashift % ignore precedence between entries and activities
                        % OrJoin pattern (PRE_OR)
                        if full(sn.actpretype(aidx)) == ActivityPrecedenceType.PRE_OR
                            if precMarker == 0 % start a new orjoin
                                precActs = java.util.ArrayList();
                                precMarker = bidx-sn.ashift;
                                precActs.add(sprintf("%s", sn.names{aidx}));
                            else
                                precActs.add(sprintf("%s", sn.names{aidx}));
                            end
                        end
                    end
                end
                if precMarker > 0
                    T{tidx-sn.tshift}.addPrecedence(jline.lang.layered.ActivityPrecedence.OrJoin(precActs, sn.names{precMarker+sn.ashift}));
                    precMarker = 0;
                end
            end

            %% AndJoin precedences (PRE_AND)
            precMarker = 0;
            for bi = sn.nacts:-1:1
                bidx = sn.ashift + bi;
                tidx = sn.parent(bidx);
                % for all predecessors
                for aidx=find(sn.graph(:,bidx))'
                    if aidx > sn.ashift % ignore precedence between entries and activities
                        % OrJoin pattern (PRE_AND)
                        if full(sn.actpretype(aidx)) == ActivityPrecedenceType.PRE_AND
                            if precMarker == 0 % start a new orjoin
                                precActs = java.util.ArrayList();
                                precMarker = bidx-sn.ashift;
                                precActs.add(sprintf("%s", sn.names{aidx}));
                            else
                                precActs.add(sprintf("%s", sn.names{aidx}));
                            end
                        end
                    end
                end
                if precMarker > 0
                    % Find quorum parameter from original precedence structure
                    postActName = sn.names{precMarker+sn.ashift};
                    localTaskIdx = tidx - sn.tshift;
                    quorum = [];
                    for ap = 1:length(line_layered_network.tasks{localTaskIdx}.precedences)
                        precedence = line_layered_network.tasks{localTaskIdx}.precedences(ap);
                        if precedence.preType == ActivityPrecedenceType.PRE_AND
                            % Check if this precedence contains our post activity
                            if any(strcmp(precedence.postActs, postActName))
                                quorum = precedence.preParams;
                                break;
                            end
                        end
                    end
                    
                    if isempty(quorum)
                        T{tidx-sn.tshift}.addPrecedence(jline.lang.layered.ActivityPrecedence.AndJoin(precActs, sn.names{precMarker+sn.ashift}));
                    else
                        T{tidx-sn.tshift}.addPrecedence(jline.lang.layered.ActivityPrecedence.AndJoin(precActs, sn.names{precMarker+sn.ashift}, quorum));
                    end
                    precMarker = 0;
                end
            end

        end

        function jdist = from_line_lqn_dist(ptype, dmean, dscv, dparams, dproc)
            % JDIST = FROM_LINE_LQN_DIST(PTYPE, DMEAN, DSCV, DPROC)
            % Rebuild a JAR distribution from the LayeredNetworkStruct fields of
            % an LQN distribution, keeping its variability. Passing the mean
            % alone to a setSomething(double) overload rebuilds it as Exp(1/mean)
            % with SCV 1, which silently discards everything above the first
            % moment: an Erlang setup and an exponential one of the same mean
            % would reach the JAR as the same process.
            switch ptype
                case ProcessType.IMMEDIATE
                    jdist = jline.lang.processes.Immediate;
                case ProcessType.EXP
                    jdist = jline.lang.processes.Exp(1/dmean);
                case ProcessType.ERLANG
                    jdist = jline.lang.processes.Erlang.fitMeanAndSCV(dmean, dscv);
                case ProcessType.HYPEREXP
                    % Rebuilt from its own (p,lambda1,lambda2), not a two-moment refit -- see _kb/12-interfaces-and-docs.md
                    if ~isempty(dparams) && length(dparams) >= 3
                        jdist = jline.lang.processes.HyperExp(dparams(1), dparams(2), dparams(3));
                    else
                        jdist = jline.lang.processes.HyperExp.fitMeanAndSCV(dmean, dscv);
                    end
                case ProcessType.COXIAN
                    jdist = jline.lang.processes.Coxian.fitMeanAndSCV(dmean, dscv);
                case ProcessType.APH
                    jdist = jline.lang.processes.APH.fitMeanAndSCV(dmean, dscv);
                case {ProcessType.PH, ProcessType.MAP}
                    if ~isempty(dproc)
                        if ptype == ProcessType.PH
                            % dproc is {D0,D1}; the JAR PH takes (alpha,T), and a renewal PH has alpha = map_pie
                            jdist = jline.lang.processes.PH(JLINE.from_line_matrix(map_pie(dproc)), JLINE.from_line_matrix(dproc{1}));
                        else
                            jdist = jline.lang.processes.MAP(JLINE.from_line_matrix(dproc{1}), JLINE.from_line_matrix(dproc{2}));
                        end
                    else
                        jdist = jline.lang.processes.Exp(1/dmean);
                    end
                case ProcessType.DET
                    jdist = jline.lang.processes.Det(dmean);
                otherwise
                    % Any other type is carried by mean and SCV, which is exact
                    % for SCV 1 and a two-moment fit otherwise.
                    if abs(dscv-1) < GlobalConstants.FineTol
                        jdist = jline.lang.processes.Exp(1/dmean);
                    else
                        jdist = jline.lang.processes.APH.fitMeanAndSCV(dmean, dscv);
                    end
            end
        end

    end
end
