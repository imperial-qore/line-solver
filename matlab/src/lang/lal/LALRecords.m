classdef LALRecords
    % LALRECORDS Private record constructors of LAL agents (not part of the public API)
    %
    % MATLAB twin of line_solver.lal._records._Records. LAL agents are
    % declared action by action, or obtained by embedding LINE model objects
    % (Composition.add). These constructors build the same finite agents for
    % LAL's own internal use: SolverMAM's lowering of embedded Queue and
    % Source nodes into the level and source agents its recognizers read
    % (lal_mam_lower), and the synthetic marked stream its traffic fitting
    % substitutes for a source (lal_traffic_solve_reduced). They were public
    % Agent static methods (Agent.queue, mmap, phService, bufferedJoin,
    % bufferedMapJoin, bufferedMmapJoin, fromMarkedMap, fromMap,
    % fromNetworkProcess, fromGenerator) until 2026-11-15; internal
    % regression tests of features with no LINE counterpart (unbounded queue
    % records, buffered joins) still call them.
    %
    % Name-value keys accept both camelCase and snake_case spellings
    % ('serviceRate' or 'service_rate'). Phase and state INDICES given to
    % these constructors ('initial' of mmap/fromGenerator, station/jobclass
    % of fromNetworkProcess) are 1-based.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods (Static)
        function agent = queue(name, varargin)
            % AGENT = QUEUE(NAME, 'capacity', C, 'serviceRate', MU, 'arrivals', A, ...)
            %
            % Single-class queue with states n_0..n_C. capacity = [] or Inf or
            % 'unbounded' is unbounded (Python capacity=None). Optional keys:
            % 'departures' (struct or Nx2 cell label->probability, default
            % {'departure',1}), 'servers' (1), 'initial' (0 jobs),
            % 'serviceInput'/'serviceInputs' and 'servicePhase' for an external
            % passive service clock, which requires 'serviceRate' = [].
            o = lal_nv(varargin, {'capacity','servicerate','arrivals','departures','servers', ...
                'initial','serviceinput','serviceinputs','servicephase'}, {'capacity','servicerate','arrivals'});
            servers = lal_getfield(o, 'servers', 1);
            initial = lal_getfield(o, 'initial', 0);
            capacity = o.capacity;
            if ischar(capacity) || isstring(capacity)
                if ~strcmpi(capacity, 'unbounded')
                    error('LINE:input:Model', 'capacity must be an integer >= 1');
                end
                capacity = [];
            end
            unbounded = isempty(capacity) || (isnumeric(capacity) && isscalar(capacity) && isinf(capacity) && capacity > 0);
            unboundedInitial = [];
            if unbounded
                if ~lal_isint(servers) || servers < 1
                    error('LINE:input:Model', 'servers must be an integer >= 1');
                end
                if servers > 1000
                    error('LINE:input:Model', 'an unbounded queue supports at most 1000 servers');
                end
                capacity = double(servers) + 1;
                if ~lal_isint(initial) || initial < 0
                    error('LINE:input:Model', 'initial must be an integer >= 0');
                end
                unboundedInitial = double(initial);
                initial = min(unboundedInitial, capacity);
            end
            vals = {capacity, servers, initial}; fields = {'capacity','servers','initial'}; mins = [1 1 0];
            for k = 1:3
                if ~lal_isint(vals{k}) || vals{k} < mins(k)
                    error('LINE:input:Model', '%s must be an integer >= %d', fields{k}, mins(k));
                end
            end
            capacity = double(capacity); servers = double(servers); initial = double(initial);
            if initial > capacity
                error('LINE:input:Model', 'initial cannot exceed capacity');
            end
            serviceInput = lal_getfield(o, 'serviceinput', []);
            hasInputs = isfield(o, 'serviceinputs') && ~isempty(o.serviceinputs);
            if isfield(o, 'serviceinputs') && ~isempty(serviceInput)
                error('LINE:input:Model', 'specify service_input or service_inputs, not both');
            end
            if isfield(o, 'serviceinputs')
                si = o.serviceinputs;
                if ischar(si)
                    error('LINE:input:Model', 'service_inputs must be a collection of action names');
                end
                if isstring(si), si = cellstr(si); end
                serviceInputs = reshape(si, 1, []);
                if ~hasInputs
                    error('LINE:input:Model', 'service_inputs must be nonempty');
                end
            elseif isempty(serviceInput)
                serviceInputs = {};
            else
                serviceInputs = {char(serviceInput)};
            end
            servicePhase = lal_getfield(o, 'servicephase', []);
            serviceRate = o.servicerate;
            hasDepartures = isfield(o, 'departures') && ~(isnumeric(o.departures) && isempty(o.departures));
            if isempty(serviceInputs)
                if ~isempty(servicePhase)
                    error('LINE:input:Model', 'service_phase requires service_input');
                end
                if ~isnumeric(serviceRate) || ~isscalar(serviceRate) || ~isreal(serviceRate) || ...
                        ~isfinite(serviceRate) || serviceRate <= 0
                    error('LINE:input:Model', 'service_rate must be finite and positive');
                end
                serviceRate = double(serviceRate);
            elseif ~isempty(serviceRate) || hasDepartures || servers ~= 1
                error('LINE:input:Model', 'passive service requires service_rate=None, no departures and one server');
            else
                serviceRate = [];
            end
            arrivals = o.arrivals;
            if ischar(arrivals)
                error('LINE:input:Model', 'arrivals must be a collection of distinct action names');
            end
            if isstring(arrivals), arrivals = cellstr(arrivals); end
            if isempty(arrivals), arrivals = {}; end
            arrivals = reshape(arrivals, 1, []);
            if ~iscellstr(arrivals) || numel(unique(arrivals)) ~= numel(arrivals)
                error('LINE:input:Model', 'arrivals must contain distinct action names');
            end
            for k = 1:numel(arrivals), lal_identifier(arrivals{k}, 'arrival action'); end
            if ~hasDepartures && isempty(serviceInputs)
                routeLabels = {'departure'}; routeProbs = {1.0};
            elseif hasDepartures
                [routeLabels, routeProbs] = lal_named_list(o.departures, 'departures must map action names to routing probabilities');
            else
                routeLabels = {}; routeProbs = {};
            end
            if isempty(serviceInputs) && isempty(routeLabels)
                error('LINE:input:Model', 'departures must map action names to routing probabilities');
            end
            probs = zeros(1, numel(routeLabels));
            for k = 1:numel(routeLabels)
                lal_identifier(routeLabels{k}, 'departure action');
                p = routeProbs{k};
                if ~isnumeric(p) || ~isscalar(p) || ~isreal(p) || ~isfinite(p) || p <= 0
                    error('LINE:input:Model', 'routing probabilities must be finite and positive');
                end
                probs(k) = double(p);
            end
            passiveService = serviceInputs;
            if ~isempty(servicePhase), passiveService{end+1} = char(servicePhase); end
            for k = 1:numel(passiveService), lal_identifier(passiveService{k}, 'service action'); end
            if numel(unique(passiveService)) ~= numel(passiveService) || ...
                    ~isempty(intersect(arrivals, [routeLabels, passiveService]))
                error('LINE:input:Model', 'arrival and departure action names must be distinct');
            end
            if isempty(serviceInputs) && abs(sum(probs) - 1.0) > 1e-12
                error('LINE:input:Model', 'routing probabilities must sum to one');
            end
            states = arrayfun(@(n) sprintf('n_%d', n), 0:capacity, 'UniformOutput', false);
            agent = Agent(name, 'states', states, 'initial', states{initial+1});
            for n = 0:capacity-1
                for k = 1:numel(arrivals)
                    agent.passive(states{n+1}, arrivals{k}, 'target', states{n+2});
                end
            end
            for n = 1:capacity
                if ~isempty(serviceInputs)
                    for k = 1:numel(serviceInputs)
                        agent.passive(states{n+1}, serviceInputs{k}, 'target', states{n});
                    end
                    if ~isempty(servicePhase)
                        agent.passive(states{n+1}, char(servicePhase), 'target', states{n+1});
                    end
                end
                for k = 1:numel(routeLabels)
                    agent.active(states{n+1}, routeLabels{k}, 'rate', min(n, servers) * serviceRate * probs(k), ...
                        'target', states{n});
                end
            end
            if unbounded, capInfo = []; else, capInfo = capacity; end
            if isempty(serviceInput), siInfo = []; else, siInfo = char(serviceInput); end
            if isempty(servicePhase), spInfo = []; else, spInfo = char(servicePhase); end
            agent.queueInfo_ = struct('capacity', capInfo, 'servers', servers, 'arrivals', {arrivals}, ...
                'departures', {routeLabels}, 'service_input', siInfo, 'service_inputs', {serviceInputs}, ...
                'service_phase', spInfo, 'service_rate', serviceRate, ...
                'routes', struct('labels', {routeLabels}, 'probs', probs));
            agent.queueTemplate_ = {agent.states, agent.initial, agent.transitions_};
            if unbounded
                agent.unboundedQueue_ = true;
                agent.unboundedInitial_ = unboundedInitial;
                agent.unboundedTemplate_ = {agent.states, agent.initial, agent.transitions_};
            end
        end

        function agent = mmap(name, D0, marks, varargin)
            % AGENT = MMAP(NAME, D0, MARKS, 'initial', I)
            %
            % MARKS is a struct or an Nx2 cell {label, matrix}. 'initial' is a
            % 1-based phase index (default 1) or a probability vector. Each
            % off-diagonal D0 entry becomes an active '_phase' transition.
            o = lal_nv(varargin, {'initial'}, {});
            initialArg = lal_getfield(o, 'initial', 1);
            d0 = D0;
            if ~isnumeric(d0) || ~ismatrix(d0) || isempty(d0) || size(d0,1) ~= size(d0,2)
                error('LINE:input:Model', 'D0 must be a nonempty square matrix');
            end
            d0 = full(double(d0));
            if ~all(isfinite(d0(:)))
                error('LINE:input:Model', 'D0 must be finite');
            end
            n = size(d0, 1);
            initialDistribution = [];
            if isnumeric(initialArg) && isscalar(initialArg) && ~islogical(initialArg) && ...
                    initialArg == round(initialArg)
                if initialArg < 1 || initialArg > n
                    error('LINE:input:Model', 'initial must be a valid phase index');
                end
                initialIndex = double(initialArg);
            else
                initialDistribution = reshape(double(initialArg), 1, []);
                if numel(initialDistribution) ~= n || ~all(isfinite(initialDistribution)) || ...
                        any(initialDistribution < 0) || abs(sum(initialDistribution) - 1) > 1e-12
                    error('LINE:input:Model', 'initial must be a valid probability vector');
                end
                initialIndex = find(initialDistribution > 0, 1);
            end
            if (isstruct(marks) && isempty(fieldnames(marks))) || (iscell(marks) && isempty(marks)) || ...
                    ~(isstruct(marks) || iscell(marks) || isa(marks, 'containers.Map'))
                error('LINE:input:Model', 'marks must be a nonempty mapping of names to matrices');
            end
            [labels, blocks] = lal_named_list(marks, 'marks must be a nonempty mapping of names to matrices');
            if isempty(labels)
                error('LINE:input:Model', 'marks must be a nonempty mapping of names to matrices');
            end
            off = d0; off(1:n+1:end) = 0;
            if any(off(:) < 0) || any(diag(d0) > 0)
                error('LINE:input:Model', 'D0 requires nonnegative off-diagonals and nonpositive diagonals');
            end
            total = d0;
            for k = 1:numel(labels)
                lal_identifier(labels{k}, 'mark name');
                if strcmp(labels{k}, '_phase')
                    error('LINE:input:Model', 'mark name _phase is reserved for internal phase changes');
                end
                b = blocks{k};
                if ~isnumeric(b) || ~isequal(size(b), size(d0)) || ~all(isfinite(b(:))) || any(b(:) < 0)
                    error('LINE:input:Model', 'mark %s must be a finite nonnegative matrix of D0 order', labels{k});
                end
                blocks{k} = full(double(b));
                total = total + blocks{k};
            end
            scale = max([realmin, max(abs(total(:))), max(abs(d0(:)))]);
            if ~all(abs(sum(total, 2)) <= 1e-12 * scale)
                error('LINE:input:Model', 'D0 plus mark matrices must have zero row sums');
            end
            states = arrayfun(@(i) sprintf('phase_%d', i), 0:n-1, 'UniformOutput', false);
            agent = Agent(name, 'states', states, 'initial', states{initialIndex});
            if ~isempty(initialDistribution)
                agent.initialDistribution_ = initialDistribution;
            end
            [jj, ii] = find(off.'); % row-major order, as numpy.nonzero
            for k = 1:numel(ii)
                agent.active(states{ii(k)}, '_phase', 'rate', off(ii(k), jj(k)), 'target', states{jj(k)});
            end
            for k = 1:numel(labels)
                b = blocks{k};
                if ~any(b(:))
                    agent.appendRaw_(lal_transition(states{1}, labels{k}, 'active', 0.0, states{1}));
                end
                [jj, ii] = find(b.');
                for m = 1:numel(ii)
                    agent.active(states{ii(m)}, labels{k}, 'rate', b(ii(m), jj(m)), 'target', states{jj(m)});
                end
            end
        end

        function agent = bufferedJoin(name, varargin)
            % AGENT = BUFFEREDJOIN(NAME, 'leftRate', L, 'rightRate', R, 'capacity', K, 'output', 'complete')
            o = lal_nv(varargin, {'leftrate','rightrate','capacity','output'}, {'leftrate','rightrate','capacity'});
            left = o.leftrate; right = o.rightrate;
            if ~isnumeric(left) || ~isnumeric(right) || ~isscalar(left) || ~isscalar(right) || ...
                    ~isfinite(left) || ~isfinite(right) || left <= 0 || right <= 0
                error('LINE:input:Model', 'input rates must be finite and positive');
            end
            agent = LALRecords.bufferedMapJoin(name, {-left, left}, {-right, right}, ...
                'capacity', o.capacity, 'output', lal_getfield(o, 'output', 'complete'));
        end

        function agent = bufferedMapJoin(name, left, right, varargin)
            % AGENT = BUFFEREDMAPJOIN(NAME, {D0,D1}, {D0,D1}, 'capacity', K, 'output', 'complete')
            o = lal_nv(varargin, {'capacity','output'}, {'capacity'});
            capacity = o.capacity; output = lal_getfield(o, 'output', 'complete');
            if ~lal_isint(capacity) || capacity < 1
                error('LINE:input:Model', 'capacity must be a positive integer');
            end
            if ~iscell(left) || numel(left) ~= 2 || ~iscell(right) || numel(right) ~= 2
                error('LINE:input:Model', 'left and right must be (D0, D1) MAP pairs');
            end
            if ~ismatrix(left{1}) || ~ismatrix(right{1})
                error('LINE:input:Model', 'left and right D0 matrices must be two-dimensional');
            end
            order = size(left{1}, 1) * size(right{1}, 1) * (2 * capacity + 1);
            if order > 512
                error('LINE:input:Model', 'buffered MAP join exceeds 512 phases');
            end
            LALRecords.mmap('LeftValidation', left{1}, {'arrival', left{2}});
            LALRecords.mmap('RightValidation', right{1}, {'arrival', right{2}});
            blocks = mmap_max({full(double(left{1})), full(double(left{2}))}, ...
                {full(double(right{1})), full(double(right{2}))}, double(capacity));
            agent = LALRecords.mmap(name, blocks{1}, {char(output), blocks{2}});
        end

        function agent = bufferedMmapJoin(name, left, right, varargin)
            % AGENT = BUFFEREDMMAPJOIN(NAME, LEFT, RIGHT, 'capacity', K, 'labels', L)
            % LEFT/RIGHT use the M3A layout {D0, D1, D1_1, ...}.
            o = lal_nv(varargin, {'capacity','labels'}, {'capacity','labels'});
            capacity = o.capacity; labels = o.labels;
            if ~lal_isint(capacity) || capacity < 1
                error('LINE:input:Model', 'capacity must be a positive integer');
            end
            if ~iscell(left) || ~iscell(right) || numel(left) < 3 || numel(left) ~= numel(right)
                error('LINE:input:Model', 'inputs must be M3A lists with matching mark counts');
            end
            if ischar(labels)
                error('LINE:input:Model', 'labels must be a collection of distinct mark names');
            end
            if isstring(labels), labels = cellstr(labels); end
            labels = reshape(labels, 1, []);
            if numel(labels) ~= numel(left) - 2 || numel(unique(labels)) ~= numel(labels)
                error('LINE:input:Model', 'labels must contain one distinct name per mark');
            end
            order = size(left{1}, 1) * size(right{1}, 1) * (2 * capacity + 1);
            if order > 512
                error('LINE:input:Model', 'buffered MMAP join exceeds 512 phases');
            end
            sides = {left, right};
            for s = 1:2
                v = sides{s};
                LALRecords.mmap('JoinValidation', v{1}, [labels(:), reshape(v(3:end), [], 1)]);
                agg = zeros(size(v{1}));
                for k = 3:numel(v), agg = agg + double(v{k}); end
                d1 = double(v{2});
                if any(abs(d1(:) - agg(:)) > 1e-12 + 1e-12 * abs(agg(:)))
                    error('LINE:input:Model', 'the aggregate mark matrix must equal the sum of the mark matrices');
                end
            end
            L = cellfun(@(x) full(double(x)), left, 'UniformOutput', false);
            R = cellfun(@(x) full(double(x)), right, 'UniformOutput', false);
            blocks = mmap_max(L, R, double(capacity));
            agent = LALRecords.mmap(name, blocks{1}, [labels(:), reshape(blocks(3:end), [], 1)]);
        end

        function agent = phService(name, alpha, T, varargin)
            % AGENT = PHSERVICE(NAME, ALPHA, T, 'completion', 'complete')
            % 'completion' is an action name or a struct/Nx2 cell of routing
            % probabilities.
            o = lal_nv(varargin, {'completion'}, {});
            completion = lal_getfield(o, 'completion', 'complete');
            initial = reshape(double(alpha), 1, []);
            S = double(T);
            n = numel(initial);
            if n == 0 || ~isequal(size(S), [n n]) || ~all(isfinite(S(:))) || ~all(isfinite(initial)) || ...
                    any(initial < 0) || abs(sum(initial) - 1) > 1e-12
                error('LINE:input:Model', 'alpha and T must define a finite PH distribution');
            end
            off = S; off(1:n+1:end) = 0;
            exitRates = -sum(S, 2);
            scale = max(realmin, max(abs(S(:))));
            if any(off(:) < 0) || any(diag(S) >= 0) || any(exitRates < -1e-12*scale) || ...
                    max(real(eig(S/scale))) >= -1e-12
                error('LINE:input:Model', 'T must be a transient PH subgenerator');
            end
            exitRates = max(exitRates, 0);
            if ischar(completion) || isstring(completion)
                labels = {char(completion)}; probs = {1.0};
            else
                if ~(isstruct(completion) || iscell(completion)) || isempty(completion)
                    error('LINE:input:Model', 'completion must be an action name or routing-probability mapping');
                end
                [labels, probs] = lal_named_list(completion, 'completion must be an action name or routing-probability mapping');
                if isempty(labels)
                    error('LINE:input:Model', 'completion must be an action name or routing-probability mapping');
                end
            end
            p = zeros(1, numel(labels));
            for k = 1:numel(labels)
                lal_identifier(labels{k}, 'completion action');
                v = probs{k};
                if ~isnumeric(v) || ~isscalar(v) || ~isfinite(v) || v <= 0
                    error('LINE:input:Model', 'completion routing probabilities must be finite and positive');
                end
                p(k) = double(v);
            end
            if abs(sum(p) - 1) > 1e-12
                error('LINE:input:Model', 'completion routing probabilities must sum to one');
            end
            base = exitRates(:) * initial;
            marks = cell(numel(labels), 2);
            for k = 1:numel(labels)
                marks{k,1} = labels{k}; marks{k,2} = base * p(k);
            end
            agent = LALRecords.mmap(name, S, marks, 'initial', initial);
        end

        function agent = fromMarkedMap(name, process, labels, varargin)
            % AGENT = FROMMARKEDMAP(NAME, MARKEDMAP, LABELS, 'initial', I)
            o = lal_nv(varargin, {'initial'}, {});
            if ~isa(process, 'MarkedMAP')
                error('LINE:input:Model', 'process must be a stationary LINE MarkedMAP');
            end
            if ischar(labels)
                error('LINE:input:Model', 'labels must contain one name per mark');
            end
            if isstring(labels), labels = cellstr(labels); end
            labels = reshape(labels, 1, []);
            K = process.getNumberOfTypes();
            if numel(labels) ~= K || numel(unique(labels)) ~= numel(labels)
                error('LINE:input:Model', 'labels must contain one distinct name per mark');
            end
            marks = cell(K, 2);
            for k = 1:K
                marks{k,1} = labels{k}; marks{k,2} = full(process.D(1, k));
            end
            agent = LALRecords.mmap(name, full(process.D(0)), marks, 'initial', lal_getfield(o, 'initial', 1));
        end

        function agent = fromMap(name, process, varargin)
            % AGENT = FROMMAP(NAME, MAP, [ACTION], 'initial', I)  (MAP or MMPP2)
            action = 'arrival';
            if mod(numel(varargin), 2) == 1
                action = varargin{1}; varargin = varargin(2:end);
            end
            o = lal_nv(varargin, {'action','initial'}, {});
            action = lal_getfield(o, 'action', action);
            if ~(isa(process, 'MAP') || isa(process, 'MMPP2'))
                error('LINE:input:Model', 'process must be a stationary LINE MAP or MMPP2');
            end
            agent = LALRecords.mmap(name, full(process.D(0)), {char(action), full(process.D(1))}, ...
                'initial', lal_getfield(o, 'initial', 1));
        end

        function agent = fromNetworkProcess(name, sn, station, jobclass, varargin)
            % AGENT = FROMNETWORKPROCESS(NAME, SN, IST, R, 'labels', L, 'initial', I)
            % IST and R are 1-based station and class indices of SN.
            o = lal_nv(varargin, {'labels','initial'}, {});
            initial = lal_getfield(o, 'initial', 1);
            labels = lal_getfield(o, 'labels', []);
            vals = {station, jobclass}; fields = {'station','jobclass'};
            for k = 1:2
                if ~lal_isint(vals{k}) || vals{k} < 1
                    error('LINE:input:Model', '%s must be a 1-based integer', fields{k});
                end
            end
            try
                declared = sn.procid(station, jobclass);
                matrices = sn.proc{station}{jobclass};
            catch
                error('LINE:input:Model', 'station or jobclass is absent from the network struct');
            end
            if isnan(declared)
                error('LINE:input:Model', 'unknown network process type');
            end
            try
                kind = ProcessType.toText(declared);
            catch
                error('LINE:input:Model', 'unknown network process type');
            end
            if ~any(strcmp(kind, {'MAP','MMPP2','MMAP','MPH'}))
                error('LINE:input:Model', 'unsupported network process type %s; expected stationary MAP or MMAP', kind);
            end
            if ~iscell(matrices) || numel(matrices) < 2
                error('LINE:input:Model', 'network process has no stationary matrix representation');
            end
            if any(strcmp(kind, {'MMAP','MPH'}))
                if isprop(sn, 'markidx') || isfield(sn, 'markidx')
                    markidx = sn.markidx;
                    if ~isempty(markidx) && markidx(station, jobclass) > 1
                        error('LINE:input:Model', 'import a marked source from its first-mark carrier');
                    end
                end
                blocks = matrices(3:end);
                agg = zeros(size(matrices{1}));
                for k = 1:numel(blocks), agg = agg + blocks{k}; end
                if isempty(blocks) || any(abs(matrices{2}(:) - agg(:)) > 1e-12 + 1e-12 * abs(agg(:)))
                    error('LINE:input:Model', 'invalid M3A aggregate or missing mark matrices');
                end
                if isempty(labels) || ischar(labels)
                    error('LINE:input:Model', 'labels must contain one distinct name per mark');
                end
                if isstring(labels), labels = cellstr(labels); end
                labels = reshape(labels, 1, []);
                if numel(labels) ~= numel(blocks) || numel(unique(labels)) ~= numel(labels)
                    error('LINE:input:Model', 'labels must contain one distinct name per mark');
                end
                agent = LALRecords.mmap(name, matrices{1}, [labels(:), reshape(blocks, [], 1)], 'initial', initial);
                return
            end
            if isempty(labels), labels = {'arrival'}; end
            if ischar(labels) || isstring(labels), labels = cellstr(labels); end
            if numel(labels) ~= 1
                error('LINE:input:Model', 'a MAP requires exactly one action label');
            end
            agent = LALRecords.mmap(name, matrices{1}, {labels{1}, matrices{2}}, 'initial', initial);
        end

        function agent = fromGenerator(name, generator, varargin)
            % AGENT = FROMGENERATOR(NAME, Q, 'events', E, 'initial', I)
            % E is a struct or Nx2 cell label -> nonnegative rate matrix;
            % unlabelled off-diagonal rates become '_internal'.
            o = lal_nv(varargin, {'events','initial'}, {});
            events = lal_getfield(o, 'events', {});
            initialArg = lal_getfield(o, 'initial', 1);
            q = full(double(generator));
            if ~ismatrix(q) || isempty(q) || size(q,1) ~= size(q,2) || ~all(isfinite(q(:)))
                error('LINE:input:Model', 'generator must be a finite nonempty square matrix');
            end
            n = size(q, 1);
            tol = 1e-12 * max(realmin, max(abs(q(:))));
            off = q; off(1:n+1:end) = 0;
            if any(off(:) < -tol) || any(diag(q) > tol) || any(abs(sum(q, 2)) > tol)
                error('LINE:input:Model', 'generator must have nonnegative off-diagonals and zero row sums');
            end
            off = max(off, 0);
            if isempty(events)
                labels = {}; blocks = {};
            else
                if ~(isstruct(events) || iscell(events) || isa(events, 'containers.Map'))
                    error('LINE:input:Model', 'events must map action names to rate matrices');
                end
                [labels, blocks] = lal_named_list(events, 'events must map action names to rate matrices');
            end
            labelled = zeros(n);
            for k = 1:numel(labels)
                lal_identifier(labels{k}, 'action name');
                if strcmp(labels{k}, '_internal')
                    error('LINE:input:Model', 'action name _internal is reserved');
                end
                b = full(double(blocks{k}));
                if ~isequal(size(b), size(q)) || ~all(isfinite(b(:))) || any(b(:) < 0)
                    error('LINE:input:Model', 'event %s must be a finite nonnegative matrix of generator order', labels{k});
                end
                blocks{k} = b;
                labelled = labelled + b;
            end
            labelled(1:n+1:end) = 0;
            remainder = off - labelled;
            if any(remainder(:) < -tol)
                error('LINE:input:Model', 'event filters exceed the generator; filters may overlap');
            end
            remainder = max(remainder, 0);
            states = arrayfun(@(i) sprintf('state_%d', i), 0:n-1, 'UniformOutput', false);
            initialDistribution = [];
            if isnumeric(initialArg) && isscalar(initialArg) && initialArg == round(initialArg)
                if initialArg < 1 || initialArg > n
                    error('LINE:input:Model', 'initial must be a valid state index');
                end
                initialIndex = double(initialArg);
            else
                initialDistribution = reshape(double(initialArg), 1, []);
                if numel(initialDistribution) ~= n || ~all(isfinite(initialDistribution)) || ...
                        any(initialDistribution < 0) || abs(sum(initialDistribution) - 1) > 1e-12
                    error('LINE:input:Model', 'initial must be a valid probability vector');
                end
                initialIndex = find(initialDistribution > 0, 1);
            end
            agent = Agent(name, 'states', states, 'initial', states{initialIndex});
            if ~isempty(initialDistribution)
                agent.initialDistribution_ = initialDistribution;
            end
            if any(remainder(:))
                labels{end+1} = '_internal'; blocks{end+1} = remainder;
            end
            for k = 1:numel(labels)
                b = blocks{k};
                if ~any(b(:))
                    agent.appendRaw_(lal_transition(states{1}, labels{k}, 'active', 0.0, states{1}));
                end
                [jj, ii] = find(b.');
                for m = 1:numel(ii)
                    agent.active(states{ii(m)}, labels{k}, 'rate', b(ii(m), jj(m)), 'target', states{jj(m)});
                end
            end
        end
    end
end
