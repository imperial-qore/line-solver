function [QNt, UNt, TNt] = getTranAvg(self, varargin)
% Ensemble means on a time grid, from independent serial SSA runs.
self.assertNetworkQuery('getTranAvg');
self.assertNotChainModel('getTranAvg');
options = self.options;
span = options.timespan;
if numel(span) ~= 2 || any(~isfinite(span)) || span(1) < 0 || span(2) <= span(1)
    line_error('LINE:input:Option', mfilename, 'SSA getTranAvg requires a finite timespan [t0 t1] with 0 <= t0 < t1.');
end
if any(strcmpi(options.method, {'mlmc','ssa.mlmc','tstep','ssa.tstep'}))
    line_error('LINE:unsupported:Method', mfilename, 'SSA getTranAvg requires an event-driven method.');
end
if strcmp(options.lang, 'java')
    LineBackend.serve(self, 'ssaTranAvg');
elseif ~LineBackend.serve(self, 'getTranAvg')
    sn = self.getStruct;
    if any(ismember(sn.nodetype, [NodeType.Fork, NodeType.Join])) || sn_has_fluid_places(sn)
        line_error('LINE:unsupported:Structure', mfilename, 'SSA getTranAvg requires a serial trajectory without fork-join or fluid places.');
    end
    step = options.timestep;
    t = linspace(span(1), span(2), 101)';
    if ~isempty(step) && isfinite(step) && step > 0
        t = (span(1):step:span(2))';
        t = [t(t < span(2)); span(2)];
    end
    replicas = 8;
    if isfield(options.config, 'nreplicas') && ~isempty(options.config.nreplicas)
        replicas = options.config.nreplicas;
    end
    validateattributes(replicas, {'numeric'}, {'scalar','integer','positive'});
    options.method = 'serial';
    verboseGuard = self.runAnalyzerChecks(options); %#ok<NASGU>
    timeoutGuard = lineTimeoutArm(options); %#ok<NASGU>
    options.config.warmupfrac = 0;
    if isfield(options, 'events') && ~isempty(options.events) && isfinite(options.events) && options.events > 0
        options.samples = options.events;
    end
    options.samples = options.samples + 1;
    options.config.phfit = 'ph';
    sn = sn_nonmarkov_toph(sn, options);
    if isfield(options.config, 'nonmkv') && strcmpi(options.config.nonmkv, 'none')
        ctmc_refuse_nonmarkov(sn);
    end
    sn = solver_ctmc_mapc(sn);
    clockStart = tic;
    q = zeros(numel(t), sn.nstations, sn.nclasses);
    u = q;
    x = q;
    for r = 1:replicas
        Solver.resetRandomGeneratorSeed(mod(options.seed + r - 1, 2^32));
        cache = EventCache.create(false, sn);
        [~, ~, ~, rates, path, ~, ~, ~, ~, ~, ~, ~, states] = ...
            solver_ssa(sn, sn.state, options, cache, true);
        [qr, ur, xr] = ssa_tran_observe(sn, t, path, states, rates);
        q = q + qr / replicas;
        u = u + ur / replicas;
        x = x + xr / replicas;
    end
    Q = cell(sn.nstations, sn.nclasses);
    U = Q;
    X = Q;
    for i = 1:sn.nstations
        for k = 1:sn.nclasses
            Q{i,k} = [q(:,i,k), t];
            U{i,k} = [u(:,i,k), t];
            X{i,k} = [x(:,i,k), t];
        end
    end
    self.setTranAvgResults(Q, U, {}, X, {}, {}, toc(clockStart));
end
[QNt, UNt, TNt] = getTranAvg@NetworkSolver(self, varargin{:});
end
