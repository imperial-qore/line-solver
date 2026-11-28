function lal_ssa_run(self, options)
% LAL_SSA_RUN(SELF, OPTIONS) SolverSSA analysis of a LAL Composition.
%
% Methods 'default'/'serial'/'ssa' run the serial Gillespie race and 'nrm'
% the next-reaction method (lal_ssa_simulate). The event budget is
% options.events when set, else options.samples; the warmup fraction is
% options.config.warmupfrac (empty = 0). Both tables carry the provenance
% struct in Properties.UserData (method, statistical, exact, seed, events,
% duration, absorbed, warmupfrac, truncated).
comp = self.model;
[ok, reason] = self.supportsModelMethod(options.method);
if ~ok
    line_error('LINE:unsupported:Method', mfilename, '%s', reason);
end
if ~lal_native_lang(options, SolverSSA.defaultOptions())
    line_error('LINE:unsupported:Language', mfilename, 'LAL SSA requires lang=''matlab''.');
end
defaults = SolverSSA.defaultOptions();
cfg = options.config; dcfg = defaults.config;
if isfield(cfg, 'warmupfrac'), cfg = rmfield(cfg, 'warmupfrac'); end
if isfield(dcfg, 'warmupfrac'), dcfg = rmfield(dcfg, 'warmupfrac'); end
if ~isequal(options.timespan, [0, Inf]) || ~isequaln(cfg, dcfg) || ~isempty(options.timestep) ...
        || isfinite(options.timeout) || isfinite(options.cutoff)
    line_error('LINE:unsupported:Option', mfilename, ['LAL SSA does not yet support finite timespan, config, timestep, ', ...
        'timeout or cutoff options.']);
end
warmupfrac = 0;
if isfield(options.config, 'warmupfrac') && ~isempty(options.config.warmupfrac)
    warmupfrac = options.config.warmupfrac;
end
if isfield(options, 'events') && ~isempty(options.events) && ~isnan(options.events)
    count = options.events;
else
    count = options.samples;
end
method = lal_ssa_method(options.method);
if strcmp(method, 'nrm'), engine = 'nrm'; else, engine = 'ssa'; end
sig = lal_ssa_signature(self, options);
res = lal_ssa_simulate(sig.model, 'events', count, 'seed', options.seed, ...
    'warmupfrac', warmupfrac, 'method', engine);
prov = struct('method', res.method, 'statistical', true, 'exact', false, 'seed', options.seed, ...
    'events', res.events, 'duration', res.duration, 'absorbed', res.absorbed, ...
    'warmupfrac', warmupfrac, 'truncated', sig.truncated);
res.stateTable.Properties.UserData = prov;
res.actionTable.Properties.UserData = prov;
self.result = struct('solver', self.getName(), 'lal', res);
self.result.lalSignature = lal_ssa_signature(self);
end
