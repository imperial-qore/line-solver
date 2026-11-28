function [tranSysState, tranSync, startTag, preemptTag] = trajectory(self, options)
% [TRANSYSSTATE, TRANSYNC, STARTTAG, PREEMPTTAG] = TRAJECTORY(OPTIONS)
%
% Serial SSA trajectory under OPTIONS, simulated once and reused.
%
% runAnalyzer reseeds from options.seed on every call, so two calls with the
% same options on the same model return the same path. getProb, getProbAggr,
% getProbSys, getProbSysAggr, sampleSys and sampleSysAggr each used to pay for
% that path afresh; they now read it from here, and a later call reruns the
% simulation only when the key differs. The key is the options that reach the
% engine, with the warmup fraction resolved as solver_ssa_analyzer resolves it
% (so an unset fraction and an explicit 0 on a closed model are one key),
% together with the model's structVersion and its node states. Options that
% cannot change the path (verbose, force) are left out. A run stopped by the
% wall-clock budget is not cached, since its length depends on the clock.
%
% startTag/preemptTag are the run's per-step START/PREEMPT tags, cached with
% the path so that they cannot come from a later getAvg run.

lal_ssa_refuse_path(self);
key = trajectoryKey(self, options);
if ~isempty(self.trajCache) && isequaln(self.trajCache.key, key)
    tranSysState = self.trajCache.tranSysState;
    tranSync = self.trajCache.tranSync;
    startTag = self.trajCache.startTag;
    preemptTag = self.trajCache.preemptTag;
    return
end
[~, tranSysState, tranSync] = self.runAnalyzer(options);
startTag = {};
preemptTag = {};
if isfield(self.result,'startTag')
    startTag = self.result.startTag;
    preemptTag = self.result.preemptTag;
end
timedOut = isfield(self.result,'Avg') && isfield(self.result.Avg,'timedOut') && self.result.Avg.timedOut;
if timedOut
    self.trajCache = [];
else
    % keyed after the run: a Cache node's results refresh the chains and bump structVersion
    self.trajCache = struct('key', trajectoryKey(self, options), 'tranSysState', {tranSysState}, ...
        'tranSync', tranSync, 'startTag', {startTag}, 'preemptTag', {preemptTag});
end
end

function key = trajectoryKey(self, options)
sn = self.getStruct; % syncs the node states into sn.state
options.config.warmupfrac = ssa_warmupfrac(sn, options);
options = rmfield(options, intersect(fieldnames(options), {'verbose','force'}));
key = struct('options', options, 'structVersion', self.model.structVersion, 'state', {sn.state});
end
