function tf = hasInterlock(self)
% TF = HASINTERLOCK() True when the interlock correction would act on this model
%
% Some server has interlocked sources: a client reaches it along two paths that
% share a parent entry (il_num_sources > 0 and common entries, the condition
% under which updatePopulations' computeInterlockProb returns a nonzero
% probability). The tables are the ones init() builds through initInterlock,
% which only reads self.lqn, so they can be built early here.
%
% Read by the 'srvn' alias: srvn.ph builds no call classes and so switches the
% correction off, which on an interlocked model reported the uncorrected answer
% (10-interlock 0.2236 against lqns's 0.25) under the default method. The alias
% takes srvn.cs there instead.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

tf = false;
cfg = self.options.config;
if ~isfield(cfg, 'interlocking') || ~cfg.interlocking
    return
end
if isempty(self.il_num_sources)
    initInterlock(self);
end
for s = 1:numel(self.il_num_sources)
    if self.il_num_sources(s) > 0 && ~isempty(self.il_common_entries{s})
        tf = true;
        return
    end
end
end
