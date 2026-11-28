function h = ctmcHeldServers(sn, ind, space_var)
% H = CTMCHELDSERVERS(SN, IND, SPACE_VAR)
%
% Servers held at node IND by synchronous calls awaiting their REPLY, one
% entry per row of SPACE_VAR. Under server parallelism (sn.ctmcstate{ind}
% .parallel) a pending call of class r holds the n_r servers its job seized,
% not one, so the per-class counts of State.replyBlocked are weighted by the
% degrees. Without parallelism it is the plain count.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
b = State.replyBlocked(sn, ind, space_var);
par = ones(1, sn.nclasses);
if isfield(sn,'ctmcstate') && numel(sn.ctmcstate) >= ind && isstruct(sn.ctmcstate{ind}) ...
        && isfield(sn.ctmcstate{ind},'parallel') && ~isempty(sn.ctmcstate{ind}.parallel)
    p = sn.ctmcstate{ind}.parallel.par;
    par(1:numel(p)) = p;
end
h = b * par(:);
end
