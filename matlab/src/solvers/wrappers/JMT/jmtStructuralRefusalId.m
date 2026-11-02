function errId = jmtStructuralRefusalId(sn, reason)
% ERRID = JMTSTRUCTURALREFUSALID(SN, REASON)
%
% The id for a SolverJMT structural refusal sentence: 'LINE:unsupported:Cache'
% when REASON is one of the cache refusals of jmtCachePromotion (the id the
% JSIM writer throws for them), else 'LINE:unsupported:Structure'. Mirrors the
% JAR's SolverJMT.jmtStructuralRefusalId.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

errId = 'LINE:unsupported:Structure';
if isempty(reason) || isempty(sn)
    return
end
for ind = find(sn.nodetype(:)' == NodeType.Cache)
    [~, why] = jmtCachePromotion(sn, ind);
    if ~isempty(why) && contains(reason, why)
        errId = 'LINE:unsupported:Cache';
        return
    end
end
end
