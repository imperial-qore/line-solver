function rec = ctmc_region_arrival(node, class, parked, released, prob)
% REC = CTMC_REGION_ARRIVAL(NODE, CLASS, PARKED, RELEASED, PROB)
%
% An arrival record of an arc that the LAL embedding reads (options.lal_collect
% in solver_ctmc). MATLAB twin of RegionArrival in the Python CTMC handler.
%
% The finite capacity region generator (solver_ctmc_fcr_waitq) settles each
% sync action into one of several outcomes, and LAL labels each arc with the
% events that actually happened on it: the action's passive arrival is
% admitted into the region (the sync's own passive Event), or the job is
% PARKED in the region's waiting queue (WAITQ) or destroyed (DROP) and arrives
% nowhere; and a transition that frees capacity RELEASED the head-of-line jobs
% it let in, each an arrival at its destination. A BMAP batch arc uses the same
% records: a batch member that its destination refuses is parked (lost,
% arriving nowhere). The fields mirror a sync Event's passive part (node,
% event, class, prob), so EmbeddedNetwork reads the key the same way.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 3, parked = false; end
if nargin < 4, released = false; end
if nargin < 5, prob = NaN; end
rec = struct('node', node, 'event', EventType.ARV, 'class', class, 'prob', prob, ...
    'parked', logical(parked), 'released', logical(released));
end
