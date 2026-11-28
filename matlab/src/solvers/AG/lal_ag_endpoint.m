function [owner, action] = lal_ag_endpoint(key)
% [OWNER, ACTION] = LAL_AG_ENDPOINT(KEY) split an 'Agent.action' endpoint
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
k = find(key == '.', 1);
owner = key(1:k-1);
action = key(k+1:end);
end
