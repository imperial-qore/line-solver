function isf = ldesSampleStateful(res, node)
% ISF = LDESSAMPLESTATEFUL(RES, NODE)
%
% Position of NODE (a Node or a 1-based node index) among the stateful nodes of
% a SolverLDES sample path RES (runSamplePathJson). A node that holds no state
% has no sample path and is refused by name.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if isa(node, 'Node')
    ind = node.index;
    name = node.name;
else
    ind = node;
    name = sprintf('%d', node);
end
isf = find(res.statefulNodes == ind, 1);
if isempty(isf)
    line_error('LINE:input:Argument', mfilename, ...
        sprintf('SolverLDES: node ''%s'' is not stateful and has no sample path.', name));
end
end
