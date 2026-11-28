function [factor, row] = basBlockArc(sn, ind, codes, curvec, class_a, node_p, class_p)
% [FACTOR, ROW] = BASBLOCKARC(SN, IND, CODES, CURVEC, CLASS_A, NODE_P, CLASS_P)
%
% Become-blocked arc of the true-BAS station IND for a completion of CLASS_A
% refused by CLASS_P at NODE_P, from the local row CURVEC: FACTOR =
% free/in-service of CLASS_A (held jobs do not count as being served) and ROW
% is CURVEC with one more held job for that target. ROW is empty when there is
% no such arc: the target has no code, no class-A job is free, or a single
% server is already holding a job. Mirrors bas_block_arc in the native Python.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

factor = 0;
row = [];
if node_p > sn.nnodes || ~sn.isstation(node_p)
    return
end
R = sn.nclasses;
jst_p = sn.nodeToStation(node_p);
code = 1 + (class_a-1) + R*((class_p-1) + R*(jst_p-1));
k = find(codes == code, 1);
if isempty(k)
    return
end
cols = State.basBlockCols(sn, ind, numel(curvec));
h = curvec(cols);
ist = sn.nodeToStation(ind);
if State.basSingleServer(sn, ist) && any(h > 0)
    return
end
[nr, free] = State.basFree(sn, ind, codes, curvec, h, class_a);
if nr <= 0 || free <= 0
    return
end
factor = free / nr;
row = curvec;
row(cols(k)) = row(cols(k)) + 1;
end
