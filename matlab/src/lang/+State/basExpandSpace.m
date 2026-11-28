function out = basExpandSpace(sn, ind, space)
% OUT = BASEXPANDSPACE(SN, IND, SPACE)
%
% Append the true-BAS held-job block to every row of SPACE (the local states
% of node IND without the block): each row is repeated once per held vector
% State.basHeldCombos admits for its in-service counts (BUG-110).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

R = sn.nclasses;
codes = State.basCodes(sn, ind);
nc = sn.nvars(ind, 2*R+1);
ist = sn.nodeToStation(ind);
single = State.basSingleServer(sn, ist);
snt = sn;
snt.nvars(ind, 2*R+1) = 0; % rows carry no block yet
if isempty(space)
    out = zeros(0, size(space,2) + nc);
    return
end
out = zeros(0, size(space,2) + nc);
for i = 1:size(space,1)
    row = space(i,:);
    [~, ~, sir] = State.toMarginal(snt, ind, row);
    H = State.basHeldCombos(sn, codes, sir, single);
    if size(H,2) < nc
        H = [H, zeros(size(H,1), nc - size(H,2))]; %#ok<AGROW>
    end
    out = [out; repmat(row, size(H,1), 1), H]; %#ok<AGROW>
end
end
