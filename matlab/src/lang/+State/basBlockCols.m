function cols = basBlockCols(sn, ind, rowlen)
% COLS = BASBLOCKCOLS(SN, IND, ROWLEN)
%
% Column indices, in a local state row of length ROWLEN of node IND, of the
% true-BAS held-job block: one counter per target code of State.basCodes, in
% the same order, at least one column. The block owns the shared node-block
% column group sn.nvars(IND,2*R+1), so it trails the modulation and routing
% variables and precedes only the synchronous-call (REPLY) counters.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

R = sn.nclasses;
nc = sn.nvars(ind, 2*R+1);
after = 0;
if size(sn.nvars,2) > 2*R+1
    after = sum(sn.nvars(ind, (2*R+2):end));
end
last = rowlen - after;
cols = (last-nc+1):last;
end
