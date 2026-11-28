function space = rrSpace(sn, ind, space, initOnly)
% SPACE = RRSPACE(SN, IND, SPACE, INITONLY)
%
% Append the round-robin node block (State.rrInfo) to the rows of SPACE, which
% must hold the [buffer | server | modulation and routing vars] layout of an
% RR station. Each row is expanded into one row per way of splitting the
% server count of every (class, service phase) pair over the quantum phases,
% so the block is always consistent with the server counts it refines.
%
% With INITONLY true, a row gets a single block instead, with every job in
% service in the first quantum phase that the quantum can start in: this is
% the deterministic initial state of State.initDefault, and the remaining
% configurations are reached by the dynamics.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargin < 4
    initOnly = false;
end
rinfo = State.rrInfo(sn, ind);
if isempty(rinfo) || isempty(space)
    if ~isempty(rinfo)
        space = zeros(0, size(space,2) + rinfo.width);
    end
    return
end
R = sn.nclasses;
sumK = sum(rinfo.K);
nrv = sum(sn.nvars(ind,1:2*R));
w = size(space,2);
srvcols = (w - nrv - sumK) + (1:sumK);
Kshift = [0, cumsum(rinfo.K(1:end-1))];

out = [];
for row=1:size(space,1)
    blocks = zeros(1, 0);
    for r=1:R
        for k=1:rinfo.K(r)
            nrk = space(row, srvcols(Kshift(r)+k));
            Q = rinfo.Q(r);
            if initOnly
                q0 = find(rinfo.qa{r} > 0, 1);
                b = zeros(1, Q);
                b(q0) = nrk;
            else
                b = State.spaceClosedSingle(Q, nrk);
            end
            blocks = State.cartesian(blocks, b);
        end
    end
    out = [out; repmat(space(row,:), size(blocks,1), 1), blocks]; %#ok<AGROW>
end
space = out;
end
