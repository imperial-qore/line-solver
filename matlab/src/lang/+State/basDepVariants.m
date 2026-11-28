function [vnew, vrate, vxfer, vstart, vpreempt] = basDepVariants(sn, ind, codes, staterow, class_a, node_p, class_p)
% [VNEW, VRATE, VXFER, VSTART, VPREEMPT] = BASDEPVARIANTS(SN, IND, CODES, STATEROW, CLASS_A, NODE_P, CLASS_P)
%
% Hashed outcomes of a DEP of CLASS_A at the true-BAS blocking station IND,
% from local row STATEROW of sn.space, toward an arrival of CLASS_P at NODE_P
% (BUG-110). The trailing block counts, per target code (State.basCodes), the
% completed jobs the station holds for that target, so a DEP splits into
%
%   transfer (VXFER true)   a job held for exactly this target enters it: rate
%                           1e7 (effectively instant), no routing probability
%                           (it was drawn when the job blocked), and the
%                           outcome row has one held job fewer for the target;
%   fresh    (VXFER false)  a job still in service completes at the DEP rate
%                           times free/in-service of its class (held jobs are
%                           not being served); the block is unchanged. Absent
%                           when a single server is holding a job.
%
% A row holding jobs is fired as the same row with its block cleared, since
% the cleared row always exists while the held one minus a job may not; the
% block is then reattached to every outcome row. VNEW are local row indices
% (-1 when the outcome has no row), VRATE the rates, VSTART/VPREEMPT the
% START/PREEMPT tags of State.afterEventHashed replicated per outcome. All
% outputs are empty when the DEP has no outcome. Mirrors bas_dep_variants and
% bas_dep_arcs in the native Python.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

BAS_TRANSFER_RATE = 1e7;
vnew = zeros(0,1); vrate = zeros(0,1); vxfer = false(0,1);
vstart = []; vpreempt = [];
isf = sn.nodeToStateful(ind);
space = sn.space{isf};
cur = space(staterow,:);
cols = State.basBlockCols(sn, ind, size(space,2));
h = cur(cols);
rowev = staterow;
if any(h > 0)
    cl = cur; cl(cols) = 0;
    rowev = matchrow(space, cl);
    if rowev < 1
        return
    end
end
[newrows, rates, ~, start, preempt] = State.afterEventHashed(sn, ind, rowev, EventType.DEP, class_a);
newrows = newrows(:); rates = rates(:);
if isempty(newrows) || all(newrows < 0)
    return
end
% arcs: {factor, held block after, transfer}
arcs = {};
if ~any(h > 0)
    arcs{end+1} = {1, h, false};
else
    R = sn.nclasses;
    if node_p <= sn.nnodes && sn.isstation(node_p)
        jst_p = sn.nodeToStation(node_p);
        code = 1 + (class_a-1) + R*((class_p-1) + R*(jst_p-1));
        k = find(codes == code, 1);
        if ~isempty(k) && h(k) > 0
            h2 = h; h2(k) = h2(k) - 1;
            arcs{end+1} = {1, h2, true};
        end
    end
    if ~State.basSingleServer(sn, sn.nodeToStation(ind))
        [nr, free] = State.basFree(sn, ind, codes, cur, h, class_a);
        if nr > 0 && free > 0
            arcs{end+1} = {free/nr, h, false};
        end
    end
end
n = numel(newrows);
for a = 1:numel(arcs)
    f = arcs{a}{1}; hh = arcs{a}{2}; xfer = arcs{a}{3};
    remap = -ones(n,1);
    for k = 1:n
        if newrows(k) > 0
            v = space(newrows(k),:);
            v(cols) = hh;
            remap(k) = matchrow(space, v);
        end
    end
    vnew = [vnew; remap]; %#ok<AGROW>
    if xfer
        vrate = [vrate; BAS_TRANSFER_RATE * ones(n,1)]; %#ok<AGROW>
    else
        vrate = [vrate; rates * f]; %#ok<AGROW>
    end
    vxfer = [vxfer; repmat(xfer, n, 1)]; %#ok<AGROW>
    if ~isempty(start)
        vstart = [vstart; start(min(1:n, size(start,1)),:)]; %#ok<AGROW>
    end
    if ~isempty(preempt)
        vpreempt = [vpreempt; preempt(min(1:n, size(preempt,1)),:)]; %#ok<AGROW>
    end
end
end
