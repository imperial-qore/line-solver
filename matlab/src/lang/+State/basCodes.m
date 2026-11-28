function codes = basCodes(sn, ind)
% CODES = BASCODES(SN, IND)
%
% Sorted target codes of the true-BAS held-job block of node IND (row vector,
% empty when IND is not a true-BAS blocking station). One code per (held class
% r, destination station jst, arriving class s) such that the routing sends
% class r at IND to class s at jst with positive probability and a refusal of
% class s at jst blocks IND (BAS declared on IND or on jst, jst a finite
% capacity station directly downstream of IND, as in declaresBlockedMarker of
% refreshLocalVars). The code is
%
%   code = 1 + (r-1) + R*((s-1) + R*(jst-1))
%
% the same value as bas_code in the native Python (0-based r, s, jst there).
% A destination whose capacity is at least the total closed population can
% never refuse, so no job is ever held for it and it has no code.
%
% The block of held-job counters (one per code, State.basBlockCols) replaced
% the single {0,1} blocked marker (BUG-110): with one marker a multi-server
% station feeding a full BAS destination could hold only one completed job,
% and the CTMC split into closed communicating classes.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

codes = zeros(1,0);
if ~isfield(sn,'isbasblocking') || isempty(sn.isbasblocking) || numel(sn.isbasblocking) < ind ...
        || sn.isbasblocking(ind) ~= 1
    return
end
R = sn.nclasses;
ist = sn.nodeToStation(ind);
isf = sn.nodeToStateful(ind);
if isnan(ist) || ist < 1 || isnan(isf) || isf < 1
    return
end
njobs = sn.njobs(:)';
if all(isfinite(njobs))
    total = sum(njobs);
else
    total = Inf;
end
dests = sub_downstream_stations(sn, ind);
for d = dests
    jst = sn.nodeToStation(d);
    jsf = sn.nodeToStateful(d);
    if isnan(jst) || jst < 1 || isnan(jsf) || jsf < 1 || sn.nodetype(d) == NodeType.Source
        continue
    end
    dcap = sn.cap(jst);
    if isempty(dcap) || ~isfinite(dcap) || dcap <= 0
        continue % the destination must be able to fill
    end
    if isfinite(total) && dcap >= total
        continue % can never refuse
    end
    for s = 1:R
        hereBAS = size(sn.droprule,2) >= s && sn.droprule(ist,s) == DropStrategy.BAS;
        thereBAS = size(sn.droprule,2) >= s && sn.droprule(jst,s) == DropStrategy.BAS;
        if ~(hereBAS || thereBAS)
            continue
        end
        for r = 1:R
            i = (isf-1)*R + r;
            j = (jsf-1)*R + s;
            if i <= size(sn.rt,1) && j <= size(sn.rt,2) && sn.rt(i,j) > 0
                codes(end+1) = 1 + (r-1) + R*((s-1) + R*(jst-1)); %#ok<AGROW>
            end
        end
    end
end
codes = unique(codes);
codes = codes(:)';
end

function out = sub_downstream_stations(sn, ind)
% Stations directly downstream of IND, walking through stateless nodes and
% stopping at the first station on each path (refreshLocalVars
% downstreamStations, read off the struct).
out = [];
conn = sn.connmatrix;
if isempty(conn)
    return
end
n = sn.nnodes;
seen = false(1,n);
queue = ind;
seen(ind) = true;
while ~isempty(queue)
    cur = queue(1); queue(1) = [];
    for j = 1:min(n, size(conn,2))
        if conn(cur,j) ~= 1 || seen(j)
            continue
        end
        seen(j) = true;
        if sn.isstation(j)
            out(end+1) = j; %#ok<AGROW>
        else
            queue(end+1) = j; %#ok<AGROW>
        end
    end
end
end
