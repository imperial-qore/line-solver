function [bRate, bNext, bTagS, bTagP, bDep, bStartA, bPreA, bStartP, bPreP, eventCache] = ssa_bas_enabled(sn, syncAct, cur_state, ...
    isf_a, isf_p, node_a, class_a, node_p, event_p, class_p, codes, rows_a, ra, outprob_a, start_a, preempt_a, ...
    isSimulation, eventCache, aectx, R)
% [BRATE,BNEXT,BTAGS,BTAGP,BDEP,BSTARTA,BPREA,BSTARTP,BPREP,EVENTCACHE] = SSA_BAS_ENABLED(...)
% The enabled transitions of a DEP of CLASS_A at the true-BAS blocking station
% NODE_A toward an arrival of CLASS_P at NODE_P (BUG-110), on raw (unhashed)
% simulation states, as in the CTMC generator and the JAR's
% Solver_ssa_findenabled.basEnabled. The held-job block (one counter per target
% code, State.basCodes) trails the station row and the state machine carries it
% through the DEP, so ROWS_A/RA are the outcomes of the DEP fired on the current
% row. Per departure arc:
%
%   transfer  a job held for exactly this target enters it at the immediate
%             rate 1e7, with no routing probability (drawn when it blocked),
%             one held job fewer for the target;
%   fresh     a job still in service completes at the DEP rate times
%             free/in-service of its class (held jobs are not being served),
%             block unchanged; absent while a single server holds a job.
%
% When the destination refuses a fresh completion, the become-blocked move
% holds one more job for this target (State.basBlockArc) at the completion
% rate times the probability of routing here. That move is not a departure,
% so it adds no DEP/ARV rate and carries no tag.
%
% Returns the rates BRATE, successor state cells BNEXT, tags BTAGS/BTAGP, and
% the increments of the DEP/ARV rate (BDEP, the same for the departing and the
% arriving side) and of the START/PREEMPT rates of the two nodes.
%
% Shared by the inline enumeration in SOLVER_SSA and by SOLVER_SSA_FINDENABLED,
% so the two enumerations cannot drift apart on the BAS arcs. AECTX may be [].
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

BAS_TRANSFER_RATE = 1e7;
bRate = zeros(0,1); bNext = {}; bTagS = {}; bTagP = {};
bDep = 0;
bStartA = zeros(1,R); bPreA = zeros(1,R); bStartP = zeros(1,R); bPreP = zeros(1,R);
if isempty(rows_a) || isempty(ra)
    return
end
cur = cur_state{isf_a};
cols = State.basBlockCols(sn, node_a, numel(cur));
h = cur(cols);
ist = sn.nodeToStation(node_a);
single = State.basSingleServer(sn, ist);
% departure arcs: {factor, held block after, transfer}
arcs = {};
if ~any(h > 0)
    arcs{end+1} = {1, h, false};
else
    if sn.isstation(node_p)
        jst_p = sn.nodeToStation(node_p);
        code = 1 + (class_a-1) + R*((class_p-1) + R*(jst_p-1));
        k = find(codes == code, 1);
        if ~isempty(k) && h(k) > 0
            h2 = h; h2(k) = h2(k) - 1;
            arcs{end+1} = {1, h2, true};
        end
    end
    if ~single
        [nr, free] = State.basFree(sn, node_a, codes, cur, h, class_a);
        if nr > 0 && free > 0
            arcs{end+1} = {free/nr, h, false};
        end
    end
end
isSdr = sn.isstatedep(node_a,3) && isa(syncAct.passive{1}.prob,'function_handle');
for a = 1:numel(arcs)
    f = arcs{a}{1}; hh = arcs{a}{2}; xfer = arcs{a}{3};
    for k = 1:size(rows_a,1)
        if all(rows_a(k,:) == -1)
            continue
        end
        if xfer
            rate = BAS_TRANSFER_RATE;
        elseif k <= numel(ra)
            rate = ra(k) * f;
        else
            rate = 0;
        end
        if isnan(rate) || rate <= 0
            continue
        end
        rowA = rows_a(k,:);
        rowA(State.basBlockCols(sn, node_a, numel(rowA))) = hh;
        nextA = cur_state;
        nextA{isf_a} = rowA;
        [rowsP, ~, outprobP, eventCache, startP, preemptP] = State.afterEvent(sn, node_p, cur_state{isf_p}, event_p, class_p, isSimulation, eventCache, aectx);
        if isempty(rowsP)
            if xfer
                continue % the target is still full: the held job waits
            end
            [~, blkRow] = State.basBlockArc(sn, node_a, codes, cur, class_a, node_p, class_p);
            if isempty(blkRow)
                continue
            end
            if isSdr
                ps = syncAct.passive{1}.prob(cur_state, nextA);
            else
                ps = syncAct.passive{1}.prob;
            end
            if rate * ps <= 0
                continue
            end
            nb = cur_state;
            nb{isf_a} = blkRow;
            bRate(end+1,1) = rate * ps; %#ok<AGROW>
            bNext{end+1} = nb; %#ok<AGROW>
            bTagS{end+1} = zeros(0,2); %#ok<AGROW>
            bTagP{end+1} = zeros(0,2); %#ok<AGROW>
            continue
        end
        next = nextA;
        next{isf_p} = rowsP(1,:);
        if xfer
            ps = 1;
        elseif isSdr
            ps = syncAct.passive{1}.prob(cur_state, next);
        else
            ps = syncAct.passive{1}.prob;
        end
        eff = rate * ps;
        if eff <= 0
            continue
        end
        pa = 1;
        if ~isempty(outprob_a)
            pa = outprob_a(min(k, numel(outprob_a)));
        end
        pp = 1;
        if ~isempty(outprobP)
            pp = outprobP(1);
        end
        bDep = bDep + pa * pp * eff;
        tagS = zeros(0,2); tagP = zeros(0,2);
        if ~isempty(start_a) && k <= size(start_a,1)
            bStartA = bStartA + eff * start_a(k,:);
            bPreA = bPreA + eff * preempt_a(k,:);
            tagS = [tagS; sub_tagrows(isf_a, start_a(k,:))]; %#ok<AGROW>
            tagP = [tagP; sub_tagrows(isf_a, preempt_a(k,:))]; %#ok<AGROW>
        end
        if ~isempty(startP)
            bStartP = bStartP + eff * startP(1,:);
            bPreP = bPreP + eff * preemptP(1,:);
            tagS = [tagS; sub_tagrows(isf_p, startP(1,:))]; %#ok<AGROW>
            tagP = [tagP; sub_tagrows(isf_p, preemptP(1,:))]; %#ok<AGROW>
        end
        bRate(end+1,1) = eff; %#ok<AGROW>
        bNext{end+1} = next; %#ok<AGROW>
        bTagS{end+1} = tagS; %#ok<AGROW>
        bTagP{end+1} = tagP; %#ok<AGROW>
    end
end
end

function rows = sub_tagrows(isf, tagrow)
% ROWS=SUB_TAGROWS(ISF,TAGROW) one [statefulIndex class] row per tagged job.
rows = zeros(0,2);
for r = find(tagrow(:)' > 0)
    for c = 1:tagrow(r)
        rows(end+1,:) = [isf, r]; %#ok<AGROW>
    end
end
end
