function [t, blocks, ev] = ssa_sample_path(self, options, numEvents)
% [T, BLOCKS, EV] = SSA_SAMPLE_PATH(SELF, OPTIONS, NUMEVENTS)
%
% The serial SSA sample path behind sample, sampleAggr, sampleSys and
% sampleSysAggr: the sample* contract shared with SolverLDES and with the JAR
% and Python SolverSSA (see _kb/07-cross-language-parity.md).
%
% ROWS: EXACTLY numEvents rows (fewer only when a wall-clock budget stopped the
% run). solver_ssa returns samples-1 rows, so the run is asked for numEvents+2
% samples, which gives numEvents+1 rows, and cut to numEvents. The draws are
% sequential, so the kept rows are those of a run of that length; the extra row
% is the successor state the last step's PHASE and DROP fill reads.
%
% T is numEvents x 1, BLOCKS{isf} the raw state rows of stateful node isf (row
% k is the state occupied until T(k), so the step at T(k) goes from row k to row
% k+1), and EV the run's events: per step the active then passive events of the
% synchronization that fired, then its PREEMPT and START tags, each stamped
% with the step epoch. Every event carries job = NaN (SSA tracks no job ids).
% A PHASE event carries the 1-based phase whose occupancy of its class rose
% over the step (NaN when no single phase did). A passive ARV at a station
% whose drop rule for the class is DROP, that leaves the station's count of the
% class unchanged and is not a self-loop of the step's active node, was a LOSS
% and is reported as DROP. A step with no successor row is left unrefined.

options.samples = numEvents + 2;
options.method = 'serial'; % nrm does not support tran*
options.force = true;
if ~isfield(options.config, 'warmupfrac') || isempty(options.config.warmupfrac)
    options.config.warmupfrac = 0; % a sample path keeps its initial transient (ssa_warmupfrac)
end
[tranSystemState, tranSync, startTag, preemptTag] = self.trajectory(options);
sn = self.getStruct;
tfull = tranSystemState{1};
full = tranSystemState(2:end);
n = min(numEvents, numel(tfull));
t = tfull(1:n);
blocks = cell(1, numel(full));
for isf = 1:numel(full)
    blocks{isf} = full{isf}(1:min(n, size(full{isf},1)), :);
end
nfull = size(full{1}, 1);

ev = {};
for e = 1:min(n, numel(tranSync))
    first = numel(ev) + 1;
    sync = sn.sync{tranSync(e)};
    for a = 1:length(sync.active)
        ev{end+1} = sync.active{a}; %#ok<AGROW>
        ev{end}.t = t(e);
    end
    for p = 1:length(sync.passive)
        ev{end+1} = sync.passive{p}; %#ok<AGROW>
        ev{end}.t = t(e);
    end
    % PREEMPT before START at the same instant: the victim leaves the server
    % before the job that displaced it takes it.
    if e <= numel(preemptTag) && ~isempty(preemptTag{e})
        for j = 1:size(preemptTag{e},1)
            ev{end+1} = Event(EventType.PREEMPT, sn.statefulToNode(preemptTag{e}(j,1)), preemptTag{e}(j,2)); %#ok<AGROW>
            ev{end}.t = t(e);
        end
    end
    if e <= numel(startTag) && ~isempty(startTag{e})
        for j = 1:size(startTag{e},1)
            ev{end+1} = Event(EventType.START, sn.statefulToNode(startTag{e}(j,1)), startTag{e}(j,2)); %#ok<AGROW>
            ev{end}.t = t(e);
        end
    end
    for q = first:numel(ev)
        ev{q}.job = NaN;
    end
    if e + 1 <= nfull
        ev(first:end) = refineStep(sn, ev(first:end), full, e);
    end
end
end

function evs = refineStep(sn, evs, full, k)
% the phase a PHASE event enters and the ARV that were losses, from rows k, k+1
activeNode = -1;
for i = 1:numel(evs)
    if ~any(evs{i}.event == [EventType.ARV, EventType.START, EventType.PREEMPT])
        activeNode = evs{i}.node;
        break
    end
end
for i = 1:numel(evs)
    e = evs{i};
    % only a PHASE or an ARV is refined; a LOCAL event names no node
    if e.event ~= EventType.PHASE && e.event ~= EventType.ARV
        continue
    end
    ind = e.node;
    if ~sn.isstation(ind) || ~sn.isstateful(ind)
        continue
    end
    r = e.class;
    pair = full{sn.nodeToStateful(ind)}(k:k+1, :);
    [~, nir, ~, kir] = State.toMarginal(sn, ind, pair);
    if e.event == EventType.PHASE
        rose = [];
        for h = 1:size(kir,3) % kir is states x classes x phases
            if kir(2,r,h) > kir(1,r,h)
                rose(end+1) = h; %#ok<AGROW>
            end
        end
        if isscalar(rose)
            e.phase = rose;
        else
            e.phase = NaN;
        end
        evs{i} = e;
    elseif ind ~= activeNode && sn.droprule(sn.nodeToStation(ind), r) == DropStrategy.DROP ...
            && nir(2,r) == nir(1,r)
        d = Event(EventType.DROP, ind, r);
        d.t = e.t;
        d.job = e.job;
        evs{i} = d;
    end
end
end
