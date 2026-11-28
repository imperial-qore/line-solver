function apevent = ldesSampleActivePassive(event, step, nrows)
% APEVENT = LDESSAMPLEACTIVEPASSIVE(EVENT, STEP, NROWS)
%
% The markActivePassive view of a SolverLDES sample path, as SolverSSA builds
% it in @SolverSSA/sample.m: one struct per row but the last, with the events
% of step ti filed under .active (DEP, PHASE), .passive (ARV, DROP), and the
% START and PREEMPT tags in their own .start/.preempt lists, so a tag never
% displaces the event that fired. DROP is filed as passive because it stands in
% for the arrival that was lost. Returned as a column cell, as in SolverSSA.
% STEP(e) is the row of EVENT{e}; SolverSSA finds it by matching the event time
% against T, which this does not need since the engine reports the step itself
% (two steps may share an epoch, e.g. around an immediate transition).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

apevent = cell(1, max(0, nrows - 1));
for ti = 1:length(apevent)
    apevent{ti} = struct('active', [], 'passive', [], 'start', {{}}, 'preempt', {{}});
end
for e = 1:length(event)
    ti = step(e);
    if ti < nrows
        switch event{e}.event
            case {EventType.ARV, EventType.DROP}
                apevent{ti}.passive = event{e};
            case EventType.START
                apevent{ti}.start{end+1} = event{e};
            case EventType.PREEMPT
                apevent{ti}.preempt{end+1} = event{e};
            otherwise
                apevent{ti}.active = event{e};
        end
    end
end
apevent = apevent';
end
