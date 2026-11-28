function name = sn_polling_extension(sn)
% NAME = SN_POLLING_EXTENSION(SN)
% The first polling extension a POLLING station of SN carries, as its
% registry name ('PollingTable', 'PollingOrder' or 'PollingTimer'), or '' if
% every polling station is a plain cyclic one.
%
% The three settings come from Queue.setPollingTable, setPollingOrder and
% setPollingTimer and live in sn.nodeparam (refreshLocalVars writes them only
% when set). Engines that read pollingType alone (the SSA NRM, the JMT
% writer) ask this predicate to refuse instead of answering the cyclic system.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

name = '';
for ist = find(sn.sched(:)' == SchedStrategy.POLLING)
    ind = sn.stationToNode(ist);
    if ~iscell(sn.nodeparam) || numel(sn.nodeparam) < ind || ~iscell(sn.nodeparam{ind})
        continue
    end
    for r = 1:numel(sn.nodeparam{ind})
        np = sn.nodeparam{ind}{r};
        if ~isstruct(np)
            continue
        end
        if isfield(np,'pollingTable') && ~isempty(np.pollingTable)
            name = 'PollingTable';
            return
        end
        if isfield(np,'pollingOrder') && ~isempty(np.pollingOrder) && PollingOrder.toId(np.pollingOrder) ~= PollingOrder.CYCLIC
            name = 'PollingOrder';
            return
        end
        if isfield(np,'pollingTimerScope') && ~isempty(np.pollingTimerScope) && PollingTimer.toId(np.pollingTimerScope) ~= PollingTimer.NONE
            name = 'PollingTimer';
            return
        end
    end
end
end
