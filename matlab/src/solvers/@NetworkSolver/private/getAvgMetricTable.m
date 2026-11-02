function MT = getAvgMetricTable(self, metric, H, keepDisabled)
% MT = GETAVGMETRICTABLE(SELF, METRIC, H, KEEPDISABLED)
% One metric's Station/JobClass table, cut from getAvgTable so its rows are the
% full table's rows. METRIC is 1 QLen, 2 Util, 3 RespT, 4 Tput. H, when not
% empty, replaces that metric's handles; the other metrics keep the defaults.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
outPos = [2, 3, 4, 7]; % QT, UT, RT, TT in getAvgTable's output order
outs = cell(1, outPos(metric));
if isempty(H)
    [outs{:}] = getAvgTable(self, logical(keepDisabled));
else
    handles = cell(1, 6);
    [handles{:}] = getAvgHandles(self); % Q,U,R,T,A,W
    handles{metric} = H;
    [outs{:}] = getAvgTable(self, handles{:}, logical(keepDisabled));
end
MT = outs{end};
end
