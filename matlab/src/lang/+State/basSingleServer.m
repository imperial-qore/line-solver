function tf = basSingleServer(sn, ist)
% TF = BASSINGLESERVER(SN, IST)
%
% True when the true-BAS station IST holds at most one completed job in total:
% a non-INF station with a single server. A holding single server is blocked
% and completes nothing until the held job transfers.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

tf = sn.sched(ist) ~= SchedStrategy.INF && sn.nservers(ist) <= 1;
end
