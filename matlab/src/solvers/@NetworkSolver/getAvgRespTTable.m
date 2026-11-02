function [AvgTable,RT] = getAvgRespTTable(self,R,keepDisabled)
% [AVGTABLE,RT] = GETAVGRESPTTABLE(SELF,R,KEEPDISABLED)
% Return the table of average station response times: the Station, JobClass
% and RespT columns of getAvgTable, row for row, so it never disagrees with the
% full table. R is an optional handle cell; KEEPDISABLED keeps all-zero rows.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 2
    R = [];
end
if nargin < 3
    keepDisabled = false;
end
RT = getAvgMetricTable(self, 3, R, keepDisabled);
AvgTable = IndexedTable(RT);
end
