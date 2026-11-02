function [AvgTable,UT] = getAvgUtilTable(self,U,keepDisabled)
% [AVGTABLE,UT] = GETAVGUTILTABLE(SELF,U,KEEPDISABLED)
% Return the table of average station utilizations: the Station, JobClass and
% Util columns of getAvgTable, row for row, so it never disagrees with the full
% table. U is an optional handle cell; KEEPDISABLED keeps all-zero rows.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 2
    U = [];
end
if nargin < 3
    keepDisabled = false;
end
UT = getAvgMetricTable(self, 2, U, keepDisabled);
AvgTable = IndexedTable(UT);
end
