function [AvgTable,TT] = getAvgTputTable(self,T,keepDisabled)
% [AVGTABLE,TT] = GETAVGTPUTTABLE(SELF,T,KEEPDISABLED)
% Return the table of average station throughputs: the Station, JobClass and
% Tput columns of getAvgTable, row for row, so it never disagrees with the full
% table. T is an optional handle cell; KEEPDISABLED keeps all-zero rows.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 2
    T = [];
end
if nargin < 3
    keepDisabled = false;
end
TT = getAvgMetricTable(self, 4, T, keepDisabled);
AvgTable = IndexedTable(TT);
end
