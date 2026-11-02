function [AvgTable,QT] = getAvgQLenTable(self,Q,keepDisabled)
% [AVGTABLE,QT] = GETAVGQLENTABLE(SELF,Q,KEEPDISABLED)
% Return the table of average station queue lengths: the Station, JobClass and
% QLen columns of getAvgTable, row for row, so it never disagrees with the full
% table. Q is an optional handle cell; KEEPDISABLED keeps all-zero rows.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 2
    Q = [];
end
if nargin < 3
    keepDisabled = false;
end
QT = getAvgMetricTable(self, 1, Q, keepDisabled);
AvgTable = IndexedTable(QT);
end
