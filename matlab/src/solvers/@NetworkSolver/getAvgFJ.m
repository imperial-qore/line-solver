function [FJQLen, FJRespT, FJTput, forks, joins] = getAvgFJ(self)
% [FJQLEN, FJRESPT, FJTPUT, FORKS, JOINS] = GETAVGFJ()
%
% Fork-join section metrics, one row per Fork/Join pair of the model (the
% nonzeros of sn.fj, ordered by fork node and then join node) and one column
% per job class:
%   FJRespT(p,r)  mean time from a class-r job's arrival at the Fork of pair p
%                 to its departure from the matching Join;
%   FJTput(p,r)   class-r throughput through the pair;
%   FJQLen(p,r)   mean number of class-r jobs inside the section.
% FORKS and JOINS are the node indices of each pair.
%
% Solvers that compute them: MVA, NC and FLD (from the MMT/HT fork-join fixed
% point, FJQLen = FJTput .* FJRespT exactly), JMT (the 'Fork Join Response Time'
% and 'Fork Join Number of Customers' measures, FJTput being the Join
% throughput) and LDES (measured per fork job on the sample path, FJQLen =
% FJTput .* FJRespT). Every other solver, and any model without a Fork/Join
% pair, returns empty matrices.
%
% See also NetworkSolver.getAvgFJTable
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

FJQLen = []; FJRespT = []; FJTput = []; forks = []; joins = [];
if ~self.hasResults
    self.getAvg();
end
if ~isstruct(self.result) || ~isfield(self.result, 'FJ') || isempty(self.result.FJ)
    return
end
FJ = self.result.FJ;
FJQLen = FJ.QLen;
FJRespT = FJ.RespT;
FJTput = FJ.Tput;
forks = FJ.forks;
joins = FJ.joins;
end
