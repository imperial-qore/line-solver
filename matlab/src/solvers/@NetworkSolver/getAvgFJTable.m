function varargout = getAvgFJTable(self,varargin)
% FJTABLE = GETAVGFJTABLE()
%
% Table of the fork-join section metrics FJQLen, FJRespT and FJTput, one row
% per Fork/Join pair and job class crossing it.
%
% Reported as a separate table rather than as extra rows or columns of
% getAvgTable, so that the average table keeps its shape on fork-join models.
% Empty for a model without Fork/Join pairs and for a solver that does not
% compute these metrics.
%
% See also NetworkSolver.getAvgFJ
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
% The result recorder captures the returned table together with the solver
% that produced it, so cross-codebase parity is asserted against the values a
% solver RETURNED rather than the text it printed. Off unless a run asked for
% it (LineResultRecorder.enable), and then it costs one appdata lookup here.
% The wrapper exists so that recording happens on EVERY exit path, including
% the early returns inside the implementation below.
[scope, scopeGuard] = LineResultRecorder.enter(); %#ok<ASGLU>
[varargout{1:max(nargout,1)}] = getAvgFJTable_impl(self,varargin{:});
LineResultRecorder.capture(scope, self, 'fj', varargout{1});
end

function FJTable = getAvgFJTable_impl(self)
% GETAVGFJTABLE_IMPL Implementation of GETAVGFJTABLE; see the wrapper above.

[QF, RF, TF, forks, joins] = self.getAvgFJ();
sn = self.model.getStruct();

Fork = {};
Join = {};
JobClass = {};
FJQLen = [];
FJRespT = [];
FJTput = [];
for p = 1:numel(forks)
    for r = 1:size(QF,2)
        if QF(p,r) > 0 || RF(p,r) > 0 || TF(p,r) > 0
            Fork{end+1,1} = sn.nodenames{forks(p)}; %#ok<AGROW>
            Join{end+1,1} = sn.nodenames{joins(p)}; %#ok<AGROW>
            JobClass{end+1,1} = sn.classnames{r}; %#ok<AGROW>
            FJQLen(end+1,1) = QF(p,r); %#ok<AGROW>
            FJRespT(end+1,1) = RF(p,r); %#ok<AGROW>
            FJTput(end+1,1) = TF(p,r); %#ok<AGROW>
        end
    end
end

FJTable = Table(Fork, Join, JobClass, FJQLen, FJRespT, FJTput);
FJTable = IndexedTable(FJTable);
end
