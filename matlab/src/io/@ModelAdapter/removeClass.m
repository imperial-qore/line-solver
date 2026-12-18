function newmodel = removeClass(model, jobclass)
% NEWMODEL = REMOVECLASS(MODEL, JOBCLASS)
%
% Non-mutating variant of Network.removeClass: return a copy of MODEL in
% which JOBCLASS has been removed, leaving MODEL itself untouched. Use this
% when the original model must stay solvable (e.g. ablation studies, or a
% per-chain decomposition that peels one class at a time).
%
% The removal logic lives in @MNetwork/removeClass.m and is delegated to
% here rather than duplicated, so that the two entry points cannot drift.
% The lookup on the copy is by class name (see @MNetwork/removeClass.m), so
% passing the JOBCLASS object of the original model is correct.
%
% When MODEL has its struct built, so does NEWMODEL (without initial state).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

newmodel = model.copy();
newmodel.removeClass(jobclass);
% Network.removeClass resets the struct of the copy. A model that came in
% with its struct built goes out with it rebuilt for the remaining classes,
% so a caller may refresh it incrementally (refreshProcesses reads
% sn.nodetype and the rest of the struct) rather than in full.
if model.hasStruct
    newmodel.getStruct(false);
end
end
