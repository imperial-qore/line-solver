function tf = mam_declares_reneging(sn)
% TF = MAM_DECLARES_RENEGING(SN)
%
% True when some station-class pair declares RENEGING impatience, with or
% without a patience law the MAP/M/s+G analyzer can read. The gates and the
% analyzer dispatch must ask THIS, not MAM_HAS_RENEGING_PATIENCE: a Det or
% Gamma patience carries no (D0,D1) pair in sn.patienceProc, and read off the
% presence test alone such a model would fall through to dec.source and be
% solved with the patience ignored. MAM_RENEGING_APPLICABLE then refuses it,
% naming the law. JAR Solver_mam_reneging.declaresReneging, Python
% qsys/retrial.py declares_reneging, C++ mam_declares_reneging.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

tf = isfield(sn, 'impatienceClass') && ~isempty(sn.impatienceClass) ...
    && any(sn.impatienceClass(:) == ImpatienceType.RENEGING);
end
