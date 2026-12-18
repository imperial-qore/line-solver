function ph = matchingPhases(sn, ist, r, initialOnly)
% PH = MATCHINGPHASES(SN, IST, R, INITIALONLY)
%
% Patience phases a waiting class-R job can be in at Matching station IST:
% 1 when the class has no patience; otherwise 1..K for a K-phase Markovian
% patience, restricted to the phases with positive initial probability when
% INITIALONLY is true.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

ph = 1;
if ~isfield(sn, 'impatienceClass') || sn.impatienceClass(ist, r) ~= ImpatienceType.RENEGING
    return
end
proc = sn.impatienceProc{ist, r};
if isempty(proc)
    line_error(mfilename, 'A Matching node supports only Markovian (phase-type) patience distributions.');
end
K = size(proc{1}, 1);
if initialOnly
    alpha = map_pie(proc);
    ph = find(alpha > 0);
else
    ph = 1:K;
end
ph = ph(:)';
end
