function ok = wf_validate_sequence(sequence, linkMatrix)
% OK = WF_VALIDATE_SEQUENCE(SEQUENCE, LINKMATRIX)
%
% True when SEQUENCE has at least two nodes and every consecutive pair of
% nodes is a link of LINKMATRIX.
%
% Twins: python line_solver.api.wf.validate_sequence, JAR
% jline.api.wf.Wf_sequence_detector.validateSequence, C++
% line/api/wf/wf_sequence_detector.h.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

ok = false;
if numel(sequence) < 2
    return;
end
if isempty(linkMatrix)
    return;
end
for i = 1:(numel(sequence)-1)
    if ~any(linkMatrix(:,1) == sequence(i) & linkMatrix(:,2) == sequence(i+1))
        return;
    end
end
ok = true;
end
