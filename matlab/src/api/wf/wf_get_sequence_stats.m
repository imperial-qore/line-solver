function stats = wf_get_sequence_stats(sequences)
% STATS = WF_GET_SEQUENCE_STATS(SEQUENCES)
%
% Statistics of the detected sequences (a cell array of node vectors): fields
% numSequences, totalNodes, avgLength, maxLength and minLength.
%
% Twins: python line_solver.api.wf.get_sequence_stats, JAR
% jline.api.wf.Wf_sequence_detector.getSequenceStats, C++
% line/api/wf/wf_sequence_detector.h.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

lens = cellfun(@numel, sequences(:)');
stats = struct();
stats.numSequences = numel(sequences);
stats.totalNodes = sum(lens);
if isempty(lens)
    stats.avgLength = 0.0;
    stats.maxLength = 0;
    stats.minLength = 0;
else
    stats.avgLength = mean(lens);
    stats.maxLength = max(lens);
    stats.minLength = min(lens);
end
end
