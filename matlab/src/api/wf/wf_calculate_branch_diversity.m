function metrics = wf_calculate_branch_diversity(pattern)
% METRICS = WF_CALCULATE_BRANCH_DIVERSITY(PATTERN)
%
% Diversity of the branch probabilities of PATTERN (a struct from
% WF_DETECT_BRANCHES): entropy (Shannon, natural log), normalizedEntropy
% (entropy/log(n), 0 for a single branch), gini (inequality coefficient,
% divided by (n-1)*sum(p) when n > 1) and balance (inverse of the largest
% probability).
%
% Twins: python line_solver.api.wf.calculate_branch_diversity, JAR
% jline.api.wf.Wf_branch_detector.calculateBranchDiversity, C++
% line/api/wf/wf_branch_detector.h.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

probs = pattern.probabilities(:)';
n = numel(probs);
pos = probs(probs > 0);
entropy = -sum(pos .* log(pos));
metrics = struct();
metrics.entropy = entropy;
if n > 1
    metrics.normalizedEntropy = entropy / log(n);
else
    metrics.normalizedEntropy = 0.0;
end
sp = sort(probs);
gini = 0.0;
for i = 1:n
    gini = gini + (2*i - n - 1) * sp(i);
end
if n > 1 && sum(probs) > 0
    gini = gini / ((n - 1) * sum(probs));
end
metrics.gini = abs(gini);
if isempty(probs)
    maxProb = 1.0;
else
    maxProb = max(probs);
end
if maxProb > 0
    metrics.balance = 1.0 / maxProb;
else
    metrics.balance = 0.0;
end
end
