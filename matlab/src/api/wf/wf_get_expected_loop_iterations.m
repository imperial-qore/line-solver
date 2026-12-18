function n = wf_get_expected_loop_iterations(loopProbability)
% N = WF_GET_EXPECTED_LOOP_ITERATIONS(LOOPPROBABILITY)
%
% Expected number of loop iterations 1/(1-p) of a geometric loop with repeat
% probability p; Inf when p >= 1.
%
% Twins: python line_solver.api.wf.get_expected_loop_iterations, JAR
% jline.api.wf.Wf_loop_detector.getExpectedLoopIterations, C++
% line/api/wf/wf_loop_detector.h.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if loopProbability >= 1.0
    n = Inf;
else
    n = 1.0 / (1.0 - loopProbability);
end
end
