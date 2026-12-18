function name = wf_get_optimal_solver(source, options)
% NAME = WF_GET_OPTIMAL_SOLVER(SOURCE, OPTIONS)
%
% Name of the solver the workflow-aware selection recommends, without the rest
% of the analysis report.
%
% Twins: python get_optimal_solver, JAR WorkflowManager.getOptimalSolver.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if nargin < 2
    options = [];
end
name = wf_auto_integration(source, options).recommendedSolver;
end
