function solver_mam_ispn_refuse(sn, entryname)
% SOLVER_MAM_ISPN_REFUSE(SN, ENTRYNAME)
%
% Refuses the SolverMAM entry point ENTRYNAME on a stochastic Petri net model
% (one holding a Place node) with LINE:unsupported:Place. The ispn method
% (solver_mam_ispn) returns steady-state averages only, so no state
% probability, response time distribution, transient or MAM result entry point
% can answer on a Place model. The JAR (SolverMAM.refusePlace), Python
% (_refuse_place) and C++ (ispn_refuse_entry) raise the same id and wording.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if any(sn.nodetype == NodeType.Place)
    line_error('LINE:unsupported:Place', mfilename, ...
        'SolverMAM: %s has no stochastic Petri net analysis; the ispn method reports steady-state averages only', ...
        entryname);
end
end
