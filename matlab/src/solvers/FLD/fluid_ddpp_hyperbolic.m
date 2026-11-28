function [bool, reason, errid] = fluid_ddpp_hyperbolic(sn, options)
% [BOOL, REASON, ERRID] = FLUID_DDPP_HYPERBOLIC(SN, OPTIONS)
%
% @brief Does the fluid fixed point admit the refined (1/N) expansion?
%
% FLUID_DDPP_ADMITS decides the model class statically, but whether the fixed
% point is smooth and exponentially stable is a property of the numbers: a
% closed Delay -> FCFS repairman with N=3, think rate 1 and service rate 2 puts
% exactly one job at the single server, on the kink of min(1, c/X). The support
% gate (FLUID_METHOD_REFUSAL) asks this after the static predicate, so
% findSolver does not offer a run that would refuse. It runs SOLVER_FLUID_DDPP
% up to its hyperbolicity checks and no further. Call it only once
% FLUID_DDPP_ADMITS has accepted the model.
%
% @param sn NetworkStruct, as the run sees it
% @param options solver options
% @return bool true when the fixed point is hyperbolic
% @return reason the refusal, or ''
% @return errid LINE:numerical:FluidNonHyperbolic or LINE:numerical:NonConvergence, or ''

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

bool = true;
reason = '';
errid = '';
try
    solver_fluid_ddpp(sn, options, true);
catch err
    if any(strcmp(err.identifier, {'LINE:numerical:FluidNonHyperbolic', 'LINE:numerical:NonConvergence'}))
        bool = false;
        reason = err.message;
        errid = err.identifier;
    else
        rethrow(err);
    end
end
end
