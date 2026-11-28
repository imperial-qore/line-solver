function status = lineTimeoutOutputFcn(~, ~, flag)
% STATUS = LINETIMEOUTOUTPUTFCN(T, Y, FLAG)
% ODE OutputFcn that halts the integration when the armed wall-clock budget
% (lineTimeoutArm) runs out. A halted integrator returns the trajectory up to
% the last accepted step, which is the interim solution, and the budget is
% marked tripped so the analyzer flags the averages (flagTimeout).
%
% ODE_SOLVE and ODE_SOLVE_STIFF chain it into the OutputFcn slot only while a
% budget is armed, so an unbudgeted solve integrates exactly as before.
%
% See also LINETIMEOUTEXCEEDED, FLUID_OUTPUTFCN_CHAIN.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

status = 0;
if isempty(flag) && lineTimeoutExceeded()
    status = 1;
end
end
