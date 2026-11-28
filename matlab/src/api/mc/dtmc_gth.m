function [p,flag] = dtmc_gth(P)
% [PROB,FLAG]=DTMC_GTH(P)
%
% Stationary distribution of a DTMC with transition matrix P by
% Grassmann-Taksar-Heyman elimination, i.e. CTMC_GTH(P - I): the stationary
% vectors of P and of the generator P - I coincide, and only the off-diagonal
% entries of P are read, so the self-loop probabilities never enter the
% computation. Periodic chains are fine: GTH solves the balance equations
% directly and never iterates P. See CTMC_GTH for accuracy, cost and FLAG.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if nargout < 2
    p = ctmc_gth(P);
else
    [p,flag] = ctmc_gth(P);
end
end
