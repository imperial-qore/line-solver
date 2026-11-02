function y = lqn_nlp_softmin(a, b, alpha)
% Y = LQN_NLP_SOFTMIN(A, B, ALPHA)
%
% Smooth stand-in for min(a,b) used by LQN_EXPORT_NLP as the multiserver rate:
% (a*e^-alpha*a + b*e^-alpha*b) over the same two exponentials, factored
% through the smaller argument so nothing overflows. Written to accept a
% complex argument, since the program differentiates its rate functions
% through it by complex step: the branch is taken on the REAL parts, and once
% alpha times the gap exceeds 700 the exponential has underflowed and the
% smaller argument is returned as is. Twin of the python exporter's softmin.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if real(a) <= real(b)
    lo = a; hi = b;
else
    lo = b; hi = a;
end
gap = hi - lo;
if real(gap) * alpha > 700.0
    y = lo;
    return
end
w = exp(-alpha * gap);
y = lo + gap * w / (1.0 + w);
end
