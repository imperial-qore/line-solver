function g = lqn_nlp_mgrad(f, u)
% G = LQN_NLP_MGRAD(F, U)
%
% Gradient of a MULTIVARIATE smooth term F at the real vector U by complex
% step, one coordinate at a time: exact to machine precision for any analytic
% F, with no subtraction and so no step size to trade against cancellation.
% LQN_EXPORT_NLP uses it for the AND-fork closure LQN_NLP_FJ_MAX_EXP. G is a
% row vector the size of U.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

u = u(:).';
g = zeros(1, numel(u));
for j = 1:numel(u)
    z = complex(u, zeros(size(u)));
    z(j) = complex(real(z(j)), 1e-20);
    g(j) = imag(f(z)) / 1e-20;
end
end
