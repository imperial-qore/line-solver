function p = lal_mam_stationary_generator(generator)
% P = LAL_MAM_STATIONARY_GENERATOR(Q) stationary vector of a uniquely
% stationary generator, solved with scale-free balance rows.
%
% MATLAB port of solver_mam.lal_qbd.stationary_generator. The generator is
% divided by its largest magnitude and each balance row by its own largest
% magnitude before the normalization row replaces the last one, so the
% solve does not depend on the time unit the rates are written in.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
Q = full(double(generator));
n = size(Q, 1);
if n == 1
    p = 1;
    return
end
scale = max(abs(Q(:)));
if ~isfinite(scale) || scale == 0
    error('LINE:unsupported:Numerical', '%s', 'QBD phase generator has no unique stationary solution.');
end
Q = Q / scale;
A = Q.';
rowScales = max(abs(A), [], 2);
nz = rowScales > 0;
A(nz, :) = A(nz, :) ./ rowScales(nz);
A(end, :) = 1;
rhs = zeros(n, 1);
rhs(end) = 1;
[x, singular] = lal_mam_linsolve(A, rhs);
if singular
    error('LINE:unsupported:Numerical', '%s', 'QBD phase balance equations are singular.');
end
p = reshape(x, 1, []);
if ~all(isfinite(p)) || min(p) < -1e-10 || norm(p * Q, 1) > 1e-8
    error('LINE:unsupported:Numerical', '%s', 'QBD phase balance equations produced invalid probabilities.');
end
p = max(p, 0);
p = p / sum(p);
end

