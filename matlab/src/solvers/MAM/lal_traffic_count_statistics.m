function [rates, covariance] = lal_traffic_count_statistics(stream, duration)
% [RATES, COVARIANCE] = LAL_TRAFFIC_COUNT_STATISTICS(STREAM, DURATION)
%
% Marked count rates and count covariance of the MMAP cell STREAM
% ({D0, D1, D1c...}) over a window of length DURATION (MATLAB port of
% solver_mam.lal_traffic._count_statistics). RATES is the column vector of
% per-mark stationary rates theta*D1c*e; COVARIANCE is the K-by-K covariance
% of the mark counts in (0, DURATION]. Both match mmap_count_lambda and
% mmap_count_mcov, but the window integral is taken from one block
% exponential of [Q*t, I, 0; 0, 0, I; 0, 0, 0] with the marks scaled by t,
% so the result is free of the time scale of STREAM. lal_traffic_fit uses it
% for both the offered and the fitted streams.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
matrices = cellfun(@(x) double(full(x)), stream, 'UniformOutput', false);
Q = matrices{1} + matrices{2};
n = size(Q, 1);
marks = matrices(3:end);
theta = lal_mam_stationary_generator(Q);
e = ones(n, 1);
rates = zeros(numel(marks), 1);
for k = 1:numel(marks)
    rates(k) = theta * marks{k} * e;
end
G = zeros(3 * n);
G(1:n, 1:n) = Q * duration;
G(1:n, n+1:2*n) = eye(n);
G(n+1:2*n, 2*n+1:end) = eye(n);
if ~all(isfinite(G(:)))
    error('LINE:unsupported:Numerical', '%s', 'Traffic count window exceeds numerical limits.');
end
E = expm(G);
integral = E(1:n, 2*n+1:end);
scaled = cellfun(@(x) x * duration, marks, 'UniformOutput', false);
means = rates * duration;
covariance = zeros(numel(marks));
for i = 1:numel(marks)
    for j = 1:numel(marks)
        covariance(i, j) = theta * scaled{i} * integral * scaled{j} * e + ...
            theta * scaled{j} * integral * scaled{i} * e - means(i) * means(j);
        if i == j
            covariance(i, j) = covariance(i, j) + means(i);
        end
    end
end
end
