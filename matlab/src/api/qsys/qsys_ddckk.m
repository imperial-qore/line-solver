function result = qsys_ddckk(EO, ES, c, K)
% QSYS_DDCKK Exact analysis of the deterministic finite-source D/D/c/K/K queue.
%
% RESULT = QSYS_DDCKK(EO, ES, C, K) analyzes K sources, each operating for a
% constant time EO before requesting service, and C servers with constant
% service time ES, C <= K. With z = EO/ES, after the transient the system
% settles in a periodic regime with per-server utilization
%
%   a = min(1, K/(C (1 + z))),
%
% throughput X = C a / ES, cycle time E[T] = K/X - EO, waiting time
% E[W] = E[T] - ES, mean number at the facility E[N] = X E[T] and mean number
% waiting E[Q] = X E[W] (Little's law).
%
% Returns a struct with fields:
%   meanQueueLength, meanQueueLengthQ, meanWaitingTime, meanSojournTime,
%   throughput, utilization, meanOperating, analyzer
%
% Example:
%   r = qsys_ddckk(4, 1, 2, 12);
%
% Reference:
%   J. Sztrik, Basic Queueing Theory, Univ. of Debrecen, 2021, Sec. 3.8.
%
% See also QSYS_MMCKK, QSYS_MG1KK
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if ~isnumeric(EO) || ~isscalar(EO) || ~isreal(EO) || EO < 0
    line_error(mfilename, 'EO must be a non-negative real scalar');
end
if ~isnumeric(ES) || ~isscalar(ES) || ~isreal(ES) || ES <= 0
    line_error(mfilename, 'ES must be a positive real scalar');
end
if ~isnumeric(c) || ~isscalar(c) || c < 1 || floor(c) ~= c
    line_error(mfilename, 'c must be a positive integer');
end
if ~isnumeric(K) || ~isscalar(K) || K < c || floor(K) ~= K
    line_error(mfilename, 'K must be an integer >= c');
end

z = EO / ES;
a = min(1, K / (c * (1 + z)));
X = c * a / ES;
ET = K / X - EO;
EW = max(ET - ES, 0);
ET = EW + ES;

result = struct();
result.meanQueueLength = X * ET;
result.meanQueueLengthQ = X * EW;
result.meanWaitingTime = EW;
result.meanSojournTime = ET;
result.throughput = X;
result.utilization = a;
result.meanOperating = X * EO;
result.analyzer = sprintf('exact:D/D/%d/%d/%d', c, K, K);
end
