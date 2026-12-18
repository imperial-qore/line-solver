function result = qsys_mapg1(D0, D1, serviceMoments, varargin)
% QSYS_MAPG1 Analyzes a MAP/G/1 queue using BUTools MMAPPH1FCFS.
%
% RESULT = QSYS_MAPG1(D0, D1, SERVICEMOMENTS) analyzes a MAP/G/1 queue with:
%   D0             - MAP hidden transition matrix (n x n)
%   D1             - MAP arrival transition matrix (n x n)
%   SERVICEMOMENTS - First k raw moments of service time [E[S], E[S^2], ...]
%                    (k = 2 or 3 for best accuracy)
%
% The general service time is fitted to a Phase-Type distribution using
% moment matching before analysis. A deterministic service (cv2 = m2/m1^2 - 1
% within 1e-12 of zero, and m3 = m1^3 when given) has no PH fit and is solved
% exactly by QSYS_MAPD1 instead. Moments no distribution on [0, inf) can have
% (cv2 < 0, or m1*m3 < m2^2) raise LINE:input:Argument.
%
% RESULT = QSYS_MAPG1(..., 'numQLMoms', K) computes K queue length moments
% RESULT = QSYS_MAPG1(..., 'numQLProbs', N) computes N queue length probs
% RESULT = QSYS_MAPG1(..., 'numSTMoms', K) computes K sojourn time moments
%
% Returns a struct with fields:
%   meanQueueLength   - Mean number of customers in system
%   meanWaitingTime   - Mean waiting time in queue
%   meanSojournTime   - Mean sojourn time (waiting + service)
%   utilization       - Server utilization
%   queueLengthDist   - Queue length distribution P(Q=n)
%   queueLengthMoments- Raw moments of queue length
%   sojournTimeMoments- Raw moments of sojourn time
%   analyzer          - Name of analyzer used
%
% See also MMAPPH1FCFS, APHFrom3Moments, qsys_mapph1, qsys_mapd1

% Parse optional arguments
p = inputParser;
addParameter(p, 'numQLMoms', 3);
addParameter(p, 'numQLProbs', 100);
addParameter(p, 'numSTMoms', 3);
parse(p, varargin{:});

numQLMoms = p.Results.numQLMoms;
numQLProbs = p.Results.numQLProbs;
numSTMoms = p.Results.numSTMoms;

% Admissibility of the moments, and the deterministic case. cv2 is scale-free,
% so "cv2 = 0" is read within MAPG1_DET_TOL of zero: a caller that writes
% [m1, m1^2] for a deterministic service leaves cv2 a few ulps off zero
% (e.g. [0.1, 0.01] gives cv2 = -2.2e-16), and no PH fit exists there anyway.
MAPG1_DET_TOL = 1e-12;
m1 = serviceMoments(1);
if length(serviceMoments) >= 2
    cv2 = serviceMoments(2) / (m1 * m1) - 1.0;
    if cv2 < -MAPG1_DET_TOL
        line_error('LINE:input:Argument', mfilename, ...
            sprintf('the second service moment %g is below m1^2 = %g (cv2 = %g < 0): no distribution has these moments', ...
            serviceMoments(2), m1 * m1, cv2));
    end
    isDet = abs(cv2) <= MAPG1_DET_TOL;
    if length(serviceMoments) >= 3
        m2 = serviceMoments(2);
        m3 = serviceMoments(3);
        if isDet
            % a degenerate law has every moment fixed: m3 must be m1^3
            if abs(m3 / (m1 ^ 3) - 1.0) > MAPG1_DET_TOL
                line_error('LINE:input:Argument', mfilename, ...
                    sprintf('m2 = m1^2 makes the service deterministic, so m3 must be m1^3 = %g, not %g', ...
                    m1 ^ 3, m3));
            end
        elseif m1 * m3 - m2 * m2 < -MAPG1_DET_TOL * m2 * m2
            % Stieltjes moment condition on [0, inf): det([m1 m2; m2 m3]) >= 0
            line_error('LINE:input:Argument', mfilename, ...
                sprintf('the third service moment %g is below m2^2/m1 = %g: no distribution on [0, inf) has these moments', ...
                m3, m2 * m2 / m1));
        end
    end
    if isDet
        % Deterministic service: the exact MAP/D/1 queue, not a PH fit
        result = mapg1Deterministic(D0, D1, m1, numQLMoms, numQLProbs, numSTMoms);
        return
    end
end

% Fit service distribution to PH using moment matching
[sigma, S] = fitServiceToPH(serviceMoments);

% Build arrival MMAP structure for BUTools (single class)
D = {D0, D1};

% Service parameters as cell arrays
sigmaCell = {sigma};
SCell = {S};

% Call BUTools solver
[ncMoms, ncDistr, stMoms] = MMAPPH1FCFS(D, sigmaCell, SCell, ...
    'ncMoms', numQLMoms, 'ncDistr', numQLProbs, 'stMoms', numSTMoms);

% Compute utilization from arrival and service rates. Every branch of
% fitServiceToPH preserves m1 (APHFrom3Moments clamps m2 and m3 only), so the
% input mean is the fitted law's mean.
theta = ctmc_solve(D0 + D1);
lambda = sum(theta * D1);

meanService = serviceMoments(1);
mu = 1.0 / meanService;
rho = lambda / mu;

% Extract results
if ~isempty(ncMoms)
    meanQL = ncMoms(1);
else
    meanQL = 0;
end

if ~isempty(stMoms)
    meanST = stMoms(1);
else
    meanST = 0;
end

% Waiting time = sojourn time - service time
meanWT = max(0, meanST - meanService);

% Build result struct
result = struct();
result.meanQueueLength = meanQL;
result.meanWaitingTime = meanWT;
result.meanSojournTime = meanST;
result.utilization = rho;
result.queueLengthDist = ncDistr;
result.queueLengthMoments = ncMoms;
result.sojournTimeMoments = stMoms;
result.analyzer = 'BUTools:MMAPPH1FCFS';

end

function result = mapg1Deterministic(D0, D1, s, numQLMoms, numQLProbs, numSTMoms)
% MAPG1DETERMINISTIC The cv2 = 0 case: qsys_mapd1, returned in this
% function's result layout. The queue-length moments are those of the whole
% distribution qsys_mapd1 returns, and queueLengthDist keeps its first
% numQLProbs entries (zero-padded), as MMAPPH1FCFS's ncDistr does.
% sojournTimeMoments carries the mean only: MAP/D/1 has no closed form for the
% higher sojourn moments under a non-Poisson arrival.
r = qsys_mapd1(D0, D1, s);
ql = r.queueLengthDist(:)';
n = 0:(length(ql) - 1);
qlMoms = zeros(1, numQLMoms);
for k = 1:numQLMoms
    qlMoms(k) = sum((n .^ k) .* ql);
end
dist = zeros(1, numQLProbs);
m = min(numQLProbs, length(ql));
dist(1:m) = ql(1:m);
result = struct();
result.meanQueueLength = r.meanQueueLength;
result.meanWaitingTime = r.meanWaitingTime;
result.meanSojournTime = r.meanSojournTime;
result.utilization = r.utilization;
result.queueLengthDist = dist;
result.queueLengthMoments = qlMoms;
if numSTMoms >= 1
    % MAP/D/1 has no closed form for E[T^k], k >= 2, under a non-Poisson
    % arrival: the mean is exact and the higher orders are NaN, so the vector
    % keeps the numSTMoms length of the MMAPPH1FCFS branch
    result.sojournTimeMoments = [r.meanSojournTime, NaN(1, numSTMoms - 1)];
else
    result.sojournTimeMoments = [];
end
result.analyzer = r.analyzer;
end

function [sigma, S] = fitServiceToPH(moments)
% FITSERVICETOPH Fits a general service time distribution to PH.
%
% Uses moment matching with APHFrom3Moments when 3 moments are available,
% otherwise falls back to simpler approximations.

m1 = moments(1);

if length(moments) >= 3
    % Use APH from 3 moments for best accuracy
    % BuTools refuses infeasible moments with an id-less error(); an error with
    % an identifier is a runtime fault and is rethrown, not fallen back from
    try
        [sigma, S] = APHFrom3Moments(moments(1:3));
    catch ME
        if ~isempty(ME.identifier)
            rethrow(ME);
        end
        % Fallback to 2-phase PH
        try
            [sigma, S] = PH2From3Moments(moments(1:3));
        catch ME2
            if ~isempty(ME2.identifier)
                rethrow(ME2);
            end
            % Ultimate fallback to exponential
            [sigma, S] = createExponentialPH(m1);
        end
    end
elseif length(moments) >= 2
    % Use 2 moments - create PH(2) with matching mean and variance
    m2 = moments(2);
    cv2 = m2 / (m1 * m1) - 1.0;  % Squared coefficient of variation

    % cv2 <= 0 never reaches here: qsys_mapg1 refuses cv2 < 0 and sends
    % cv2 = 0 to qsys_mapd1
    if cv2 < 1
        % Hypoexponential: the Tijms mixture of Erlang-(k-1) and Erlang-k with
        % a common rate, which matches both moments exactly. A rounded
        % Erlang-k would match only the mean (cv2 = 0.99 became an Erlang-2,
        % L = 1.667 against the P-K 1.993 at rho = 2/3).
        [sigma, S] = createErlangMixturePH(m1, cv2);
    elseif cv2 == 1
        % Exponential
        [sigma, S] = createExponentialPH(m1);
    else
        % Hyperexponential: use 2-phase hyperexponential
        [sigma, S] = createHyperexp2PH(m1, cv2);
    end
else
    % Only mean provided - use exponential
    [sigma, S] = createExponentialPH(m1);
end

end

function [sigma, S] = createExponentialPH(mean)
% Creates an exponential PH distribution.
sigma = 1;
S = -1.0 / mean;
end

function [sigma, S] = createErlangMixturePH(mean, cv2)
% Moment-exact PH for 0 < cv2 < 1 (Tijms, A First Course in Stochastic
% Models, 2003, Sec. 2.4): with k = ceil(1/cv2), Erlang(k-1, a) with
% probability p and Erlang(k, a) with probability 1-p, where
%   p = (k*cv2 - sqrt(k*(1+cv2) - k^2*cv2)) / (1+cv2),  a = (k-p)/mean.
% As a PH on k phases in series at rate a, a job enters phase 2 with
% probability p and phase 1 otherwise. p = 0 is the pure Erlang-k at
% cv2 = 1/k, and the law tends to the exponential as cv2 -> 1.
k = ceil(1.0 / cv2);
p = (k * cv2 - sqrt(k * (1.0 + cv2) - k * k * cv2)) / (1.0 + cv2);
p = min(max(p, 0.0), 1.0);
a = (k - p) / mean;
sigma = zeros(1, k);
sigma(1) = 1.0 - p;
sigma(2) = p;
S = zeros(k, k);
for i = 1:k
    S(i, i) = -a;
    if i < k
        S(i, i+1) = a;
    end
end
end

function [sigma, S] = createHyperexp2PH(mean, cv2)
% Creates a 2-phase hyperexponential with matched mean and cv2.

% Balanced means approach
cv = sqrt(cv2);
p = 0.5 * (1.0 + sqrt((cv2 - 1.0) / (cv2 + 1.0)));
lambda1 = 2.0 * p / mean;
lambda2 = 2.0 * (1.0 - p) / mean;

sigma = [p, 1.0 - p];
S = diag([-lambda1, -lambda2]);
end
