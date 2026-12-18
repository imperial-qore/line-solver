% Example 12: Posterior analysis with uncertain parameters
%
% This tutorial demonstrates how to analyze queueing models with parameter
% uncertainty using the Posterior solver. The Posterior solver works with
% Prior distributions that represent uncertainty about model parameters,
% computing prior-weighted distributions of conditional mean metrics.
%
% Scenario: An M/M/1 queue where the service rate is uncertain. We model
% this uncertainty using a Prior distribution with 30 alternatives,
% creating a Gaussian-like distribution of possible service rates.

%% Block 1: Create model with uncertain service rate
model = Network('UncertainServiceModel');

% Create nodes
source = Source(model, 'Source');
queue = Queue(model, 'Queue', SchedStrategy.FCFS);
sink = Sink(model, 'Sink');

% Create job class
jobClass = OpenClass(model, 'Jobs');

% Set arrival rate (lambda = 0.5)
lambda = 0.5;
source.setArrival(jobClass, Exp(lambda));

%% Block 2: Define Prior distribution for uncertain service rate
% Use many alternatives to create a smooth, continuous-looking PDF
% Service rates range from 0.7 to 2.5 with a Gaussian-like prior
numAlternatives = 30;
serviceRates = linspace(0.7, 2.5, numAlternatives);

% Create Gaussian-like prior probabilities centered at mu=1.3
priorMean = 1.3;
priorStd = 0.4;
priorProbs = exp(-0.5 * ((serviceRates - priorMean) / priorStd).^2);
priorProbs = priorProbs / sum(priorProbs);  % Normalize to sum to 1

alternatives = cell(1, numAlternatives);
for i = 1:numAlternatives
    alternatives{i} = Exp(serviceRates(i));
end

prior = Prior(alternatives, priorProbs);
queue.setService(jobClass, prior);

%% Block 3: Complete model topology
model.link(model.serialRouting(source, queue, sink));

fprintf('Model: M/M/1 with uncertain service rate\n');
fprintf('Arrival rate: lambda = %.1f\n', lambda);
fprintf('Number of service rate alternatives: %d\n', numAlternatives);
fprintf('Service rate range: mu in [%.2f, %.2f]\n', min(serviceRates), max(serviceRates));
fprintf('Prior: Gaussian-like centered at mu=%.1f with std=%.1f\n\n', priorMean, priorStd);

%% Block 4: Solve with Posterior wrapper using MVA
post = UQ(model, @MVA);
post.runAnalyzer();

%% Block 5: Get prior-weighted average results
avgTable = post.getAvgTable()

%% Block 6: Get posterior table with per-alternative results
postTable = post.getPosteriorTable()

%% Block 7: Extract posterior distributions for different metrics
% Get the prior distribution of the conditional mean response time at the queue
respDist = post.getPosteriorDist('R', queue, jobClass);

% Get the prior distribution of the conditional mean queue length at the queue
qlenDist = post.getPosteriorDist('Q', queue, jobClass);

% Get the prior distribution of conditional utilization at the queue
utilDist = post.getPosteriorDist('U', queue, jobClass);

%% Block 8: Extract values and probabilities from the EmpiricalCDF objects
% For response time
respCdfData = respDist.data;  % [CDF, Value]
respValues = respCdfData(:, 2);
respCdf = respCdfData(:, 1);
respProbs = [respCdf(1); diff(respCdf)];  % Convert CDF to PMF

% For queue length
qlenCdfData = qlenDist.data;
qlenValues = qlenCdfData(:, 2);
qlenCdf = qlenCdfData(:, 1);
qlenProbs = [qlenCdf(1); diff(qlenCdf)];

% For utilization
utilCdfData = utilDist.data;
utilValues = utilCdfData(:, 2);
utilCdf = utilCdfData(:, 1);
utilProbs = [utilCdf(1); diff(utilCdf)];

%% Block 9: Print posterior distribution statistics
% Response time statistics
expectedR = sum(respValues .* respProbs);
[~, modeIdxR] = max(respProbs);
fprintf('Response Time (R) at Queue:\n');
fprintf('  Expected Value E[R]: %.4f\n', expectedR);
fprintf('  Mode (most likely): %.4f\n\n', respValues(modeIdxR));

% Queue length statistics
expectedQ = sum(qlenValues .* qlenProbs);
[~, modeIdxQ] = max(qlenProbs);
fprintf('Queue Length (Q) at Queue:\n');
fprintf('  Expected Value E[Q]: %.4f\n', expectedQ);
fprintf('  Mode (most likely): %.4f\n\n', qlenValues(modeIdxQ));

% Utilization statistics
expectedU = sum(utilValues .* utilProbs);
[~, modeIdxU] = max(utilProbs);
fprintf('Utilization (U) at Queue:\n');
fprintf('  Expected Value E[U]: %.4f\n', expectedU);
fprintf('  Mode (most likely): %.4f\n\n', utilValues(modeIdxU));

% Optional: Find median from CDF
medianIdx = find(respCdf >= 0.5, 1, 'first');
if ~isempty(medianIdx)
    medianR = respValues(medianIdx);
    fprintf('Response Time Median: %.4f\n', medianR);
end

%% Block 10: Create PDF plots
figure('Name', 'Prior distributions of conditional means', 'Position', [100, 100, 1200, 400]);

% Plot 1: Response Time PDF
subplot(1, 3, 1);
bar(respValues, respProbs, 1.0, 'FaceColor', [0.2, 0.6, 0.8], 'EdgeColor', [0.1, 0.4, 0.6]);
hold on;
xline(expectedR, 'r-', 'LineWidth', 2.5);
hold off;
xlabel('Conditional mean response time');
ylabel('Probability');
title('Prior distribution of mean response time');
legend({'P(R)', sprintf('E[R] = %.3f', expectedR)}, 'Location', 'best');
grid on;

% Plot 2: Queue Length PDF
subplot(1, 3, 2);
bar(qlenValues, qlenProbs, 1.0, 'FaceColor', [0.4, 0.8, 0.4], 'EdgeColor', [0.2, 0.6, 0.2]);
hold on;
xline(expectedQ, 'r-', 'LineWidth', 2.5);
hold off;
xlabel('Queue Length (Q)');
ylabel('Probability');
title('Prior distribution of mean queue length');
legend({'P(Q)', sprintf('E[Q] = %.3f', expectedQ)}, 'Location', 'best');
grid on;

% Plot 3: Utilization PDF
subplot(1, 3, 3);
bar(utilValues, utilProbs, 1.0, 'FaceColor', [0.8, 0.4, 0.4], 'EdgeColor', [0.6, 0.2, 0.2]);
hold on;
xline(expectedU, 'r-', 'LineWidth', 2.5);
hold off;
xlabel('Utilization (U)');
ylabel('Probability');
title('Prior distribution of utilization');
legend({'P(U)', sprintf('E[U] = %.3f', expectedU)}, 'Location', 'best');
grid on;

sgtitle('Prior distributions of conditional means for M/M/1 with Uncertain Service Rate');

%% Block 11: Posterior PDF (density) of the response time
% Difference the empirical CDF into probability masses, then normalise by the
% bin width to obtain a density estimate over the unequally spaced values.
figure('Name', 'Conditional mean response time', 'Position', [150, 150, 700, 400]);

edges = [respValues(1); (respValues(1:end-1) + respValues(2:end)) / 2; respValues(end)];
widths = diff(edges);
density = respProbs ./ widths;

histogram('BinEdges', edges(:).', 'BinCounts', density(:).');
hold on;
xline(expectedR, 'k--', 'LineWidth', 2);
medianIdx = find(respCdf >= 0.5, 1, 'first');
if ~isempty(medianIdx)
    medianR = respValues(medianIdx);
    xline(medianR, 'r--', 'LineWidth', 2);
    legend({'f(R)', sprintf('mean = %.3f', expectedR), sprintf('median = %.3f', medianR)}, 'Location', 'best');
else
    legend({'f(R)', sprintf('mean = %.3f', expectedR)}, 'Location', 'best');
end
hold off;
xlabel('Conditional mean response time');
ylabel('Prior mass per unit mean response time');
title('Prior distribution of mean response time');
grid on;

sgtitle('Response Time Posterior Distribution');
