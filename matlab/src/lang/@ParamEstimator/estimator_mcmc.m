function estVal = estimator_mcmc(self, nodes)
    % Gibbs Sampling MCMC-based optimization
    % Supports closed, open, and mixed queueing networks.
    % For open classes, uses the open-to-closed equivalence Z_r = N_r / lambda_r.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.
    % This code is released under the 3-Clause BSD License.

    sn = self.model.getStruct;

    % Get effective population for open classes
    if isfield(self.options, 'openPopulation') && ~isempty(self.options.openPopulation)
        Nopen = self.options.openPopulation;
    else
        Nopen = 100;
    end

    % Determine population per class
    P = zeros(1, sn.nclasses);
    for r = 1:sn.nclasses
        if sn.njobs(r) < Inf
            P(r) = sn.njobs(r);
        else
            P(r) = Nopen;
        end
    end

    % Extract think times
    Z = zeros(1, sn.nclasses);
    allNodes = self.model.getNodes;
    for n = 1:length(allNodes)
        if isa(allNodes{n}, 'Delay')
            svcProc = allNodes{n}.getService;
            for r = 1:sn.nclasses
                if sn.njobs(r) < Inf
                    Z(r) = Z(r) + svcProc{r}.getMean();
                end
            end
        elseif isa(allNodes{n}, 'Source')
            svcProc = allNodes{n}.getService;
            for r = 1:sn.nclasses
                if sn.njobs(r) == Inf
                    lambda_r = 1 / svcProc{r}.getMean();
                    Z(r) = P(r) / lambda_r;
                end
            end
        end
    end

    % obtain per class metrics
    for n=1:size(nodes,2)
        node = nodes{n};

        % per-class samples when every class has them; otherwise the aggregate,
        % which identifies only sum_r Q(i,r), so it is shared equally by the
        % classes (the symmetric split, as no sample tells the classes apart)
        perClass = true;
        for r=1:sn.nclasses
            qr = self.getQLen(node, self.model.classes{r});
            if isempty(qr) || iscell(qr)
                perClass = false;
                break
            end
            avgAQLen{n,r} = qr.data;
        end
        if ~perClass
            aggr = self.getAggrQLen(node);
            if isempty(aggr)
                error('Transient queue-length data for node %d is missing.', self.model.getNodeIndex(node));
            end
            for r=1:sn.nclasses
                avgAQLen{n,r} = aggr.data / sn.nclasses;
            end
        end
    end

    try
        avgQL = cell2mat(avgAQLen);
        experiments = size(avgQL,1);
        avgQL = reshape(avgQL, size(avgQL,1)/size(avgAQLen, 1), size(avgAQLen, 1), sn.nclasses);
        avgQL = reshape(mean(avgQL,1), size(avgAQLen,1), sn.nclasses); % stations x classes
    catch me
        switch me.identifier
            case 'MATLAB:catenate:dimensionMismatch'
                error('Sampled metrics have different number of samples, use interpolate() before starting this estimation algorithm.');
            otherwise
                rethrow(me);
        end
    end

    % visit ratio of each class at each estimated node, to turn demands into
    % mean service times
    esn = self.getEvalStruct(nodes);
    V = zeros(size(nodes,2), sn.nclasses);
    for n=1:size(nodes,2)
        % sn.visits rows are STATEFUL nodes, not stations: the two coincide
        % only while no non-station stateful node precedes the estimated one
        isf = esn.nodeToStateful(self.model.getNodeIndex(nodes{n}));
        for r=1:sn.nclasses
            V(n,r) = esn.visits{find(esn.chains(:,r),1)}(isf, r);
        end
    end

    % prior density of a demand; empty keeps the uniform prior on the grid
    priorFun = [];
    if isfield(self.options, 'prior') && ~isempty(self.options.prior)
        priorFun = self.options.prior;
    end

    estVal = mcmc_data(avgQL, V, experiments, self.options.iter_max, P, Z, priorFun);
end

% mcmc procedure based on the comon data format
function demEst = mcmc_data(avgQL, V, experiments, ITERMAX, P, Z, priorFun)

    %% number of resources
    M = size(avgQL,1);
    %% number of classes
    R = size(avgQL,2);

    %% Number of experiments
    N = experiments;

    %% Number of Gibbs samples
    S = 100;

    % a demand cannot exceed 1/X(c) (unit utilization), and X(c) is at least
    % (P(c)-sum_i Q(i,c))/Z(c) when the rest of the population thinks at Z(c)
    upper = max(avgQL(:));
    for c=1:R
        if Z(c) > 0 && P(c) > sum(avgQL(:,c))
            upper = max(upper, Z(c) / (P(c) - sum(avgQL(:,c))));
        end
    end
    integralRange = [0, upper];
    thetaStep = integralRange(2) / 400;


    %% uniform prior distribution, the default
    function p = prior(integralRange, delta)
        p = delta / (integralRange(2) - integralRange(1));
    end

    % exact convolution while the population lattice is small, else pfqn_nc
    exactG = prod(P+1) <= 1e4;
    theta = zeros(S, M, R);
    steps = integralRange(1):thetaStep:integralRange(2);

    % log prior of each grid demand. options.prior is a function handle
    % giving the (unnormalised) prior density of a demand theta, shared by
    % every estimated station and class; it must be finite and nonnegative on
    % the grid [0, upper] and positive somewhere on it. Constant factors cancel
    % in the posterior, so the default adds the same constant to every point.
    if isempty(priorFun)
        logPriorSteps = log(prior(integralRange, thetaStep)) * ones(size(steps));
    else
        priorSteps = zeros(size(steps));
        for st=1:length(steps)
            priorSteps(st) = priorFun(steps(st));
        end
        if any(~isfinite(priorSteps)) || any(priorSteps < 0) || ~any(priorSteps > 0)
            line_error('LINE:input:Option', mfilename, ...
                'options.prior must return a finite, nonnegative density on the demand grid [0, %g], positive somewhere on it.', integralRange(2));
        end
        logPriorSteps = log(priorSteps);
    end

    for s=1:S
        sampleTheta = reshape(theta(s,:,:), M, R);
        for i=1:M
            for c=1:R
                logPosteriors = zeros(size(steps));
                for st=1:length(steps)
                    stepTheta = steps(st);
                    % the normalizing constant is a function of the candidate
                    % demand, so it is evaluated with theta(i,c) set to it
                    candTheta = sampleTheta;
                    candTheta(i, c) = stepTheta;
                    if exactG
                        [~, lG] = pfqn_ca(candTheta, P, Z);
                    else
                        lG = pfqn_nc([], candTheta, P, Z);
                    end
                    logPosteriors(st) =  N*avgQL(i, c)*log(stepTheta)-N*lG+logPriorSteps(st);
                end

                probs = exp(logPosteriors-max(logPosteriors));
                probs = probs / sum(probs);

                cumulativeProb = cumsum(probs);
                u = rand(1);
                index = find(u<cumulativeProb, 1, 'first');
                sampleTheta(i, c) = steps(index);
            end
        end
        theta(s+1,:,:) = reshape(sampleTheta, 1, M, R);
    end

    % posterior mean of the demands over the second half of the chain, divided
    % by the visit ratios to give mean service times (stations x classes)
    cutoff = round(S / 2);
    demEst = reshape(mean(theta(cutoff:end,:,:), 1), M, R) ./ V;
end
