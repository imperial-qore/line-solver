classdef WorkflowActivity < Element
    % A computational activity in a Workflow.
    %
    % WorkflowActivity represents a stage of computation in a standalone
    % workflow model. Unlike Activity in LayeredNetwork, it carries no call
    % list: an external call is represented as an activity whose host demand
    % is the law of the call response time, so that a synchronous call and a
    % local computation compose in the same way. An asynchronous call blocks
    % the caller for no time and is simply left out of the workflow.
    %
    % Each activity has a service time distribution that can be any
    % phase-type compatible distribution (Exp, Erlang, APH, HyperExp, etc.).
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties
        hostDemand;         % Distribution object (Exp, APH, Erlang, etc.)
        hostDemandMean;     % double - mean service time
        hostDemandSCV;      % double - squared coefficient of variation
        workflow;           % Reference to parent Workflow
        index;              % Index in the workflow's activity list
        metadata;           % Optional struct for external metadata (e.g., WfCommons)
    end

    properties (Constant)
        % Order of the Erlang surrogate of a deterministic host demand, the
        % default nonmkvorder of sn_nonmarkov_toph
        DetPhases = 20;
    end

    methods
        function obj = WorkflowActivity(workflow, name, hostDemand)
            % WORKFLOWACTIVITY Create a workflow activity
            %
            % OBJ = WORKFLOWACTIVITY(WORKFLOW, NAME, HOSTDEMAND)
            %
            % Parameters:
            %   workflow   - Parent Workflow object
            %   name       - Activity name (string)
            %   hostDemand - Service time distribution or numeric mean
            %
            % If hostDemand is numeric, it is treated as the mean of an
            % exponential distribution.

            if nargin < 2
                line_error(mfilename, 'Constructor requires at least workflow and name.');
            end

            obj@Element(name);
            obj.workflow = workflow;

            if nargin < 3
                hostDemand = GlobalConstants.FineTol;
            elseif isnumeric(hostDemand) && hostDemand == 0
                hostDemand = GlobalConstants.FineTol;
            end

            obj.setHostDemand(hostDemand);
        end

        function obj = setHostDemand(obj, hostDemand)
            % SETHOSTDEMAND Set the service time distribution
            %
            % OBJ = SETHOSTDEMAND(OBJ, HOSTDEMAND)
            %
            % Parameters:
            %   hostDemand - Distribution object or numeric mean

            if isnumeric(hostDemand)
                if hostDemand <= GlobalConstants.FineTol
                    obj.hostDemand = Immediate.getInstance();
                    obj.hostDemandMean = GlobalConstants.FineTol;
                    obj.hostDemandSCV = GlobalConstants.FineTol;
                else
                    obj.hostDemand = Exp(1/hostDemand);
                    obj.hostDemandMean = hostDemand;
                    obj.hostDemandSCV = 1.0;
                end
            elseif isa(hostDemand, 'Distribution')
                obj.hostDemand = hostDemand;
                obj.hostDemandMean = hostDemand.getMean();
                obj.hostDemandSCV = hostDemand.getSCV();
            else
                line_error(mfilename, 'hostDemand must be a Distribution or numeric value.');
            end

            % The parent caches the composed law, so the leaf must be marked
            % dirty here as well as on a topology change
            if ~isempty(obj.workflow) && ~isempty(obj.index)
                obj.workflow.invalidateActivity(obj.index);
            end
        end

        function obj = setHostDemandMean(obj, meanValue)
            % SETHOSTDEMANDMEAN Change the mean, preserving the shape
            %
            % OBJ = SETHOSTDEMANDMEAN(OBJ, MEANVALUE)
            %
            % Scales the current law in time rather than refitting it, so the
            % SCV, the skewness and the order are preserved and the cached
            % series-parallel tree keeps its shape. Falls back to a plain
            % exponential when the current law has no usable mean.

            if ~isnumeric(meanValue) || ~isscalar(meanValue) || ~isfinite(meanValue) || meanValue <= 0
                line_error(mfilename, 'The activity mean must be a positive finite scalar.');
            end

            oldMean = obj.hostDemandMean;
            if isempty(obj.hostDemand) || isa(obj.hostDemand, 'Immediate') || ...
                    ~isnumeric(oldMean) || ~isfinite(oldMean) || oldMean <= 0
                obj.setHostDemand(Exp(1 / meanValue));
                return;
            end

            factor = oldMean / meanValue;
            obj.hostDemand = dist_scale_rate(obj.hostDemand, factor);
            obj.hostDemandMean = meanValue;
            % The SCV is invariant under a time scaling
            if ~isempty(obj.workflow) && ~isempty(obj.index)
                obj.workflow.rescaleActivityLeaf(obj.index, factor);
            end
        end

        function [alpha, T] = getPHRepresentation(obj)
            % GETPHREPRESENTATION Get the phase-type representation
            %
            % [ALPHA, T] = GETPHREPRESENTATION(OBJ)
            %
            % Returns:
            %   alpha - Initial probability vector (1 x n)
            %   T     - Subgenerator matrix (n x n)
            %
            % For Markovian distributions, extracts the PH representation.
            % For other distributions, fits an APH from the first two moments.

            if isa(obj.hostDemand, 'Immediate')
                % Immediate activity: single absorbing state
                alpha = 1;
                T = -GlobalConstants.Immediate;  % zero-time activity
                return;
            end

            if isa(obj.hostDemand, 'Markovian')
                % Extract from Markovian distribution
                if ismethod(obj.hostDemand, 'getInitProb') && ismethod(obj.hostDemand, 'getSubgenerator')
                    alpha = obj.hostDemand.getInitProb();
                    T = obj.hostDemand.getSubgenerator();
                else
                    % Use process representation
                    proc = obj.hostDemand.getProcess();
                    T = proc{1};
                    % Extract alpha from D1 = -T*e*alpha
                    n = size(T, 1);
                    e = ones(n, 1);
                    absRate = -T * e;
                    D1 = proc{2};
                    % D1(i,j) = absRate(i) * alpha(j), so alpha = D1(k,:) / absRate(k) for any k with absRate(k) > 0
                    idx = find(absRate > GlobalConstants.FineTol, 1);
                    if ~isempty(idx)
                        alpha = D1(idx, :) / absRate(idx);
                    else
                        alpha = zeros(1, n);
                        alpha(1) = 1;
                    end
                end
            else
                % Fit APH from moments
                mean_val = obj.hostDemandMean;
                scv_val = obj.hostDemandSCV;
                if scv_val < GlobalConstants.FineTol
                    % A deterministic law has no finite PH representation
                    % and a two-moment fit would need infinitely many
                    % phases. It is replaced by the Erlang of order
                    % WorkflowActivity.DetPhases, the surrogate
                    % sn_nonmarkov_toph uses for Det (its default
                    % nonmkvorder). It used to be an Exp of the same mean,
                    % which made a fork-join of Det leaves the Exp fork-join
                    % and got even the mean wrong.
                    ph = Erlang.fitMeanAndOrder(mean_val, WorkflowActivity.DetPhases);
                else
                    ph = APH.fitMeanAndSCV(mean_val, scv_val);
                end
                alpha = ph.getInitProb();
                T = ph.getSubgenerator();
            end

            % Ensure alpha is a row vector
            alpha = reshape(alpha, 1, []);
        end

        function n = getNumberOfPhases(obj)
            % GETNUMBEROFPHASES Get the number of phases
            %
            % N = GETNUMBEROFPHASES(OBJ)
            %
            % Returns the number of phases in the PH representation.

            if isa(obj.hostDemand, 'Immediate')
                n = 1;
            elseif isa(obj.hostDemand, 'Markovian')
                if isprop(obj.hostDemand, 'nPhases')
                    n = obj.hostDemand.nPhases;
                else
                    [~, T] = obj.getPHRepresentation();
                    n = size(T, 1);
                end
            else
                % Fit to get phase count
                [~, T] = obj.getPHRepresentation();
                n = size(T, 1);
            end
        end
    end
end
