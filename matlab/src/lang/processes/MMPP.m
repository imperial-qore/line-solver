classdef MMPP < MAP
    % Markov-Modulated Poisson Process MMPP(Q, lambda)
    %
    % A modulating CTMC with generator Q emits arrivals at rate lambda(i)
    % while in phase i, so the process IS the MAP with D0 = Q - diag(lambda)
    % and D1 = diag(lambda). It keeps the MAP name, process type, JSON wire
    % type and feature name, so every consumer of a MAP serves it; MMPP2 is
    % its two-phase case.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods
        function self = MMPP(Q, lambda)
            % SELF = MMPP(Q, LAMBDA)
            lambda = lambda(:);
            n = size(Q,1);
            if size(Q,2) ~= n
                line_error(mfilename,'Q must be a square matrix.');
            end
            if numel(lambda) ~= n
                line_error(mfilename,sprintf('lambda must have length %d.', n));
            end
            if any(lambda < 0)
                line_error(mfilename,'lambda must be non-negative.');
            end
            self@MAP(Q - diag(lambda), diag(lambda));
        end

        function Q = getQ(self)
            % Q = GETQ() the modulating generator
            Q = self.D(0) + self.D(1);
        end

        function lambda = getLambda(self)
            % LAMBDA = GETLAMBDA() the per-phase Poisson rates
            lambda = diag(self.D(1));
        end
    end
end
