classdef MarkedMMPP < MarkedMAP
    % Marked Markov-Modulated Poisson Process
    % Also referred to as a M3PP model
    %
    % A MarkedMMPP IS a MarkedMAP, the one whose marked blocks D1k are all
    % diagonal (an arrival never changes the phase). Deriving from MarkedMAP
    % gives it the M3A process cell, D(i,j), sampling and every consumer that
    % tests isa(dist,'MarkedMAP'): refreshRates, Source.setMarkedArrival, the
    % LAL records. It used to copy MarkedMAP's methods onto MarkovModulated
    % without the process cell, so D() returned nothing and every use failed.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    methods
        %Constructor
        function self = MarkedMMPP(D,K)
            % SELF = MarkedMMPP(D,K)
            %
            % LINE uses the M3A representation format
            % D={D0, D1, D11, D12, D13, ..., D1K}
            % K is the number of marking types

            self@MarkedMAP(D,K);
            self.name = 'MarkedMMPP';
            for k = 2:K+2
                Dk = self.getParam(k).paramValue;
                if any(any(Dk-diag(diag(Dk))))
                    line_error(mfilename,'Non-diagonal elements in the D1k matrices, not a Marked MMPP.');
                end
            end
        end

        function MMAPr = toTimeReversed(self)
            % The reversal diag(pi)^-1*D1k'*diag(pi) of a diagonal block is
            % diagonal, so the reversed process is again a MarkedMMPP.
            MMAPr = MarkedMMPP(mmap_timereverse(self.D), self.getNumberOfTypes);
        end
    end

    methods (Static)

        function m3pp = fit(trace, markings, order)
            % M3PP = FIT(TRACE, ORDER)
            T = m3afit_init(trace,markings);
            m3pp = m3afit_auto(T,'NumStates',order,'Method',1);
        end

        function m3pp = rand(order, nclasses)
            % M3PP = RAND(ORDER,NCLASSES)
            %
            % Generate random MarkedMMPP using uniform random numbers: a
            % random modulating generator and one random diagonal block per
            % marking type.
            if nargin < 1
                order = 2;
            end
            if nargin < 2
                nclasses = 2;
            end
            D0 = rand(order);
            D0(1:order+1:end) = 0;
            D = cell(1, nclasses+1);
            D1 = zeros(order);
            for k = 1:nclasses
                D{1+k} = diag(rand(order,1));
                D1 = D1 + D{1+k};
            end
            D0 = D0 - diag(sum(D0,2) + diag(D1));
            D{1} = D0;
            m3pp = MarkedMMPP(D, nclasses);
        end
    end
end
