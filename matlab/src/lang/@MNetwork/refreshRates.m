function [rates, scv, hasRateChanged, hasSCVChanged] = refreshRates(self, statSet, classSet)
% [RATES, SCV] = REFRESHRATES()

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

hasRateChanged = false;
hasSCVChanged = false;
self.ratesDirty = false; % the caller has taken the refresh in hand, possibly for a subset (LN refreshes the layers it changed)
M = getNumberOfStations(self);
K = getNumberOfClasses(self);
if nargin<2
    statSet = 1:M;
    classSet = 1:K;
    rates = zeros(M,K);
    scv = nan(M,K);
    hasRateChanged = true;
    hasSCVChanged = true;
elseif nargin==2
    classSet = 1:K;
    if isempty(self.sn) || isempty(self.sn.rates)
        rates = zeros(M,K);
        scv = nan(M,K);
        hasRateChanged = true;
        hasSCVChanged = true;
    else
        rates = self.sn.rates;
        scv = self.sn.scv;
        rates_orig = self.sn.rates;
        scv_orig = self.sn.scv;
    end
elseif nargin==3 % this is used only to update self.sn
    % we are only updating selected stations and classes so use the
    % existing ones for the others
    rates = self.sn.rates;
    scv = self.sn.scv;
    rates_orig = self.sn.rates;
    scv_orig = self.sn.scv;
end
hasOpenClasses = self.hasOpenClasses;

stations = self.stations;
% determine rates
for i=statSet
    station_i = stations{i};
    for r=classSet
        switch station_i.server.className
            case 'ServiceTunnel'
                % do nothing
                switch class(station_i)
                    case 'Source'
                        if isempty(station_i.input.sourceClasses{r})
                            rates(i,r) = NaN;
                            scv(i,r) = NaN;
                        else
                            distr = station_i.input.sourceClasses{r}{end};
                            if isa(distr,'MarkedMAP') && ~isempty(station_i.markedClasses) && ismember(r, station_i.markedClasses)
                                % Marked arrival: class r receives only the
                                % mark-k stream; its marginal MAP moves the
                                % other marks' transitions into the hidden part
                                % (MarkedMAP.toMAPs).
                                k = find(station_i.markedClasses == r, 1);
                                marginals = distr.toMAPs(k);
                                rates(i,r) = marginals{1}.getRate();
                                scv(i,r) = marginals{1}.getSCV();
                            else
                                rates(i,r) = distr.getRate();
                                scv(i,r) = distr.getSCV();
                            end
                        end
                    case 'Join'
                        rates(i,r) = Inf;
                        scv(i,r) = 0;
                    case 'Place'
                        rates(i,r) = NaN;
                        scv(i,r) = NaN;
                        %Draft SPN code:
                        %rates(i,r) = 1;
                        %scv(i,r) = 0;                        
                end
            otherwise
                if ~hasOpenClasses || i ~= self.getIndexSourceStation
                    % LENGTH FIRST, THEN EMPTY. A station whose per-class cell was
                    % never padded to nclasses -- REFRESHRATES is reachable without
                    % SANITIZE, e.g. SolverLN refreshes the rates of a layer on its
                    % own -- made this index throw MATLAB's own "Index exceeds the
                    % number of array elements", which names neither the station nor
                    % the class and buries the real fault (a class with no service).
                    % SANITIZE.m spells the same test this way; keep both halves.
                    if r > numel(station_i.server.serviceProcess) || ...
                            isempty(station_i.server.serviceProcess{r})
                        rates(i,r) = NaN;
                        scv(i,r) = NaN;
                    else
                        distr = station_i.server.serviceProcess{r}{end};
                        rates(i,r) = distr.getRate();
                        scv(i,r) = distr.getSCV();
                    end
                end
        end
    end
end

if ~hasRateChanged
    if any((abs(rates-rates_orig)>0))
        hasRateChanged = true;
    end
end

if ~hasSCVChanged
    if any((abs(scv-scv_orig)>0))
        hasSCVChanged = true;
    end
end

%if ~isempty(self.sn)
    if hasRateChanged
        self.sn.rates = rates;
    end
    if hasSCVChanged
        self.sn.scv = scv;
    end
%end

end
