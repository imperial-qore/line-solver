function alpha = getLimitedLoadDependence(self)
% alpha = GETLIMITEDLOADDEPENDENCE()

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

M = getNumberOfStations(self);

% First pass: find maximum size needed
maxsize = 0;
for ist=1:M
    mu = self.stations{ist}.lldScaling;
    if ~isempty(mu)
        maxsize = max(maxsize, length(mu));
    end
end

% Initialize with correct size and fill with ones (a station with no load
% dependence keeps alpha(n) = 1)
alpha = ones(M, maxsize);

% Second pass: populate with actual values. A row SHORTER than the longest one
% is clamped to its last entry, alpha(n) = alpha(end) for n beyond its table,
% which is how every consumer extends a table past its own length; padding it
% with ones instead dropped the station back to unit rate at the populations
% only a longer table elsewhere in the model happened to reach.
for ist=1:M
    mu = self.stations{ist}.lldScaling;
    if ~isempty(mu)
        alpha(ist, 1:length(mu)) = mu;
        alpha(ist, length(mu)+1:end) = mu(end);
        % Replace any zeros with ones
        alpha(ist, alpha(ist,:)==0) = 1;
    end
end
end
