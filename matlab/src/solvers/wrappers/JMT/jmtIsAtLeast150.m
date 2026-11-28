function bool = jmtIsAtLeast150(version)
% BOOL = JMTISATLEAST150(VERSION)
%
% True for a JMT release at or after 1.5.0, compared numerically on the
% leading major.minor.patch. An empty or unparseable version is a release
% before 1.5.0, so the legacy path is the default.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

bool = false;
if nargin < 1 || isempty(version) || ~(ischar(version) || isstring(version))
    return
end
% The leading dotted run, split afterwards: MATLAB's regexp drops a capture
% nested inside an optional (?:...) group, so '(\d+)(?:\.(\d+))?' yields '1'
% alone for '1.5.0'.
lead = regexp(char(version), '^\s*\d+(\.\d+)*', 'match', 'once');
if isempty(lead)
    return
end
tok = strsplit(strtrim(lead), '.');
part = zeros(1, 3);
for k = 1:min(3, numel(tok))
    part(k) = str2double(tok{k});
end
ref = [1 5 0];
for k = 1:3
    if part(k) ~= ref(k)
        bool = part(k) > ref(k);
        return
    end
end
bool = true;
end
