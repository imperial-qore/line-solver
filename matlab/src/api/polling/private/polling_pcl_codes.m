function code = polling_pcl_codes(disc,n)
% CODE = POLLING_PCL_CODES(DISC,N)
%
% Map per-queue disciplines to the pseudo-conservation-law classes
% 'E' (exhaustive), 'G' (gated), 'L' (1-limited) and 'D' (decrementing).
% DISC is a PollingType id, a character, or a cell array of either.
% K-limited and G-limited entries must be given as {PollingType.X, K} with
% K=1; K>1 has no pseudo-conservation law of this form.

if ~iscell(disc) || (numel(disc)==2 && isnumeric(disc{1}) && isnumeric(disc{2}) && n~=2)
    disc = repmat({disc},1,n);
end
if numel(disc) ~= n
    line_error(mfilename,'polling_pcl: DISC must give one discipline per queue.');
end
code = repmat('E',1,n);
for i=1:n
    d = disc{i};
    K = 1;
    if iscell(d)
        K = d{2};
        d = d{1};
    end
    if ischar(d)
        c = upper(d(1));
    else
        switch d
            case PollingType.EXHAUSTIVE
                c = 'E';
            case PollingType.GATED
                c = 'G';
            case {PollingType.KLIMITED, PollingType.GLIMITED}
                c = 'L';
            case PollingType.DECREMENTING
                c = 'D';
            otherwise
                c = '?';
        end
    end
    if ~any(c=='EGLD')
        line_error(mfilename,'polling_pcl: unsupported discipline.');
    end
    if c=='L' && K~=1
        line_error(mfilename,['polling_pcl: no pseudo-conservation law of this form ' ...
            'is known for limited service with K>1.']);
    end
    code(i) = c;
end
end
