function SMMAP = npfqn_traffic_merge_cs(MMAP, prob, config)
% Given a cell array of n MMAPs with arrivals of R classes, produces a new
% MMAP after flow merging  and class switching
% prob((i-1)*R+r,s): prob that a class-r arrival from MMAP i switches to class-s
n = length(MMAP);
[nR,R] = size(prob);
if nR ~= n*R
    line_error('LINE:input:Model', mfilename, sprintf('prob must be (n*R) x R with one R x R block per flow: got %d x %d for %d flows.', nR, R, n));
end

if nargin<3 || isempty(config)
    config = struct();
end
if ~isfield(config,'merge')
    config.merge = 'default';
end
% an absent compress leaves the merged flow as superposed, which is what this
% function always returned
if ~isfield(config,'compress')
    config.compress = 'none';
end

% First let's convert from types to classes
for i=1:n
    P = zeros(R);
    for r=1:R
        for s=1:R
            P(r,s) = prob((i-1)*R+r,s);
        end
    end
    MMAP{i} = mmap_mark(MMAP{i}, P);
end

if n == 1
    SMMAP = MMAP{1};
    return;
else
    switch config.merge
        case {'default','super'}
            SMMAP = MMAP{1};
            for j=2:n
                SMMAP = mmap_super(SMMAP, MMAP{j},'match');
            end
        otherwise
            line_error('LINE:unsupported:Structure', mfilename,'Unsupported configuration for merge.');
    end

    switch config.compress
        case 'none'
            % do nothing
        case 'default'
            SMMAP = mmap_compress(SMMAP);
    end
end
end