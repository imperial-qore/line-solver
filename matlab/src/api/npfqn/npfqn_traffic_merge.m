function SMMAP = npfqn_traffic_merge(MMAP, config)
%Given a cell array of n MMAPs with arrivals of R classes, produces a new
%MMAP after flow merging
empty = cellfun(@isempty, MMAP);
MMAP(empty)=[];
n = length(MMAP);

if nargin<2%~exist('config','var')
    config = struct('merge','default');
end

if n == 1
    SMMAP = MMAP{1};
    return;
else
    switch config.merge
        case {'default','super'}
            SMMAP = MMAP{1};
            for j=2:n
                if ~isempty(MMAP{j})
                    SMMAP = mmap_super(SMMAP, MMAP{j},'match');
                end
            end
        case 'mixture'
            SMMAP = MMAP{1};
            for j=2:n
                if ~isempty(MMAP{j})
                    SMMAP = mmap_super(SMMAP, MMAP{j},'match');
                    if mmap_isfeasible(SMMAP)
                        SMMAP = mmap_mixture_fit_mmap(SMMAP);
                    end
                end
            end
        case 'interpos'
            FLOW = {};
            for j=1:n
                if ~isempty(MMAP{j})
                    FLOW{end+1} = m3pp2m_fitc_theoretical(MMAP{j}, 'exact_delta', 1, 1e6);
                end
            end
            SMMAP = m3pp2m_interleave(FLOW);
            % the interleave concatenates the class lists of its flows, while mark k
            % of every flow is class k: fold like marks together, as 'match' does
            R = length(FLOW{1}) - 2;
            if any(cellfun(@(f) length(f) - 2 ~= R, FLOW))
                line_error('LINE:input:Model', mfilename, 'Merged flows carry different numbers of classes.');
            end
            folded = SMMAP(1:2);
            for k = 1:R
                folded{2+k} = SMMAP{2+k};
                for j = 2:length(FLOW)
                    folded{2+k} = folded{2+k} + SMMAP{2+(j-1)*R+k};
                end
            end
            SMMAP = folded;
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
SMMAP = mmap_normalize(SMMAP);
end
