function k = cd_state_key(n)
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
k = strjoin(arrayfun(@(x) sprintf('%d', x), n(:)', 'UniformOutput', false), ',');
end
