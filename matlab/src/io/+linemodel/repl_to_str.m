function s = repl_to_str(id)
% Map ReplacementStrategy numeric ID to the wire enum name.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if id == ReplacementStrategy.LRU,   s = 'LRU';
elseif id == ReplacementStrategy.FIFO, s = 'FIFO';
elseif id == ReplacementStrategy.RR, s = 'RR';
elseif id == ReplacementStrategy.SFIFO, s = 'SFIFO';
elseif id == ReplacementStrategy.HLRU, s = 'HLRU';
elseif id == ReplacementStrategy.CLIMB, s = 'CLIMB';
elseif id == ReplacementStrategy.QLRU, s = 'QLRU';
else
    line_error('LINE:input:Model', 'linemodel_save', sprintf('Unrecognized replacement strategy id %d.', id));
end
end
