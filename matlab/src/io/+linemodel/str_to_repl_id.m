function id = str_to_repl_id(str)
% Map replacement strategy string to ReplacementStrategy numeric ID.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
switch upper(str)
    case 'LRU',   id = ReplacementStrategy.LRU;
    case 'FIFO',  id = ReplacementStrategy.FIFO;
    case 'RR',    id = ReplacementStrategy.RR;
    case 'SFIFO', id = ReplacementStrategy.SFIFO;
    case 'HLRU',  id = ReplacementStrategy.HLRU;
    case 'CLIMB', id = ReplacementStrategy.CLIMB;
    case 'QLRU',  id = ReplacementStrategy.QLRU;
    otherwise
        line_error('LINE:input:Format', 'linemodel_load', sprintf('Unrecognized replacement strategy "%s".', str));
end
end
