function id = str_to_sched_id(str)
% Map a wire scheduling enum name to a SchedStrategy numeric ID.
%
% SchedStrategy.fromText case-folds and resolves the FCFSPRIO/HOL, LAS/FB and
% SET/SETF aliases, and errors on an unknown name. Do not reintroduce a
% hand-rolled whitelist here: the previous one covered 23 of 40 strategies,
% silently degraded the rest to FCFS, and lacked the PAS/OI cases that
% linemodel_save itself emits.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if iscell(str)
    str = str{1};
end
switch upper(str)
    case 'RAND'
        % Legacy alias kept for files written before SIRO was named: JMT calls
        % the same discipline "RAND". Not a SchedStrategy.fromText case.
        id = SchedStrategy.SIRO;
    otherwise
        id = SchedStrategy.fromText(lower(char(str)));
end
end
