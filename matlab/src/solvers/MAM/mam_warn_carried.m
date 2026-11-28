function mam_warn_carried(sn, ist, K, corrSvc)
% MAM_WARN_CARRIED  Name the approximations left at a carried-phase station.
%
% A station whose correlated MAP service is answered through QSYS_MMAPMAP1 has
% every class's service phase carried across that class's own services, so the
% autocorrelation is kept. Two things are still approximate and are said here
% by name rather than left silent:
%
%   - c > 1 servers with K > 1 classes (or a single class whose exact
%     MAP/MAP/c chain was too large): there is no exact multiclass FCFS
%     multiserver analysis, so the station runs on the single-fast-server
%     surrogate (service scaled by 1/c plus a surrogate delay);
%   - a class that DECLARES a non-phase-type law (Det, Uniform, Gamma, Pareto,
%     Weibull, Lognormal, ME): MMAP[K]/G[K]/1, which would read it exactly, takes
%     i.i.d. service only, so next to a correlated class that law is read
%     through its phase-type fit.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

name = sn.nodenames{sn.stationToNode(ist)};
corrNames = strjoin(sn.classnames(corrSvc), ', ');
if sn.nservers(ist) > 1 && K == 1
    line_warning_always(mfilename, ...
        ['Station %s has a correlated MAP service (class %s) at %g servers, and its exact MAP/MAP/c ', ...
        'chain is too large. MAM carries the service phase on the single-fast-server surrogate, ', ...
        'which is an approximation.'], name, corrNames, sn.nservers(ist));
elseif sn.nservers(ist) > 1
    line_warning_always(mfilename, ...
        ['Station %s has a correlated MAP service (class %s) at %g servers with %d classes. ', ...
        'No exact multiclass multiserver analysis exists, so MAM carries each class''s service phase ', ...
        'across its services on the single-fast-server surrogate, which is an approximation.'], ...
        name, corrNames, sn.nservers(ist), K);
end
if isfield(sn, 'procidDeclared') && ~isempty(sn.procidDeclared)
    procid = sn.procidDeclared;
else
    procid = sn.procid;
end
nonPh = [ProcessType.DET, ProcessType.UNIFORM, ProcessType.GAMMA, ...
    ProcessType.PARETO, ProcessType.WEIBULL, ProcessType.LOGLOGISTIC, ProcessType.MASSATORIGIN, ProcessType.LOGNORMAL, ProcessType.ME];
fitted = ismember(procid(ist, 1:K), nonPh) & ~corrSvc;
if any(fitted)
    line_warning_always(mfilename, ...
        ['Station %s mixes a correlated MAP service (class %s) with the non-phase-type service of class %s, ', ...
        'which is read through its phase-type fit: MMAP[K]/G[K]/1 admits only independent service times.'], ...
        name, corrNames, strjoin(sn.classnames(fitted), ', '));
end
end
