function ctmc_refuse_nonmarkov(sn)
% CTMC_REFUSE_NONMARKOV(SN) refuse a law that config.nonmkv='none' left without
% a phase-type representation.
%
% sn_nonmarkov_toph returns early under 'none', so a Gamma, Weibull, Det, ...
% reaches the CTMC as its raw parameters. The generator has no phases to
% enumerate for it, so the law is refused by its FeatureSet name
% (LINE:unsupported:Gamma, ...) instead of being solved as something else.
% The same rule holds in the JAR, python and C++ CTMC.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

markovianTypes = [ProcessType.EXP, ProcessType.ERLANG, ProcessType.HYPEREXP, ...
                  ProcessType.PH, ProcessType.APH, ProcessType.MAP, ...
                  ProcessType.DMAP, ProcessType.MMAP, ProcessType.MPH, ...
                  ProcessType.BMAP, ... % Markovian batches, as in sn_nonmarkov_toph
                  ProcessType.ME, ProcessType.RAP, ...
                  ProcessType.COXIAN, ProcessType.COX2, ProcessType.MMPP2, ...
                  ProcessType.IMMEDIATE, ProcessType.DISABLED];
for ist = 1:sn.nstations
    for r = 1:sn.nclasses
        procType = sn.procid(ist, r);
        if isnan(procType) || any(procType == markovianTypes) ...
                || procType == ProcessType.NHPP || procType == ProcessType.MAPT ...
                || procType == ProcessType.PHT || ProcessType.isMarkedSchedule(procType)
            continue;
        end
        nm = ProcessType.toText(procType);
        line_error(['LINE:unsupported:' nm], mfilename, sprintf(['config.nonmkv=''none'' leaves the %s ' ...
            'service of class ''%s'' at station ''%s'' without a phase-type representation, which a ' ...
            'CTMC cannot carry; use nonmkv=''bernstein'' or declare a phase-type law.'], ...
            nm, sn.classnames{r}, sn.nodenames{sn.stationToNode(ist)}));
    end
end
if isfield(sn, 'nodeparam') && ~isempty(sn.nodeparam)
    for ind = 1:sn.nnodes
        if ind > length(sn.nodeparam) || isempty(sn.nodeparam{ind}) || sn.nodetype(ind) ~= NodeType.Transition
            continue;
        end
        nparam = sn.nodeparam{ind};
        for m = 1:nparam.nmodes
            if length(nparam.firingphases) >= m && ~isnan(nparam.firingphases(m)) && nparam.firingphases(m) > 0
                continue;
            end
            procidT = nparam.firingprocid(m);
            if isnan(procidT) || any(procidT == markovianTypes)
                continue;
            end
            nm = ProcessType.toText(procidT);
            line_error(['LINE:unsupported:' nm], mfilename, sprintf(['config.nonmkv=''none'' leaves the %s ' ...
                'firing law of mode %d of transition ''%s'' without a phase-type representation, which a ' ...
                'CTMC cannot carry; use nonmkv=''bernstein'' or declare a phase-type law.'], ...
                nm, m, sn.nodenames{ind}));
        end
    end
end
end
