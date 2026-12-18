function [Q,U,R,T,C,X,lG,runtime,iter,method] = solver_ncld_analyzer(sn, options)
% [Q,U,R,T,C,X,LG,RUNTIME,ITER,METHOD] = SOLVER_NCLD_ANALYZER(QN, OPTIONS)

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
Tstart = tic;
method = options.method;

line_debug('NC load-dependent analyzer starting: method=%s, nstations=%d, nclasses=%d, njobs=%s', method, sn.nstations, sn.nclasses, mat2str(sn.njobs));

% No open-multiserver refusal here: a model that reaches this analyzer carries
% its server counts in sn.lldscaling, either converted by runAnalyzer's 'exact'
% arm or folded by SOLVER_NCLD (ncld_fold_servers), and the mixed route
% (pfqn_ncldmx) is exact on both. SOLVER_NC_ANALYZER keeps the refusal, since
% the Seidmann surrogate it would use is not.

eta = abs(sn.njobs - floor(sn.njobs));
if any(eta>GlobalConstants.FineTol)
    line_debug('Fractional populations detected, using interpolation');
    if any(strcmpi(options.method,{'exact','enum'}))
        line_error('LINE:unsupported:Structure', mfilename,'NC load-dependent solver cannot provide exact solutions for fractional populations.');
    end

    sn_floor = sn; sn_floor.njobs = floor(sn.njobs);
    [Qf,Uf,Rf,Tf,Cf,Xf,lGf,~,iterf] = solver_ncld(sn_floor, options);
    sn_ceil = sn; sn_ceil.njobs = ceil(sn.njobs);
    [Qc,Uc,Rc,Tc,Cc,Xc,lGc,~,iterc,method] = solver_ncld(sn_ceil, options);
    Q = Qf +  eta .* (Qc-Qf);
    U = Uf +  eta .* (Uc-Uf);
    R = Rf +  eta .* (Rc-Rf);
    T = Tf +  eta .* (Tc-Tf);
    C = Cf +  eta .* (Cc-Cf);
    X = Xf +  eta .* (Xc-Xf);
    % lG is interpolated in log space between the floor and the ceiling solve.
    % It used to read lGf + eta.*(lGf-lGc), which extrapolates AWAY from the
    % ceiling (a single queue of demand L gives lG = N*log(L) exactly, and that
    % form returned (floor(N)-eta)*log(L)) and is a vector when several classes
    % are fractional. The weight is the mean fraction over the fractional
    % classes, i.e. the position of sum(N) between sum(floor(N)) and sum(ceil(N)).
    w = mean(eta(eta > GlobalConstants.FineTol));
    lG = lGf + w * (lGc - lGf);
    iter = iterc + iterf;
    line_debug('NC interpolation complete: used %d + %d iterations', iterf, iterc);
else % if integers or open model
    if any(isinf(sn.njobs))
        line_debug('Open/mixed model detected, calling solver_ncld');
    else
        line_debug('Using exact integer populations, calling solver_ncld');
    end
    [Q,U,R,T,C,X,lG,~,iter,method] = solver_ncld(sn, options);
end
runtime = toc(Tstart);
end