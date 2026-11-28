function [ok, reason, errid] = fluid_ddpp_admits(sn, options)
% [OK, REASON, ERRID] = FLUID_DDPP_ADMITS(SN, OPTIONS)
%
% @brief The model class of the refined mean-field method 'ddpp', decided
% statically (before the fixed point is solved).
%
% SOLVER_FLUID_DDPP expands the stationary mean of a density-dependent
% population process whose size N is the total CLOSED population. What it
% admits is what that family is defined for:
%
%   closed classes only     an open class has no population to scale, and a
%                           stable open fixed point is unsaturated, where the
%                           drift is linear and the correction is zero anyway
%   INF, PS, FCFS stations  the rate of coordinate a is x_a*min(1,c/X_i);
%                           FCFS only with exponential service at one rate for
%                           every class, where its stationary counts are those
%                           of PS (BCMP), so the PS chain is the right family
%   renewal PH service      any phase count, read from sn.proc after
%                           sn_nonmarkov_toph
%   steady state            the expansion is of the stationary mean, so a finite
%                           options.timespan is refused
%
% Load dependence, time-varying rates and the coordinate cap
% (options.config.moment_maxstate, default 200, the cap the moment methods use)
% are refused too. Everything else (DPS, GPS, HOL, SIRO, LCFS, caches,
% fork-join, Petri nets, MAP service) is withdrawn from the method feature set
% in SolverFLD.getMethodFeatureSet, and is also refused here so a direct call of
% the analyzer cannot reach it.
%
% @param sn NetworkStruct after sn_nonmarkov_toph
% @param options solver options
% @return ok true when 'ddpp' can answer the model
% @return reason the refusal, '' when OK
% @return errid the LINE:<category>:<kind> identifier of the refusal

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

ok = false;
reason = '';
errid = '';

if any(sn.nodetype == NodeType.Transition) || any(sn.nodetype == NodeType.Place)
    errid = 'LINE:unsupported:Transition';
    reason = 'The ''ddpp'' method has no drift for a stochastic Petri net. Use options.method=''dae''.';
    return
end
if any(sn.nodetype == NodeType.Cache)
    errid = 'LINE:unsupported:Cache';
    reason = 'The ''ddpp'' method does not support caching stations. Use options.method=''rmf''.';
    return
end
if any(sn.nodetype == NodeType.Fork) || any(sn.nodetype == NodeType.Join)
    errid = 'LINE:unsupported:Fork';
    reason = 'The ''ddpp'' method does not support fork-join models.';
    return
end
if sn_has_open_classes(sn)
    errid = 'LINE:unsupported:OpenClass';
    reason = ['The ''ddpp'' method supports closed models only: its system size N is the total ' ...
        'closed population. Use options.method=''minnormal'' for open or mixed models.'];
    return
end
if isfinite(options.timespan(2))
    errid = 'LINE:unsupported:Analysis';
    reason = ['The ''ddpp'' method corrects the STATIONARY mean only, so it has no transient. ' ...
        'Leave options.timespan(2) infinite, or use options.method=''matrix'' for a trajectory.'];
    return
end
if isfield(options,'config') && ((isfield(options.config,'rate_traj') && ~isempty(options.config.rate_traj)) ...
        || (isfield(options.config,'nhpp_sched') && ~isempty(options.config.nhpp_sched)))
    errid = 'LINE:unsupported:Analysis';
    reason = 'The ''ddpp'' method needs an autonomous drift, but options.config makes the rates time-varying.';
    return
end
if isfield(sn,'lldscaling') && ~isempty(sn.lldscaling) && any(abs(sn.lldscaling(:)-1) > GlobalConstants.Zero)
    errid = 'LINE:unsupported:LoadDependence';
    reason = 'The ''ddpp'' method does not evaluate load dependence. Use options.method=''closing''.';
    return
end

nstate = 0;
for ist = 1:sn.nstations
    sched = sn.sched(ist);
    if ~(sched == SchedStrategy.INF || sched == SchedStrategy.PS || sched == SchedStrategy.FCFS)
        errid = ['LINE:unsupported:', SchedStrategy.toFeature(sched)];
        reason = sprintf(['The ''ddpp'' method supports INF, PS and FCFS stations only, and station %d ' ...
            'uses %s.'], ist, SchedStrategy.toText(sched));
        return
    end
    fcfsRate = NaN;
    for r = 1:sn.nclasses
        if isnan(sn.rates(ist,r)) || sn.phases(ist,r) == 0 || isempty(sn.proc{ist}{r})
            continue
        end
        if isfield(sn,'procid') && any(sn.procid(ist,r) == [ProcessType.MAP, ProcessType.MMPP2, ...
                ProcessType.NHPP, ProcessType.MAPT, ProcessType.PHT])
            errid = 'LINE:unsupported:Distribution';
            reason = sprintf(['The ''ddpp'' method needs a renewal phase-type service, and class %d at ' ...
                'station %d has a %s process.'], r, ist, ProcessType.toText(sn.procid(ist,r)));
            return
        end
        nph = size(sn.proc{ist}{r}{1},1);
        nstate = nstate + nph;
        if sched == SchedStrategy.FCFS
            if nph > 1
                errid = 'LINE:unsupported:SchedStrategy_FCFS';
                reason = sprintf(['The ''ddpp'' method takes an FCFS station only with exponential ' ...
                    'service, where its stationary counts are those of PS, and class %d at station %d ' ...
                    'has a %d-phase service.'], r, ist, nph);
                return
            end
            if isnan(fcfsRate)
                fcfsRate = sn.rates(ist,r);
            elseif abs(sn.rates(ist,r) - fcfsRate) > 1e-10 * max(1, fcfsRate)
                errid = 'LINE:unsupported:SchedStrategy_FCFS';
                reason = sprintf(['The ''ddpp'' method takes an FCFS station only with one service rate ' ...
                    'for every class, where its stationary counts are those of PS, and station %d ' ...
                    'serves at rates %g and %g.'], ist, fcfsRate, sn.rates(ist,r));
                return
            end
        end
    end
end

maxstate = 200;
if isfield(options,'config') && isfield(options.config,'moment_maxstate') ...
        && ~isempty(options.config.moment_maxstate)
    maxstate = options.config.moment_maxstate;
end
if nstate > maxstate
    errid = 'LINE:numerical:StateSpace';
    reason = sprintf(['The phase-resolved state has %d coordinates, above the moment_maxstate limit ' ...
        'of %d that bounds the Lyapunov solve.'], nstate, maxstate);
    return
end

ok = true;
end
