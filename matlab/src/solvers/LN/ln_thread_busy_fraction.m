function u = ln_thread_busy_fraction(layer, station_t, UN, TN)
% U = LN_THREAD_BUSY_FRACTION(LAYER, STATION_T, UN, TN)
%
% Busy fraction of a task's threads read from its own layer model LAYER, for
% the LN think-time closure Z = njobs*(1-U)/X. That closure conserves
% throughput across a call only when njobs*U is the mean number of HELD
% threads, sum_r T_r*S_r over c servers, S_r the nominal service mean of the
% task station. Without a rate dependence that is the reported Util. With one
% it is not: a load-, class- or joint-dependent station (server pools lower to
% the joint form) reports Util normalized by its declared peak instead of its
% server count, so a 5-thread task with class-dependence peak [2 1] read
% U = 1.35, abs() folded it and flow balance across the call broke (T0 1.4341
% against E1/E2 1.9489). For such a station the fraction is computed from the
% definition. The dependence lives only in the task's OWN layer: the host layer
% charges the unscaled demands. An infinite server returns the plain row sum,
% a mean number of busy threads. JAR twin: SolverLN.threadBusyFraction (peak
% form, identical for cd/jd); python twin: SolverLN._thread_busy_fraction. See
% _kb/06-solver-catalog.md (LN section).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

% Read off the station object rather than getStruct: a layer is re-parameterised
% every iteration, so its struct is stale and a refresh per task per iteration
% would dominate the run.
st = layer.stations{station_t};
c = st.numberOfServers;
hasDep = ~isempty(st.lldScaling) || ~isempty(st.lcdScaling) || ~isempty(st.ljdScaling);
if ~hasDep || isinf(c) || c <= 0
    u = sum(UN(station_t,:),2);
    return
end
busy = 0;
for r = 1:size(TN,2)
    x = TN(station_t, r);
    if isnan(x) || x <= 0
        continue
    end
    d = st.getService(layer.classes{r});
    if isempty(d)
        continue
    end
    s = d.getMean();
    if isfinite(s)
        busy = busy + x * s;
    end
end
u = busy / c;
end
