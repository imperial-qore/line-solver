function [q, u, x] = ssa_tran_observe(sn, t, path, states, rates)
% Observe the state held at each grid point and its instantaneous departure rate.
if isempty(path{1}) || path{1}(end) <= t(end)
    line_error('LINE:input:Option', mfilename, 'SSA path did not reach the transient horizon. Increase events or the timeout.');
end
rows = zeros(numel(t), 1);
j = 1;
for p = 1:numel(t)
    while path{1}(j) <= t(p)
        j = j + 1;
    end
    rows(p) = j;
end
q = zeros(numel(t), sn.nstations, sn.nclasses);
u = q;
x = q;
sharing = [SchedStrategy.PS, SchedStrategy.PSPRIO, SchedStrategy.DPS, ...
    SchedStrategy.DPSPRIO, SchedStrategy.GPS, SchedStrategy.GPSPRIO];
for i = 1:sn.nstations
    ind = sn.stationToNode(i);
    sf = sn.stationToStateful(i);
    if ~isfinite(sf) || sf < 1
        continue
    end
    x(:,i,:) = rates(states(rows),sf,:);
    if sn.sched(i) == SchedStrategy.EXT
        continue
    end
    [~, jobs, busy] = State.toMarginal(sn, ind, path{1+sf}(rows,:));
    q(:,i,:) = reshape(jobs, numel(t), 1, sn.nclasses);
    if sn.sched(i) == SchedStrategy.INF
        busy = jobs;
    elseif ismember(sn.sched(i), sharing)
        busy = jobs;
        if ismember(sn.sched(i), [SchedStrategy.PSPRIO, SchedStrategy.DPSPRIO, SchedStrategy.GPSPRIO])
            for p = find(sum(jobs,2) > sn.nservers(i))'
                priority = min(sn.classprio(jobs(p,:) > 0));
                busy(p, sn.classprio ~= priority) = 0;
            end
        end
        if ismember(sn.sched(i), [SchedStrategy.PS, SchedStrategy.PSPRIO])
            busy = busy ./ max(sn.nservers(i), sum(busy,2));
        else
            if ismember(sn.sched(i), [SchedStrategy.GPS, SchedStrategy.GPSPRIO])
                busy = double(busy > 0);
            end
            busy = busy .* sn.schedparam(i,:);
            total = sum(busy,2);
            total(total == 0) = 1;
            busy = busy ./ total;
        end
    elseif isfinite(sn.nservers(i)) && sn.nservers(i) > 0
        busy = busy / sn.nservers(i);
    end
    u(:,i,:) = reshape(busy, numel(t), 1, sn.nclasses);
end
end
