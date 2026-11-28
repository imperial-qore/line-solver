function [reason, errId] = jmt150Refusal(sn, method, version)
% [REASON, ERRID] = JMT150REFUSAL(SN, METHOD, VERSION)
%
% What JMT 1.5.0 and later simulate WRONGLY, worded as a refusal. REASON is ''
% for a release before 1.5.0 and for every jmva method, which 1.5.0 solves as
% before. 1.5.0's PreemptiveServer serves the jobs non-preemptively and lacks
% the PI strategies, and its Cache never routes a job to the hit class.
% ERRID is LINE:unsupported:SchedStrategy_<NAME> or LINE:unsupported:Cache.
% Twin of the JAR's SolverJMT.jmt150Refusal, Python's handler.jmt150_refusal
% and C++ jmt::jmt150_refusal.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

reason = '';
errId = '';
if ~jmtIsAtLeast150(version)
    return
end
method = char(method);
if startsWith(method, 'jmva') || startsWith(method, 'jmt.jmva')
    return
end
preemptive = [SchedStrategy.SRPT, SchedStrategy.SRPTPRIO, ...
    SchedStrategy.LCFSPR, SchedStrategy.LCFSPRPRIO, SchedStrategy.LCFSPI, SchedStrategy.LCFSPIPRIO, ...
    SchedStrategy.FCFSPR, SchedStrategy.FCFSPRPRIO, SchedStrategy.FCFSPI, SchedStrategy.FCFSPIPRIO, ...
    SchedStrategy.EDF];
for ist = 1:sn.nstations
    if any(sn.sched(ist) == preemptive)
        name = SchedStrategy.toText(sn.sched(ist));
        reason = sprintf(['Station %s uses %s scheduling, which JMT %s does not simulate correctly: ' ...
            'its PreemptiveServer serves the jobs non-preemptively (and the FCFS-PI/LCFS-PI strategies ' ...
            'are missing), so the result would describe a different discipline. Use the JMT.jar shipped ' ...
            'with LINE (setJMTJarPath), or SolverSSA, SolverLDES or SolverCTMC.'], ...
            sn.nodenames{sn.stationToNode(ist)}, lower(name), version);
        errId = ['LINE:unsupported:', SchedStrategy.toFeature(sn.sched(ist))];
        return
    end
end
for ind = find(sn.nodetype(:)' == NodeType.Cache)
    reason = sprintf(['Node %s is a Cache, which JMT %s does not simulate correctly: its cache never ' ...
        'routes a job to the hit class, so hit rates and hit/miss throughputs come back as zero, and a ' ...
        'closed cache model does not terminate. Use the JMT.jar shipped with LINE (setJMTJarPath), or ' ...
        'SolverLDES, SolverSSA, SolverNC or SolverMVA.'], sn.nodenames{ind}, version);
    errId = 'LINE:unsupported:Cache';
    return
end
end
