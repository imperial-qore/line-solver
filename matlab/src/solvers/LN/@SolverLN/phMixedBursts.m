function tf = phMixedBursts(self)
% TF = PHMIXEDBURSTS() True when some task that does not share its threads is
% reached in call bursts of different sizes
%
% 'srvn.ph' folds the calls an invocation makes to a server into ONE service
% law, so the server layer queues a whole burst as one visit. A real caller
% returns to the queue after every reply, so at a server that serves in arrival
% order (FCFS, LCFS, SIRO, HOL) the two differ as soon as the bursts differ: a
% caller making a single call then waits behind the whole burst of another
% rather than behind one of its calls. On 1 + 3 callers making 1 and 3 calls of
% mean 0.1 to a one-thread FCFS task, the encoding gave X1 = 0.987 against LDES
% 2.141, while 'srvn.cs', which carries the calls as visits, gave 2.139. Equal
% bursts (3 and 3) and a PS task agree under both encodings, so the 'srvn'
% alias takes 'srvn.cs' only here.
%
% A burst is the expected number of synchronous calls ONE invocation of a
% caller ENTRY makes to the task, from the static execution counts of its
% workflow; a caller task whose entries make different numbers of calls is a
% mixed burst as well, since the encoding mixes them into one class. Read after
% buildLayersPH(self,'probe'), which composes the workflows into self.ph.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

tf = false;
lqn = self.lqn;
sharing = [SchedStrategy.INF, SchedStrategy.REF, SchedStrategy.PS, SchedStrategy.DPS, ...
    SchedStrategy.GPS, SchedStrategy.PSPRIO, SchedStrategy.DPSPRIO, SchedStrategy.GPSPRIO];
for t = 1:lqn.ntasks
    tidx = lqn.tshift + t;
    if self.ignore(tidx) || lqn.isref(tidx) || any(lqn.sched(tidx) == sharing) ...
            || ~isfinite(lqn.mult(tidx))
        continue
    end
    bmin = Inf;
    bmax = 0;
    for e = 1:lqn.nentries
        eidx = lqn.eshift + e;
        ex = self.ph.execs{eidx};
        if isempty(ex)
            continue
        end
        b = 0;
        for aidx = lqn.actsof{eidx}
            for cidx = lqn.callsof{aidx}
                if lqn.calltype(cidx) == CallType.SYNC && lqn.parent(lqn.callpair(cidx,2)) == tidx
                    b = b + ex(aidx) * lqn.callproc_mean(cidx);
                end
            end
        end
        if b > GlobalConstants.FineTol
            bmin = min(bmin, b);
            bmax = max(bmax, b);
        end
    end
    if bmax > 0 && bmax - bmin > GlobalConstants.CoarseTol * bmax
        tf = true;
        return
    end
end
end
