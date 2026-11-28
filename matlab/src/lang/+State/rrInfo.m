function rinfo = rrInfo(sn, ind)
% RINFO = RRINFO(SN, IND)
%
% Derived description of the round-robin (SchedStrategy.RR) node block at the
% station of node IND. Returns [] when the node is not an RR station.
%
% An RR station keeps the FCFS preempt-resume layout [buffer | server | vars]
% (the buffer holds right-aligned (class, phase) pairs, the oldest job on the
% right) and adds, in the shared node-block column group nvars(ind,2*R+1), the
% joint counts m(r,k,q) of the class-r jobs IN SERVICE whose service is in
% phase k and whose current time slice (quantum) is in phase q. The block is
% laid out class by class, service phase by service phase:
%
%   col(r,k,q) = off(r) + (k-1)*Q(r) + q,   off(r) = sum_{s<r} K(s)*Q(s)
%
% with K(r) the service phases and Q(r) the quantum phases of class r. The
% server counts of the layout are sum_q m(r,k,q); the block refines them.
%
% Fields:
%   K, Q        1xR service and quantum phase counts
%   off         1xR block offset of each class
%   width       number of block columns, sum(K.*Q)
%   qT, qt      1xR cells: quantum sub-generator D0 (QxQ) and exit-rate column
%               vector -D0*1 (Qx1); the expiry restarts nothing, since a new
%               quantum is drawn from qa at the next entry into service
%   qa          1xR cells: quantum initial probability vector (1xQ)
%   markovian   1xR logical, false for a quantum with no renewal phase-type
%               form (Det, Uniform, MAP, ME, ...), which only simulation solves; such a quantum is
%               sized as one placeholder phase so the model still builds

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

rinfo = [];
if ~sn.isstation(ind)
    return
end
ist = sn.nodeToStation(ind);
if sn.sched(ist) ~= SchedStrategy.RR
    return
end
np = sn.nodeparam{ind};
if ~isempty(np) && iscell(np) && ~isempty(np{1}) && isfield(np{1},'rrinfo')
    rinfo = np{1}.rrinfo;
    return
end

R = sn.nclasses;
rinfo.K = zeros(1,R);
rinfo.Q = ones(1,R);
rinfo.qT = cell(1,R);
rinfo.qt = cell(1,R);
rinfo.qa = cell(1,R);
rinfo.markovian = true(1,R);
for r=1:R
    if isempty(sn.proc{ist}{r})
        rinfo.K(r) = 1;
    else
        rinfo.K(r) = length(sn.proc{ist}{r}{1});
    end
    if isempty(np) || numel(np) < r || isempty(np{r}) || ~isfield(np{r},'rrQuantum')
        line_error('LINE:input:Model', mfilename, sprintf('Round-robin station %s has no quantum for class %d.', sn.nodenames{ind}, r));
    end
    procid = np{r}.rrQuantumProcId;
    proc = np{r}.rrQuantum;
    % Only a renewal phase-type quantum has a state-space form: a MAP or
    % MMPP2 would carry a phase across quanta, and ME/RAP have no
    % probabilistic phases.
    isPH = ismember(procid, [ProcessType.EXP, ProcessType.ERLANG, ProcessType.HYPEREXP, ...
        ProcessType.PH, ProcessType.APH, ProcessType.COXIAN, ProcessType.COX2]);
    if ~isPH || ~iscell(proc) || numel(proc) < 2
        rinfo.markovian(r) = false;
        rinfo.Q(r) = 1;
        rinfo.qT{r} = -1;
        rinfo.qt{r} = 1;
        rinfo.qa{r} = 1;
        continue
    end
    D0 = proc{1};
    rinfo.Q(r) = size(D0,1);
    rinfo.qT{r} = D0;
    rinfo.qt{r} = -sum(D0,2);
    rinfo.qa{r} = map_pie(proc);
end
rinfo.off = [0, cumsum(rinfo.K(1:end-1).*rinfo.Q(1:end-1))];
rinfo.width = sum(rinfo.K.*rinfo.Q);
end
