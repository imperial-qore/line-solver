function [Q,U,R,T,C,X,lG,runtime,totiter,actualmethod] = solver_mva_finite_source_analyzer(sn, options)
% [Q,U,R,T,C,X,LG,RUNTIME,ITER,ACTUALMETHOD] = SOLVER_MVA_FINITE_SOURCE_ANALYZER(SN, OPTIONS)
%
% Finite-source (machine repair) analyzer for the closed single-class model of
% N jobs cycling between a Delay (the operating time of the sources) and one
% FCFS Queue, in the variant SolverMVA.finiteSourceVariant names:
%   'mg1kk' - exponential think time, one server with a general renewal
%             service law (qsys_mg1kk; Takacs 1962)
%   'ddckk' - deterministic think and service times, c servers (qsys_ddckk)
%   'mmckk' - exponential think and service times, c servers (qsys_mmckk)
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

T0 = tic;
totiter = 0;
lG = NaN;
[actualmethod, lst] = SolverMVA.finiteSourceVariant(sn, options.method);
if isempty(actualmethod)
    line_error('LINE:unsupported:Structure', mfilename, 'no finite-source closed form for this model');
end
M = sn.nstations;
Q = zeros(M,1); U = zeros(M,1); R = zeros(M,1); T = zeros(M,1); C = zeros(1,1); X = zeros(1,1);

delay_ist = find(sn.sched == SchedStrategy.INF, 1);
queue_ist = find(sn.sched ~= SchedStrategy.INF, 1);
N = sn.njobs(1);
c = min(sn.nservers(queue_ist), N);
EO = 1 / sn.rates(delay_ist, 1);
ES = 1 / sn.rates(queue_ist, 1);

switch actualmethod
    case 'mg1kk'
        line_debug('Using M/G/1/K/K exact solution (K=%d)', N);
        % means only: the analyzer reads the Takacs means, never the chain
        res = qsys_mg1kk(1/EO, N, lst, ES, true);
    case 'ddckk'
        line_debug('Using D/D/c/K/K exact solution (c=%d, K=%d)', c, N);
        res = qsys_ddckk(EO, ES, c, N);
    case 'mmckk'
        line_debug('Using M/M/c/K/K exact solution (c=%d, K=%d)', c, N);
        res = qsys_mmckk(1/EO, 1/ES, c, N);
end

Xs = res.throughput;
Q(queue_ist,1) = res.meanQueueLength;
R(queue_ist,1) = res.meanSojournTime;
T(queue_ist,1) = Xs;
U(queue_ist,1) = Xs * ES / sn.nservers(queue_ist);
Q(delay_ist,1) = N - res.meanQueueLength;
R(delay_ist,1) = EO;
T(delay_ist,1) = Xs;
U(delay_ist,1) = Q(delay_ist,1);
% one visit to each station per cycle, the reference station being the Delay
C(1,1) = res.meanSojournTime + EO;
X(1,1) = Xs;
runtime = toc(T0);
end
