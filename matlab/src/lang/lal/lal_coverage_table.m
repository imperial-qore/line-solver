function T = lal_coverage_table()
% T = LAL_COVERAGE_TABLE() coverage matrix of LAL against the features LINE declares
%
% MATLAB port of line_solver.lal.coverage.coverage_table. LAL captures ALL
% and ONLY the Markovian models LINE declares; this table is the checked-in
% record of that claim, one row per feature, so that a feature LINE gains
% and LAL does not cover shows up as a missing row rather than as a silent
% gap. Columns:
%   Family, Feature  what LINE declares;
%   Status           'accepted', 'refused' (outside the Markovian scope, with
%                    LINE:unsupported:NonMarkovian or the named error) or
%                    'gap' (Markovian, but not yet expressible);
%   Hand             expressible by hand-declared agents;
%   Embedded         expressible by embedding the LINE object;
%   Solvers          LAL solver paths that interpret it;
%   Reason           the refusal or gap reason.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
ALL = 'CTMC, SSA(serial)';
rows = cell(0, 7);
    function add(family, feature, status, hand, embedded, solvers, reason)
        if nargin < 7, reason = ''; end
        rows(end+1, :) = {family, feature, status, hand, embedded, solvers, reason};
    end

% --- laws
% MMPP is the MAP (Q - diag(lambda), diag(lambda)) and MarkedMMPP the MMAP with
% diagonal marked blocks; each is stored, gated and solved as that process.
laws = {'Exp', 'Erlang', 'HyperExp', 'PH', 'APH', 'Coxian', 'Cox2', 'MAP', 'MMPP2', 'MMPP', ...
    'MarkedMAP (MMAP)', 'MarkedMMPP', 'MPH'};
for k = 1:numel(laws)
    add('Law', laws{k}, 'accepted', 'yes (phases as states)', 'yes', [ALL ', MAM where recognized']);
end
add('Law', 'BMAP (arrivals)', 'accepted', 'yes (phases as states)', 'yes', ALL, ...
    ['a batch arc departs the Source once per job and lands each job where it is routed; a BMAP ' ...
    'service (bulk server) is refused by SolverCTMC']);
add('Law', 'Immediate', 'accepted', 'yes (immediate action)', 'yes', ALL, 'zero-time: vanishing states are eliminated');
add('Law', 'Disabled', 'accepted', 'yes (no transition)', 'yes', ALL);
laws = {'Det', 'Uniform', 'Gamma', 'Pareto', 'Weibull', 'Lognormal', 'LogLogistic', 'Normal', ...
    'Expolynomial', 'MassAtOrigin', 'Defective', 'Prior', 'MultivariateNormal'};
for k = 1:numel(laws)
    add('Law', laws{k}, 'refused', 'no', 'no', '', 'non-Markovian holding time');
end
laws = {'ME', 'CME', 'RAP'};
for k = 1:numel(laws)
    add('Law', laws{k}, 'refused', 'no', 'no', '', 'matrix-exponential law with no CTMC representation in general');
end
laws = {'DMAP', 'MMDP', 'MMDP2'};
for k = 1:numel(laws)
    add('Law', laws{k}, 'refused', 'no', 'no', '', 'discrete-time process');
end
laws = {'NHPP', 'NNPP', 'MAPt', 'PHt', 'MMAPt', 'MPHt', 'BMMAPt'};
for k = 1:numel(laws)
    add('Law', laws{k}, 'refused', 'no', 'no', '', 'time-inhomogeneous process');
end
laws = {'Geometric', 'Binomial', 'NegBinomial', 'Poisson', 'Zipf', 'Empirical', 'Bernoulli', ...
    'DiscreteUniform', 'DiscreteSampler', 'EmpiricalCdf'};
for k = 1:numel(laws)
    add('Law', [laws{k} ' (holding time or batch size)'], 'refused', 'no', 'no', '', ...
        'discrete law; accepted only as a cache popularity or fork task count');
end
add('Law', 'Replayer, Trace', 'refused', 'no', 'no', '', 'trace-driven');

% --- network nodes and features
nodes = {'Source', 'Sink', 'Queue', 'Delay', 'Router', 'ClassSwitch', 'Fork', 'Join', 'Cache', 'Place', ...
    'Transition', 'Logger'};
for k = 1:numel(nodes)
    add('Node', nodes{k}, 'accepted', 'yes (agents with typed state)', 'yes, one agent per node', ALL, ...
        'non-stateful nodes are agents on the routing paths they lie on (sn.rtnodes)');
end
scheds = {'FCFS', 'LCFS', 'LCFSPR', 'LCFSPI', 'PS', 'DPS', 'GPS', 'INF', 'RAND/SIRO', 'HOL', 'SEPT', 'LEPT', ...
    'POLLING', 'LPS', 'PSPRIO/DPSPRIO/GPSPRIO', 'FCFS/LCFS priority and preemptive variants', ...
    'PAS/OI', 'RR', 'EXT (at a Source)'};
for k = 1:numel(scheds)
    add('Scheduling', scheds{k}, 'accepted', 'yes', 'yes', ALL);
end
scheds = {'EDD', 'EDF', 'SETF', 'FSP'};
for k = 1:numel(scheds)
    add('Scheduling', scheds{k}, 'refused', 'no', 'no', '', ...
        'deadline/elapsed-time policies need a per-job clock outside a memoryless CTMC');
end
scheds = {'SJF', 'LJF', 'SRPT', 'SRPTPRIO', 'PSJF', 'LRPT', 'FB/LAS'};
for k = 1:numel(scheds)
    add('Scheduling', scheds{k}, 'refused', 'no', 'no', '', ...
        ['size-based policies order jobs by their size, remaining or attained service, a per-job ' ...
        'quantity outside a memoryless CTMC; SolverCTMC refuses them in every codebase']);
end
routings = {'PROB', 'RAND', 'RROBIN', 'WRROBIN', 'JSQ', 'SQ', 'SDR', 'FIRING', 'DISABLED'};
for k = 1:numel(routings)
    add('Routing', routings{k}, 'accepted', 'yes (functional weights for state-dependent rules)', 'yes', ALL);
end
features = {'finite capacity, drop rules (DROP, BAS, BBS, RSRD, WAITQ)', ...
    'multiserver, heterogeneous servers', 'load/class/joint/global dependence', ...
    'class priorities', 'reneging (Exp patience)', 'retrial (Exp, unlimited)', 'balking', ...
    'breakdown and repair', 'polling (switchover)', 'switchover times', ...
    'negative signals and catastrophes', 'immediate feedback', 'marked arrivals (MMAP)', ...
    'cache replacement RR/FIFO/SFIFO/LRU/HLRU/CLIMB/QLRU, item sizes, retrieval', ...
    'fork-join (closed classes)', 'Petri-net modes, inhibitors, priorities, weights, firing-rate dependence'};
for k = 1:numel(features)
    add('Network feature', features{k}, 'accepted', 'yes', 'yes', ALL);
end
add('Network feature', 'finite capacity regions (DROP or WAITQ)', 'accepted', 'yes', 'yes', ALL, ...
    ['read from SolverCTMC''s augmented region generator: a refused job''s arc carries its departure but ' ...
    'no arrival, and a release carries the arrival of each job it lets in']);
add('Network feature', 'fork-join with open classes, quorum or partial joins', 'accepted', 'yes', 'yes', ALL, ...
    ['a partial join fires on its quorum; an open chain through a Fork is truncated at the cutoff, ' ...
    'which is how many fork-join jobs may be in progress at once']);
add('Network feature', 'server parallelism (FCFS)', 'accepted', 'yes', 'yes', ALL, ...
    'a class-r job holds n_r servers for its whole service; head-of-line jobs start while they fit');
add('Network feature', 'setup and delay-off (FCFS)', 'accepted', 'yes', 'yes', ALL, ...
    ['servers are OFF, in SETUP, ACTIVE or in DELAYOFF, with SETUP and DELAYOFF clock actions; ' ...
    'SolverCTMC serves it at FCFS stations']);
add('Network feature', 'retrial with an attempt limit (open class, LINEAR policy)', 'accepted', 'yes', 'yes', ALL, ...
    'the orbit is split by the retries each job has failed; a job failing its last allowed retry is lost');
add('Network feature', 'batch arrivals (Source.setArrivalBatch)', 'refused', 'no', 'no', '', ...
    'discrete batch-size law (a BMAP expresses Markovian batches)');
add('Network feature', 'fluid places and transitions', 'refused', 'no', 'no', '', 'fluid, not a CTMC');
add('Network feature', 'Markovian features SolverCTMC refuses', 'gap', 'case by case', 'no', '', ...
    'the embedding reads SolverCTMC''s generator, so its refusal is the embedding''s');

% --- other families
add('Family', 'Environment (competing PH clocks, kernel arcs)', 'accepted', 'yes', 'yes', ALL, ...
    'reset: keep, queue-length maps (clear, callables), resetStateFun');
add('Family', 'Environment with a non-Markovian holding law', 'refused', 'no', 'no', '', 'semi-Markov');
add('Family', 'LayeredNetwork (infinite-server tasks)', 'accepted', 'yes', 'yes, through LQN2QN', ALL, ...
    'LINE''s own LQN2QN translation; what it refuses, LAL refuses');
add('Family', 'LayeredNetwork with a finite task multiplicity', 'accepted', 'yes', 'yes, through LQN2QN', ALL, ...
    ['LQN2QN admits a finite-multiplicity task through a WAITQ finite capacity region, which embeds ' ...
    '(see the finite capacity regions row)']);
add('Family', 'MarkovProcess', 'accepted', 'yes', 'yes, one agent', ALL);
add('Family', 'MarkovChain', 'accepted', 'yes (discrete-time agent)', 'yes, one agent', 'CTMC', ...
    'one part only; throughputs are per-step frequencies; SSA refuses it');
add('Family', 'Workflow (series-parallel)', 'accepted', 'yes', 'yes, labelled by activity', ALL);
add('Family', 'Workflow (not series-parallel)', 'accepted', 'yes', 'yes, completion events only', ALL, ...
    'LINE''s block reduction does not attribute phases to activities');

T = cell2table(rows, 'VariableNames', {'Family', 'Feature', 'Status', 'Hand', 'Embedded', 'Solvers', 'Reason'});
end
