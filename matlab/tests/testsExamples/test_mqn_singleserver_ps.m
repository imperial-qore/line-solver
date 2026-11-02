exampleName = 'mqn_singleserver_ps';
% Baseline recorded before SSA's open-model warmup default (2026-10-16): pin no warmup discard.
testSolverConfig = struct('SolverSSA', struct('warmupfrac', 0));
runTestExample;
