function avg = lal_mam_native_avg_table(network, options)
% AVG = LAL_MAM_NATIVE_AVG_TABLE(NETWORK, OPTIONS)
%
% Station average table of the native SolverMAM on the Network NETWORK that a
% LAL network decomposition lowers to (lal_map_network_solve,
% lal_marked_network_solve). It is SolverMAM(NETWORK, OPTIONS).getAvgTable()
% and nothing more. It is a separate file so that the single point where a
% LAL decomposition hands its lowered network to the native solver can be
% replaced, by shadowing this function from a folder earlier on the path, the
% way Python's tests monkeypatch SolverMAM.getAvgTable: the callers' own
% check that the native result preserves the station traffic rate is then
% testable (test_network_lowering_refuses_native_loss_of_throughput).
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
avg = SolverMAM(network, options).getAvgTable();
end
