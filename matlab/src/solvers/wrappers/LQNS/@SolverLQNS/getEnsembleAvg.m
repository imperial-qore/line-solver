function [QN,UN,RN,TN,AN,WN] = getEnsembleAvg(self)
% [QN,UN,RN,TN,AN,WN] = GETENSEMBLEAVG(SELF)

runAnalyzer(self);
%QN = self.result.Avg.QLen;
UN = self.result.Avg.Util;
RN = self.result.Avg.RespT;
TN = self.result.Avg.Tput;
PN = self.result.Avg.ProcUtil;
SN = self.result.Avg.SvcT;
AN = TN*NaN;
WN = self.result.Avg.ResidT;
QN = UN;
UN = PN;
RN = SN;

% UN is lqns' proc-utilization, aggregated over the activity graph for
% entries, which lqns itself reports as 0 in the activity-graph form. lqns
% sums it over the host's busy servers; it is divided by the servers the work
% can reach (lsn_host_reach_mult), the divisor of SolverLN and SolverLDES, so
% the three Util columns agree (P150).
if isa(self.model, 'LayeredNetwork')
    lsn = self.model.getStruct();
    for i = 1:min(numel(UN), lsn.nidx)
        UN(i) = UN(i) / lsn_host_reach_mult(lsn, i);
    end
end
end
