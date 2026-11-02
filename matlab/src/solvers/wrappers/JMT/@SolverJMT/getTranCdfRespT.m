function RD = getTranCdfRespT(self, R)
% RD = GETTRANCDFRESPT(R)

if GlobalConstants.DummyMode
    RD = NaN;
    return
end

sn = self.getStruct;

if nargin<2 %~exist('R','var')
    R = getAvgRespTHandles(self);
end
RD = cell(sn.nstations, sn.nclasses);
cdfmodel = self.model.copy;
cdfmodel.resetNetwork;
cdfmodel.reset;
isNodeClassLogged = false(cdfmodel.getNumberOfNodes, cdfmodel.getNumberOfClasses);
for i= 1:cdfmodel.getNumberOfStations
    for r=1:cdfmodel.getNumberOfClasses
        if ~R{i,r}.disabled
            ni = self.model.getNodeIndex(cdfmodel.getStationNames{i});
            isNodeClassLogged(ni,r) = true;
        end
    end
end
Plinked = sn.rtorig;
isNodeLogged = max(isNodeClassLogged,[],2);
logpath = lineTempDir;
cdfmodel.linkAndLog(Plinked, isNodeLogged, logpath, true);
cdfOptions = self.getOptions;
cdfOptions.lang = 'matlab'; % CDF computation requires log files from native JMT
% getAvg refuses a finite timespan, which is exactly what a transient caller sets, and the
% transient ensemble re-logs the already logged copy (duplicate Logger names). One JSIM run
% bounded by the timespan writes the logs we parse.
if isfinite(cdfOptions.timespan(end))
    cdfOptions.method = 'jsim';
    cdfSolver = SolverJMT(cdfmodel, cdfOptions);
    cdfSolver.runAnalyzer(cdfOptions); % log data
else
    SolverJMT(cdfmodel, cdfOptions).getAvg(); % log data
end
logData = SolverJMT.parseLogs(cdfmodel, isNodeLogged, MetricType.toText(MetricType.RespT));
% from here convert from nodes in logData to stations
for i= 1:cdfmodel.getNumberOfStations
    ni = cdfmodel.getNodeIndex(cdfmodel.getStationNames{i});
    for r=1:cdfmodel.getNumberOfClasses
        if isNodeClassLogged(ni,r)
            if ~isempty(logData{ni,r})
                [F,X] = ecdf(logData{ni,r}.RespT);
                RD{i,r} = [F,X];
            end
        end
    end
end
end