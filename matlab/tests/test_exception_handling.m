function tests = test_exception_handling
tests = functiontests(localfunctions);
end

function model = openQueue(queueName)
if nargin == 0
    queueName = 'Queue';
end
model = Network('audit');
src = Source(model, 'Source'); q = Queue(model, queueName, SchedStrategy.FCFS);
snk = Sink(model, 'Sink'); c = OpenClass(model, 'C');
src.setArrival(c, Exp(1)); q.setService(c, Exp(2));
model.link(Network.serialRouting(src,q,snk));
end

function auto = withProbes(mode)
auto = SolverAUTO(openQueue(), 'method', mode, 'verbose', 0);
for i = 1:numel(auto.solvers)
    auto.solvers{i} = exceptiontest.Probe();
end
auto.candidates = auto.solvers;
end

function testExactRunPinsMethodOnRetry(tc)
auto = withProbes('exact');
auto.solvers{auto.CANDIDATE_MVA}.runId = 'LINE:unsupported:Method';
tc.verifyEqual(auto.runAnalyzer(), 1);
tc.verifyEqual(auto.solvers{auto.CANDIDATE_MVA}.calls, 1);
tc.verifyEqual(auto.solvers{auto.CANDIDATE_NC}.methodRun, 'exact');
end

function testSimExhaustionPreservesLastError(tc)
auto = withProbes('sim');
auto.solvers{auto.CANDIDATE_LDES}.runId = 'LINE:unsupported:Method';
auto.solvers{auto.CANDIDATE_SSA}.runId = 'LINE:external:Tool';
tc.verifyError(@() auto.getAvgChainTable(), 'LINE:external:Tool');
tc.verifyEqual(sum(cellfun(@(s) s.calls, auto.solvers)), 2);
end

function testProbeTerminalErrorAndRefusal(tc)
auto = withProbes('exact');
first = auto.solvers{auto.CANDIDATE_MVA};
first.gateId = 'LINE:numerical:Timeout';
tc.verifyError(@() auto.runAnalyzer(), first.gateId);
first.gateId = 'LINE:unsupported:Method';
tc.verifyEqual(auto.runAnalyzer(), 1);
tc.verifyEqual(first.calls, 0);
end

function testConfigFiltersOnlyRefusingEngine(tc)
auto = SolverAUTO(openQueue(), 'config.fj_accuracy', 50, 'verbose', 0);
tc.verifyEmpty(auto.solvers{auto.CANDIDATE_LDES});
tc.verifyNotEmpty(auto.solvers{auto.CANDIDATE_MVA});
end

function testWatchdogDistinguishesChildExit(tc)
tc.assumeTrue(isunix && system('command -v timeout >/dev/null') == 0);
guard = lineTimeoutArm(struct('timeout', 60)); %#ok<NASGU>
for status = [124 137]
    prefix = lineTimeoutKillPrefix(0);
    rc = system([prefix sprintf('sh -c ''exit %d''', status)]);
    tc.verifyEqual(rc, status);
    tc.verifyFalse(lineTimeoutKilled(rc, prefix));
end
end

function testWatchdogReportsActualExpiry(tc)
tc.assumeTrue(isunix && system('command -v timeout >/dev/null') == 0);
guard = lineTimeoutArm(struct('timeout', 0.5)); %#ok<NASGU>
prefix = lineTimeoutKillPrefix(0);
tc.verifyTrue(lineTimeoutKilled(system([prefix 'sleep 3']), prefix));
end

function testMalformedWebSocketFrames(tc)
for frame = {'no argument line', uint8('no argument line')}
    reply = jsondecode(lineWebSocketReply(frame{1}));
    tc.verifyEqual(reply.errorId, 'LINE:input:Argument');
end
end

function testWebSocketModelInTextAndBinaryFrames(tc)
f = [tempname '.json'];
guard = onCleanup(@() CPPLINE.tryDelete(f)); %#ok<NASGU>
linemodel_save(openQueue(), f);
frame = sprintf('-i,json,-s,mva,-a,avg\n%s', fileread(f));
textReply = lineWebSocketReply(frame);
tc.verifyTrue(startsWith(strtrim(textReply), '['));
bytes = typecast(unicode2native(frame, 'UTF-8'), 'int8');
tc.verifyEqual(jsondecode(lineWebSocketReply(bytes(:))), jsondecode(textReply));
end

function testQnsReadsNativeStationRows(tc)
tc.assumeTrue(isunix);
folder = tempname;
mkdir(folder);
folderGuard = onCleanup(@() rmdir(folder, 's')); %#ok<NASGU>
exe = fullfile(folder, 'qnsolver');
fid = fopen(exe, 'w');
fprintf(fid, '%s\n', '#!/bin/sh', 'while [ "$1" != "-o" ]; do shift; done', ...
    'cat "$(dirname "$0")/result.csv" > "$2"');
fclose(fid);
tc.assertEqual(system(['chmod +x ' CPPLINE.shellQuote(exe)]), 0);
oldPath = getenv('PATH');
pathGuard = onCleanup(@() setenv('PATH', oldPath)); %#ok<NASGU>
setenv('PATH', [folder pathsep oldPath]);
model = openQueue('Station, $Queue');
sn = model.getStruct();
opts = SolverLQNS.defaultOptions;
csv = fullfile(folder, 'result.csv');
fid = fopen(csv, 'w');
fprintf(fid, 'Station, $Q, $R, $U, $X\nStation, $Queue,1,1,0.5,1\n');
fclose(fid);
Q = solver_qns(sn, opts);
tc.verifyEqual(Q(sn.nodeToStation(strcmp(sn.nodenames, 'Station, $Queue')), 1), 1);
for rows = {'Station, $Queue,invalid,1,0.5,1', ...
        sprintf('Station, $Queue,1,1,0.5,1\nUnexpected,1,1,0.5,1'), ...
        sprintf('Station, $Queue,1,1,0.5,1\nStation, $Queue,1,1,0.5,1')}
    fid = fopen(csv, 'w');
    fprintf(fid, '%s\n', rows{1});
    fclose(fid);
    tc.verifyError(@() solver_qns(sn, opts), 'LINE:external:LQNS');
end
end

function testCliReportsAnalysisFailure(tc)
model = Network('unsupported discipline');
d = Delay(model,'Think'); q = Queue(model,'Q',SchedStrategy.FCFSPR);
c = ClosedClass(model,'C',3,d); d.setService(c,Exp(1)); q.setService(c,Exp(2));
model.link(Network.serialRouting(d,q));
f = [tempname '.json'];
guard = onCleanup(@() CPPLINE.tryDelete(f)); %#ok<NASGU>
linemodel_save(model, f);
args = {'-f', f, '-i','json','-s','mva','-a','avg','-v','silent'};
reply = jsondecode(linemcr(args{:}));
tc.verifyEqual(reply.errorId, 'LINE:unsupported:SchedStrategy_FCFSPR');
tc.verifyError(@() linemcr(args{:}), reply.errorId);
end

function testLayerDoesNotReusePreviousMetricsOnTerminalFailure(tc)
layered = LQN2MATLAB(which('lqn_serial.xml'));
outer = SolverLN(layered, @(m) SolverMVA(m), 'verbose', 0);
probe = exceptiontest.Probe();
outer.solvers{1} = probe;
outer.results{1,1} = struct('QN',1,'UN',1,'RN',1,'TN',1,'AN',1,'WN',1);
for id = {'LINE:numerical:Timeout','LINE:input:Model','LINE:internal:Invariant'}
    probe.runId = id{1};
    tc.verifyError(@() outer.analyze(1,1), id{1});
    tc.verifyError(@() outer.analyze(2,1), id{1});
end
end

function testExplicitErrorIdentifiers(tc)
tc.verifyError(@() line_error('LINE:Error', 'probe', 'unclassified'), 'LINE:Error');
tc.verifyError(@() line_error('LINE:input:Bad-Kind', 'probe', 'invalid'), 'LINE:internal:BadErrorId');
end

function testFormattedMexError(tc)
tc.assumeTrue(license('test','MATLAB_Coder') && exist('codegen','file') ~= 0);
previous = pwd;
where = tempname;
mkdir(where);
cd(where);
restore = onCleanup(@() cd(previous)); %#ok<NASGU>
args = {coder.Constant('LINE:input:Option'), coder.Constant('example'), coder.Constant('value %d'), 0};
codegen('-config:mex','line_error','-args',args,'-o','audit_error_mex');
try
    audit_error_mex('LINE:input:Option','example','value %d',7);
    tc.assertFail('The MEX function returned successfully.');
catch ME
    tc.verifyEqual(ME.identifier, 'LINE:input:Option');
    tc.verifySubstring(ME.message, 'value 7');
end
clear audit_error_mex
clear restore
rmdir(where, 's');
end
