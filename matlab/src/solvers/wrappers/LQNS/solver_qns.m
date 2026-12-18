function [QN,UN,RN,TN,CN,XN,actualMethod] = solver_qns(sn, options)
% [Q,U,R,T,C,X] = SOLVER_QNS(QN, OPTIONS)

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

M = sn.nstations; % number of stations
K = sn.nclasses; % number of classes

% see _kb/06-solver-catalog.md (Wrappers: two ways to reach an external binary)
filePath = lineTempName('qns');
fileName = 'model';
fname = [fileName,'.jmva'];
logFileName = 'console';
logfname = fullfile(filePath, [logFileName,'.out']);
outputFileName = [filePath,filesep,fname];
outputFileName = SolverJMT.writeJMVA(sn, outputFileName, options);
fileName = 'result';
ofname = [fileName,'.jmva'];
resultFileName = [filePath,filesep,ofname];

% Track the actual method that will be used
actualMethod = options.method;

line_debug('QNS solver starting: nstations=%d, nclasses=%d, method=%s', M, K, options.method);

switch options.method
    case 'conway'
        options.config.multiserver='conway';
    case 'reiser'
        options.config.multiserver='reiser';
    case 'rolia'
        options.config.multiserver='rolia';
    case 'zhou'
        options.config.multiserver='zhou';
end
if any(sn.nservers>1 & sn.nservers<Inf)
    line_debug('Multi-server queues detected, selecting multiserver method');
    % The switch below has no arm for 'suri' or 'schmidt', so it used to fall
    % through with CMD unassigned and fail at the LD_LIBRARY_PATH line with an
    % undefined-variable error about a temporary. Ask the rule instead, which is
    % the same one @SolverLQNS/supportsModelMethod asks.
    [msok, msreason] = qns_multiserver_refusal(sn, options.config.multiserver);
    if ~msok
        line_error('LINE:unsupported:Structure', mfilename, '%s', msreason);
    end
    switch options.config.multiserver
        case {'default','conway'}
            if strcmpi(options.config.multiserver, 'default')
                line_debug('Default method: using Conway multiserver approximation\n');
            end
            line_debug('Using Conway multiserver approximation');
            if ispc
                cmd=['qnsolver -l ',outputFileName,' -mconway -o ',resultFileName,' > ',logfname];
            else
                cmd=['qnsolver -l ',outputFileName,' -mconway -o ',resultFileName,' > ',logfname,' 2>&1'];
            end
            actualMethod = 'conway';
        case 'reiser'
            line_debug('Using Reiser multiserver approximation');
            if ispc
                cmd=['qnsolver -l ',outputFileName,' -mreiser -o ',resultFileName,' > ',logfname];
            else
                cmd=['qnsolver -l ',outputFileName,' -mreiser -o ',resultFileName,' > ',logfname,' 2>&1'];
            end
            actualMethod = 'reiser';
        case 'rolia'
            line_debug('Using Rolia multiserver approximation');
            if ispc
                cmd=['qnsolver -l ',outputFileName,' -mrolia -o ',resultFileName,' > ',logfname];
            else
                cmd=['qnsolver -l ',outputFileName,' -mrolia -o ',resultFileName,' > ',logfname,' 2>&1'];
            end
            actualMethod = 'rolia';
        case 'zhou'
            line_debug('Using Zhou multiserver approximation');
            if ispc
                cmd=['qnsolver -l ',outputFileName,' -mzhou -o ',resultFileName,' > ',logfname];
            else
                cmd=['qnsolver -l ',outputFileName,' -mzhou -o ',resultFileName,' > ',logfname,' 2>&1'];
            end
            actualMethod = 'zhou';
    end
else
    if ispc
        cmd=['qnsolver -l ',outputFileName,' -o ',resultFileName,' > ',logfname];
    else
        cmd=['qnsolver -l ',outputFileName,' -o ',resultFileName,' > ',logfname,' 2>&1'];
    end
end

if isunix
    % see _kb/06-solver-catalog.md (Wrappers: LQNS/lqsim/qnsolver LD_LIBRARY_PATH GLIBCXX strip)
    cmd = ['env -u LD_LIBRARY_PATH ', cmd];
end
if GlobalConstants.Verbose == VerboseLevel.DEBUG
    line_printf('SolverLQNS command:\n');
    disp(cmd)
end
LineConsole.step('running the qnsolver binary as a subprocess');
killPrefix = lineTimeoutKillPrefix();
status = system([killPrefix, cmd]);
if lineTimeoutKilled(status, killPrefix)
    line_error('LINE:numerical:Timeout', mfilename, ['qnsolver overran the wall-clock time ' ...
        'budget (options.timeout) and was killed; it wrote no results.']);
end
if status ~= 0
    line_error('LINE:external:LQNS', mfilename, 'qnsolver exited with status %d. %s', status, readLog(logfname));
end
LineConsole.step('parsing the qnsolver output');
[Lchain,STchain,Vchain,alpha,~,~,~] = sn_get_demands_chain(sn);
[fid, reason] = fopen(resultFileName,'r');
if fid == -1
    line_error('LINE:external:LQNS', mfilename, 'Cannot open qnsolver output %s: %s. %s', ...
        resultFileName, reason, readLog(logfname));
end
fileGuard = onCleanup(@() fclose(fid));
Qchain = zeros(M,sn.nchains);
Wchain = zeros(M,sn.nchains);
Uchain = zeros(M,sn.nchains);
Tchain = zeros(M,sn.nchains);
stationNames = reshape(sn.nodenames(sn.stationToNode), 1, []);
% writeJMVA exports only Queue and Delay stations.
expected = reshape(ismember(sn.nodetype(sn.stationToNode), [NodeType.Queue, NodeType.Delay]), 1, []);
seen = false(size(expected));
stride = sn.nchains + (sn.nchains > 1); % a final aggregate column per multiclass block
strline = fgetl(fid);
while ischar(strline)
    fields = strsplit(strline, ',', 'CollapseDelimiters', false);
    isHeader = numel(fields) > 1 && strcmp(strtrim(fields{1}), 'Station') && ...
        startsWith(strtrim(fields{2}), '$Q') && strcmp(strtrim(fields{end}), '$X');
    if ~isempty(strtrim(strline)) && ~isHeader
        % Native qnsolver writes station names verbatim, including commas.
        nameFields = numel(fields) - 4*stride;
        if nameFields < 1
            line_error('LINE:external:LQNS', mfilename, 'Incomplete qnsolver row: %s', strline);
        end
        station = strtrim(strjoin(fields(1:nameFields), ','));
        idx = find(strcmp(station, stationNames) & expected, 1);
        if isempty(idx) || seen(idx)
            line_error('LINE:external:LQNS', mfilename, 'Unexpected or duplicate qnsolver station: %s', station);
        end
        metrics = strtrim(fields(nameFields+1:end));
        values = str2double(metrics);
        if ~isreal(values) || any(isnan(values) & ~strcmpi(metrics, 'nan'))
            line_error('LINE:external:LQNS', mfilename, 'Invalid qnsolver metric for %s.', station);
        end
        cols = 1:sn.nchains;
        Qchain(idx,:) = values(cols);
        Wchain(idx,:) = values(stride + cols);
        Uchain(idx,:) = values(2*stride + cols);
        Tchain(idx,:) = values(3*stride + cols);
        seen(idx) = true;
    end
    strline = fgetl(fid);
end
[reason, readError] = ferror(fid);
if readError
    line_error('LINE:external:LQNS', mfilename, 'Cannot read qnsolver output %s: %s', resultFileName, reason);
end
clear fileGuard
missing = stationNames(expected & ~seen);
if ~any(seen) || ~isempty(missing)
    line_error('LINE:external:LQNS', mfilename, 'Missing qnsolver station metrics in %s (%s). %s', ...
        resultFileName, strjoin(missing, ', '), readLog(logfname));
end

refstatchain = sn_get_refstat_chain(sn);
Xchain = zeros(1,sn.nchains);
for c=1:sn.nchains
    % sn.refstat is indexed by CLASS, so the chain's reference station comes
    % from sn_get_refstat_chain, as writeJMVA and sn_get_demands_chain both do.
    % Indexing sn.refstat with the chain number lands on an unrelated class
    % once class switching makes the two index spaces differ.
    Xchain(c)=Tchain(refstatchain(c),c);
    if Xchain(c) == 0
        % For open chains where refstat is Source (not in qnsolver output),
        % recover Xchain from any station with valid throughput:
        % Xchain(c) = Tchain(i,c) / Vchain(i,c)
        for i=1:sn.nstations
            if Vchain(i,c) > 0 && Tchain(i,c) > 0
                Xchain(c) = Tchain(i,c) / Vchain(i,c);
                break;
            end
        end
    end
end
% The Source is not written to the JMVA file, so qnsolver reports no row for
% it and its chain throughput read 0: the Source row vanished and every ArvR
% derived from it was 0.
for c=1:sn.nchains
    for i=1:sn.nstations
        if Tchain(i,c) == 0 && Vchain(i,c) > 0
            Tchain(i,c) = Xchain(c) * Vchain(i,c);
        end
    end
end
%Rchain=Wchain./Vchain; % needs to be reinstated for starred output
Rchain=Wchain;
Rchain(isnan(Rchain))=0;
for i=1:sn.nstations
    if ~isinf(sn.nservers(i))
        Uchain(i,:) = Uchain(i,:) / sn.nservers(i);
    end
end

[QN,UN,RN,TN,CN,XN] = sn_deaggregate_chain_results(sn, Lchain, [], STchain, Vchain, alpha, Qchain, Uchain, Rchain, Tchain, [], Xchain);
end

function text = readLog(path)
text = '';
if isfile(path)
    text = strtrim(fileread(path));
end
end
