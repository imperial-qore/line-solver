function [status, cmdout] = jmtRun(self, mode, fname, seed, options)
% [STATUS, CMDOUT] = JMTRUN(MODE, FNAME, SEED, OPTIONS)
%
% Run one batch analysis of jmt.commandline.Jmt on the model FNAME and leave
% the result file where the JMT CLI itself would leave it, that is at
% [FNAME,'-result.jsim'] for MODE='sim' and [FNAME,'-result.jmva'] for
% MODE='mva'. Every backend below satisfies that contract, so getResultsJSIM
% and getResultsJMVA parse the same file whichever one ran.
%
% Backend selection, in order:
%   1. options.rest_url non-empty: POST to a JMT REST server (the
%      imperialqore/jmt-rest container). Nothing is executed locally.
%   2. a local JVM plus common/JMT.jar: the default, unchanged. The launcher
%      is resolved by line_java_exe, so a host whose PATH has no java (typical
%      on Windows) still runs through the JRE bundled with MATLAB.
%   3. no local JVM, but Docker is usable: ask the user once per session
%      whether to pull and use the JMT image, and dispatch through it.
%
% TIME BUDGET. The remaining armed budget (lineTimeoutArm) goes to JMT as
% `-maxtime`, whole seconds rounded UP: JSIM then aborts every measure and still
% writes the result file, so the run returns interim estimates and the budget is
% marked tripped. JMVA has no such switch. Either backend is also bounded by
% lineTimeoutKillPrefix, and a run killed there wrote no result, so it raises
% LINE:numerical:Timeout.
%
% see _kb/06-solver-catalog.md (Wrappers: three ways to reach an external binary)
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

restUrl = '';
if isfield(options, 'rest_url') && ~isempty(options.rest_url)
    restUrl = char(options.rest_url);
end

if ~isempty(restUrl)
    [status, cmdout] = jmtSolveRest(self, restUrl, mode, fname, seed, options);
    return;
end

javaExe = line_java_exe();
if ~isempty(javaExe)
    killPrefix = lineTimeoutKillPrefix();
    cmd = [killPrefix, '"', javaExe, '" ', jmtPrivateTmpDirFlag(fname), ' -cp "', getJMTJarPath(self), filesep, 'JMT.jar" jmt.commandline.Jmt ', ...
        mode, ' "', fname, '" -seed ', num2str(seed), jmtMaxTimeFlag(mode), ' --illegal-access=permit'];
    if options.verbose == VerboseLevel.DEBUG
        line_printf('JMT command: %s\n', cmd);
    end
    [status, cmdout] = system(cmd);
    jmtCheckBudget(status, killPrefix, mode);
    return;
end

image = jmtDockerImage(options);
if isempty(image)
    line_error('LINE:external:JMT', mfilename, ['SolverJMT requires a Java runtime and JMT.jar. No JVM was found ', ...
        'on the path, and Docker is not usable either. Install Java, or start a JMT REST ', ...
        'server and set options.rest_url.']);
end

[status, cmdout] = jmtRunDocker(image, mode, fname, seed, options);
end


function image = jmtDockerImage(options)
% IMAGE = JMTDOCKERIMAGE(OPTIONS)
% Resolve the JMT Docker image to dispatch through, asking the user for
% consent before anything is pulled. Returns '' when Docker is unusable, when
% no image can be obtained, or when the user declines.
%
% The consent is remembered for the session: a sweep over many models must not
% ask once per model.
persistent decision
image = '';

% Docker bind-mount dispatch is supported on unix hosts only, as for LQNS.
if ispc
    return;
end
if unix('docker info >/dev/null 2>&1') ~= 0
    return;
end

if isfield(options, 'config') && isstruct(options.config) ...
        && isfield(options.config, 'container') && ~isempty(options.config.container)
    candidates = {char(options.config.container)};
else
    % LINE_JMT_IMAGE overrides the default image (parity with the Java/Python rows).
    envImage = getenv('LINE_JMT_IMAGE');
    if ~isempty(envImage)
        candidates = {strtrim(envImage)};
    else
        candidates = {'imperialqore/jmt-rest:latest', 'imperialqore/jmt-rest'};
    end
end

% An image already on the host needs no pull and no question.
for i = 1:numel(candidates)
    [st, out] = unix(['docker images -q ', candidates{i}, ' 2>/dev/null']);
    if st == 0 && ~isempty(strtrim(out))
        image = candidates{i};
        return;
    end
end

if strcmp(decision, 'no')
    return;
elseif strcmp(decision, 'yes')
    % Consent given earlier in the session but the pull left nothing behind.
    decision = '';
end

target = candidates{1};
if ~jmtAskDockerConsent(target)
    decision = 'no';
    return;
end
decision = 'yes';

% Storage check before pulling (shared guard used by the LQNS wrappers).
if ~lineDockerHasStorageFor(target)
    line_warning(mfilename, ['Skipping docker pull of %s: insufficient free space at the ' ...
        'Docker storage location. Install Java, or set options.rest_url to a running ' ...
        'JMT REST server.\n'], target);
    decision = 'no';
    return;
end

line_printf('Pulling %s (this happens once)...\n', target);
if unix(['docker pull ', target]) ~= 0
    line_warning(mfilename, 'Could not pull %s. Install Java, or set options.rest_url to a running JMT REST server.\n', target);
    decision = 'no';
    return;
end
image = target;
end


function tf = jmtAskDockerConsent(image)
% TF = JMTASKDOCKERCONSENT(IMAGE)
% Ask whether the JMT Docker image may be pulled and used. LINE_JMT_DOCKER
% answers for the user in unattended runs: '1' consents, '0' refuses.
env = getenv('LINE_JMT_DOCKER');
if ~isempty(env)
    tf = any(strcmpi(strtrim(env), {'1', 'true', 'yes', 'y'}));
    return;
end

% Headless/unattended runs must never block on a prompt: refuse without asking
% (mirrors the System.console()==null / stdin.isatty() guards in the Java and
% Python rows). LINE_JMT_DOCKER above is how such runs opt in.
if jmtIsHeadless()
    tf = false;
    return;
end

line_printf(['\nSolverJMT needs Java, which was not found on this host.\n', ...
    'Docker is available and can run JMT from the image %s instead.\n'], image);
answer = input('Pull and use that image? [y/N]: ', 's');
% An empty answer, which is also what a non-interactive session returns, is a
% refusal: a solver must never block or download without being asked.
tf = ~isempty(answer) && any(strcmpi(strtrim(answer), {'y', 'yes'}));
end


function tf = jmtIsHeadless()
% TF = JMTISHEADLESS()
% True in an unattended MATLAB session (started with -batch), where input()
% must not be reached. batchStartupOptionUsed exists since R2019a, below the
% R2023b floor, so it needs no guard.
tf = batchStartupOptionUsed;
end


function [status, cmdout] = jmtRunDocker(image, mode, fname, seed, options)
% [STATUS, CMDOUT] = JMTRUNDOCKER(IMAGE, MODE, FNAME, SEED, OPTIONS)
% Run the analysis in the JMT container and copy the result back next to
% FNAME, so the caller sees the same layout the local JVM would have produced.
%
% The model is staged under HOME rather than run in place: snap-confined
% Docker cannot bind-mount the system temp dir where the JMT model normally
% lives. In mva mode JMT rewrites the model file itself, which is why the
% staged copy, not the original, is what the container touches.
workdir = lineTempName('jmt-docker', true);
if ~exist(workdir, 'dir')
    mkdir(workdir);
end
cleanup = onCleanup(@() rmdirQuiet(workdir));

[~, base, ext] = fileparts(fname);
staged = fullfile(workdir, [base, ext]);
copyfile(fname, staged);
stagedPerms = filePermissions(staged);
stagedPerms.Writable = true;

[~, hostUid] = unix('id -u');
[~, hostGid] = unix('id -g');
hostUid = strtrim(hostUid);
hostGid = strtrim(hostGid);
% A NAMED container, so that a budget kill can remove it: the kill prefix stops
% only the `docker run` client, and the container would otherwise run on.
killPrefix = lineTimeoutKillPrefix();
[~, cname] = fileparts(workdir);
cname = ['line-', regexprep(cname, '[^A-Za-z0-9_.-]', '-')];
cmd = [killPrefix, 'docker run --rm --name ', cname, ' --user ', hostUid, ':', hostGid, ...
    ' -v ', workdir, ':', workdir, ' -w ', workdir, ' ', image, ' ', ...
    mode, ' "', [base, ext], '" -seed ', num2str(seed), jmtMaxTimeFlag(mode)];

if options.verbose == VerboseLevel.DEBUG
    line_printf('JMT command: %s\n', cmd);
end
[status, cmdout] = system(cmd);
if lineTimeoutKilled(status, killPrefix)
    system(['docker rm -f ', cname, ' >/dev/null 2>&1']);
end
jmtCheckBudget(status, killPrefix, mode);

resultName = [base, ext, '-result.', jmtResultExt(mode)];
staged_result = fullfile(workdir, resultName);
if exist(staged_result, 'file')
    copyfile(staged_result, [fname, '-result.', jmtResultExt(mode)]);
end
end


function flag = jmtMaxTimeFlag(mode)
% FLAG = JMTMAXTIMEFLAG(MODE)
% ' -maxtime N' for a JSIM run under an armed budget, N the remaining seconds
% rounded up (JMT parses a whole number), else ''. JMVA takes no such switch.
flag = '';
remaining = lineTimeoutRemaining();
if strcmp(mode, 'sim') && isfinite(remaining)
    flag = sprintf(' -maxtime %d', max(1, ceil(remaining)));
end
end


function jmtCheckBudget(status, killPrefix, mode)
% JMTCHECKBUDGET(STATUS, KILLPREFIX, MODE)
% A run killed by the hard bound left no result: raise. A JSIM run that reached
% the end of the budget was aborted by -maxtime and wrote interim results: mark
% the budget tripped, which flagTimeout turns into Avg.timedOut.
if lineTimeoutKilled(status, killPrefix)
    line_error('LINE:numerical:Timeout', mfilename, sprintf(['JMT (%s) overran the wall-clock ' ...
        'time budget (options.timeout) and was killed; no result was written.'], mode));
end
if strcmp(mode, 'sim')
    lineTimeoutExceeded();
end
end


function ext = jmtResultExt(mode)
% EXT = JMTRESULTEXT(MODE)
% The suffix jmt.commandline.Jmt appends to the model path per analysis.
switch mode
    case 'sim'
        ext = 'jsim';
    case 'mva'
        ext = 'jmva';
    otherwise
        line_error('LINE:unsupported:Analysis', mfilename, sprintf('Unknown JMT analysis mode: %s', mode));
end
end


function rmdirQuiet(d)
% RMDIRQUIET Remove directory d and contents, ignoring errors.
try
    if exist(d, 'dir')
        rmdir(d, 's');
    end
catch
end
end


function flag = jmtPrivateTmpDirFlag(fname)
% FLAG = JMTPRIVATETMPDIRFLAG(FNAME)
% The -Djava.io.tmpdir switch that keeps this run's JMT scratch private.
%
% NOT A TIDINESS MEASURE: without it two JMT runs on one host CORRUPT EACH
% OTHER. jmt.commandline.Jmt hands the engine a copy of the model under
% java.io.tmpdir, and XMLSimulationOutput.writeAllMeasures then writes the
% measures to [thatDir,'/res_sim_',<the sim name attribute>], copies that file
% to [FNAME,'-result.jsim'] and DELETES it. Every LINE-written model carries
% the same name attribute -- 'model.jsim', from getJSIMTempPath and its
% python/JAR/C++ twins -- so with a shared /tmp every concurrent run fights
% over one path, /tmp/res_sim_model.jsim. Two outcomes, both seen in the
% 2026-09-11 suite: the other run deletes the file first and this one dies
% 'FileNotFoundException ... at jmt.commandline.Jmt.copyFile', or it copies
% the OTHER run's measures and reports another model's numbers as its own.
% The model already sits in a directory of its own (lineTempName), so pointing
% the JVM's temp dir at it makes every scratch file this run creates private.
d = fileparts(fname);
if isempty(d)
    d = pwd;
end
flag = ['-Djava.io.tmpdir="', d, '"'];
end
