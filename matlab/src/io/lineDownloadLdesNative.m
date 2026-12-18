function native_path = lineDownloadLdesNative(verbose)
% LINEDOWNLOADLDESNATIVE Fetch the published native LDES engine, or return ''.
%
% native_path = lineDownloadLdesNative()
% native_path = lineDownloadLdesNative(verbose)
%
% Fetches https://line-solver.sourceforge.net/latest/ldes (uploaded by
% ldes/upload.sh) into SolverLDES.getLdesCommonDir() as 'ldes', marked
% executable. Twin of SolverLDES._download_ldes_native in the Python package
% (python/line_solver/solvers/wrappers/solver_ldes/solver_ldes.py).
%
% UNLIKE lineDownloadLineCli THIS NEVER ERRORS: ldes.jar is the fallback
% engine, so a host the download cannot serve still solves, and every failure
% returns ''. The fetch is attempted at most once per MATLAB session and only
% on a host with a published build (Linux glnxa64), and not under
% LINE_LDES_FORCE_JAR or LINE_LDES_DOWNLOAD=0.
%
% The file lands under a temporary name and replaces common/ldes only after it
% passes the checks getLdesNativePath applies (ELF architecture and
% `ldes --protocol` at the required level), so a working local build is never
% overwritten by one that cannot run here. A rejected build is remembered in
% common/ldes.rejected by its Last-Modified and Content-Length (the same file
% and format the Python client writes), so later sessions skip it with a HEAD
% request until a new one is uploaded.
%
% Args:
%   verbose (optional): If true, print status messages (default: true)
%
% Returns:
%   native_path: Full path to the installed binary, or '' when none was installed

if nargin < 1 || isempty(verbose)
    verbose = true;
end
native_path = '';

persistent tried
if ~isempty(tried)
    return;
end
tried = true;

if ~isempty(getenv('LINE_LDES_FORCE_JAR'))
    return;
end
if strcmp(strtrim(getenv('LINE_LDES_DOWNLOAD')), '0')
    return;
end
% One entry per build ldes/upload.sh actually uploads.
if ~(isunix && ~ismac && strcmp(computer('arch'), 'glnxa64'))
    return;
end

common_dir = SolverLDES.getLdesCommonDir();
if isempty(common_dir)
    return;
end
url = 'https://line-solver.sourceforge.net/latest/ldes';
target = fullfile(common_dir, 'ldes');
marker = [target '.rejected'];

% HEAD first: an offline host stops here cheaply, and a build already
% rejected is recognised without downloading it again.
try
    resp = matlab.net.http.RequestMessage('HEAD').send(matlab.net.URI(url));
    if resp.StatusCode ~= matlab.net.http.StatusCode.OK
        return;
    end
    stamp = sprintf('%s|%s', ldesHeader(resp, 'Last-Modified'), ldesHeader(resp, 'Content-Length'));
catch
    return;
end
if isfile(marker)
    try
        if strcmp(strtrim(fileread(marker)), stamp)
            return;
        end
    catch
    end
end

tmp_path = sprintf('%s.part.%d', target, feature('getpid'));
try
    if verbose
        fprintf('Downloading the native LDES engine from %s...\n', url);
    end
    websave(tmp_path, url, weboptions('Timeout', 300, 'ContentType', 'binary'));
    fileattrib(tmp_path, '+x');

    % Probed inline rather than through SolverLDES.nativeProtocolOk, whose
    % warning would name the temporary file and advise a rebuild.
    hostm = SolverLDES.hostElfMachine();
    binm = SolverLDES.elfMachine(tmp_path);
    ok = ~isempty(binm) && (isempty(hostm) || binm == hostm);
    if ok
        [rc, out] = system(sprintf('"%s" --protocol 2>/dev/null', tmp_path));
        tok = regexp(out, 'ldes-protocol\s+(\d+)', 'tokens', 'once');
        ok = rc == 0 && ~isempty(tok) && str2double(tok{1}) >= 1;
    end
    if ~ok
        fid = fopen(marker, 'w');
        if fid >= 0
            fprintf(fid, '%s', stamp);
            fclose(fid);
        end
        line_warning(mfilename, ['The native LDES engine published at %s cannot run on this ', ...
            'host or predates protocol 1; using ldes.jar instead.'], url);
        ldesCleanup(tmp_path);
        return;
    end
    movefile(tmp_path, target, 'f');
    if isfile(marker)
        delete(marker);
    end
    native_path = target;
    if verbose
        fprintf('Installed the native LDES engine at %s\n', target);
    end
catch
    ldesCleanup(tmp_path);
end
end

% -----------------------------------------------------------------------
function v = ldesHeader(resp, name)
% Raw value of one response header field, or '' when absent.
v = '';
f = resp.getFields(name);
if ~isempty(f)
    v = char(f(1).Value);
end
end

% -----------------------------------------------------------------------
function ldesCleanup(tmp_path)
if isfile(tmp_path)
    try
        delete(tmp_path);
    catch
    end
end
end
