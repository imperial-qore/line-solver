function tmpdir = lineTempDir
% LINETEMPDIR Generate a temporary directory in the workspace folder
%
% Directories are prefixed with 'tmp_' to identify them as temporary.

% Per-user root under the system temp dir, <tmp>/line_<user>: the temp dir is
% shared by every user of a machine, and a line_workspace created there by one
% user (mode 755) locks every other user out of it. Same name as the JAR's
% SysUtils.userTempRoot and Python line_temp_name.
user = getenv('USER');
if isempty(user), user = getenv('USERNAME'); end
user = regexprep(user, '[^A-Za-z0-9._-]', '_');
if isempty(user), user = 'user'; end
basedir = fullfile(tempdir, ['line_', user], 'line_workspace');
if ~exist(basedir, 'dir')
    mkdir(basedir);
end

% Generate temp name and add 'tmp_' prefix to the directory name
rawname = tempname(basedir);
[parentdir, dirname] = fileparts(rawname);
tmpdir = [fullfile(parentdir, ['tmp_', dirname]), filesep];

if ~exist(tmpdir, 'dir')
    mkdir(tmpdir);
end
end