function version = jmtVersion(jarPath)
% VERSION = JMTVERSION(JARPATH)
%
% The release of a JMT jar: the jmt.version= line of
% jmt/common/globalsettings.conf inside it. LINE's own patched jar reports
% '1.3.1-BETA2'; stock JMT 1.5.0 reports '1.5.0'. Returns '' when the jar or
% the entry is missing, which jmtIsAtLeast150 reads as a release before 1.5.0,
% so the legacy path is the default. Cached by path, size and modification
% time. Twin of the JAR's SysUtils.jmtVersion, Python's handler.jmt_version and
% C++ jmt::jmt_version.

% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

persistent cache
if isempty(cache)
    cache = containers.Map('KeyType', 'char', 'ValueType', 'char');
end
version = '';
if nargin < 1 || isempty(jarPath)
    return
end
jarPath = char(jarPath);
info = dir(jarPath);
if isempty(info) || info(1).isdir
    return
end
key = sprintf('%s|%d|%.6f', jarPath, info(1).bytes, info(1).datenum);
if isKey(cache, key)
    version = cache(key);
    return
end
text = '';
if usejava('jvm')
    zf = [];
    try
        zf = java.util.zip.ZipFile(jarPath);
        entry = zf.getEntry('jmt/common/globalsettings.conf');
        if ~isempty(entry)
            sc = java.util.Scanner(zf.getInputStream(entry), 'UTF-8');
            sc.useDelimiter('\A');
            if sc.hasNext()
                text = char(sc.next());
            end
            sc.close();
        end
    catch
        text = '';
    end
    if ~isempty(zf)
        zf.close();
    end
else
    [st, out] = system(['unzip -p "', jarPath, '" jmt/common/globalsettings.conf 2>/dev/null']);
    if st == 0
        text = out;
    end
end
tok = regexp(text, '(?m)^jmt\.version=([^\r\n]*)', 'tokens', 'once');
if ~isempty(tok)
    version = strtrim(tok{1});
end
cache(key) = version;
end
