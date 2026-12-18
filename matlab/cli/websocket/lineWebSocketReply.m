function reply = lineWebSocketReply(frame)
% First line: comma-separated CLI arguments. Remaining bytes: model document.
try
    if ischar(frame) || isstring(frame)
        bytes = unicode2native(char(frame), 'UTF-8');
    else
        % Java WebSocket frames arrive as signed bytes. Preserve their bits.
        bytes = reshape(typecast(frame(:), 'uint8'), 1, []);
    end
    sep = find(bytes == 10, 1);
    if isempty(sep) || sep == numel(bytes)
        error('LINE:input:Argument', 'A request needs an argument line and a model document.');
    end
    header = strtrim(native2unicode(bytes(1:sep-1), 'UTF-8'));
    args = {};
    if ~isempty(header)
        args = strtrim(strsplit(header, ','));
        if numel(args) >= 2 && ~startsWith(args{1}, '-') && isfinite(str2double(args{2}))
            args(1:2) = []; % The Java client includes its destination host and port.
        end
    end
    if mod(numel(args), 2) || any(ismember(args(1:2:end), {'-p','--port','-f','--file'}))
        error('LINE:input:Argument', 'Expected CLI option/value pairs for the attached model.');
    end
    path = tempname;
    [fid, why] = fopen(path, 'wb');
    if fid < 0, error('LINE:external:IO', 'Cannot open the request file: %s', why); end
    cleanup = onCleanup(@() CPPLINE.tryDelete(path)); %#ok<NASGU>
    writer = onCleanup(@() fclose(fid));
    if fwrite(fid, bytes(sep+1:end), 'uint8') ~= numel(bytes)-sep
        error('LINE:external:IO', 'Could not write the complete model document.');
    end
    clear writer
    reply = linemcr(args{:}, '--file', path, '--verbosity', 'silent');
    if ~ischar(reply)
        reply = jsonencode(reply);
    end
catch ME
    id = ME.identifier;
    if isempty(id), id = 'LINE:Error'; end
    reply = jsonencode(struct('error', ME.message, 'errorId', id));
end
end
