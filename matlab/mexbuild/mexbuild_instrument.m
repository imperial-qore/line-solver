function ok = mexbuild_instrument(file, idx)
% MEXBUILD_INSTRUMENT  Insert the type-recording call into one MATLAB file.
%   ok = mexbuild_instrument(file, idx) rewrites file IN PLACE so that its
%   primary function calls mexbuild_record(idx, inputs) before its first
%   statement, and returns false (leaving the file untouched) when the file
%   has no instrumentable body (see mexbuild_parse). Only ever run it on the
%   harvest copy of the tree.
%
%   The call is prepended to the first statement's own line, after the
%   signature and any arguments blocks, so every line keeps its number and
%   errors raised by the instrumented copy point at the original lines.
%   Inputs that were not supplied stay empty in the recorded cell; ignored
%   inputs (~) are recorded as empty.

info = mexbuild_parse(file);
ok = info.Reason == "" && info.InsertAt > 0;
if ~ok, return; end
inputs = info.Inputs;
named = inputs(1:end-info.Varargin);
call = "MEXB__=cell(1,nargin);";
for i = 1:numel(named)
    if named(i) ~= "~"
        call = call + sprintf(" if nargin>=%d, MEXB__{%d}=%s; end;", i, i, named(i));
    end
end
if info.Varargin
    call = call + sprintf(" if nargin>%d, MEXB__(%d:nargin)=varargin; end;", numel(named), numel(named)+1);
end
call = call + sprintf(" mexbuild_record(%d,MEXB__);", idx);
lines = info.Lines;
lines(info.InsertAt) = call + " " + lines(info.InsertAt);
fid = fopen(file, 'w');
if fid < 0, error('LINE:mexbuild:Instrument', 'cannot write %s', file); end
fprintf(fid, '%s', join(lines, newline));
fclose(fid);
end
