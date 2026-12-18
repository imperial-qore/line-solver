function test_mexify(buildBinaries)
% TEST_MEXIFY  Check recipe discovery. Pass true to compile and compare kernels.
if nargin == 0, buildBinaries = false; end
root = fileparts(fileparts(mfilename('fullpath')));
previousPath = path;
restorePath = onCleanup(@() path(previousPath));
addpath(root);

targets = run_all_mexify('list');
for name = ["factln","pfqn_mva","infer_compute_ql_at_arrival","me_oqn","moment_binotrans"]
    assert(nnz(targets.Function == name) == 1, 'Missing or duplicated entry point %s.',name);
end
assert(~any(ismember(targets.Function,["pfqn_propfair","circul"])), ...
    'Commented-out codegen calls were included.');
files = run_all_mexify('inventory','moment');
assert(all(ismember(files.Function(files.Configured),targets.Function)));
assert(any(files.Function == "moment_jointtrans" & ~files.Configured));
assert(~any(startsWith(files.Function,"mexify")));
checkHarvestPipeline(root);
if ~buildBinaries, return; end

out = tempname;
mkdir(out);
cleanup = onCleanup(@() removeBuild(out));
% Build a legacy ARGS{1} recipe as well as variable-size array signatures.
for family = ["factln","moment"]
    report = run_all_mexify('build',family,out);
    assert(all(report.Status == "built"),'%s',join(report.Detail(report.Status == "failed"),newline));
end
addpath(fullfile(root,'util'),fullfile(root,'src','api','moment'));
addpath(out,'-begin');
assert(strcmp(which('factln_mex'),fullfile(out,['factln_mex.' mexext])), ...
    'A pre-existing binary is shadowing the test build.');
assert(abs(factln_mex(6)-factln(6)) <= 1e-12);
for name = report.Function.'
    built = char(name + "_mex");
    assert(strcmp(which(built),fullfile(out,[built '.' mexext])));
    for input = {1, [1 2 6 22], [1; 2; 6; 22]}
        expected = feval(char(name),input{1});
        actual = feval(built,input{1});
        assert(isequal(size(expected),size(actual)) && ...
            all(abs(expected(:)-actual(:)) <= 1e-12), 'Parity failure in %s.',built);
    end
end
end

function removeBuild(out)
% Windows requires the test binaries to be unloaded before unlinking them.
files = dir(fullfile(out,['*_mex.' mexext]));
for k = 1:numel(files)
    [~,name] = fileparts(files(k).name);
    clear(name);
end
rmdir(out,'s');
end

function checkHarvestPipeline(root)
% Parse, instrument, record and generate recipes for fixture files.
addpath(fullfile(root, 'mexbuild'));
fx = tempname;
mkdir(fx);
addpath(fx);
cleanup = onCleanup(@() leaveFixtures(fx));
writeLines(fullfile(fx, 'fxa.m'), [
    "function [a,b] = fxa(x, ... first input"
    "    y)"
    "% help text"
    "arguments"
    "    x double"
    "    y double = 2"
    "end"
    "a = x + y;"
    "b = numel(x);"
    "if x(1) < 0, error('fx:line', 'negative'); end"
    "end"]);
writeLines(fullfile(fx, 'fxb.m'), [
    "function y = fxb(~, s, varargin)"
    "y = numel(varargin) + s.a;"
    "end"]);
writeLines(fullfile(fx, 'fxc.m'), "function y = fxc(x), y = x; end");
writeLines(fullfile(fx, 'fxd.m'), ["classdef fxd", "end"]);
writeLines(fullfile(fx, 'fxe.m'), "x = 1;");

pa = mexbuild_parse(fullfile(fx, 'fxa.m'));
assert(isequal(pa.Inputs, ["x" "y"]) && ~pa.Varargin && pa.InsertAt == 8, ...
    'Signature continuation or arguments block parsed wrongly.');
pb = mexbuild_parse(fullfile(fx, 'fxb.m'));
assert(isequal(pb.Inputs, ["~" "s" "varargin"]) && pb.Varargin && pb.InsertAt == 2);
assert(mexbuild_parse(fullfile(fx, 'fxc.m')).Reason == "empty body");
assert(mexbuild_parse(fullfile(fx, 'fxd.m')).Kind == "classdef");
assert(mexbuild_parse(fullfile(fx, 'fxe.m')).Kind == "script");

before = numel(splitlines(string(fileread(fullfile(fx, 'fxa.m')))));
assert(mexbuild_instrument(fullfile(fx, 'fxa.m'), 1));
assert(mexbuild_instrument(fullfile(fx, 'fxb.m'), 2));
assert(~mexbuild_instrument(fullfile(fx, 'fxc.m'), 3));
assert(numel(splitlines(string(fileread(fullfile(fx, 'fxa.m'))))) == before, ...
    'Instrumentation changed the line count.');

mexbuild_record('init', 3, fullfile(fx, 'records.mat'));
fxa([1 2 3], 4);
fxa(5);
try
    fxa(-1, 1);
    error('test:mexify', 'fxa should have failed.');
catch failure
    assert(strcmp(failure.identifier, 'fx:line') && failure.stack(1).line == 10, ...
        'Instrumentation moved the error line.');
end
fxb(0, struct('a', 1), 'x', {2});
fxb([], struct('a', 2));
records = mexbuild_record('get');
assert(records{1}.arity == 2 && isequal(records{1}.args{1}.smin, [1 1]) && ...
    isequal(records{1}.args{1}.smax, [1 3]) && isequal(records{1}.args{2}.smax, [1 1]));
assert(records{2}.arity == 4 && isfield(records{2}.args{2}.fields, 'a') && ...
    records{2}.args{3}.class == "char" && records{2}.args{4}.class == "cell");
assert(isempty(records{3}));

candidates = table(["fx";"fx";"fx"], ["fxa";"fxb";"fxc"], ["fx/fxa.m";"fx/fxb.m";"fx/fxc.m"], ...
    ["x,y";"~,s,varargin";"x"], 'VariableNames', {'Area','Function','Source','Inputs'});
meta = struct('release', version('-release'), 'date', 'fixture');
typesFile = fullfile(fx, 'types.mat');
save(typesFile, 'records', 'candidates', 'meta');
out = fullfile(fx, 'recipes');
summary = mexbuild_recipes(typesFile, out, "fxb");
assert(summary.emitted == 1 && summary.hand == 1);
text = string(fileread(fullfile(out, 'mexify_auto_fx.m')));
assert(contains(text, "% mexify-area: fx") && contains(text, "cfg.TargetLang = 'C';"));
assert(contains(text, "codegen -config cfg fxa -args {coder.typeof(0,[1 Inf],[0 1]), coder.typeof(0)}"), ...
    'Unexpected recipe for fxa:\n%s', text);
% Every column is text, so the header row must be named explicitly: detection
% cannot tell it from the data and would take a data row as the header.
skipped = readtable(fullfile(out, 'skipped.csv'), 'TextType', 'string', ...
    'ReadVariableNames', true, 'Delimiter', ',');
assert(skipped.Reason(skipped.Function == "fxb") == "hand recipe");
assert(skipped.Reason(skipped.Function == "fxc") == "never called by the suites");

% Without the hand recipe, fxb's struct, cell and ignored inputs are typed.
mexbuild_recipes(typesFile, out);
text = string(fileread(fullfile(out, 'mexify_auto_fx.m')));
fxbArgs = regexp(text, 'codegen -config cfg fxb -args (\{[^\n]*\})', 'tokens', 'once');
assert(~isempty(fxbArgs), 'No recipe for fxb:\n%s', text);
if license('test', 'MATLAB_Coder')
    types = eval(char(fxbArgs{1}));
    assert(iscell(types) && numel(types) == 4 && isa(types{2}, 'coder.StructType') && ...
        isa(types{4}, 'coder.CellType'), 'Generated -args for fxb did not evaluate to Coder types.');
end
end

function writeLines(file, lines)
fid = fopen(file, 'w');
fprintf(fid, '%s\n', lines);
fclose(fid);
end

function leaveFixtures(fx)
if isappdata(groot, 'LINE_MEXBUILD_RECS'), rmappdata(groot, 'LINE_MEXBUILD_RECS'); end
if isappdata(groot, 'LINE_MEXBUILD_FILE'), rmappdata(groot, 'LINE_MEXBUILD_FILE'); end
clear mexbuild_record fxa fxb
rmpath(fx);
rmdir(fx, 's');
end
