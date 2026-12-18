function perfopt_micro()
% PERFOPT_MICRO Micro-benchmarks behind the SSA memoization design.
rng(23000, 'twister');
gs = RandStream.getGlobalStream();
N = 2e5;
t = tic; for i = 1:N, s = gs.State; end; a = toc(t) / N; %#ok<NASGU>
fprintf('PERFOPT MICRO RandStream.State get      %.2f us\n', a * 1e6);
s0 = gs.State;
t = tic; for i = 1:N, e = isequal(gs.State, s0); end; a = toc(t) / N; %#ok<NASGU>
fprintf('PERFOPT MICRO State get + isequal       %.2f us\n', a * 1e6);
t = tic; for i = 1:N, s = gs.State; q = s(end); end; a = toc(t) / N; %#ok<NASGU>
fprintf('PERFOPT MICRO State get + last element  %.2f us\n', a * 1e6);
s1 = gs.State; rand; s2 = gs.State;
fprintf('PERFOPT MICRO changed entries after one rand: %d, last %d -> %d, numel %d\n', ...
    nnz(s1 ~= s2), s1(end), s2(end), numel(s1));
x = [1 2 3 0 0 1 0]; y = [1 2 3 0 0 1 0];
t = tic; for i = 1:N, e = isequal(x, y); end; a = toc(t) / N; %#ok<NASGU>
fprintf('PERFOPT MICRO isequal on a state row    %.2f us\n', a * 1e6);
global PERFOPT_G %#ok<GVMIS>
PERFOPT_G = 0;
t = tic; for i = 1:N, r = microDraw(); end; a = toc(t) / N; %#ok<NASGU>
fprintf('PERFOPT MICRO counted rand wrapper      %.2f us\n', a * 1e6);
t = tic; for i = 1:N, r = rand; end; a = toc(t) / N; %#ok<NASGU>
fprintf('PERFOPT MICRO plain rand                %.2f us\n', a * 1e6);
end

function r = microDraw()
global PERFOPT_G %#ok<GVMIS>
PERFOPT_G = PERFOPT_G + 1;
r = rand;
end
