function RD = getCdfRespTLN(self)
% RD = GETCDFRESPTLN()
%
% Empirical response time distribution of every ENTRY of a LayeredNetwork,
% measured on the simulated sample path.
%
% The simulated counterpart of @SolverLN/getCdfRespT: where the moment3 pass
% fits an APH to three moments and convolves, this is the ecdf of the response
% times the run observed, so its tail is measured rather than extrapolated. The
% engine times each request from the instant the entry acquires a thread to the
% instant it replies -- the interval RLN averages -- so the mean of this law
% reproduces that row.
%
% RD is an (nentries x 1) cell of [F(t), t] matrices, in the entry-local index
% space (lsn.eshift + i), the column order every getCdfRespT in LINE follows. An
% entry the run observed nothing at is left EMPTY rather than filled with a
% guess.
%
% The run is JSON-mediated like every LDES run (2026-11-14): runAnalyzer asks
% the engine for --respt-samples, which the native C++ engine does not carry,
% so solveCli hands it to ldes.jar, and the samples come back in the layered
% ldes-result under entryRespTimeSamples. The ecdf is built here exactly as the
% JAR's computeEmpiricalCDF builds it: sorted samples, F = k/n, ties collapsed
% onto the largest F at each distinct time.
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.

if ~isa(self.model, 'LayeredNetwork')
    line_error('LINE:unsupported:Structure', mfilename, ['getCdfRespTLN requires a LayeredNetwork; this solver holds a ' ...
        'Network, whose response times are indexed by (station, class). Use getCdfRespT.']);
end

lsn = self.model.getStruct();
RD = cell(lsn.nentries, 1);
if GlobalConstants.DummyMode
    return
end

T0 = tic;
% The samples ride on the LN result, so the run has to have happened, and with
% the samples asked for: a run made by getAvg did not retain them.
if isempty(self.result) || ~isfield(self.result, 'LN') || isempty(self.result.LN) ...
        || isempty(self.result.LN.entryRespTimeSamples)
    options = self.getOptions;
    options.respt_samples = true;
    runAnalyzer(self, options);
end
samples = self.result.LN.entryRespTimeSamples;
if isempty(samples)
    line_error('LINE:unsupported:Analysis', mfilename, ['The LDES run returned no entry response time samples, ' ...
        'so an empirical CDF cannot be built. Increase options.samples, or shorten the warmup.']);
end

for e = 1:min(lsn.nentries, numel(samples))
    x = sort(samples{e}(:));
    n = numel(x);
    if n == 0
        continue
    end
    F = (1:n)' / n;
    last = [x(1:end-1) ~= x(2:end); true]; % the last of each run of ties
    RD{e} = [F(last), x(last)];
end

runtime = toc(T0);
self.setDistribResults(RD, runtime);
end
