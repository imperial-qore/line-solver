% Coder entry points for univariate moment conversions. Both row and column
% inputs use this signature; each function preserves the input orientation.
cfg = coder.config('mex','ecoder',false);
cfg.GenerateReport = false;
vector = coder.typeof(0,[Inf Inf],[1 1]);

codegen -config cfg moment_binotrans -args {vector}
codegen -config cfg moment_binotransinv -args {vector}
codegen -config cfg moment_binomial_from_factorial -args {vector}
codegen -config cfg moment_factorial_from_binomial -args {vector}
codegen -config cfg moment_cumulant_from_raw -args {vector}
codegen -config cfg moment_raw_from_cumulant -args {vector}
