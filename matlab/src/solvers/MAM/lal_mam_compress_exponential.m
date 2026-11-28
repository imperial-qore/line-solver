function out = lal_mam_compress_exponential(mmap)
% OUT = LAL_MAM_COMPRESS_EXPONENTIAL(MMAP) compress the MMAP cell {D0, D1,
% D1c...} to a marked Poisson process: one state carrying the aggregate rate,
% split across the marks by their arrival probabilities (MATLAB twin of the
% native-Python mmap_compress method 'exponential'). Preserves the aggregate
% and per-mark rates; discards every other statistic.
K = numel(mmap) - 2;
lam = map_lambda({mmap{1}, mmap{2}});
p = mmap_pc(mmap);
out = cell(1, K + 2);
out{1} = -lam;
out{2} = lam;
for c = 1:K
    out{2 + c} = p(c) * lam;
end
out = mmap_normalize(out);
end
