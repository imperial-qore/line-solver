function B = ssa_batch_count()
% B = SSA_BATCH_COUNT()
%
% @brief Number of batches of the SSA batch-means confidence intervals
% @return B Batch count, the same in every SSA engine and codebase
%
% Twenty non-overlapping batches of equal length, cut from the post-warmup
% path: few enough that each batch mean is close to independent of its
% neighbours on a run of the default length, many enough that the Student t
% quantile with B-1 degrees of freedom is not inflated by a tiny sample.
% Schmeiser (Oper. Res. 30(3), 1982) recommends 10 to 30.
B = 20;
end
