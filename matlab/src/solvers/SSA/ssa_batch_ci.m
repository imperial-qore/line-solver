function [QNCI, UNCI, RNCI, TNCI, ANCI, WNCI] = ssa_batch_ci(batchStats, confintLevel, sn)
% [QNCI, UNCI, RNCI, TNCI, ANCI, WNCI] = SSA_BATCH_CI(BATCHSTATS, CONFINTLEVEL, SN)
%
% @brief Batch-means confidence half-widths of the SSA steady-state metrics
% @param batchStats Struct with fields Q, U, T, R, each B x M x K: the metric
%        as the engine estimates it, restricted to one batch of the path
% @param confintLevel Confidence level in (0,1), e.g. 0.95
% @param sn Network structure
% @return QNCI,UNCI,RNCI,TNCI,ANCI,WNCI Half-widths (M x K) of the two-sided
%         intervals
%
% Each engine cuts its post-warmup path into ssa_batch_count() batches of
% equal length and applies its OWN point estimator to each batch, so every
% metric gets the interval of the estimator it is reported with: QLen from the
% time-averaged per-class population, Tput from the departure-rate integral,
% Util through the same scheduling-specific rule as the point value, and
% RespT as the per-batch ratio QLen/Tput (a ratio estimator, consistent as
% the batch length grows). An Immediate station takes its per-batch Tput from
% flow balance, as the point value does (ssa_imm_tput_balance), and ArvR and
% ResidT are derived per batch by the same maps getAvg applies to the point
% values (sn_get_arvr_from_tput, sn_get_residt_from_respt). The
% half-width is t_{1-a/2,B-1} * s / sqrt(B), with s the sample standard
% deviation of the B batch means (Schmeiser, Oper. Res. 30(3), 1982). With fewer than two batches the half-widths are zero-sized
% empty matrices, which getAvg reports as "no interval".
QNCI = []; UNCI = []; RNCI = []; TNCI = []; ANCI = []; WNCI = [];
if isempty(batchStats) || ~isstruct(batchStats) || size(batchStats.Q, 1) < 2
    return
end
B = size(batchStats.Q, 1);
M = sn.nstations;
K = sn.nclasses;
Ab = zeros(B, M, K);
Wb = zeros(B, M, K);
WH = repmat({struct('disabled', false)}, M, K);
for b = 1:B
    Tb = reshape(batchStats.T(b,:,:), M, K);
    Rb = reshape(batchStats.R(b,:,:), M, K);
    [Tb, Rb] = ssa_imm_tput_balance(sn, reshape(batchStats.Q(b,:,:), M, K), Rb, Tb, zeros(1,K), zeros(1,K));
    batchStats.T(b,:,:) = Tb;
    batchStats.R(b,:,:) = Rb;
    An = sn_get_arvr_from_tput(sn, Tb, Tb);
    if ~isempty(An)
        Ab(b,:,:) = An;
    end
    Wn = sn_get_residt_from_respt(sn, Rb, WH);
    Wn(isnan(Wn)) = 0;
    Wb(b,:,:) = Wn;
end
tq = sim_tinv(1 - (1 - confintLevel) / 2, B - 1);
hw = @(X) reshape(tq * std(X, 0, 1) / sqrt(B), M, K);
QNCI = hw(batchStats.Q);
UNCI = hw(batchStats.U);
TNCI = hw(batchStats.T);
RNCI = hw(batchStats.R);
ANCI = hw(Ab);
WNCI = hw(Wb);
end
