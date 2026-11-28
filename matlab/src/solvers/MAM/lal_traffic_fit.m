function fit = lal_traffic_fit(traffic, original, method, compressMethod, fitTime, fitTolerance)
% FIT = LAL_TRAFFIC_FIT(TRAFFIC, ORIGINAL, METHOD, COMPRESSMETHOD, FITTIME, FITTOLERANCE)
%
% Fit the offered marked streams of TRAFFIC (from lal_traffic_offered) and
% enforce a finite-time counting budget (MATLAB port of
% solver_mam.lal_traffic.fit_traffic). METHOD is 'compress' (ORIGINAL, the
% superposed MMAP, is compressed by COMPRESSMETHOD) or 'interpos' (each
% stream is fitted by an M3PP(2,m) and the fits are interleaved).
%
% FIT fields: fitted (MMAP cell {D0, D1, D1c...}), before_rate, after_rate
% (column vectors), before_cov, after_cov, rate_error, covariance_error.
% Every error check is relative to its own reference quantity, per mark: a
% rate by its own magnitude, a count covariance by the product of the two
% reference standard deviations, with a floor of max(realmin, 1e-12 * max)
% only where the reference is zero. The count rates and covariances are
% computed by lal_traffic_count_statistics with a scale-free block
% exponential, and the fit itself runs on
% rates divided by the largest rate when that rate lies outside [1e-8, 1e8].
%
% Copyright (c) 2012-2026, Imperial College London
% All rights reserved.
if ~isfinite(fitTime) || fitTime <= 0
    error('LINE:input:Option', '%s', 'lal_fit_time must be finite and positive');
end
if ~isfinite(fitTolerance) || fitTolerance < 0
    error('LINE:input:Option', '%s', 'lal_fit_tolerance must be finite and nonnegative');
end
if strcmp(method, 'compress') && isempty(original)
    refuse('Compression requires the original superposed MMAP within its storage limit.');
end
streams = traffic.streams;
for s = 1:numel(streams)
    if ~lal_mam_irreducible(streams{s}{1} + streams{s}{2})
        refuse('Traffic fitting requires irreducible offered phase processes.');
    end
    if ~any(streams{s}{2}(:) > 0)
        refuse('Traffic fitting does not support an entirely zero-rate source.');
    end
end
largestRate = 0;
for s = 1:numel(streams)
    for k = 1:numel(streams{s})
        largestRate = max(largestRate, max(abs(streams{s}{k}(:))));
    end
end
if largestRate < 1e-8 || largestRate > 1e8
    factor = largestRate;
else
    factor = 1.0;
end
if ~isfinite(factor) || factor <= 0 || ~isfinite(fitTime * factor) || fitTime * factor == 0
    refuse('Traffic fitting time scale exceeds numerical limits.');
end
fittingStreams = cellfun(@(st) cellfun(@(x) double(full(x)) / factor, st, 'UniformOutput', false), ...
    streams, 'UniformOutput', false);
if isempty(original)
    fittingOriginal = original;
else
    fittingOriginal = cellfun(@(x) double(full(x)) / factor, original, 'UniformOutput', false);
end
fittingTime = fitTime * factor;
switch method
    case 'compress'
        if strcmp(compressMethod, 'exponential')
            fitted = lal_mam_compress_exponential(fittingOriginal);
        else
            fitted = mmap_compress(fittingOriginal, struct('method', compressMethod));
        end
    case 'interpos'
        if numel(streams) < 2
            refuse('Interposition requires at least two independent marked sources.');
        end
        fs = cell(1, numel(streams));
        for s = 1:numel(streams)
            fs{s} = fitSource(fittingStreams{s}, fittingTime);
        end
        orders = cellfun(@(x) size(x{1}, 1), fs);
        if any(orders ~= 1 & orders ~= 2)
            refuse('Interposition requires one- or two-phase fitted source processes.');
        end
        % Interleaving differences successive upward rates. Order the inputs
        % to make those differences nonnegative where possible, then restore
        % the declared mark order in the result.
        nondeg = find(orders == 2);
        poisson = find(orders == 1);
        up = arrayfun(@(i) fs{i}{1}(1, 2), nondeg);
        [~, perm] = sort(up, 'descend');
        order = nondeg(perm);
        % A Poisson flow needs no additional interleaving level: it fires at
        % every phase. Avoid introducing unreachable levels for those flows.
        if ~isempty(order)
            combined = m3pp2m_interleave(fs(order));
        else
            combined = {0, 0};
        end
        slices = cell(1, numel(fs));
        offset = 3;
        for i = order
            cnt = numel(fs{i}) - 2;
            slices{i} = combined(offset:offset + cnt - 1);
            offset = offset + cnt;
        end
        n = size(combined{1}, 1);
        added = 0;
        for i = poisson
            slices{i} = cellfun(@(mk) eye(n) * mk(1, 1), fs{i}(3:end), 'UniformOutput', false);
            added = added + sum(cellfun(@(mk) mk(1, 1), fs{i}(3:end)));
        end
        fitted = {combined{1} - eye(n) * added, combined{2} + eye(n) * added};
        for i = 1:numel(fs)
            fitted = [fitted, slices{i}]; %#ok<AGROW>
        end
    otherwise
        error('LINE:input:Option', '%s', 'Unknown LAL traffic fitting method');
end
fitted = cellfun(@(x) double(full(x)) * factor, fitted, 'UniformOutput', false);
fittedScale = max([realmin; reshape(cellfun(@(x) max([0; abs(x(:))]), fitted), [], 1)]);
if numel(fitted) ~= numel(traffic.marks) + 2 || any(cellfun(@(x) ~all(isfinite(x(:))), fitted)) ...
        || ~mmap_isfeasible(fitted, 1e-10 * fittedScale)
    refuse('The fitted marked process is infeasible or lost mark matrices.');
end
offDiagonal = fitted{1};
offDiagonal(1:size(offDiagonal, 1) + 1:end) = 0;
if any(offDiagonal(:) < 0) || any(diag(fitted{1}) > 0) || any(cellfun(@(x) any(x(:) < 0), fitted(2:end)))
    refuse('The fitted marked process contains negative transition rates.');
end
rowError = abs(sum(fitted{1} + fitted{2}, 2));
rowScale = max(sum(abs(fitted{1}) + abs(fitted{2}), 2), realmin);
if any(rowError > 1e-10 * rowScale)
    refuse('The fitted marked process has invalid generator row sums.');
end
markSum = zeros(size(fitted{2}));
for k = 3:numel(fitted)
    markSum = markSum + fitted{k};
end
markScale = max(max(abs(fitted{2}), abs(markSum)), realmin);
if any(any(abs(fitted{2} - markSum) > 1e-10 * markScale))
    refuse('The fitted aggregate event matrix does not match its marks.');
end
if ~lal_mam_irreducible(fitted{1} + fitted{2})
    refuse('The fitted offered phase process is reducible.');
end
beforeRate = []; covs = cell(1, numel(streams));
for s = 1:numel(streams)
    [r, covs{s}] = lal_traffic_count_statistics(streams{s}, fitTime);
    beforeRate = [beforeRate; r]; %#ok<AGROW>
end
beforeCov = blkdiag(covs{:});
[afterRate, afterCov] = lal_traffic_count_statistics(fitted, fitTime);
if ~all(isfinite(beforeRate)) || ~all(isfinite(afterRate)) || ~all(isfinite(beforeCov(:))) || ~all(isfinite(afterCov(:)))
    refuse('Traffic fit counting statistics are not finite.');
end
tiny = realmin;
covList = {beforeCov, afterCov};
for c = 1:2
    C = covList{c};
    scale = max(tiny, max(abs(C(:))));
    if any(any(abs(C - C') > 1e-8 * scale)) || min(eig((C + C') / 2)) < -1e-8 * scale
        refuse('Traffic fit count covariance is numerically invalid.');
    end
end
% Check every mark, rather than allowing a large class to mask the loss of a
% low-rate one. Cross-covariances are scaled by the geometric mean of the two
% reference variances, which stays meaningful when the original
% cross-covariance is zero.
rateFloor = max(tiny, max(abs(beforeRate)) * 1e-12);
rateScale = abs(beforeRate);
rateScale(rateScale <= 0) = rateFloor;
covFloor = max(tiny, max(abs(beforeCov(:))) * 1e-12);
sd = sqrt(max(diag(beforeCov), 0));
covScale = sd * sd';
covScale(covScale <= 0) = covFloor;
rateError = max(abs(afterRate - beforeRate) ./ rateScale);
covError = max(max(abs(afterCov - beforeCov) ./ covScale));
if max(rateError, covError) > fitTolerance
    refuse(sprintf('Traffic fit error exceeds lal_fit_tolerance: rate=%s, count covariance=%s.', ...
        lal_mam_g(rateError), lal_mam_g(covError)));
end
fit = struct('fitted', {fitted}, 'before_rate', beforeRate, 'after_rate', afterRate, ...
    'before_cov', beforeCov, 'after_cov', afterCov, 'rate_error', rateError, 'covariance_error', covError);
end

function src = fitSource(src, fitTime)
% A one- or two-phase M3PP is already in the required family. Avoid an
% unnecessary, potentially ill-conditioned moment fit.
if size(src{1}, 1) <= 2
    diagMarks = true;
    for k = 3:numel(src)
        mk = src{k};
        scale = max(realmin, max(abs(mk(:))));
        if max(max(abs(mk - diag(diag(mk))))) > 1e-12 * scale
            diagMarks = false;
            break
        end
    end
    if diagMarks
        return
    end
end
sourceScale = max(cellfun(@(x) max(abs(x(:))), src));
if sourceScale < 1e-8 || sourceScale > 1e8
    localFactor = sourceScale;
else
    localFactor = 1.0;
end
localTime = fitTime * localFactor;
if ~isfinite(localTime) || localTime <= 0
    refuse('An interposition source has an unsupported time scale.');
end
normalized = cellfun(@(x) double(full(x)) / localFactor, src, 'UniformOutput', false);
src = m3pp2m_fitc_theoretical(normalized, 'exact_delta', localTime, 1e6);
src = cellfun(@(x) double(full(x)) * localFactor, src, 'UniformOutput', false);
end

function refuse(msg)
error('LINE:unsupported:Model', '%s', msg);
end
