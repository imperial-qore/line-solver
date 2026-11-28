%{ @file sn_is_discrete_time.m
 %  @brief Decides whether a model lives on a discrete (slotted) time scale
 %
 %  @author LINE Development Team
%}

%{
 % @brief Decides whether a model lives on a discrete (slotted) time scale
 %
 % @details
 % A model is discrete-time when every enabled interarrival and service law is
 % lattice-valued on a common slot length d, and at least one of them is
 % intrinsically discrete. The slot length is the LATTICE UNIT: a law keeps the
 % meaning it has in every other solver, and is admitted when each of its
 % samples is a positive multiple of d, which is the rule the LDES slotted
 % engine enforces in slotSnap. Geometric (support {1,2,...}), DMAP and
 % DiscreteUniform (integral bounds) step in whole time units, so they are on
 % the lattice exactly when 1/d is an integer; Det(v) is on it when v/d is a
 % positive integer. Immediate is deliberately not a lattice law: a zero
 % interval is not a point of {d,2d,...}.
 %
 % Under timescale 'auto' a model whose laws are all Det is NOT discrete-time,
 % even when every value is a whole number of slots: D/D/c is a continuous-time
 % model with a continuous-time answer, and only a Geometric, DiscreteUniform
 % or DMAP says that the model was written per slot. An explicit
 % timescale='discrete' (or slotted=true) still admits it.
 %
 % The test runs on sn.procid, sn.rates and sn.scv rather than on sn.proc,
 % because refreshProcessRepresentations already replaced a Geometric by a
 % continuous MAP fit through convertToMAP. procid keeps the requested family
 % and (mean, SCV) identify the member of it exactly for every family above,
 % so the discrete law can be rebuilt losslessly. DMAP is the exception: its
 % (D0,D1) pair survives verbatim in sn.proc because it already has MAP shape.
 %
 % @par Syntax:
 % @code
 % bool = sn_is_discrete_time(sn)
 % [bool, slotLength, info] = sn_is_discrete_time(sn, options)
 % @endcode
 %
 % @par Parameters:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>sn<td>Network structure
 % <tr><td>options<td>(Optional) solver options; reads config.slotted,
 %                    config.timescale ('auto' default, 'discrete',
 %                    'continuous') and config.slotlength (default 1)
 %                    through LINE_SLOTTED_REQUEST
 % </table>
 %
 % @par Returns:
 % <table>
 % <tr><th>Name<th>Description
 % <tr><td>bool<td>True when the model is discrete-time on slotLength
 % <tr><td>slotLength<td>Slot length in model time units
 % <tr><td>info<td>Struct with fields hasLattice, hasContinuous, mixed,
 %                 hasDmap, hasIntrinsic and reason (empty when bool is true)
 % </table>
%}
function [bool, slotLength, info] = sn_is_discrete_time(sn, options)

if nargin < 2
    options = struct();
end

[timescale, slotLength] = line_slotted_request(options);

info = struct('hasLattice', false, 'hasContinuous', false, 'mixed', false, ...
    'hasDmap', false, 'hasIntrinsic', false, 'reason', '');

if strcmp(timescale, 'continuous')
    bool = false;
    return;
end

M = sn.nstations;
K = sn.nclasses;
tol = GlobalConstants.FineTol;
% Geometric, DiscreteUniform and DMAP step in whole time units: they are on the
% lattice {d,2d,...} exactly when one time unit is a whole number of slots.
unitSlots = 1 / slotLength;
unitOnLattice = round(unitSlots) >= 1 && abs(unitSlots - round(unitSlots)) <= tol * max(1, unitSlots);

for ist = 1:M
    for r = 1:K
        procType = sn.procid(ist, r);
        if isnan(procType) || procType == ProcessType.DISABLED
            continue;
        end
        rate = sn.rates(ist, r);
        if isnan(rate) || rate <= 0
            % a disabled or absent class carries no interval law
            continue;
        end
        meanTime = 1 / rate;
        meanSlots = meanTime / slotLength;
        switch procType
            case ProcessType.GEOMETRIC
                % mean 1/p time units; p in (0,1] is recovered exactly from the mean
                info.hasLattice = true;
                info.hasIntrinsic = true;
                if meanTime < 1 - tol
                    info.hasContinuous = true;
                    info.reason = sprintf(['Geometric at station %d class %d has mean %g, ' ...
                        'below the minimum of its support {1,2,...}.'], ist, r, meanTime);
                elseif ~unitOnLattice
                    info.hasContinuous = true;
                    info.reason = off_lattice_reason('Geometric', ist, r, slotLength);
                end
            case ProcessType.DMAP
                info.hasLattice = true;
                info.hasDmap = true;
                info.hasIntrinsic = true;
                if ~unitOnLattice
                    info.hasContinuous = true;
                    info.reason = off_lattice_reason('DMAP', ist, r, slotLength);
                end
            case ProcessType.DUNIFORM
                info.hasLattice = true;
                info.hasIntrinsic = true;
                [lo, hi] = duniform_bounds(meanTime, sn.scv(ist, r));
                if isnan(lo) || lo < 1 - tol
                    info.hasContinuous = true;
                    info.reason = sprintf(['DiscreteUniform at station %d class %d spans [%g,%g], ' ...
                        'which is not contained in {1,2,...}.'], ist, r, lo, hi);
                elseif ~unitOnLattice
                    info.hasContinuous = true;
                    info.reason = off_lattice_reason('DiscreteUniform', ist, r, slotLength);
                end
            case ProcessType.DET
                if abs(meanSlots - round(meanSlots)) <= tol * max(1, meanSlots) && round(meanSlots) >= 1
                    info.hasLattice = true;
                else
                    % a Det off the lattice is what makes the model continuous
                    info.hasContinuous = true;
                    info.reason = sprintf(['Det at station %d class %d is %g, which is not a ' ...
                        'positive multiple of the slot length %g.'], ist, r, meanTime, slotLength);
                end
            otherwise
                info.hasContinuous = true;
        end
    end
end

info.mixed = info.hasLattice && info.hasContinuous;

if strcmp(timescale, 'discrete')
    if info.mixed
        line_error(mfilename, ['A discrete time scale was requested (options.config.slotted or timescale=''discrete'') but the model ' ...
            'mixes lattice and non-lattice laws. %s'], info.reason);
    end
    if ~info.hasLattice
        line_error(mfilename, ['A discrete time scale was requested (options.config.slotted or timescale=''discrete'') but no ' ...
            'interarrival or service law is lattice-valued on a slot of %g. %s'], slotLength, info.reason);
    end
    bool = true;
    return;
end

% A model of Det laws alone is a continuous-time model (D/D/c) unless the
% caller says otherwise: auto needs a law that was written per slot.
bool = info.hasLattice && ~info.hasContinuous && info.hasIntrinsic;

if ~bool && info.hasDmap
    % A DMAP has no continuous-time reading: its (D0,D1) are probability
    % matrices, so the CTMC machinery would compute inv(-D0) where the law
    % needs inv(I-D0) and return a wrong number in silence.
    line_error(mfilename, ['The model mixes a DMAP with continuous-time laws. A DMAP is only ' ...
        'defined on a slotted time scale, so no solver can interpret this model. %s'], info.reason);
end

if ~bool && isempty(info.reason) && info.mixed
    info.reason = 'the model mixes lattice-valued and continuous laws';
end

end

%% Reason for a whole-time-unit law on a lattice that does not divide one unit
function reason = off_lattice_reason(family, ist, r, slotLength)
reason = sprintf(['%s at station %d class %d steps in whole time units, which are not ' ...
    'multiples of the slot length %g. A slot length d admits it only when 1/d is an integer.'], ...
    family, ist, r, slotLength);
end

%% Recovers the integral bounds of a DiscreteUniform from its mean and SCV
function [lo, hi] = duniform_bounds(meanSlots, scv)
if isnan(scv) || scv < 0
    lo = NaN; hi = NaN;
    return;
end
varSlots = scv * meanSlots^2;
% var = ((hi-lo+1)^2-1)/12 for integral bounds
width = sqrt(max(0, 12 * varSlots + 1)) - 1;
lo = round(meanSlots - width / 2);
hi = round(meanSlots + width / 2);
end
