package jline.api.sn;

import jline.lang.NetworkStruct;
import jline.lang.constant.ProcessType;
import jline.lang.nodes.Station;
import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.solvers.SlottedRequest;
import jline.solvers.SolverOptions;

/**
 * Decides whether a model lives on a discrete (slotted) time scale.
 *
 * <p>A model is discrete-time when every enabled interarrival and service law
 * is lattice-valued on a common slot length and at least one of them is
 * intrinsically discrete. The slot length d is the LATTICE UNIT: a law keeps
 * the meaning it has in every other solver and is admitted when each of its
 * samples is a positive multiple of d, the rule the LDES slotted engine
 * enforces in slotSnap. Geometric (support {1,2,...}), DMAP and
 * DiscreteUniform (integral bounds) step in whole time units, so they are on
 * the lattice exactly when 1/d is an integer; Det(v) is on it when v/d is a
 * positive integer. Immediate is deliberately not a lattice law: a zero
 * interval is not a point of {d,2d,...}.
 *
 * <p>Under timescale "auto" a model whose laws are all Det is NOT
 * discrete-time: D/D/c is a continuous-time model with a continuous-time
 * answer, and only a Geometric, DiscreteUniform or DMAP says that the model was
 * written per slot. An explicit discrete request still admits it.
 *
 * <p>The test runs on procid, rates and scv rather than on proc, because the
 * struct refresh may already have replaced a lattice law by a continuous
 * surrogate. procid keeps the requested family and (mean, SCV) identify the
 * member of it exactly for every family above.
 *
 * <p>MATLAB twin: sn_is_discrete_time.m
 */
public final class SnIsDiscreteTime {
    private SnIsDiscreteTime() {}

    /** Outcome of the test: the verdict, the slot length and why it failed. */
    public static final class Result {
        public final boolean isDiscreteTime;
        public final double slotLength;
        public final boolean hasLattice;
        public final boolean hasContinuous;
        public final boolean hasDmap;
        /** A Geometric, DiscreteUniform or DMAP law: the model was written per slot. */
        public final boolean hasIntrinsic;
        public final String reason;

        public Result(boolean isDiscreteTime, double slotLength, boolean hasLattice,
                      boolean hasContinuous, boolean hasDmap, boolean hasIntrinsic, String reason) {
            this.isDiscreteTime = isDiscreteTime;
            this.slotLength = slotLength;
            this.hasLattice = hasLattice;
            this.hasContinuous = hasContinuous;
            this.hasDmap = hasDmap;
            this.hasIntrinsic = hasIntrinsic;
            this.reason = reason;
        }
    }

    public static Result snIsDiscreteTime(NetworkStruct sn, SolverOptions options) {
        double tol = 1e-8;
        SlottedRequest req = SlottedRequest.of(options);
        String timescale = req.mode;
        double slotLength = req.slotLength;
        if ("continuous".equals(timescale)) {
            return new Result(false, slotLength, false, false, false, false, "");
        }

        boolean hasLattice = false;
        boolean hasContinuous = false;
        boolean hasDmap = false;
        boolean hasIntrinsic = false;
        String reason = "";

        // Geometric, DiscreteUniform and DMAP step in whole time units: they are on
        // the lattice {d,2d,...} exactly when one time unit is a whole number of slots.
        double unitSlots = 1.0 / slotLength;
        boolean unitOnLattice = Math.round(unitSlots) >= 1
                && Math.abs(unitSlots - Math.round(unitSlots)) <= tol * Math.max(1.0, unitSlots);

        for (int ist = 0; ist < sn.nstations; ist++) {
            Station station = sn.stations.get(ist);
            for (int r = 0; r < sn.nclasses; r++) {
                ProcessType procType = null;
                if (sn.procid.containsKey(station)) {
                    procType = sn.procid.get(station).get(sn.jobclasses.get(r));
                }
                if (procType == null || procType == ProcessType.DISABLED) {
                    continue;
                }
                double rate = sn.rates.get(ist, r);
                if (Double.isNaN(rate) || rate <= 0) {
                    continue;
                }
                double meanTime = 1.0 / rate;
                double meanSlots = meanTime / slotLength;

                if (procType == ProcessType.GEOMETRIC) {
                    hasLattice = true;
                    hasIntrinsic = true;
                    if (meanTime < 1 - tol) {
                        hasContinuous = true;
                        reason = "Geometric at station " + ist + " class " + r + " has mean "
                                + meanTime + ", below the minimum of its support {1,2,...}.";
                    } else if (!unitOnLattice) {
                        hasContinuous = true;
                        reason = offLattice("Geometric", ist, r, slotLength);
                    }
                } else if (procType == ProcessType.DMAP) {
                    hasLattice = true;
                    hasDmap = true;
                    hasIntrinsic = true;
                    if (!unitOnLattice) {
                        hasContinuous = true;
                        reason = offLattice("DMAP", ist, r, slotLength);
                    }
                } else if (procType == ProcessType.DUNIFORM) {
                    hasLattice = true;
                    hasIntrinsic = true;
                    double varTime = sn.scv.get(ist, r) * meanTime * meanTime;
                    double width = Math.sqrt(Math.max(0.0, 12 * varTime + 1)) - 1;
                    long lo = Math.round(meanTime - width / 2);
                    if (lo < 1) {
                        hasContinuous = true;
                        reason = "DiscreteUniform at station " + ist + " class " + r
                                + " is not contained in {1,2,...}.";
                    } else if (!unitOnLattice) {
                        hasContinuous = true;
                        reason = offLattice("DiscreteUniform", ist, r, slotLength);
                    }
                } else if (procType == ProcessType.DET) {
                    if (Math.abs(meanSlots - Math.round(meanSlots)) <= tol * Math.max(1.0, meanSlots)
                            && Math.round(meanSlots) >= 1) {
                        hasLattice = true;
                    } else {
                        // a Det off the lattice is what makes the model continuous
                        hasContinuous = true;
                        reason = "Det at station " + ist + " class " + r + " is " + meanTime
                                + ", which is not a positive multiple of the slot length " + slotLength + ".";
                    }
                } else {
                    hasContinuous = true;
                }
            }
        }

        if ("discrete".equals(timescale)) {
            if (hasLattice && hasContinuous) {
                throw new LineInputException(ErrorId.input("Model"), "A discrete time scale was requested "
                        + "(config.slotted or timescale='discrete') but the model mixes lattice and "
                        + "non-lattice laws. " + reason);
            }
            if (!hasLattice) {
                throw new LineInputException(ErrorId.input("Model"), "A discrete time scale was requested "
                        + "(config.slotted or timescale='discrete') but no interarrival or service law is "
                        + "lattice-valued on a slot of " + slotLength + ". " + reason);
            }
            return new Result(true, slotLength, hasLattice, hasContinuous, hasDmap, hasIntrinsic, "");
        }

        // A model of Det laws alone is a continuous-time model (D/D/c) unless the
        // caller says otherwise: auto needs a law that was written per slot.
        boolean isDT = hasLattice && !hasContinuous && hasIntrinsic;

        if (!isDT && hasDmap) {
            // A DMAP has no continuous-time reading: its (D0,D1) are probability
            // matrices, so the CTMC machinery would compute inv(-D0) where the
            // law needs inv(I-D0) and return a wrong number in silence.
            throw new LineInputException(ErrorId.input("Model"), "The model mixes a DMAP with "
                    + "continuous-time laws. A DMAP is only defined on a slotted time scale, so no "
                    + "solver can interpret this model. " + reason);
        }

        return new Result(isDT, slotLength, hasLattice, hasContinuous, hasDmap, hasIntrinsic, reason);
    }

    private static String offLattice(String family, int ist, int r, double slotLength) {
        return family + " at station " + ist + " class " + r + " steps in whole time units, which "
                + "are not multiples of the slot length " + slotLength + ". A slot length d admits it "
                + "only when 1/d is an integer.";
    }
}
