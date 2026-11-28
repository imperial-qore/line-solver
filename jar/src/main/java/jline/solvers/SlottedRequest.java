package jline.solvers;

import jline.io.ErrorId;
import jline.io.LineInputException;

/**
 * The one reading of the discrete-time switch shared by SolverNC, SolverMAM and
 * SolverLDES, so the same options mean the same thing to all three.
 *
 * <p>{@link #mode} is "discrete" when config.slotted is true or
 * config.timescale is "discrete", "continuous" when config.timescale is
 * "continuous", and "auto" otherwise. Asking for slotted together with a
 * continuous timescale is an error. What "auto" means is the solver's
 * business: MAM infers the time scale from the laws (SnIsDiscreteTime), NC and
 * LDES read it as continuous.
 *
 * <p>{@link #slotLength} is config.slotlength (default 1), the lattice unit d
 * in model time units. Every interarrival and service sample must be a
 * positive multiple of d; a law keeps its meaning whatever d is.
 *
 * <p>MATLAB twin: line_slotted_request.m
 */
public final class SlottedRequest {

    /** "auto", "discrete" or "continuous". */
    public final String mode;
    /** The lattice unit d in model time units. */
    public final double slotLength;

    private SlottedRequest(String mode, double slotLength) {
        this.mode = mode;
        this.slotLength = slotLength;
    }

    /** True when a discrete time scale was requested. */
    public boolean isDiscrete() {
        return "discrete".equals(mode);
    }

    /**
     * Whether an LDES run is slotted: its own {@code LDESOptions.slotted} or a
     * discrete request through options.config, so config.slotted means the same
     * to LDES as to NC and MAM.
     */
    public static boolean ldesSlotted(SolverOptions options) {
        boolean own = options instanceof jline.solvers.ldes.LDESOptions
                && ((jline.solvers.ldes.LDESOptions) options).slotted;
        return own || of(options).isDiscrete();
    }

    /**
     * The LDES slot length: options.config.slotlength when set, else
     * {@code LDESOptions.slotLength}, else 1.
     */
    public static double ldesSlotLength(SolverOptions options) {
        if (options != null && options.config != null && options.config.slotlength != null) {
            return of(options).slotLength;
        }
        if (options instanceof jline.solvers.ldes.LDESOptions) {
            return ((jline.solvers.ldes.LDESOptions) options).slotLength;
        }
        return 1.0;
    }

    public static SlottedRequest of(SolverOptions options) {
        String timescale = "auto";
        boolean slotted = false;
        double slotLength = 1.0;
        if (options != null && options.config != null) {
            Object ts = options.config.get("timescale");
            if (ts instanceof String) {
                timescale = ((String) ts).toLowerCase();
            }
            slotted = options.config.slotted;
            // slotlength is a typed Config field; unset (null) keeps the default of 1
            if (options.config.slotlength != null) {
                slotLength = options.config.slotlength;
            }
        }
        if (!"auto".equals(timescale) && !"discrete".equals(timescale) && !"continuous".equals(timescale)) {
            throw new LineInputException(ErrorId.input("Option"),
                    "options.config.timescale must be 'auto', 'discrete' or 'continuous'.");
        }
        if (slotLength <= 0 || Double.isInfinite(slotLength) || Double.isNaN(slotLength)) {
            throw new LineInputException(ErrorId.input("Option"),
                    "options.config.slotlength must be a positive finite scalar.");
        }
        if (slotted && "continuous".equals(timescale)) {
            throw new LineInputException(ErrorId.input("Option"),
                    "options.config.slotted=true asks for a discrete time scale but "
                            + "options.config.timescale='continuous' asks for a continuous one.");
        }
        return new SlottedRequest(slotted ? "discrete" : timescale, slotLength);
    }
}
