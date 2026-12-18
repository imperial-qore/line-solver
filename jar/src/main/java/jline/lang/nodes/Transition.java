/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.lang.nodes;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.io.LineUnsupportedException;
import jline.lang.FluidFlowDependence;
import jline.lang.FluidRateDependence;
import jline.lang.JobClass;
import jline.lang.Mode;
import jline.lang.Network;
import jline.lang.constant.TimingStrategy;
import jline.lang.processes.Distribution;
import jline.lang.processes.Exp;
import jline.lang.processes.Immediate;
import jline.lang.sections.Enabling;
import jline.lang.sections.Firing;
import jline.lang.sections.Timing;
import jline.util.SerializableFunction;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import static jline.io.InputOutput.line_error;
import static jline.io.InputOutput.mfilename;

/**
 * Transition as in a stochastic Petri net model
 */
public class Transition extends ServiceNode {
    public Map<Mode, Matrix> enablingConditions;
    public Map<Mode, Matrix> inhibitingConditions;
    public Map<Mode, Matrix> firingOutcomes;
    public Map<Mode, TimingStrategy> timingStrategies;
    public Map<Mode, Distribution> distributions;
    // Marking-dependent firing-rate multiplier g_mode(marking); absent == unit.
    public Map<Mode, SerializableFunction<Matrix, Double>> firingRateDependence;
    // Fluid arcs (FSPN) per mode, rows with 0-based place node indices: flows [node, rate per running server],
    // guards [node, sgn (+1 '>=', -1 '<='), threshold], impulses [node, delta]; dependences node -> h(level).
    public Map<Mode, Matrix> fluidRates;
    public Map<Mode, Matrix> fluidGuards;
    public Map<Mode, Matrix> fluidImpulses;
    public Map<Mode, List<FluidRateDependence>> fluidRateDependence;
    public Map<Mode, List<FluidFlowDependence>> fluidFlowDependence;
    public Matrix firingPriorities;
    public Matrix firingWeights;
    List<Mode> modes;
    Map<Mode, String> modeNames;
    Map<Mode, Integer> numberOfServers;
    int cap;

    public Transition(Network model, String nodeName) {
        super(nodeName);

        this.setModel(model);
        this.model.addNode(this);

        this.input = new Enabling();
        this.server = new Timing();
        this.output = new Firing(model.getClasses());

        this.cap = Integer.MAX_VALUE;
        this.enablingConditions = new HashMap<>();
        this.inhibitingConditions = new HashMap<>();
        this.modes = new ArrayList<>();
        this.modeNames = new java.util.LinkedHashMap<>();
        this.distributions = new HashMap<>();
        this.firingOutcomes = new HashMap<>();
        this.firingRateDependence = new HashMap<>();
        this.fluidRates = new HashMap<>();
        this.fluidGuards = new HashMap<>();
        this.fluidImpulses = new HashMap<>();
        this.fluidRateDependence = new HashMap<>();
        this.fluidFlowDependence = new HashMap<>();
        this.numberOfServers = new HashMap<>();
        this.timingStrategies = new HashMap<>();
        this.firingPriorities = new Matrix(0, 0);
        this.firingWeights = new Matrix(0, 0);
    }

    public Mode addMode(String modename) {
        Mode newmode = new Mode(this, modename);
        addMode(newmode);
        return newmode;
    }

    /**
     * Adds a firing mode with the given timing strategy; shorthand for
     * {@code addMode(modename)} followed by {@code setTimingStrategy(mode, timingStrategy)}.
     */
    public Mode addMode(String modename, TimingStrategy timingStrategy) {
        Mode newmode = addMode(modename);
        setTimingStrategy(newmode, timingStrategy);
        return newmode;
    }

    /**
     * Adds a TIMED firing mode with the given firing distribution; shorthand for
     * {@code addMode(modename, timingStrategy)} followed by
     * {@code setDistribution(mode, distribution)}. Refused for an IMMEDIATE mode.
     */
    public Mode addMode(String modename, TimingStrategy timingStrategy, Distribution distribution) {
        if (timingStrategy != TimingStrategy.TIMED) {
            throw new LineInputException(ErrorId.input("Argument"),
                    "A firing distribution can only be given in addMode for a TIMED mode; an IMMEDIATE mode fires in zero time.");
        }
        Mode newmode = addMode(modename, timingStrategy);
        setDistribution(newmode, distribution);
        return newmode;
    }

    public void addMode(Mode mode) {
        int nclasses = this.model.getNumberOfClasses();
        int nnodes = this.model.getNumberOfNodes();
        this.modes.add(mode);
        this.modeNames.put(mode, mode.getName());
        this.enablingConditions.put(mode, new Matrix(nnodes, nclasses));
        for (Mode m : modes) {
            Matrix E = this.enablingConditions.get(mode);
            if (E.getNumRows() != nnodes) {
                Matrix.concatRows(E, Matrix.zeros(nnodes - E.getNumRows(), E.getNumCols()), E);
            }
            if (E.getNumCols() != nclasses) {
                Matrix.concatColumns(E, Matrix.zeros(E.getNumRows(), nclasses - E.getNumCols()), E);
            }
        }
        // Inhibitor thresholds default to +Inf (no inhibition), mirroring MATLAB
        // Transition.addMode (inhibitingConditions{end+1} = Inf*ones(nnodes,nclasses)).
        Matrix inhInit = new Matrix(nnodes, nclasses);
        inhInit.fill(Double.POSITIVE_INFINITY);
        this.inhibitingConditions.put(mode, inhInit);
        for (Mode m : modes) {
            Matrix I = this.inhibitingConditions.get(mode);
            if (I.getNumRows() != nnodes) {
                Matrix pad = new Matrix(nnodes - I.getNumRows(), I.getNumCols());
                pad.fill(Double.POSITIVE_INFINITY);
                Matrix.concatRows(I, pad, I);
            }
            if (I.getNumCols() != nclasses) {
                Matrix pad = new Matrix(I.getNumRows(), nclasses - I.getNumCols());
                pad.fill(Double.POSITIVE_INFINITY);
                Matrix.concatColumns(I, pad, I);
            }
        }
        this.numberOfServers.put(mode, 1); // Initialise transition with 1 server
        this.timingStrategies.put(mode, TimingStrategy.TIMED);
        if (this.firingWeights.isEmpty()) {
            this.firingWeights = Matrix.singleton(1.0);
        } else {
            this.firingWeights = this.firingWeights.concatCols(Matrix.singleton(1.0));
        }
        if (this.firingPriorities.isEmpty()) {
            this.firingPriorities = Matrix.singleton(1.0);
        } else {
            this.firingPriorities = this.firingPriorities.concatCols(Matrix.singleton(1.0));
        }
        this.distributions.put(mode, new Exp(1));
        this.firingOutcomes.put(mode, new Matrix(nnodes, nclasses));
        this.fluidRates.put(mode, new Matrix(0, 2));
        this.fluidGuards.put(mode, new Matrix(0, 3));
        this.fluidImpulses.put(mode, new Matrix(0, 2));
        this.fluidRateDependence.put(mode, new ArrayList<FluidRateDependence>());
        this.fluidFlowDependence.put(mode, new ArrayList<FluidFlowDependence>());
    }

    public Distribution getFiringDistribution(Mode m) {
        return distributions.get(m);
    }

    /**
     * Mode names in declaration order, as MATLAB's {@code modeNames} cell and
     * Python's {@code _mode_names} list hold them: the order of
     * {@link #getModes()}, with any rename from {@link #setModeNames} applied.
     */
    public List<String> getModeNames() {
        List<String> names = new ArrayList<>(modes.size());
        for (Mode m : modes) {
            names.add(modeNames.get(m));
        }
        return names;
    }

    public List<Mode> getModes() {
        return modes;
    }

    public Matrix getNumberOfModeServers() {
        Matrix modeServers = new Matrix(1, getNumberOfModes(), getNumberOfModes());
        int mctr = 0;
        for (Mode m : modes) {
            modeServers.set(0, mctr, numberOfServers.get(m));
            mctr++;
        }
        return modeServers;
    }

    public int getNumberOfModeServers(Mode m) {
        return numberOfServers.get(m);
    }

    public int getNumberOfModes() {
        return modes.size();
    }

    public void setDistribution(Mode mode, Distribution distribution) {
        this.distributions.put(mode, distribution);
    }

    /**
     * Marking-dependent firing-rate multiplier for a timed mode. g(m) takes the
     * node-indexed input-place marking matrix and returns a positive scalar; the
     * effective firing rate of an enabled binding becomes rate_base(mode)*g(m).
     * Exact only for memoryless firing, so the mode must be TIMED and
     * exponentially distributed (mirrors the PS/FCFS-only station dependence).
     */
    public void setFiringRateDependence(Mode mode, SerializableFunction<Matrix, Double> g) {
        if (g != null) {
            if (this.timingStrategies.get(mode) == TimingStrategy.IMMEDIATE) {
                throw new LineUnsupportedException(ErrorId.unsupported("FiringRateDependence"), "Firing-rate dependence is not supported for IMMEDIATE modes; use setFiringWeights for immediate transitions.");
            }
            if (!(this.distributions.get(mode) instanceof Exp)) {
                throw new LineUnsupportedException(ErrorId.unsupported("FiringRateDependence"), "Firing-rate dependence is supported only for exponentially distributed (memoryless) firing; set an Exp distribution on the mode first.");
            }
        }
        this.firingRateDependence.put(mode, g);
    }

    public SerializableFunction<Matrix, Double> getFiringRateDependence(Mode mode) {
        return this.firingRateDependence.get(mode);
    }

    /**
     * Fluid flow of a TIMED mode into (rate &gt; 0) or out of (rate &lt; 0) the fluid place, per running
     * server: while the marking keeps k servers of the mode running, the level moves at k*rate. For a
     * single-server mode this is the classical FSPN rule "fluid flows while the transition is enabled".
     * A flow stops at the place's bounds: an empty place supplies no outflow beyond its inflow, a full
     * place admits no inflow beyond its outflow. A rate of 0 removes the arc.
     */
    public void setFluidRate(Mode mode, Place place, double rate) {
        int ind = fluidPlaceIndex(place);
        if (!Double.isFinite(rate)) {
            line_error(mfilename(new Object() {
            }), "The fluid rate must be a finite scalar.");
        }
        this.fluidRates.put(mode, setRow(this.fluidRates.get(mode), ind, rate));
    }

    /**
     * Enables the mode only while the level of the fluid place satisfies {@code level op threshold},
     * with op "&gt;=" or "&lt;=". A mode carries at most one guard per fluid place and all of them must
     * hold. A null or empty op removes the guard.
     */
    public void setFluidGuard(Mode mode, Place place, String op, double threshold) {
        int ind = fluidPlaceIndex(place);
        Matrix G = dropRows(this.fluidGuards.get(mode), ind, 3);
        if (op == null || op.isEmpty()) {
            this.fluidGuards.put(mode, G);
            return;
        }
        double sgn;
        if (">=".equals(op)) {
            sgn = 1;
        } else if ("<=".equals(op)) {
            sgn = -1;
        } else {
            line_error(mfilename(new Object() {
            }), "The fluid guard operator must be '>=' or '<='.");
            return;
        }
        if (!Double.isFinite(threshold) || threshold < 0) {
            line_error(mfilename(new Object() {
            }), "The fluid guard threshold must be a finite non-negative scalar.");
        }
        this.fluidGuards.put(mode, appendRow(G, new double[]{ind, sgn, threshold}));
    }

    /**
     * Every firing of the mode moves the level of the fluid place by delta at once (a deposit for
     * delta &gt; 0, a withdrawal for delta &lt; 0). The jump is truncated at the place's bounds; the
     * firing itself is never blocked. A delta of 0 removes the impulse.
     */
    public void setFluidImpulse(Mode mode, Place place, double delta) {
        int ind = fluidPlaceIndex(place);
        if (!Double.isFinite(delta)) {
            line_error(mfilename(new Object() {
            }), "The fluid impulse must be a finite scalar.");
        }
        this.fluidImpulses.put(mode, setRow(this.fluidImpulses.get(mode), ind, delta));
    }

    /**
     * Fluid-dependent firing rate of a TIMED, exponentially distributed mode: its rate is multiplied by
     * h(level), a non-negative function of the level of the fluid place. Several places multiply. A null
     * h removes the dependence on the place. Memoryless firing is required for the same reason as in
     * {@link #setFiringRateDependence}.
     */
    public void setFluidRateDependence(Mode mode, Place place, SerializableFunction<Double, Double> h) {
        int ind = fluidPlaceIndex(place);
        List<FluidRateDependence> D = new ArrayList<FluidRateDependence>();
        for (FluidRateDependence d : this.fluidRateDependence.get(mode)) {
            if (d.node != ind) {
                D.add(d);
            }
        }
        if (h != null) {
            if (this.timingStrategies.get(mode) == TimingStrategy.IMMEDIATE) {
                throw new LineUnsupportedException(ErrorId.unsupported("Transition"), "Fluid rate dependence is not supported for IMMEDIATE modes.");
            }
            if (!(this.distributions.get(mode) instanceof Exp)) {
                throw new LineUnsupportedException(ErrorId.unsupported("Distribution"), "Fluid rate dependence is supported only for exponentially distributed (memoryless) firing; set an Exp distribution on the mode first.");
            }
            D.add(new FluidRateDependence(ind, h));
        }
        this.fluidRateDependence.put(mode, D);
    }

    /**
     * Marking-dependent fluid flow: the flow of the mode into or out of the fluid place becomes
     * k*rate*phi(M), with k the running servers and rate the one set by {@link #setFluidRate}. phi is a
     * function of the (nnodes x nclasses) marking matrix M returning a non-negative scalar, as for
     * {@link #setFiringRateDependence}. M carries the token places readPlaces and holds every other row
     * at 0; with readPlaces null or empty it carries the input places of the mode, the marking
     * setFiringRateDependence reads. A null phi removes the dependence.
     */
    public void setFluidFlowDependence(Mode mode, Place place, SerializableFunction<Matrix, Double> phi,
                                       List<Place> readPlaces) {
        int ind = fluidPlaceIndex(place);
        List<FluidFlowDependence> D = new ArrayList<FluidFlowDependence>();
        for (FluidFlowDependence d : this.fluidFlowDependence.get(mode)) {
            if (d.node != ind) {
                D.add(d);
            }
        }
        if (phi != null) {
            java.util.TreeSet<Integer> read = new java.util.TreeSet<Integer>();
            if (readPlaces != null) {
                for (Place p : readPlaces) {
                    if (p == null) {
                        line_error(mfilename(new Object() {
                        }), "The places a fluid flow dependence reads must be Place nodes.");
                    }
                    read.add(p.getNodeIndex());
                }
            }
            int[] r = new int[read.size()];
            int i = 0;
            for (Integer v : read) {
                r[i++] = v;
            }
            D.add(new FluidFlowDependence(ind, phi, r));
        }
        this.fluidFlowDependence.put(mode, D);
    }

    /** Marking-dependent fluid flow reading the input places of the mode; see the four-argument form. */
    public void setFluidFlowDependence(Mode mode, Place place, SerializableFunction<Matrix, Double> phi) {
        setFluidFlowDependence(mode, place, phi, null);
    }

    /** @return the marking-dependent flow multipliers of the mode */
    public List<FluidFlowDependence> getFluidFlowDependence(Mode mode) {
        return this.fluidFlowDependence.get(mode);
    }

    /** @return the (F x 2) flow rows [place node index, rate] of the mode */
    public Matrix getFluidRates(Mode mode) {
        return this.fluidRates.get(mode);
    }

    /** @return the (G x 3) guard rows [place node index, sgn, threshold] of the mode */
    public Matrix getFluidGuards(Mode mode) {
        return this.fluidGuards.get(mode);
    }

    /** @return the (F x 2) impulse rows [place node index, delta] of the mode */
    public Matrix getFluidImpulses(Mode mode) {
        return this.fluidImpulses.get(mode);
    }

    /** @return the fluid rate dependences of the mode */
    public List<FluidRateDependence> getFluidRateDependence(Mode mode) {
        return this.fluidRateDependence.get(mode);
    }

    /** @return true when any mode declares a flow, guard, impulse, fluid rate or flow dependence */
    public boolean hasFluidArcs() {
        for (Mode m : this.modes) {
            Matrix r = this.fluidRates.get(m);
            Matrix g = this.fluidGuards.get(m);
            Matrix i = this.fluidImpulses.get(m);
            List<FluidRateDependence> d = this.fluidRateDependence.get(m);
            List<FluidFlowDependence> fd = this.fluidFlowDependence.get(m);
            if ((r != null && r.getNumRows() > 0) || (g != null && g.getNumRows() > 0)
                    || (i != null && i.getNumRows() > 0) || (d != null && !d.isEmpty())
                    || (fd != null && !fd.isEmpty())) {
                return true;
            }
        }
        return false;
    }

    private int fluidPlaceIndex(Place place) {
        if (place == null) {
            line_error(mfilename(new Object() {
            }), "A fluid arc must name a Place.");
        }
        return place.getNodeIndex();
    }

    private static Matrix dropRows(Matrix A, int ind, int ncols) {
        int keep = 0;
        for (int r = 0; r < A.getNumRows(); r++) {
            if ((int) A.get(r, 0) != ind) {
                keep++;
            }
        }
        Matrix B = new Matrix(keep, ncols);
        int k = 0;
        for (int r = 0; r < A.getNumRows(); r++) {
            if ((int) A.get(r, 0) != ind) {
                for (int c = 0; c < ncols; c++) {
                    B.set(k, c, A.get(r, c));
                }
                k++;
            }
        }
        return B;
    }

    private static Matrix appendRow(Matrix A, double[] row) {
        Matrix B = new Matrix(A.getNumRows() + 1, row.length);
        for (int r = 0; r < A.getNumRows(); r++) {
            for (int c = 0; c < row.length; c++) {
                B.set(r, c, A.get(r, c));
            }
        }
        for (int c = 0; c < row.length; c++) {
            B.set(A.getNumRows(), c, row[c]);
        }
        return B;
    }

    // Replace the [node, value] row of ind, dropping it when val is 0.
    private static Matrix setRow(Matrix A, int ind, double val) {
        Matrix B = dropRows(A, ind, 2);
        return val != 0 ? appendRow(B, new double[]{ind, val}) : B;
    }

    public void setEnablingConditions(Mode mode, JobClass jobclass, Place inputPlace, int enablingCondition) {
        enablingConditions.get(mode).set(inputPlace.getNodeIndex(), jobclass.getIndex() - 1, enablingCondition);
    }

    public void setFiringOutcome(Mode mode, JobClass jobclass, Node node, int firingOutcome) {
        this.firingOutcomes.get(mode).set(node.getNodeIndex(), jobclass.getIndex() - 1, firingOutcome);
    }

    public void setFiringPriorities(Mode mode, int firingPriority) {
        this.firingPriorities.set(0, modes.indexOf(mode), firingPriority);
    }

    public void setFiringWeights(Mode mode, double firingWeight) {
        this.firingWeights.set(modes.indexOf(mode), firingWeight);
    }

    public void setInhibitingConditions(Mode mode, JobClass jobclass, Place inputPlace, int inhibitingCondition) {
        inhibitingConditions.get(mode).set(inputPlace.getNodeIndex(), jobclass.getIndex() - 1, inhibitingCondition);
    }

    public void setModeNames(Mode mode, String modeName) {
        this.modeNames.put(mode, modeName);
    }

    public void setNumberOfServers(Mode mode, Integer numberOfServers) {
        this.numberOfServers.put(mode, numberOfServers);
    }

    public void setTimingStrategy(Mode mode, TimingStrategy timingStrategy) {
        this.timingStrategies.put(mode, timingStrategy);
        if (timingStrategy == TimingStrategy.IMMEDIATE) {
            this.distributions.put(mode, Immediate.getInstance());
        }
    }

}
