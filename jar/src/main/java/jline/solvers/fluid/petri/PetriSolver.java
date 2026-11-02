/**
 * @file Fluid analysis of a stochastic Petri net: one simultaneous algebraic solve per active set.
 *
 * Port of {@code matlab/src/solvers/FLD/solver_fluid_petri.m}.
 *
 * @since LINE 3.0
 */
package jline.solvers.fluid.petri;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import org.apache.commons.math3.ode.FirstOrderDifferentialEquations;

import jline.GlobalConstants;
import jline.lang.NetworkStruct;
import jline.solvers.SolverOptions;
import jline.solvers.fluid.LSODAExt;
import jline.solvers.fluid.moments.FluidLyapunov;
import jline.util.matrix.Matrix;
import jline.util.ode.Rodas;

import static jline.io.InputOutput.line_error;
import static jline.io.InputOutput.mfilename;

/**
 * Fluid analysis of a stochastic Petri net.
 *
 * <p>A net's fluid limit is NOT the queueing drift with places in place of stations. Its immediate
 * transitions have no rate at all: their limit is a FLOW, an algebraic unknown pinned by the
 * constraint that the input place they bind holds no mass. The marking, the diffusion covariance,
 * those flows, the multi-server phase latches and the capacity gates therefore solve
 * SIMULTANEOUSLY, as one algebraic system per active set, rather than by integrating an ODE to its
 * fixed point.
 *
 * <p>THE ACTIVE SET IS WHAT ITERATES. A pass solves the system for a fixed choice of which
 * immediate modes fire, which coordinate each pins, and which capacities bind; the answer says
 * whether that choice was right (a negative flow, a negative marking, a violated or a released
 * capacity), and the next pass makes ONE move. The moves are ordered so that a failure of each
 * invalidates the next.
 *
 * <p>Reference: {@code matlab/src/solvers/FLD/solver_fluid_petri.m}, and see
 * {@code _kb/06-solver-catalog.md} for the closures and their measured accuracy.
 */
public final class PetriSolver {

    private static final double FINE_TOL = GlobalConstants.FineTol;
    private static final double COARSE_TOL = GlobalConstants.CoarseTol;
    // Relative width of the seed's smoothed inhibitor gate: the seed only has to reach the basin of
    // the fixed point, and a hard gate chatters there (see PetriSystem.theta).
    private static final double SEED_GATE_WIDTH = GlobalConstants.CoarseTol;

    private final NetworkStruct sn;
    private final SolverOptions options;

    public PetriSolver(NetworkStruct sn, SolverOptions options) {
        this.sn = sn;
        this.options = options;
    }

    /** What the Petri route computes that the station table has no column for. */
    public static final class PetriReport {
        public Matrix marking;
        public Matrix markingVar;
        public List<String> modeLabel = new ArrayList<String>();
        public double[] modeFlow;
        public double[] immediateFlow;
        public List<String> invariantLabel = new ArrayList<String>();
        public double[] invariantValue;
        public double[] invariantError;
        public List<String> capacityLabel = new ArrayList<String>();
        public int[] capacityActive;
        public double[] capacityFraction;
        public int[] pinned;
        public Matrix Sigma;
        /** The fluid levels (FSPN), empty when the net has no fluid place. */
        public FluidLevels fluid;
    }

    /**
     * The reported level of every fluid place. Under 'reflect' (the default) it is the fixed point, so a
     * level on a bound is the bound; under 'diffusion' a level on a bound is the stationary mean of a
     * Brownian motion reflected on [0, B] (see {@link #fluidLevels}).
     */
    public static final class FluidLevels {
        public String[] names;
        public double[] level;
        public double[] levelVar;
        /** The mean drift of the level without its bound. */
        public double[] drift;
        /** The variance rate of the net inflow, set by the 'diffusion' refinement. */
        public double[] sigma2;
        /** +1 at the capacity, -1 at the empty level, 0 in the interior. */
        public int[] bound;
        public String boundary;
    }

    /** Everything {@link #solve} returns. */
    public static final class Result {
        public Matrix QN;
        public Matrix UN;
        public Matrix RN;
        public Matrix TN;
        /** The seed trajectory: (npoints) times and (npoints x nstate) states. */
        public double[] t;
        public double[][] xvecT;
        /** Per-station-class trajectories, [station][class][point]. */
        public double[][][] QNt;
        public double[][][] UNt;
        public double[][][] TNt;
        public double[] x;
        public int iters;
        public double resnorm;
        public boolean converged;
        public double runtime;
        public Matrix Sigma;
        public Matrix QVar;
        public Matrix QStd;
        public PetriReport petri;
        public List<String> warnings = new ArrayList<String>();
        public PetriTerms terms;
        /** The transient marking covariance (nc x nc per point of {@link #tvar}); null when not integrated. */
        public Matrix[] Sigmat;
        /** The time points of {@link #Sigmat}; empty when the covariance was not integrated. */
        public double[] tvar = new double[0];
        /** The active-set switches of the transient, as {time, event index} pairs. */
        public List<double[]> switches = new ArrayList<double[]>();
    }

    /**
     * Solve the net.
     *
     * @return the station table, the marking, the covariance and the report
     */
    public Result solve() {
        final long t0 = System.nanoTime();
        final int M = sn.nstations;
        final int K = sn.nclasses;

        PetriApplicable.Verdict v = PetriApplicable.applicable(sn, options);
        if (!v.ok) {
            throw new RuntimeException(
                    "The fluid Petri route cannot solve this model: " + v.reason + ".");
        }

        final PetriTerms terms = PetriTerms.build(sn, options);
        final int n = terms.nstate;
        final int npair = terms.npair;

        int maxstate = 100;
        if (options != null && options.config != null && options.config.dae_maxstate > 0) {
            maxstate = options.config.dae_maxstate;
        }
        if (n > maxstate) {
            throw new RuntimeException("The fluid Petri route solves a " + n
                    + "-unknown algebraic system with a finite-difference Jacobian, above the "
                    + "limit of " + maxstate + " set by options.config.dae_maxstate. Raise that "
                    + "limit, or use SolverSSA for a net of this size.");
        }

        final PetriConservation cons = PetriConservation.conservation(terms);
        if (cons.leak > 1e-7) {
            throw new RuntimeException("The conserved directions and the jump matrix disagree: the "
                    + "largest leak per unit rate is " + cons.leak + ", where it must be zero.");
        }
        final PetriConstraints con = PetriConstraints.constraints(sn, terms);
        final int ncon = con.b.length;

        // ---- seed ------------------------------------------------------------
        Seed sd = seed(terms);
        double[] x = sd.xt[sd.xt.length - 1].clone();

        PetriImmediate imm = PetriImmediate.immediate(terms, x, null);
        final int nimm = imm.n;

        // THE VARIANCE IS SEEDED POSITIVE: sigma2 = 0 is where min() has no
        // derivative, and a saturated net's first-order fixed point sits there.
        double[] s2 = new double[npair];
        boolean[] ondiag = new boolean[npair];
        for (int p = 0; p < npair; p++) {
            ondiag[p] = (terms.covPairs[p][0] == terms.covPairs[p][1]);
            if (ondiag[p]) {
                s2[p] = Math.max(FINE_TOL, x[terms.covPairs[p][0]]);
            }
        }

        // THE NEWTON TOLERANCE IS THE FINE ONE BY DEFAULT: the conservation rows
        // are LINEAR in the unknowns, so the residual norm IS the token-count
        // error, and stopping at 1e-4 would leave a closed net holding 4.0001
        // tokens.
        double tol = FINE_TOL;
        if (options != null && Double.isFinite(options.tol) && options.tol < tol) {
            tol = options.tol;
        }
        int newtonMax = 50;
        if (options != null && options.iter_max > 0) {
            newtonMax = Math.max(newtonMax, options.iter_max);
        }

        // ---- steady state ----------------------------------------------------
        // A FLUID BOUND IS READ OFF THE SEED. A level whose flows do not depend on it has a constant column of
        // drift, so a Newton step cannot move it onto a bound; the seed has already run it there.
        List<Integer> active = fluidSeedActive(terms, con, x, sd.lam);
        double[] phi = new double[nimm];
        final int nlatch = terms.latchMode.size();
        double[] mu = new double[nlatch];
        double[] zeta = new double[0];
        int iters = 0;
        final int asetMax = Math.max(6, 2 * (ncon + nimm) + 2);
        boolean converged = false;
        double resnorm = Double.POSITIVE_INFINITY;
        Best best = null;

        for (int sweep = 0; sweep < asetMax; sweep++) {
            final Ctx ctx = context(terms, cons, con, imm, active);
            double[] u0 = concat(x, s2, phi, mu, ones(active.size()));
            double[] lb = new double[u0.length];
            Arrays.fill(lb, Double.NEGATIVE_INFINITY);
            for (int k = 0; k < nimm; k++) {
                lb[n + npair + k] = 0.0;
            }
            for (int k = 0; k < active.size(); k++) {
                lb[n + npair + nimm + nlatch + k] = 0.0;
            }
            for (int p = 0; p < npair; p++) {
                if (ondiag[p]) {
                    lb[n + p] = 0.0;
                }
            }

            NewtonResult nr = newton(ctx, u0, tol, newtonMax, lb);
            iters += nr.iterations;
            resnorm = nr.resnorm;
            converged = nr.converged;
            Unpacked up = unpack(nr.u, terms, imm, active.size());
            x = up.x;
            s2 = up.s2;
            phi = up.phi;
            mu = up.mu;
            zeta = up.zeta;

            if (best == null || resnorm < best.resnorm) {
                best = new Best(x.clone(), s2.clone(), phi.clone(), mu.clone(), zeta.clone(),
                        new ArrayList<Integer>(active), imm, resnorm, converged);
            }

            // The active-set moves, in the order that a failure of each
            // invalidates the next: a negative flow means the mode does not fire
            // at all, a negative marking means the wrong coordinate was pinned,
            // and only then is it worth asking which capacity rows bind.
            boolean moved = false;
            if (nimm > 0) {
                double scale = 1.0;
                for (double p : phi) {
                    scale = Math.max(scale, Math.abs(p));
                }
                double thr = -Math.max(tol, 1e-10) * scale;
                for (int k = 0; k < nimm && !moved; k++) {
                    if (phi[k] < thr) {
                        imm.active[k] = false;
                        imm = PetriImmediate.immediate(terms, x, imm);
                        moved = true;
                    }
                }
            }
            if (!moved && nimm > 0) {
                double thr = -Math.max(tol, 1e-10);
                for (int s = 0; s < terms.nm && !moved; s++) {
                    if (x[s] >= thr) {
                        continue;
                    }
                    for (int k = 0; k < nimm; k++) {
                        PetriMode md = terms.modes.get(terms.immIdx.get(k));
                        if (imm.active[k] && md.arcSlot.contains(Integer.valueOf(s))
                                && imm.bind[k] != s) {
                            imm.bind[k] = s;
                            imm = PetriImmediate.immediate(terms, x, imm);
                            moved = true;
                            break;
                        }
                    }
                }
            }
            if (!moved && ncon > 0) {
                List<Integer> over = new ArrayList<Integer>();
                for (int c = 0; c < ncon; c++) {
                    double val = 0.0;
                    for (int s = 0; s < n; s++) {
                        val += con.A.get(c, s) * x[s];
                    }
                    if (val > con.b[c] + Math.max(1e-9, tol) && !active.contains(c)) {
                        over.add(c);
                    }
                }
                if (!over.isEmpty()) {
                    active.addAll(over);
                    moved = true;
                } else {
                    List<Integer> keep = new ArrayList<Integer>();
                    for (int i = 0; i < active.size(); i++) {
                        if (!(i < zeta.length && zeta[i] > 1 + Math.max(1e-9, tol))) {
                            keep.add(active.get(i));
                        }
                    }
                    if (keep.size() != active.size()) {
                        active = keep;
                        moved = true;
                    }
                }
            }
            if (!moved) {
                break;
            }
        }

        Result out = new Result();
        if (best != null && !converged && best.converged) {
            x = best.x;
            s2 = best.s2;
            phi = best.phi;
            mu = best.mu;
            zeta = best.zeta;
            active = best.active;
            imm = best.imm;
            converged = true;
            resnorm = best.resnorm;
        }

        if (!converged) {
            out.warnings.add(String.format("The simultaneous closure solve stopped at residual "
                    + "%.3e after %d Newton steps without reaching %.3e. The reported point is "
                    + "the last iterate.", resnorm, iters, tol));
        }
        // A NEGATIVE MARKING IS NOT ROUNDING: the fixed point wanted mass a place
        // cannot supply and no immediate mode could be rebound to pin it, so the
        // answer is outside the model's own state space and is reported as such.
        for (int s = 0; s < terms.nm; s++) {
            if (x[s] < -Math.max(tol, 1e-10)) {
                out.warnings.add(String.format("The fixed point holds %g tokens at %s, which is "
                        + "negative: no immediate transition could be rebound to pin that place "
                        + "at zero. Use SolverCTMC, SolverSSA or SolverLDES for this net.",
                        x[s], terms.namesNode.get(terms.coordNode[s])));
                break;
            }
        }

        final Ctx ctx = context(terms, cons, con, imm, active);
        Residual fin = residual(concat(x, s2, phi, mu, zeta), ctx, false);

        // ---- the trajectory --------------------------------------------------
        // The immediate flow ALONG the reported path is not the steady-state
        // one: on the seed path it is the large-finite-rate approximation the
        // seed itself integrated, so the throughput table and the trajectory it
        // is read off describe the same run.
        out.t = sd.t;
        out.xvecT = sd.xt;
        double[][] phit = seedFlows(terms, sd.xt, sd.lam);
        if (options != null && options.timespan != null && options.timespan.length > 1
                && Double.isFinite(options.timespan[1])) {
            Transient tr = transient_(terms, cons, con, imm.copy(), active, options, phi, zeta, out.warnings);
            out.t = tr.t;
            out.xvecT = tr.xt;
            phit = tr.phit;
            out.Sigmat = tr.Sigmat;
            out.tvar = tr.tvar;
            out.switches = tr.switches;
        }

        out.QN = new Matrix(M, K);
        out.UN = new Matrix(M, K);
        out.RN = new Matrix(M, K);
        out.TN = new Matrix(M, K);
        double[][] gains = gains(con, ctx.active, zeta, n);
        FluidLevels fl = fluidLevels(terms, ctx, x, s2, phi, fin.r, fin.Sigma, options);
        metrics(terms, x, fin.r, M, K, out.QN, out.UN, out.RN, out.TN, gains[1], fl);
        metricsT(terms, out.xvecT, s2, phit, M, K, out);

        out.x = x;
        out.iters = iters;
        out.resnorm = resnorm;
        out.converged = converged;
        out.Sigma = fin.Sigma;
        out.QVar = qvar(terms, fin.Sigma, M, K, fl);
        out.QStd = new Matrix(M, K);
        for (int i = 0; i < M; i++) {
            for (int k = 0; k < K; k++) {
                out.QStd.set(i, k, Math.sqrt(Math.max(0.0, out.QVar.get(i, k))));
            }
        }
        out.petri = report(terms, cons, con, imm, active, x, fin.r, phi, zeta, fin.Sigma);
        out.petri.fluid = fl;
        out.terms = terms;
        out.runtime = (System.nanoTime() - t0) / 1e9;
        return out;
    }

    // ===================== the algebraic system ==============================

    /** Everything the residual needs that does not change within one active set. */
    private static final class Ctx {
        PetriTerms terms;
        PetriImmediate imm;
        int[] active;
        PetriConstraints con;
        Matrix C;
        double[] N;
        Matrix Dp;
        Matrix Dn;
    }

    /**
     * THE CONSERVATION ROWS A BINDING CAP BREAKS ARE DROPPED: a capped place loses the tokens that
     * do not fit, so a conserved quantity supported on it is not conserved while the cap binds, and
     * keeping its row would state an equation the drift contradicts -- a singular Newton system
     * rather than an inaccuracy.
     */
    private static Ctx context(PetriTerms terms, PetriConservation cons, PetriConstraints con,
                               PetriImmediate imm, List<Integer> active) {
        Ctx ctx = new Ctx();
        ctx.terms = terms;
        ctx.imm = imm;
        ctx.active = new int[active.size()];
        for (int i = 0; i < active.size(); i++) {
            ctx.active[i] = active.get(i);
        }
        ctx.con = con;
        Matrix C = cons.C;
        double[] N = cons.N;
        if (ctx.active.length > 0 && C.getNumRows() > 0) {
            boolean[] hit = new boolean[terms.nstate];
            for (int c : ctx.active) {
                for (int s = 0; s < terms.nstate; s++) {
                    if (con.cover[c][s]) {
                        hit[s] = true;
                    }
                }
            }
            List<Integer> keep = new ArrayList<Integer>();
            for (int r = 0; r < C.getNumRows(); r++) {
                boolean drop = false;
                for (int s = 0; s < terms.nstate && !drop; s++) {
                    if (hit[s] && C.get(r, s) != 0.0) {
                        drop = true;
                    }
                }
                if (!drop) {
                    keep.add(r);
                }
            }
            Matrix Ck = new Matrix(keep.size(), terms.nstate);
            double[] Nk = new double[keep.size()];
            for (int i = 0; i < keep.size(); i++) {
                for (int s = 0; s < terms.nstate; s++) {
                    Ck.set(i, s, C.get(keep.get(i), s));
                }
                Nk[i] = N[keep.get(i)];
            }
            C = Ck;
            N = Nk;
        }
        ctx.C = C;
        ctx.N = N;
        ctx.Dp = new Matrix(terms.D.getNumRows(), terms.D.getNumCols());
        ctx.Dn = new Matrix(terms.D.getNumRows(), terms.D.getNumCols());
        for (int i = 0; i < terms.D.getNumRows(); i++) {
            for (int j = 0; j < terms.D.getNumCols(); j++) {
                double d = terms.D.get(i, j);
                ctx.Dp.set(i, j, Math.max(d, 0.0));
                ctx.Dn.set(i, j, Math.min(d, 0.0));
            }
        }
        return ctx;
    }

    /** The unknown vector, split into its blocks. */
    private static final class Unpacked {
        double[] x;
        double[] s2;
        double[] phi;
        double[] mu;
        double[] zeta;
    }

    private static Unpacked unpack(double[] u, PetriTerms terms, PetriImmediate imm, int na) {
        final int n = terms.nstate;
        final int npair = terms.npair;
        final int ni = imm.n;
        final int nl = terms.latchMode.size();
        Unpacked up = new Unpacked();
        up.x = Arrays.copyOfRange(u, 0, n);
        up.s2 = Arrays.copyOfRange(u, n, n + npair);
        up.phi = Arrays.copyOfRange(u, n + npair, n + npair + ni);
        for (int i = 0; i < up.phi.length; i++) {
            up.phi[i] = Math.max(0.0, up.phi[i]);
        }
        up.mu = Arrays.copyOfRange(u, n + npair + ni, n + npair + ni + nl);
        up.zeta = Arrays.copyOfRange(u, n + npair + ni + nl, n + npair + ni + nl + na);
        for (int i = 0; i < up.zeta.length; i++) {
            up.zeta[i] = Math.max(0.0, up.zeta[i]);
        }
        return up;
    }

    /**
     * The reduction of the fluctuation onto the manifold the fast and clamped directions leave
     * free.
     *
     * <p>AN IMMEDIATE PIN REDUCES OBLIQUELY, ALONG THE FAST REACTION ITSELF, and this is the one
     * place where the orthogonal projector the queueing twin uses is WRONG rather than merely
     * different: a slow event depositing into a pinned place is answered instantly by the immediate
     * transition, so its effective jump is its own plus the immediate flow it triggers -- the token
     * is forwarded, not lost. An orthogonal projection deletes the deposit and destroys mass in the
     * diffusion.
     *
     * <pre>    P = I - Cf * G * E_B,   G = G0 * (E_B Cf G0)^-1</pre>
     *
     * <p>A CAPACITY CAP REDUCES ORTHOGONALLY -- mass that does not fit is genuinely lost, so there
     * is nothing to forward it to. A SERVER LATCH REDUCES ORTHOGONALLY TOO, on the LINEARISED row
     * {@code [-dtheta_j/dm, 1 over the phase block]}, which is why this projector depends on the
     * iterate.
     *
     * @return the reduction, or null when it is the identity
     */
    private static Matrix clampTangent(PetriTerms terms, PetriImmediate imm, PetriConstraints con,
                                       int[] active, PetriSystem.Theta th) {
        final int[] idx = terms.covIdx;
        final int nc = idx.length;
        Matrix T = Matrix.eye(nc);

        List<Integer> actk = new ArrayList<Integer>();
        for (int k = 0; k < imm.n; k++) {
            if (imm.active[k] && imm.bind[k] >= 0) {
                actk.add(k);
            }
        }
        final int[] B = imm.pins;
        if (!actk.isEmpty() && B.length > 0) {
            Matrix Cf = new Matrix(nc, actk.size());
            for (int a = 0; a < actk.size(); a++) {
                double[] cv = terms.modes.get(terms.immIdx.get(actk.get(a))).cvec;
                for (int i = 0; i < nc; i++) {
                    Cf.set(i, a, cv[idx[i]]);
                }
            }
            Matrix G0 = new Matrix(actk.size(), B.length);
            for (int jb = 0; jb < B.length; jb++) {
                List<Integer> grp = new ArrayList<Integer>();
                double wsum = 0.0;
                for (int q = 0; q < actk.size(); q++) {
                    if (imm.bind[actk.get(q)] == B[jb]) {
                        grp.add(q);
                        wsum += terms.modes.get(terms.immIdx.get(actk.get(q))).weight;
                    }
                }
                if (grp.isEmpty()) {
                    continue;
                }
                boolean uniform = !(wsum > 0);
                for (int q : grp) {
                    double w = uniform ? 1.0
                            : terms.modes.get(terms.immIdx.get(actk.get(q))).weight;
                    G0.set(q, jb, w / (uniform ? grp.size() : wsum));
                }
            }
            Matrix EB = new Matrix(B.length, nc);
            for (int jb = 0; jb < B.length; jb++) {
                EB.set(jb, B[jb], 1.0);
            }
            Matrix Mb = EB.mult(Cf).mult(G0);
            Matrix corr = Cf.mult(G0.mult(pinv(Mb))).mult(EB);
            for (int i = 0; i < nc; i++) {
                for (int j = 0; j < nc; j++) {
                    T.set(i, j, T.get(i, j) - corr.get(i, j));
                }
            }
        }

        List<double[]> R = new ArrayList<double[]>();
        for (int c : active) {
            double[] row = new double[nc];
            for (int i = 0; i < nc; i++) {
                row[i] = con.A.get(c, idx[i]);
            }
            R.add(row);
        }
        if (th != null) {
            for (int j : terms.latchMode) {
                double[] row = new double[nc];
                PetriMode md = terms.modes.get(j);
                for (int z : md.zblk) {
                    int at = indexOf(idx, z);
                    if (at >= 0) {
                        row[at] = 1.0;
                    }
                }
                if (th.dslot[j] != null) {
                    for (int q = 0; q < th.dslot[j].length; q++) {
                        int at = indexOf(idx, th.dslot[j][q]);
                        if (at >= 0) {
                            row[at] -= th.dval[j][q];
                        }
                    }
                }
                R.add(row);
            }
        }
        if (!R.isEmpty()) {
            boolean any = false;
            for (double[] row : R) {
                for (double v : row) {
                    if (Math.abs(v) > 1e-14) {
                        any = true;
                        break;
                    }
                }
            }
            if (any) {
                Matrix Rm = new Matrix(R.size(), nc);
                for (int i = 0; i < R.size(); i++) {
                    for (int j = 0; j < nc; j++) {
                        Rm.set(i, j, R.get(i)[j]);
                    }
                }
                Matrix RRt = Rm.mult(Rm.transpose());
                Matrix P = Matrix.eye(nc);
                Matrix corr = Rm.transpose().mult(pinv(RRt)).mult(Rm);
                for (int i = 0; i < nc; i++) {
                    for (int j = 0; j < nc; j++) {
                        P.set(i, j, P.get(i, j) - corr.get(i, j));
                    }
                }
                T = P.mult(T);
            }
        }
        double worst = 0.0;
        for (int i = 0; i < nc; i++) {
            for (int j = 0; j < nc; j++) {
                worst = Math.max(worst, Math.abs(T.get(i, j) - (i == j ? 1.0 : 0.0)));
            }
        }
        return (worst <= 1e-14) ? null : T;
    }

    /**
     * One Lyapunov solve, over the marking coordinates.
     *
     * <p>THE DIFFUSION COUNTS THE STOCHASTIC EVENTS ONLY: an immediate flow is not a Poisson stream
     * with an intensity but the limit of an infinitely fast one whose fluctuation is slaved, and
     * its pinned coordinate is projected out.
     */
    private static Matrix sigmaOf(PetriTerms terms, Matrix A, double[] r, Matrix clampT) {
        final int[] idx = terms.covIdx;
        final int nc = idx.length;
        final int ns = terms.stochCol.length;
        Matrix Dc = new Matrix(nc, ns);
        for (int i = 0; i < nc; i++) {
            for (int j = 0; j < ns; j++) {
                Dc.set(i, j, terms.D.get(idx[i], terms.stochCol[j]));
            }
        }
        final int nf = terms.flowCol.length;
        Matrix Df = new Matrix(nc, nf);
        for (int i = 0; i < nc; i++) {
            for (int j = 0; j < nf; j++) {
                Df.set(i, j, terms.D.get(idx[i], terms.flowCol[j]));
            }
        }
        Matrix Am = new Matrix(nc, nc);
        for (int i = 0; i < nc; i++) {
            for (int j = 0; j < nc; j++) {
                Am.set(i, j, A.get(idx[i], idx[j]));
            }
        }
        if (clampT != null) {
            // BOTH the jump directions and the generator are reduced: reducing
            // Dc alone would fix the subspace but leave the generator's
            // orthogonal component on it, which is not the reduced dynamics when
            // the reduction is oblique.
            Dc = clampT.mult(Dc);
            if (nf > 0) {
                Df = clampT.mult(Df);
            }
            Am = clampT.mult(Am);
        }
        Matrix Q = new Matrix(nc, nc);
        for (int i = 0; i < nc; i++) {
            for (int j = 0; j < nc; j++) {
                double v = 0.0;
                for (int e = 0; e < ns; e++) {
                    v += Dc.get(i, e) * r[terms.stochCol[e]] * Dc.get(j, e);
                }
                Q.set(i, j, v);
            }
        }
        // A FLUID LEVEL FLUCTUATES THROUGH THE DRIFT, NOT THROUGH A JUMP OF ITS OWN: its flows carry no noise,
        // so range(Dc) alone would leave the level out of the reachable subspace and report it deterministic.
        Matrix basis = (nf > 0) ? Dc.concatCols(Df) : Dc;
        FluidLyapunov.Result lr = FluidLyapunov.solve(Am, Q, basis, Math.sqrt(2.220446049250313e-16));
        Matrix Sigma = new Matrix(terms.nstate, terms.nstate);
        for (int i = 0; i < nc; i++) {
            for (int j = 0; j < nc; j++) {
                Sigma.set(idx[i], idx[j], lr.sigma.get(i, j));
            }
        }
        return Sigma;
    }

    /** The stacked residual, the rates it was evaluated at, and the covariance. */
    private static final class Residual {
        double[] G;
        double[] r;
        PetriSystem.Theta th;
        Matrix Sigma;
    }

    /**
     * The coupled algebraic system, stacked.
     *
     * <p>Returns a null {@code G} when the closure cannot be evaluated at this iterate, so the line
     * search can back off; the first evaluation of a pass runs with {@code quiet=false}, where a
     * genuine failure surfaces.
     */
    private static Residual residual(double[] u, Ctx ctx, boolean quiet) {
        final PetriTerms terms = ctx.terms;
        final PetriImmediate imm = ctx.imm;
        final int n = terms.nstate;
        Unpacked up = unpack(u, terms, imm, ctx.active.length);

        Residual res = new Residual();
        res.th = PetriSystem.theta(terms, up.x, up.s2);
        res.r = PetriSystem.rates(terms, up.x, up.phi, up.mu, res.th);

        // the deposit gate of every binding capacity, and the withdrawal gate of every binding empty level,
        // as products of fractions
        double[][] g = gains(ctx.con, ctx.active, up.zeta, n);
        double[] drift = new double[n];
        for (int s = 0; s < n; s++) {
            double neg = 0.0;
            double pos = 0.0;
            for (int e = 0; e < terms.nev; e++) {
                neg += ctx.Dn.get(s, e) * res.r[e];
                pos += ctx.Dp.get(s, e) * res.r[e];
            }
            drift[s] = g[1][s] * neg + g[0][s] * pos;
        }

        try {
            Matrix A = PetriSystem.jacobian(terms, res.th);
            res.Sigma = sigmaOf(terms, A, res.r,
                    clampTangent(terms, imm, ctx.con, ctx.active, res.th));
        } catch (RuntimeException ex) {
            if (!quiet) {
                throw ex;
            }
            res.G = null;
            return res;
        }

        List<Double> G = new ArrayList<Double>();
        for (double d : drift) {
            G.add(d);
        }
        for (int r = 0; r < ctx.C.getNumRows(); r++) {
            double v = 0.0;
            for (int s = 0; s < n; s++) {
                v += ctx.C.get(r, s) * up.x[s];
            }
            G.add(v - ctx.N[r]);
        }
        for (int p = 0; p < terms.npair; p++) {
            G.add(up.s2[p] - res.Sigma.get(terms.covPairs[p][0], terms.covPairs[p][1]));
        }
        for (PetriImmediate.Row row : imm.rows) {
            if (row.kind == PetriImmediate.PIN) {
                G.add(up.x[row.a]);
            } else if (row.kind == PetriImmediate.RATIO) {
                G.add(up.phi[row.a] * row.wb - up.phi[row.b] * row.wa);
            } else {
                G.add(up.phi[row.a]);
            }
        }
        for (int j : terms.latchMode) {
            double s = 0.0;
            for (int z : terms.modes.get(j).zblk) {
                s += up.x[z];
            }
            G.add(s - res.th.theta[j]);
        }
        for (int k = 0; k < ctx.active.length; k++) {
            double v = 0.0;
            for (int s = 0; s < n; s++) {
                v += ctx.con.A.get(ctx.active[k], s) * up.x[s];
            }
            G.add(v - ctx.con.b[ctx.active[k]]);
        }
        res.G = new double[G.size()];
        for (int i = 0; i < G.size(); i++) {
            res.G[i] = G.get(i);
        }
        return res;
    }

    // ===================== the Newton solve ==================================

    private static final class NewtonResult {
        double[] u;
        int iterations;
        boolean converged;
        double resnorm;
    }

    /**
     * An iterate projected onto its feasible box, the lower bound only.
     *
     * <p>The bound is a VECTOR, one entry per unknown, never a count: a scalar "nfree" is
     * indistinguishable from a one-unknown bound vector, which is how the MATLAB twin crashed on
     * the simplest net in the tree.
     */
    private static double[] project(double[] u, double[] lb) {
        if (lb == null || lb.length == 0) {
            return u;
        }
        if (lb.length != u.length) {
            throw new RuntimeException("The bound vector has " + lb.length + " entries for "
                    + u.length + " unknowns.");
        }
        double[] w = u.clone();
        for (int i = 0; i < w.length; i++) {
            if (Double.isFinite(lb[i])) {
                w[i] = Math.max(lb[i], w[i]);
            }
        }
        return w;
    }

    /** Damped projected Newton with a finite-difference Jacobian. */
    private static NewtonResult newton(Ctx ctx, double[] u0, double tol, int maxit, double[] lb) {
        NewtonResult out = new NewtonResult();
        double[] u = project(u0.clone(), lb);
        Residual res = residual(u, ctx, false);
        if (res.G == null) {
            out.u = u;
            out.iterations = 0;
            out.converged = false;
            out.resnorm = Double.POSITIVE_INFINITY;
            return out;
        }
        double[] G = res.G;
        double resnorm = infNorm(G);
        int it = 0;
        for (it = 1; it <= maxit; it++) {
            if (resnorm <= tol) {
                out.u = u;
                out.iterations = it - 1;
                out.converged = true;
                out.resnorm = resnorm;
                return out;
            }
            Matrix J = fdjac(ctx, u, G);
            Matrix rhs = new Matrix(G.length, 1);
            for (int i = 0; i < G.length; i++) {
                rhs.set(i, 0, -G[i]);
            }
            Matrix duM;
            try {
                duM = lstsq(J, rhs);
            } catch (RuntimeException ex) {
                break;
            }
            double lam = 1.0;
            boolean improved = false;
            for (int b = 0; b < 30; b++) {
                double[] un = new double[u.length];
                for (int i = 0; i < u.length; i++) {
                    un[i] = u[i] + lam * duM.get(i, 0);
                }
                un = project(un, lb);
                Residual rn = residual(un, ctx, true);
                if (rn.G != null) {
                    double v = infNorm(rn.G);
                    if (v < resnorm) {
                        u = un;
                        G = rn.G;
                        resnorm = v;
                        improved = true;
                        break;
                    }
                }
                lam *= 0.5;
            }
            if (!improved) {
                break;
            }
        }
        out.u = u;
        out.iterations = it;
        out.converged = resnorm <= tol;
        out.resnorm = resnorm;
        return out;
    }

    /** Forward-difference Jacobian of the residual. */
    private static Matrix fdjac(Ctx ctx, double[] u, double[] G) {
        final int n = u.length;
        final int m = G.length;
        Matrix J = new Matrix(m, n);
        for (int k = 0; k < n; k++) {
            double h = 1e-7 * Math.max(1.0, Math.abs(u[k]));
            double[] up = u.clone();
            up[k] += h;
            Residual rp = residual(up, ctx, true);
            if (rp.G != null) {
                for (int i = 0; i < m; i++) {
                    J.set(i, k, (rp.G[i] - G[i]) / h);
                }
                continue;
            }
            up[k] = u[k] - h;
            Residual rm = residual(up, ctx, true);
            if (rm.G == null) {
                continue;
            }
            for (int i = 0; i < m; i++) {
                J.set(i, k, (G[i] - rm.G[i]) / h);
            }
        }
        return J;
    }

    // ===================== the seed ==========================================

    private static final class Seed {
        double[] t;
        double[][] xt;
        double lam;
    }

    /**
     * The first-order drift: the same rates at zero variance, with an immediate mode firing at LAM
     * times its enabling degree and its firing weight, and the server latch relaxed at LAM towards
     * the enabling degree instead of solved. Both are approximations of an algebraic constraint by
     * a fast reaction, and both are confined to the seed.
     */
    private static double[] seedDrift(PetriTerms terms, double[] xin, double lam) {
        double[] x = xin.clone();
        for (int i = 0; i < x.length; i++) {
            x[i] = Math.max(0.0, x[i]);
        }
        PetriSystem.Theta th =
                PetriSystem.theta(terms, x, new double[Math.max(terms.npair, 1)], SEED_GATE_WIDTH);
        double[] phi = new double[terms.immIdx.size()];
        for (int k = 0; k < phi.length; k++) {
            int j = terms.immIdx.get(k);
            phi[k] = lam * terms.modes.get(j).weight * th.theta[j];
        }
        double[] mu = new double[terms.latchMode.size()];
        for (int q = 0; q < mu.length; q++) {
            int j = terms.latchMode.get(q);
            double s = 0.0;
            for (int z : terms.modes.get(j).zblk) {
                s += x[z];
            }
            mu[q] = lam * (th.theta[j] - s);
        }
        double[] r = PetriSystem.rates(terms, x, phi, mu, th);
        double[] d = new double[terms.nstate];
        for (int s = 0; s < terms.nstate; s++) {
            double v = 0.0;
            for (int e = 0; e < terms.nev; e++) {
                v += terms.D.get(s, e) * r[e];
            }
            d[s] = v;
        }
        // A fluid level stops at its bounds: the flow that would carry it past the empty level or the capacity
        // is the part the binding multiplier would cut. The raw iterate is read, as the integrator's own is.
        for (int q = 0; q < terms.nf; q++) {
            int slot = terms.fluidSlot[q];
            if ((xin[slot] <= 0 && d[slot] < 0) || (xin[slot] >= terms.fluidCap[q] && d[slot] > 0)) {
                d[slot] = 0.0;
            }
        }
        return d;
    }

    /**
     * One first-order trajectory from the initial marking.
     *
     * <p>Newton needs a point in the basin, not an answer. The immediate modes get a large FINITE
     * rate here and only here, scaled to the model's own timescale rather than taken from
     * {@code GlobalConstants.Immediate}: 1e8 against a rate of order one is a stiffness the seed
     * does not need, and the answer does not depend on the seed's accuracy.
     */
    private Seed seed(final PetriTerms terms) {
        double rmax = 0.0;
        for (int j : terms.timedIdx) {
            double s = 0.0;
            for (double v : terms.modes.get(j).d1) {
                s += v;
            }
            rmax = Math.max(rmax, s);
        }
        for (int e = 0; e < terms.nev; e++) {
            if (terms.evKind[e] == 3 || terms.evKind[e] == 6) {
                rmax = Math.max(rmax, terms.rateBase[e]);
            }
        }
        if (!(rmax > 0)) {
            rmax = 1.0;
        }
        final double lam = Math.min(1e8, 1e4 * rmax);

        double mass = 0.0;
        for (int s = 0; s < terms.nm; s++) {
            mass += terms.x0[s];
        }
        // A fluid level has to reach its bound or its balance within the horizon too, so its initial level and
        // any finite capacity count as mass of the same units.
        for (int q = 0; q < terms.nf; q++) {
            mass += terms.fluidInit[q];
            if (Double.isFinite(terms.fluidCap[q])) {
                mass += terms.fluidCap[q];
            }
        }
        double T = 50.0 * (mass + 1.0) / rmax;

        final int n = terms.nstate;
        FirstOrderDifferentialEquations ode = new FirstOrderDifferentialEquations() {
            @Override
            public int getDimension() {
                return n;
            }

            @Override
            public void computeDerivatives(double tt, double[] y, double[] yDot) {
                double[] d = seedDrift(terms, y, lam);
                System.arraycopy(d, 0, yDot, 0, n);
            }
        };

        List<double[]> path = new ArrayList<double[]>();
        List<Double> times = new ArrayList<Double>();
        double[] xend = terms.x0.clone();
        for (int attempt = 0; attempt < 6; attempt++) {
            path.clear();
            times.clear();
            // The trajectory is sampled on a fixed grid rather than at the
            // integrator's own steps: the reported path only has to show the
            // approach, and a uniform grid keeps the transient table the same
            // shape whatever the stiffness made the stepper do.
            final int npoints = 200;
            double[] y = terms.x0.clone();
            path.add(y.clone());
            times.add(0.0);
            // The stepper's own tuning, as SolverFluid constructs it: Adams for a
            // non-stiff stretch, BDF for the stiff one the large finite immediate
            // rate creates, with the step count high enough that the seed is not
            // cut short by it.
            LSODAExt ode1 = new LSODAExt(0.0, 0.0, COARSE_TOL, FINE_TOL, 12, 5, 10000000);
            boolean failed = false;
            for (int p = 1; p < npoints; p++) {
                double ta = T * (p - 1) / (npoints - 1.0);
                double tb = T * p / (npoints - 1.0);
                double[] yOut = new double[n];
                try {
                    ode1.integrate(ode, ta, y, tb, yOut);
                } catch (RuntimeException ex) {
                    failed = true;
                    break;
                }
                y = yOut.clone();
                path.add(y.clone());
                times.add(tb);
            }
            xend = y;
            if (failed) {
                T *= 4.0;
                continue;
            }
            double[] d = seedDrift(terms, xend, lam);
            if (infNorm(d) <= COARSE_TOL * Math.max(1.0, rmax * (mass + 1.0))) {
                break;
            }
            T *= 4.0;
        }
        Seed sd = new Seed();
        sd.t = new double[times.size()];
        for (int i = 0; i < times.size(); i++) {
            sd.t[i] = times.get(i);
        }
        sd.xt = path.toArray(new double[0][]);
        sd.lam = lam;
        return sd;
    }

    /**
     * The immediate flows the SEED trajectory carried, point by point -- the approximation the seed
     * integrated, and therefore the one its throughput table has to be read at.
     */
    private static double[][] seedFlows(PetriTerms terms, double[][] xt, double lam) {
        final int nt = xt.length;
        final int ni = terms.immIdx.size();
        double[][] phit = new double[nt][ni];
        if (ni == 0) {
            return phit;
        }
        for (int a = 0; a < nt; a++) {
            PetriSystem.Theta th =
                    PetriSystem.theta(terms, xt[a], new double[Math.max(terms.npair, 1)], SEED_GATE_WIDTH);
            for (int k = 0; k < ni; k++) {
                int j = terms.immIdx.get(k);
                phit[a][k] = lam * terms.modes.get(j).weight * th.theta[j];
            }
        }
        return phit;
    }

    // ===================== the transient =====================================

    /** What {@link #transient_} returns. */
    private static final class Transient {
        double[] t;
        double[][] xt;
        double[][] phit;
        Matrix[] Sigmat;
        double[] tvar = new double[0];
        List<double[]> switches = new ArrayList<double[]>();
    }

    /**
     * The fluid vanishing-marking collapse: move the initial marking along the immediate incidence columns
     * until every pinned place is empty. Every conserved quantity survives it, since a conserved direction
     * annihilates those columns.
     */
    private static double[] collapse(PetriTerms terms, PetriImmediate imm, double[] x0) {
        double[] x = x0.clone();
        List<Integer> act = new ArrayList<Integer>();
        for (int k = 0; k < imm.n; k++) {
            if (imm.active[k]) {
                act.add(k);
            }
        }
        final int[] pins = imm.pins;
        if (act.isEmpty() || pins.length == 0) {
            return x;
        }
        final int n = terms.nstate;
        Matrix Cimm = new Matrix(n, act.size());
        for (int a = 0; a < act.size(); a++) {
            double[] cv = terms.modes.get(terms.immIdx.get(act.get(a))).cvec;
            for (int s = 0; s < n; s++) {
                Cimm.set(s, a, cv[s]);
            }
        }
        double[][] Aimm = new double[pins.length][act.size()];
        double[] b = new double[pins.length];
        for (int i = 0; i < pins.length; i++) {
            for (int a = 0; a < act.size(); a++) {
                Aimm[i][a] = Cimm.get(pins[i], a);
            }
            b[i] = -x0[pins[i]];
        }
        double[] s = mldivide(Aimm, b);
        if (s == null) {
            return x;
        }
        for (int a = 0; a < s.length; a++) {
            if (!Double.isFinite(s[a])) {
                return x;
            }
            s[a] = Math.max(0.0, s[a]);
        }
        for (int r = 0; r < n; r++) {
            double v = 0.0;
            for (int a = 0; a < s.length; a++) {
                v += Cimm.get(r, a) * s[a];
            }
            x[r] = x0[r] + v;
        }
        for (int p : pins) {
            x[p] = 0.0;
        }
        for (int r = 0; r < terms.nm; r++) {
            x[r] = Math.max(0.0, x[r]);
        }
        // the collapse moved the marking, so the servers a multi-phase mode has latched moved with it
        PetriSystem.Theta th = PetriSystem.theta(terms, x, new double[Math.max(terms.npair, 1)]);
        for (int j : terms.latchMode) {
            PetriMode md = terms.modes.get(j);
            for (int h = 0; h < md.zblk.length; h++) {
                x[md.zblk[h]] = th.theta[j] * md.pie[h];
            }
        }
        return x;
    }

    /**
     * MATLAB's {@code A\b}, which the collapse is defined by. A rectangular system takes the BASIC solution of a
     * column-pivoted Householder QR (LAPACK xGEQP3, first column of largest norm on a tie): with two immediate
     * modes draining one place it routes the whole mass down the first, where a minimum-norm solve would split
     * it. A singular square system returns null, the non-finite answer the caller already falls back on.
     */
    static double[] mldivide(double[][] A0, double[] b0) {
        final int m = A0.length;
        final int nn = (m == 0) ? 0 : A0[0].length;
        double[][] A = new double[m][];
        for (int i = 0; i < m; i++) {
            A[i] = A0[i].clone();
        }
        double[] b = b0.clone();
        int[] perm = new int[nn];
        for (int j = 0; j < nn; j++) {
            perm[j] = j;
        }
        final int kmax = Math.min(m, nn);
        double[] diagR = new double[kmax];
        for (int k = 0; k < kmax; k++) {
            int p = k;
            double best = -1.0;
            for (int j = k; j < nn; j++) {
                double nrm = 0.0;
                for (int i = k; i < m; i++) {
                    nrm += A[i][j] * A[i][j];
                }
                if (nrm > best) {
                    best = nrm;
                    p = j;
                }
            }
            if (p != k) {
                for (int i = 0; i < m; i++) {
                    double tmp = A[i][k];
                    A[i][k] = A[i][p];
                    A[i][p] = tmp;
                }
                int tp = perm[k];
                perm[k] = perm[p];
                perm[p] = tp;
            }
            double alpha = Math.sqrt(best);
            if (alpha == 0.0) {
                diagR[k] = 0.0;
                continue;
            }
            if (A[k][k] > 0) {
                alpha = -alpha;
            }
            double[] v = new double[m];
            for (int i = k; i < m; i++) {
                v[i] = A[i][k];
            }
            v[k] -= alpha;
            double vv = 0.0;
            for (int i = k; i < m; i++) {
                vv += v[i] * v[i];
            }
            if (vv > 0) {
                for (int j = k; j < nn; j++) {
                    double d = 0.0;
                    for (int i = k; i < m; i++) {
                        d += v[i] * A[i][j];
                    }
                    d = 2.0 * d / vv;
                    for (int i = k; i < m; i++) {
                        A[i][j] -= d * v[i];
                    }
                }
                double d = 0.0;
                for (int i = k; i < m; i++) {
                    d += v[i] * b[i];
                }
                d = 2.0 * d / vv;
                for (int i = k; i < m; i++) {
                    b[i] -= d * v[i];
                }
            }
            diagR[k] = A[k][k];
        }
        double tol = (kmax > 0) ? Math.max(m, nn) * Math.ulp(1.0) * Math.abs(diagR[0]) : 0.0;
        int rank = 0;
        while (rank < kmax && Math.abs(diagR[rank]) > tol) {
            rank++;
        }
        if (m == nn && rank < nn) {
            return null;
        }
        double[] z = new double[nn];
        for (int i = rank - 1; i >= 0; i--) {
            double acc = b[i];
            for (int j = i + 1; j < rank; j++) {
                acc -= A[i][j] * z[j];
            }
            z[i] = acc / A[i][i];
        }
        double[] xs = new double[nn];
        for (int j = 0; j < nn; j++) {
            xs[perm[j]] = z[j];
        }
        return xs;
    }

    /** The right-hand side of one transient segment, in the layout {@link #transient_} documents. */
    private static double[] daeRhs(double[] z, Ctx ctx, boolean withcov, int nc) {
        final PetriTerms terms = ctx.terms;
        final PetriImmediate imm = ctx.imm;
        final int n = terms.nstate;
        final int nimm = imm.n;
        final int nact = ctx.active.length;
        final int nlatch = terms.latchMode.size();
        final int nvar = n + nimm + nlatch + nact;
        double[] x = Arrays.copyOfRange(z, 0, n);
        double[] phi = Arrays.copyOfRange(z, n, n + nimm);
        double[] mu = Arrays.copyOfRange(z, n + nimm, n + nimm + nlatch);
        double[] zeta = Arrays.copyOfRange(z, n + nimm + nlatch, nvar);
        PetriSystem.Theta th = PetriSystem.theta(terms, x, new double[Math.max(terms.npair, 1)], 0.0, COARSE_TOL);
        double[] r = PetriSystem.rates(terms, x, phi, mu, th);
        double[][] g = gains(ctx.con, ctx.active, zeta, n);
        double[] drift = new double[n];
        for (int s = 0; s < n; s++) {
            double neg = 0.0;
            double pos = 0.0;
            for (int e = 0; e < terms.nev; e++) {
                neg += ctx.Dn.get(s, e) * r[e];
                pos += ctx.Dp.get(s, e) * r[e];
            }
            drift[s] = g[1][s] * neg + g[0][s] * pos;
        }
        double[] dz = new double[nvar + (withcov ? nc * nc : 0)];
        System.arraycopy(drift, 0, dz, 0, n);
        for (int p : imm.pins) {
            dz[p] = x[p];  // the algebraic level pin
        }
        int at = n;
        for (PetriImmediate.Row row : imm.rows) {
            if (row.kind == PetriImmediate.PIN) {
                dz[at++] = drift[row.a];
            } else if (row.kind == PetriImmediate.RATIO) {
                dz[at++] = phi[row.a] * row.wb - phi[row.b] * row.wa;
            } else {
                dz[at++] = phi[row.a];
            }
        }
        // the DIFFERENTIATED latch: the running-server count tracks the enabling degree, so their rates agree
        for (int j : terms.latchMode) {
            double acc = 0.0;
            for (int zc : terms.modes.get(j).zblk) {
                acc += drift[zc];
            }
            if (th.dslot[j] != null) {
                for (int q = 0; q < th.dslot[j].length; q++) {
                    acc -= th.dval[j][q] * drift[th.dslot[j][q]];
                }
            }
            dz[at++] = acc;
        }
        for (int k = 0; k < nact; k++) {
            double v = 0.0;
            for (int s = 0; s < n; s++) {
                v += ctx.con.A.get(ctx.active[k], s) * drift[s];
            }
            dz[at++] = v;
        }
        if (withcov) {
            final int[] idx = terms.covIdx;
            final int[] sc = terms.stochCol;
            Matrix A = PetriSystem.jacobian(terms, th);
            Matrix Dc = new Matrix(nc, sc.length);
            Matrix Am = new Matrix(nc, nc);
            for (int i = 0; i < nc; i++) {
                for (int e = 0; e < sc.length; e++) {
                    Dc.set(i, e, terms.D.get(idx[i], sc[e]));
                }
                for (int j = 0; j < nc; j++) {
                    Am.set(i, j, A.get(idx[i], idx[j]));
                }
            }
            Matrix clampT = clampTangent(terms, imm, ctx.con, ctx.active, th);
            if (clampT != null) {
                Dc = clampT.mult(Dc);
                Am = clampT.mult(Am);
            }
            Matrix S = new Matrix(nc, nc);
            for (int i = 0; i < nc; i++) {
                for (int j = 0; j < nc; j++) {
                    S.set(i, j, z[nvar + i * nc + j]);
                }
            }
            Matrix AS = Am.mult(S);
            Matrix SAt = S.mult(Am.transpose());
            for (int i = 0; i < nc; i++) {
                for (int j = 0; j < nc; j++) {
                    double q = 0.0;
                    for (int e = 0; e < sc.length; e++) {
                        q += Dc.get(i, e) * r[sc[e]] * Dc.get(j, e);
                    }
                    dz[nvar + i * nc + j] = AS.get(i, j) + SAt.get(i, j) + q;
                }
            }
        }
        return dz;
    }

    /**
     * Where a segment ends: a flow that would go negative, a capacity that starts or stops binding, or a marking
     * coordinate that would go negative. A crossing is a value going from positive to non-positive.
     */
    private static double[] eventValues(double[] z, Ctx ctx) {
        final PetriTerms terms = ctx.terms;
        final PetriImmediate imm = ctx.imm;
        final int n = terms.nstate;
        final int nimm = imm.n;
        final int nlatch = terms.latchMode.size();
        final int ncon = ctx.con.b.length;
        double[] val = new double[nimm + ncon + terms.nm];
        for (int k = 0; k < nimm; k++) {
            val[k] = imm.active[k] ? z[n + k] : 1.0;
        }
        for (int c = 0; c < ncon; c++) {
            int k = indexOf(ctx.active, c);
            if (k < 0) {
                double ax = 0.0;
                for (int s = 0; s < n; s++) {
                    ax += ctx.con.A.get(c, s) * z[s];
                }
                val[nimm + c] = ctx.con.b[c] - ax;
            } else {
                val[nimm + c] = 1.0 - z[n + nimm + nlatch + k];
            }
        }
        for (int s = 0; s < terms.nm; s++) {
            val[nimm + ncon + s] = (indexOf(imm.pins, s) >= 0) ? 1.0 : z[s] + FINE_TOL;
        }
        return val;
    }

    /**
     * The transient closure as an index-1 DAE with a SINGULAR mass matrix, integrated by RODAS segment by
     * segment between active-set switches. Port of {@code local_transient} in
     * {@code matlab/src/solvers/FLD/solver_fluid_petri.m} (and of python's {@code transient}).
     *
     * <p>THE INITIAL MARKING JUMPS: an immediate transition fires in zero time, so the trajectory starts at the
     * collapsed marking. Per segment, a free coordinate integrates its drift; a pinned one carries both
     * {@code x_b = 0} and the differentiated pin {@code drift_b = 0}, which determines the flow; the conflict
     * rule, the differentiated server latch and the differentiated binding rows are algebraic; and the
     * covariance {@code dS = A S + S A' + Q} rides along when it fits {@code options.config.dae_maxcov}.
     *
     * @param imm the steady-state immediate set, MUTATED here; pass a copy
     */
    private static Transient transient_(final PetriTerms terms, PetriConservation cons, final PetriConstraints con,
                                        PetriImmediate imm, List<Integer> activeSS, SolverOptions options,
                                        double[] phiss, double[] zetass, List<String> warnings) {
        final int n = terms.nstate;
        final int nimm = imm.n;
        final int nlatch = terms.latchMode.size();
        final double tEnd = options.timespan[1];
        final double tStart = Double.isFinite(options.timespan[0]) ? options.timespan[0] : 0.0;

        int maxcov = 25;
        if (options.config != null && options.config.dae_maxcov > 0) {
            maxcov = options.config.dae_maxcov;
        }
        final int nc = terms.covIdx.length;
        final boolean withcov = nc > 0 && nc <= maxcov;
        if (!withcov && nc > maxcov) {
            warnings.add(String.format("The transient covariance would add %d differential states, above the "
                    + "limit of %d set by options.config.dae_maxcov. Integrating the mean as a DAE with the "
                    + "variance held at its stationary value.", nc * nc, maxcov * maxcov));
        }

        final double[] x0 = collapse(terms, imm, terms.x0);

        // THE FLUID BOUNDS ARE RE-READ AT THE INITIAL LEVEL, not taken from the steady state: a bound the
        // initial level sits on starts binding unthrottled, and the events release it when it should.
        List<Integer> active = new ArrayList<Integer>();
        List<Double> zl = new ArrayList<Double>();
        for (int k = 0; k < activeSS.size(); k++) {
            int c = activeSS.get(k);
            if (!con.fluid[c]) {
                active.add(c);
                zl.add(k < zetass.length ? zetass[k] : 1.0);
            }
        }
        for (int q = 0; q < terms.nf; q++) {
            int slot = terms.fluidSlot[q];
            for (int c = 0; c < con.b.length; c++) {
                if (!con.fluid[c] || !con.cover[c][slot]) {
                    continue;
                }
                if ((x0[slot] <= 0 && con.lower[c]) || (x0[slot] > 0 && x0[slot] >= terms.fluidCap[q] && !con.lower[c])) {
                    active.add(c);
                    zl.add(1.0);
                    break;
                }
            }
        }
        double[] zeta = new double[zl.size()];
        for (int k = 0; k < zeta.length; k++) {
            zeta[k] = zl.get(k);
        }

        // THE REQUESTED INSTANTS (options.tranpoints) are added to RODAS's own steps from its interpolant, as the
        // queueing DAE route does, so a reader interpolating the table there pays no step-size error.
        double[] reqRaw = (options.tranpoints != null) ? options.tranpoints.clone() : new double[0];
        Arrays.sort(reqRaw);
        final double[] req = reqRaw;
        final List<Double> ts = new ArrayList<Double>();
        final List<double[]> xs = new ArrayList<double[]>();
        final List<double[]> phis = new ArrayList<double[]>();
        final List<Double> tvar = new ArrayList<Double>();
        final List<Matrix> sig = new ArrayList<Matrix>();
        Transient out = new Transient();

        double tcur = tStart;
        double[] xcur = x0.clone();
        double[] phi = phiss.clone();
        double[] mu = new double[nlatch];
        double[] Scur = new double[withcov ? nc * nc : 0];
        final int segMax = Math.max(8, 4 * (nimm + con.b.length + 1));
        for (int seg = 0; seg < segMax; seg++) {
            // THE ACTIVE SET IS RE-READ EVERY SEGMENT: a located crossing may have added or released a row.
            final Ctx ctx = context(terms, cons, con, imm, active);
            final int nact = ctx.active.length;
            final int nvar = n + nimm + nlatch + nact;
            final int nz = nvar + (withcov ? nc * nc : 0);
            final double[] diag = new double[nz];
            for (int s = 0; s < n; s++) {
                diag[s] = 1.0;
            }
            for (int p : imm.pins) {
                diag[p] = 0.0;
            }
            for (int i = nvar; i < nz; i++) {
                diag[i] = 1.0;
            }
            double[] z = new double[nz];
            System.arraycopy(xcur, 0, z, 0, n);
            System.arraycopy(phi, 0, z, n, nimm);
            System.arraycopy(mu, 0, z, n + nimm, nlatch);
            System.arraycopy(zeta, 0, z, n + nimm + nlatch, nact);
            if (withcov) {
                System.arraycopy(Scur, 0, z, nvar, nc * nc);
            }

            final List<Double> segT = new ArrayList<Double>();
            final List<double[]> segZ = new ArrayList<double[]>();
            final int[] hitIdx = new int[]{-1};
            final double[] gprev = eventValues(z, ctx);
            final int[] jreq = new int[]{0};
            final double segStart = tcur;
            while (jreq[0] < req.length && req[jreq[0]] <= segStart) {
                jreq[0]++;
            }
            Rodas.Fcn fcn = new Rodas.Fcn() {
                public void eval(double xx, double[] y, double[] f) {
                    double[] d = daeRhs(y, ctx, withcov, nc);
                    System.arraycopy(d, 0, f, 0, nz);
                }
            };
            Rodas.Mas mas = new Rodas.Mas() {
                public void eval(double[][] am) {
                    System.arraycopy(diag, 0, am[0], 0, nz);
                }
            };
            Rodas.Solout solout = new Rodas.Solout() {
                /** The requested instants (options.tranpoints) this step passed, read off its interpolant. */
                private void emitRequested(double xold, double xend, Rodas.Dense dns) {
                    while (jreq[0] < req.length && req[jreq[0]] < xend) {
                        double tq = req[jreq[0]];
                        if (tq > xold && (segT.isEmpty() || tq > segT.get(segT.size() - 1))) {
                            double[] yq = new double[nz];
                            for (int i = 0; i < nz; i++) {
                                yq[i] = dns.value(i, tq);
                            }
                            segT.add(tq);
                            segZ.add(yq);
                        }
                        jreq[0]++;
                    }
                }

                public int eval(int nr, double xold, double xc, double[] y, Rodas.Dense dns) {
                    double[] gcur = eventValues(y, ctx);
                    int cross = -1;
                    for (int c = 0; c < gcur.length; c++) {
                        if (gprev[c] > 0 && gcur[c] <= 0) {
                            cross = c;
                            break;
                        }
                    }
                    System.arraycopy(gcur, 0, gprev, 0, gcur.length);
                    if (cross < 0) {
                        if (nr > 1) {
                            emitRequested(xold, xc, dns);
                        }
                        segT.add(xc);
                        segZ.add(y.clone());
                        return 0;
                    }
                    // THE OVERSHOOTING STEP IS NOT REPORTED: the crossing is located on RODAS's own interpolant.
                    double lo = xold;
                    double hi = xc;
                    double[] ymid = new double[nz];
                    for (int bit = 0; bit < 60; bit++) {
                        double mid = 0.5 * (lo + hi);
                        for (int i = 0; i < nz; i++) {
                            ymid[i] = dns.value(i, mid);
                        }
                        if (eventValues(ymid, ctx)[cross] > 0) {
                            lo = mid;
                        } else {
                            hi = mid;
                        }
                        if (hi - lo <= 1e-12 * Math.max(1.0, Math.abs(hi))) {
                            break;
                        }
                    }
                    double[] yhit = new double[nz];
                    for (int i = 0; i < nz; i++) {
                        yhit[i] = dns.value(i, hi);
                    }
                    hitIdx[0] = cross;
                    emitRequested(xold, hi, dns);
                    segT.add(hi);
                    segZ.add(yhit);
                    return -1;
                }
            };
            Rodas.Options ro = new Rodas.Options();
            ro.ijac = 0;
            ro.mljac = nz;
            ro.mujac = nz;
            ro.ifcn = 1;
            ro.imas = 1;
            ro.mas = mas;
            ro.mlmas = 0;
            ro.mumas = 0;
            ro.iout = 1;
            ro.solout = solout;
            boolean failed = false;
            try {
                Rodas.Result res = Rodas.integrate(nz, fcn, tcur, z, tEnd, 1e-6,
                        new double[]{COARSE_TOL}, new double[]{FINE_TOL}, 0, ro);
                if (res.idid != Rodas.IDID_SUCCESS && hitIdx[0] < 0) {
                    throw new RuntimeException("RODAS returned idid=" + res.idid);
                }
            } catch (RuntimeException ex) {
                warnings.add("The transient DAE failed (" + ex.getMessage()
                        + "); the trajectory stops at the last accepted point.");
                failed = true;
            }
            if (!segT.isEmpty()) {
                for (int a = 0; a < segT.size(); a++) {
                    double[] za = segZ.get(a);
                    ts.add(segT.get(a));
                    xs.add(Arrays.copyOfRange(za, 0, n));
                    phis.add(Arrays.copyOfRange(za, n, n + nimm));
                    if (withcov) {
                        tvar.add(segT.get(a));
                        Matrix S = new Matrix(nc, nc);
                        for (int i = 0; i < nc; i++) {
                            for (int j = 0; j < nc; j++) {
                                S.set(i, j, za[nvar + i * nc + j]);
                            }
                        }
                        sig.add(S);
                    }
                }
                tcur = segT.get(segT.size() - 1);
                double[] zend = segZ.get(segZ.size() - 1);
                xcur = Arrays.copyOfRange(zend, 0, n);
                phi = Arrays.copyOfRange(zend, n, n + nimm);
                mu = Arrays.copyOfRange(zend, n + nimm, n + nimm + nlatch);
                zeta = Arrays.copyOfRange(zend, n + nimm + nlatch, nvar);
                if (withcov) {
                    Scur = Arrays.copyOfRange(zend, nvar, nz);
                }
            }
            if (failed || hitIdx[0] < 0 || tcur >= tEnd - FINE_TOL) {
                break;
            }
            // the active-set move the located crossing asks for
            boolean changed = false;
            int ev = hitIdx[0];
            final int ncon = con.b.length;
            if (ev < nimm) {
                if (imm.active[ev]) {
                    imm.active[ev] = false;
                    imm = PetriImmediate.immediate(terms, xcur, imm);
                    changed = true;
                }
            } else if (ev - nimm < ncon) {
                int c = ev - nimm;
                int k = active.indexOf(Integer.valueOf(c));
                List<Double> zz = new ArrayList<Double>();
                for (double v : zeta) {
                    zz.add(v);
                }
                if (k < 0) {
                    active.add(c);
                    zz.add(1.0);
                } else {
                    active.remove(k);
                    zz.remove(k);
                }
                zeta = new double[zz.size()];
                for (int i = 0; i < zeta.length; i++) {
                    zeta[i] = zz.get(i);
                }
                changed = true;
            } else {
                int s = ev - nimm - ncon;
                for (int k = 0; k < nimm; k++) {
                    PetriMode md = terms.modes.get(terms.immIdx.get(k));
                    if (imm.active[k] && md.arcSlot.contains(Integer.valueOf(s)) && imm.bind[k] != s) {
                        imm.bind[k] = s;
                        imm = PetriImmediate.immediate(terms, xcur, imm);
                        changed = true;
                        break;
                    }
                }
            }
            out.switches.add(new double[]{tcur, ev});
            if (!changed) {
                break;
            }
        }

        if (ts.isEmpty()) {
            out.t = new double[]{tStart};
            out.xt = new double[][]{x0};
            out.phit = new double[][]{phiss.clone()};
            return out;
        }
        out.t = new double[ts.size()];
        out.xt = new double[ts.size()][];
        out.phit = new double[ts.size()][];
        for (int a = 0; a < ts.size(); a++) {
            out.t[a] = ts.get(a);
            out.xt[a] = xs.get(a);
            out.phit[a] = phis.get(a);
        }
        if (withcov && !sig.isEmpty()) {
            out.Sigmat = sig.toArray(new Matrix[0]);
            out.tvar = new double[tvar.size()];
            for (int a = 0; a < tvar.size(); a++) {
                out.tvar[a] = tvar.get(a);
            }
        }
        return out;
    }

    // ===================== the metrics =======================================

    /**
     * The station table, in the conventions the exact SPN engines report.
     *
     * <p>A PLACE IS AN INF STATION: its queue length is its mean token count and its utilization is
     * the same number. Its throughput is the rate at which TOKENS leave it, so a consuming mode
     * contributes its firing rate times the arc multiplicity -- SolverCTMC's convention, and the
     * one Little's law needs. SolverSSA's NRM sums the UNWEIGHTED propensity, so the two disagree
     * wherever an input arc has multiplicity above one; the exact engine is the reference.
     */
    private static void metrics(PetriTerms terms, double[] x, double[] r, int M, int K,
                                Matrix QN, Matrix UN, Matrix RN, Matrix TN, double[] gN, FluidLevels fl) {
        for (int s = 0; s < terms.nm; s++) {
            int ist = terms.coordStation[s];
            int k = terms.coordClass[s];
            if (ist < 0 || ist >= M) {
                continue;
            }
            QN.set(ist, k, QN.get(ist, k) + x[s]);
            UN.set(ist, k, QN.get(ist, k));
        }
        for (Map.Entry<Integer, List<Integer>> en : terms.consumers.entrySet()) {
            int key = en.getKey();
            int ist = key / K;
            int k = key % K;
            List<Double> w = terms.consumerW.get(key);
            double v = 0.0;
            for (int i = 0; i < en.getValue().size(); i++) {
                v += w.get(i) * r[en.getValue().get(i)];
            }
            TN.set(ist, k, TN.get(ist, k) + v);
        }
        for (Map.Entry<Integer, List<Integer>> en : terms.producers.entrySet()) {
            int key = en.getKey();
            int ist = key / K;
            int k = key % K;
            double v = 0.0;
            for (int e : en.getValue()) {
                v += r[e];
            }
            TN.set(ist, k, TN.get(ist, k) + v);
        }
        // TN is zero only to the integrator's accuracy.
        for (int i = 0; i < M; i++) {
            for (int k = 0; k < K; k++) {
                if (TN.get(i, k) > GlobalConstants.Zero) {
                    RN.set(i, k, QN.get(i, k) / TN.get(i, k));
                }
            }
        }
        // A FLUID PLACE reports its level in the first class column: QN is the mean level (the reflected-diffusion
        // one under fluid_boundary='diffusion'), UN the fraction of a finite capacity it fills (the level itself
        // when unbounded), and TN the rate at which fluid LEAVES it, flows out plus negative impulses, gated at
        // the empty level, so that RN = QN/TN is the mean time a unit of fluid spends in the place.
        for (int q = 0; q < terms.nf; q++) {
            int ist = terms.fluidStation[q];
            int slot = terms.fluidSlot[q];
            if (ist < 0 || ist >= M) {
                continue;
            }
            QN.set(ist, 0, fl.level[q]);
            UN.set(ist, 0, Double.isFinite(terms.fluidCap[q]) ? fl.level[q] / terms.fluidCap[q] : fl.level[q]);
            double out = 0.0;
            for (int e = 0; e < terms.nev; e++) {
                out += Math.min(terms.D.get(slot, e), 0.0) * r[e];
            }
            double tn = -gN[slot] * out;
            TN.set(ist, 0, tn);
            RN.set(ist, 0, tn > 0 ? QN.get(ist, 0) / tn : 0.0);
        }
    }

    /** The same reader along a trajectory. */
    private static void metricsT(PetriTerms terms, double[][] xt, double[] s2, double[][] phit,
                                 int M, int K, Result out) {
        final int nt = xt.length;
        out.QNt = new double[M][K][nt];
        out.UNt = new double[M][K][nt];
        out.TNt = new double[M][K][nt];
        double[][] Rt = new double[nt][];
        for (int a = 0; a < nt; a++) {
            // the latch flow moves no marking, so it cannot change a place throughput
            PetriSystem.Theta th = PetriSystem.theta(terms, xt[a], s2);
            Rt[a] = PetriSystem.rates(terms, xt[a], phit.length > 0 ? phit[a] : null, null, th);
        }
        for (int s = 0; s < terms.nm; s++) {
            int ist = terms.coordStation[s];
            int k = terms.coordClass[s];
            if (ist < 0 || ist >= M) {
                continue;
            }
            for (int a = 0; a < nt; a++) {
                out.QNt[ist][k][a] += xt[a][s];
                out.UNt[ist][k][a] = out.QNt[ist][k][a];
            }
        }
        for (Map.Entry<Integer, List<Integer>> en : terms.consumers.entrySet()) {
            int key = en.getKey();
            int ist = key / K;
            int k = key % K;
            List<Double> w = terms.consumerW.get(key);
            for (int a = 0; a < nt; a++) {
                for (int i = 0; i < en.getValue().size(); i++) {
                    out.TNt[ist][k][a] += w.get(i) * Rt[a][en.getValue().get(i)];
                }
            }
        }
        for (Map.Entry<Integer, List<Integer>> en : terms.producers.entrySet()) {
            int key = en.getKey();
            int ist = key / K;
            int k = key % K;
            for (int a = 0; a < nt; a++) {
                for (int e : en.getValue()) {
                    out.TNt[ist][k][a] += Rt[a][e];
                }
            }
        }
        // Along a trajectory the empty-level gate is read off the level itself: at an empty place the outflow
        // is cut to the inflow, which is the value the binding multiplier takes at that instant.
        for (int q = 0; q < terms.nf; q++) {
            int ist = terms.fluidStation[q];
            int slot = terms.fluidSlot[q];
            if (ist < 0 || ist >= M) {
                continue;
            }
            double levmax = 0.0;
            for (int a = 0; a < nt; a++) {
                levmax = Math.max(levmax, Math.abs(xt[a][slot]));
            }
            double tolEmpty = COARSE_TOL * Math.max(1.0, levmax);
            for (int a = 0; a < nt; a++) {
                double lev = xt[a][slot];
                out.QNt[ist][0][a] = lev;
                out.UNt[ist][0][a] = Double.isFinite(terms.fluidCap[q]) ? lev / terms.fluidCap[q] : lev;
                double outf = 0.0;
                double inf = 0.0;
                for (int e = 0; e < terms.nev; e++) {
                    double d = terms.D.get(slot, e);
                    if (d < 0) {
                        outf -= d * Rt[a][e];
                    } else if (d > 0) {
                        inf += d * Rt[a][e];
                    }
                }
                if (lev <= tolEmpty) {
                    outf = Math.min(outf, inf);
                }
                out.TNt[ist][0][a] = outf;
            }
        }
    }

    /** The variance of each station-class token count, and of each fluid level in its first class column. */
    private static Matrix qvar(PetriTerms terms, Matrix Sigma, int M, int K, FluidLevels fl) {
        Matrix QVar = new Matrix(M, K);
        for (int s = 0; s < terms.nm; s++) {
            int ist = terms.coordStation[s];
            if (ist < 0 || ist >= M) {
                continue;
            }
            QVar.set(ist, terms.coordClass[s], Math.max(0.0, Sigma.get(s, s)));
        }
        for (int q = 0; q < terms.nf; q++) {
            int ist = terms.fluidStation[q];
            if (ist >= 0 && ist < M) {
                QVar.set(ist, 0, fl.levelVar[q]);
            }
        }
        return QVar;
    }

    /** What the Petri route computes that the station table has no column for. */
    private static PetriReport report(PetriTerms terms, PetriConservation cons,
                                      PetriConstraints con, PetriImmediate imm,
                                      List<Integer> active, double[] x, double[] r, double[] phi,
                                      double[] zeta, Matrix Sigma) {
        PetriReport rep = new PetriReport();
        rep.marking = new Matrix(terms.I, terms.K);
        rep.markingVar = new Matrix(terms.I, terms.K);
        for (int s = 0; s < terms.nm; s++) {
            rep.marking.set(terms.coordNode[s], terms.coordClass[s], x[s]);
            rep.markingVar.set(terms.coordNode[s], terms.coordClass[s],
                    Math.max(0.0, Sigma.get(s, s)));
        }
        for (PetriMode md : terms.modes) {
            rep.modeLabel.add(md.label);
        }
        rep.modeFlow = new double[terms.modes.size()];
        for (int j = 0; j < terms.modes.size(); j++) {
            double v = 0.0;
            for (int e = 0; e < terms.nev; e++) {
                if (terms.evMode[e] == j && (terms.evKind[e] == 1 || terms.evKind[e] == 4)) {
                    v += r[e];
                }
            }
            rep.modeFlow[j] = v;
        }
        rep.immediateFlow = phi.clone();
        rep.invariantLabel = cons.label;
        rep.invariantValue = cons.N.clone();
        rep.invariantError = new double[cons.C.getNumRows()];
        for (int c = 0; c < cons.C.getNumRows(); c++) {
            double v = 0.0;
            for (int s = 0; s < terms.nstate; s++) {
                v += cons.C.get(c, s) * x[s];
            }
            rep.invariantError[c] = v - cons.N[c];
        }
        rep.capacityLabel = con.label;
        rep.capacityActive = new int[active.size()];
        for (int i = 0; i < active.size(); i++) {
            rep.capacityActive[i] = active.get(i);
        }
        rep.capacityFraction = zeta.clone();
        rep.pinned = imm.pins.clone();
        rep.Sigma = Sigma;
        return rep;
    }

    // ===================== fluid places ======================================

    /**
     * The multipliers the binding rows put on the two legs of the drift, {gP, gN}. A capacity row throttles
     * the DEPOSIT leg of the coordinates it covers, an empty-level row the WITHDRAWAL leg, each by the
     * fraction zeta that keeps its place on the bound.
     */
    private static double[][] gains(PetriConstraints con, int[] active, double[] zeta, int n) {
        double[] gP = new double[n];
        double[] gN = new double[n];
        Arrays.fill(gP, 1.0);
        Arrays.fill(gN, 1.0);
        for (int k = 0; k < active.length; k++) {
            int c = active[k];
            double z = (k < zeta.length) ? zeta[k] : 1.0;
            for (int s = 0; s < n; s++) {
                if (con.cover[c][s]) {
                    if (con.lower[c]) {
                        gN[s] *= z;
                    } else {
                        gP[s] *= z;
                    }
                }
            }
        }
        return new double[][]{gP, gN};
    }

    /**
     * The bound rows of the fluid places that the seed ended on, and the refusals of the two passive levels
     * no fixed point describes.
     *
     * <p>A level that NOTHING READS (no guard, no fluid rate dependence) has a drift column of zeros, so the
     * algebraic solve cannot place it: it sits on a bound when its drift points out of the interval, and
     * otherwise it has no stationary value at all. It grows without limit under a positive drift and an
     * infinite capacity, and it wanders with no restoring force under a zero drift in the interior. Both
     * are refused by name rather than answered with the seed's end.
     */
    private static List<Integer> fluidSeedActive(PetriTerms terms, PetriConstraints con, double[] x, double lam) {
        List<Integer> active = new ArrayList<Integer>();
        if (terms.nf == 0) {
            return active;
        }
        double[] xp = x.clone();
        for (int i = 0; i < xp.length; i++) {
            xp[i] = Math.max(0.0, xp[i]);
        }
        PetriSystem.Theta th = PetriSystem.theta(terms, xp, new double[Math.max(terms.npair, 1)], COARSE_TOL);
        double[] r = PetriSystem.rates(terms, xp, new double[terms.immIdx.size()],
                new double[terms.latchMode.size()], th);
        double rbmax = 0.0;
        for (double v : terms.rateBase) {
            rbmax = Math.max(rbmax, Math.abs(v));
        }
        boolean[] read = new boolean[terms.nf];
        for (PetriMode md : terms.modes) {
            for (int q = 0; q < terms.nf; q++) {
                Integer slot = terms.fluidSlot[q];
                if (md.guardSlot.contains(slot) || md.fdepSlot.contains(slot)) {
                    read[q] = true;
                }
            }
        }
        for (int q = 0; q < terms.nf; q++) {
            int slot = terms.fluidSlot[q];
            double cap = terms.fluidCap[q];
            double dfree = 0.0;
            for (int e = 0; e < terms.nev; e++) {
                dfree += terms.D.get(slot, e) * r[e];
            }
            double scale = Math.max(1.0, Math.max(Math.abs(dfree), rbmax));
            double tolx = COARSE_TOL * Math.max(1.0, Math.min(cap, Math.max(Math.abs(x[slot]), 1.0)));
            double told = COARSE_TOL * scale;
            String name = terms.fluidName[q];
            int lowerRow = -1;
            int upperRow = -1;
            for (int c = 0; c < con.b.length; c++) {
                if (con.fluid[c] && con.cover[c][slot]) {
                    if (con.lower[c]) {
                        lowerRow = c;
                    } else {
                        upperRow = c;
                    }
                }
            }
            if (x[slot] <= tolx && dfree <= told) {
                active.add(lowerRow);
            } else if (Double.isFinite(cap) && x[slot] >= cap - tolx && dfree >= -told) {
                active.add(upperRow);
            } else if (!read[q]) {
                if (!Double.isFinite(cap) && dfree > told) {
                    line_error(mfilename(new Object() {
                    }), String.format("Fluid place %s has a positive mean drift (%g) and no capacity, so its level "
                            + "grows without bound and has no steady state. Give it a capacity with "
                            + "setFluidCapacity.", name, dfree));
                } else if (Math.abs(dfree) <= told) {
                    line_error(mfilename(new Object() {
                    }), String.format("Fluid place %s has a zero mean drift and nothing reads its level, so its "
                            + "stationary level is undetermined (the level is null recurrent).", name));
                }
            }
        }
        return active;
    }

    /**
     * The reported level of every fluid place.
     *
     * <p>Under 'reflect' (the default) it is the fixed point: a level on a bound is the bound. Under
     * 'diffusion' a level on a bound is replaced by the stationary mean of a Brownian motion reflected on
     * [0, B], with the drift mu the level would have without the bound and the variance rate sigma2 of its
     * net inflow. The inflow fluctuates through its impulses (the jumps delta) and through the marking that
     * drives its flows (gradient g), and the long-run variance rate of that integrated linear-noise process is
     *
     * <pre>  sigma2 = (delta - g W) diag(r) (delta - g W)',   W = V (V' A V)^-1 V' Dc</pre>
     *
     * <p>on the span V of the stochastic jumps Dc of the marking. With kappa = 2 mu / sigma2 the reflected
     * law is exponential on [0, B]:
     *
     * <pre>  E = B / (1 - exp(-kappa B)) - 1/kappa,   Var = 1/kappa^2 - B^2 / (4 sinh^2(kappa B / 2))</pre>
     *
     * <p>and E = -1/kappa, Var = 1/kappa^2 when B is infinite. The refinement is reported, not fed back into
     * the fixed point.
     */
    private static FluidLevels fluidLevels(PetriTerms terms, Ctx ctx, double[] x, double[] s2, double[] phi,
                                           double[] r, Matrix Sigma, SolverOptions options) {
        String mode = "reflect";
        if (options != null && options.config != null && options.config.fluid_boundary != null
                && !options.config.fluid_boundary.isEmpty()) {
            mode = options.config.fluid_boundary.toLowerCase();
        }
        if (!"reflect".equals(mode) && !"diffusion".equals(mode)) {
            throw new jline.io.LineInputException(jline.io.ErrorId.input("ConfigInvalid"),
                    String.format("options.config.fluid_boundary must be 'reflect' or 'diffusion', got '%s'.", mode));
        }
        final int nf = terms.nf;
        FluidLevels fl = new FluidLevels();
        fl.names = terms.fluidName.clone();
        fl.level = new double[nf];
        fl.levelVar = new double[nf];
        fl.drift = new double[nf];
        fl.sigma2 = new double[nf];
        fl.bound = new int[nf];
        fl.boundary = mode;
        if (nf == 0) {
            return fl;
        }
        PetriConstraints con = ctx.con;
        boolean anyBound = false;
        for (int q = 0; q < nf; q++) {
            int slot = terms.fluidSlot[q];
            fl.level[q] = x[slot];
            fl.levelVar[q] = Math.max(0.0, Sigma.get(slot, slot));
            double d = 0.0;
            for (int e = 0; e < terms.nev; e++) {
                d += terms.D.get(slot, e) * r[e];
            }
            fl.drift[q] = d;
            for (int c : ctx.active) {
                if (con.fluid[c] && con.cover[c][slot]) {
                    fl.bound[q] = con.lower[c] ? -1 : 1;
                }
            }
            anyBound = anyBound || fl.bound[q] != 0;
        }
        if (!"diffusion".equals(mode) || !anyBound) {
            return fl;
        }

        // the marking that drives the flows, reduced as the covariance is, but with the fluid bounds left out:
        // they are what the refinement replaces
        PetriSystem.Theta th = PetriSystem.theta(terms, x, s2);
        Matrix A = PetriSystem.jacobian(terms, th);
        List<Integer> tokactL = new ArrayList<Integer>();
        for (int c : ctx.active) {
            if (!con.fluid[c]) {
                tokactL.add(c);
            }
        }
        int[] tokact = new int[tokactL.size()];
        for (int i = 0; i < tokact.length; i++) {
            tokact[i] = tokactL.get(i);
        }
        final int[] idx = terms.covIdx;
        Matrix T = clampTangent(terms, ctx.imm, con, tokact, th);
        if (T == null) {
            T = Matrix.eye(idx.length);
        }
        Set<Integer> fslots = new HashSet<Integer>();
        for (int q = 0; q < nf; q++) {
            fslots.add(terms.fluidSlot[q]);
        }
        // positions in covIdx of the token (non-level) coordinates, in ascending coordinate order
        List<Integer> tokPos = new ArrayList<Integer>();
        for (int i = 0; i < idx.length; i++) {
            if (!fslots.contains(idx[i])) {
                tokPos.add(i);
            }
        }
        final int nt = tokPos.size();
        final int ns = terms.stochCol.length;
        Matrix Ttok = new Matrix(nt, nt);
        Matrix Dtok = new Matrix(nt, ns);
        Matrix Atok = new Matrix(nt, nt);
        for (int a = 0; a < nt; a++) {
            int ia = tokPos.get(a);
            for (int b = 0; b < nt; b++) {
                int ib = tokPos.get(b);
                Ttok.set(a, b, T.get(ia, ib));
                Atok.set(a, b, A.get(idx[ia], idx[ib]));
            }
            for (int e = 0; e < ns; e++) {
                Dtok.set(a, e, terms.D.get(idx[ia], terms.stochCol[e]));
            }
        }
        Matrix Dc = Ttok.mult(Dtok);
        Matrix Ar = Ttok.mult(Atok);
        Matrix V = (nt > 0 && ns > 0) ? FluidLyapunov.orth(Dc) : new Matrix(nt, 0);
        Matrix W = null;
        if (V.getNumCols() > 0) {
            Matrix Vt = V.transpose();
            Matrix lhs = Vt.mult(Ar).mult(V);
            Matrix rhs = Vt.mult(Dc);
            W = V.mult(lhs.leftMatrixDivide(rhs));
        }
        for (int q = 0; q < nf; q++) {
            if (fl.bound[q] == 0) {
                continue;
            }
            int slot = terms.fluidSlot[q];
            double[] h = new double[ns];
            for (int e = 0; e < ns; e++) {
                h[e] = terms.D.get(slot, terms.stochCol[e]);
            }
            if (W != null) {
                for (int e = 0; e < ns; e++) {
                    double gw = 0.0;
                    for (int a = 0; a < nt; a++) {
                        gw += A.get(slot, idx[tokPos.get(a)]) * W.get(a, e);
                    }
                    h[e] -= gw;
                }
            }
            double sig2 = 0.0;
            for (int e = 0; e < ns; e++) {
                sig2 += h[e] * h[e] * r[terms.stochCol[e]];
            }
            fl.sigma2[q] = sig2;
            double mu = fl.drift[q];
            double B = terms.fluidCap[q];
            if (!(sig2 > GlobalConstants.Zero)) {
                continue;
            }
            double kappa = 2.0 * mu / sig2;
            if (!Double.isFinite(B)) {
                if (kappa >= 0) {
                    continue;
                }
                fl.level[q] = -1.0 / kappa;
                fl.levelVar[q] = 1.0 / (kappa * kappa);
            } else if (Math.abs(kappa * B) < 1e-8) {
                fl.level[q] = B / 2.0;
                fl.levelVar[q] = B * B / 12.0;
            } else {
                fl.level[q] = B / (-Math.expm1(-kappa * B)) - 1.0 / kappa;
                double sh = Math.sinh(kappa * B / 2.0);
                fl.levelVar[q] = Math.max(0.0, 1.0 / (kappa * kappa) - B * B / (4.0 * sh * sh));
            }
        }
        return fl;
    }

    // ===================== small linear algebra ==============================

    /**
     * Moore-Penrose pseudo-inverse.
     *
     * {@link Matrix#pinv()} is used rather than a regularised normal-equations solve, and the
     * difference is not cosmetic: the oblique reduction of an immediate pin must ANNIHILATE the
     * pinned coordinate exactly, and a Tikhonov term of 1e-12 leaves that entry at 1e-12 instead
     * of zero. The reduced generator then keeps a marginal eigenvalue at -1e-13 and the Lyapunov
     * solve refuses the fixed point as non-hyperbolic, which is a failure to reduce reported as a
     * property of the model. Matrix.pinv uses MATLAB's own rank tolerance and gives the exact
     * inverse on the well-conditioned systems this raises.
     */
    private static Matrix pinv(Matrix A) {
        return A.pinv();
    }

    /** Least-squares solve of {@code J du = rhs}, minimum-norm where J is rank deficient. */
    private static Matrix lstsq(Matrix J, Matrix rhs) {
        return J.pinv().mult(rhs);
    }

    private static double infNorm(double[] v) {
        double m = 0.0;
        for (double d : v) {
            m = Math.max(m, Math.abs(d));
        }
        return m;
    }

    private static double[] ones(int n) {
        double[] v = new double[n];
        Arrays.fill(v, 1.0);
        return v;
    }

    private static int indexOf(int[] a, int v) {
        for (int i = 0; i < a.length; i++) {
            if (a[i] == v) {
                return i;
            }
        }
        return -1;
    }

    private static double[] concat(double[]... parts) {
        int n = 0;
        for (double[] p : parts) {
            n += p.length;
        }
        double[] out = new double[n];
        int at = 0;
        for (double[] p : parts) {
            System.arraycopy(p, 0, out, at, p.length);
            at += p.length;
        }
        return out;
    }

    /** The best iterate seen across the active-set sweeps. */
    private static final class Best {
        final double[] x;
        final double[] s2;
        final double[] phi;
        final double[] mu;
        final double[] zeta;
        final List<Integer> active;
        final PetriImmediate imm;
        final double resnorm;
        final boolean converged;

        Best(double[] x, double[] s2, double[] phi, double[] mu, double[] zeta,
             List<Integer> active, PetriImmediate imm, double resnorm, boolean converged) {
            this.x = x;
            this.s2 = s2;
            this.phi = phi;
            this.mu = mu;
            this.zeta = zeta;
            this.active = active;
            this.imm = imm;
            this.resnorm = resnorm;
            this.converged = converged;
        }
    }
}
