package jline.solvers.mam.lal;

import jline.api.mam.Map_lambda;
import jline.api.mam.Mmap_compress;
import jline.api.mam.Mmap_pc;
import jline.api.mam.m3pp.M3pp2m_fitc_theoretical;
import jline.api.mam.m3pp.M3pp2m_interleave;
import jline.lang.lal.Agent;
import jline.lang.lal.AgentRecord;
import jline.lang.lal.Composition;
import jline.lang.lal.Endpoint;
import jline.lang.lal.LalCore;
import jline.lang.lal.LalModel;
import jline.lang.lal.LalTable;
import jline.lang.lal.Sync;
import jline.lang.lal.Transition;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static jline.solvers.mam.lal.LalMamNum.*;

/**
 * Independent marked arrival proposals in finite LAL compositions and their
 * explicit fitting (Python {@code solver_mam/lal_traffic.py}). The offered
 * MMAPs describe traffic before any queue blocking; they are not substitutes
 * for the joint queue/phase dynamics of a blocked composition.
 */
public final class LalTraffic {
    private LalTraffic() {}

    /**
     * TEST-ONLY replacement of the compression step of {@link #fitTraffic}
     * (Python tests monkeypatch {@code mmap_ops.mmap_compress}). It receives
     * the original superposed MMAP {D0, D1, D11, ...} at the fitting time
     * scale and returns the fitted process in the same layout, which
     * {@link #fitTraffic} then validates unchanged.
     */
    public interface CompressHook {
        double[][][] compress(double[][][] original, String compressMethod);
    }

    /**
     * TEST-ONLY replacement of the per-source moment fit of interposition
     * (Python tests monkeypatch {@code m3a.m3pp2m_fitc_theoretical}). It
     * receives a normalised source {D0, D1, D11, ...} with the arguments of
     * {@code M3pp2m_fitc_theoretical} and returns the fitted source.
     */
    public interface SourceFitHook {
        double[][][] fit(double[][][] source, String method, double t, double tinf);
    }

    private static volatile CompressHook compressHook = null;
    private static volatile SourceFitHook sourceFitHook = null;

    /**
     * TEST-ONLY: installs (or, with null, removes) the {@link CompressHook}.
     * It is never set in production code.
     *
     * @return the hook it replaces, so a test can restore it
     */
    public static CompressHook setCompressHookForTesting(CompressHook hook) {
        CompressHook previous = compressHook;
        compressHook = hook;
        return previous;
    }

    /**
     * TEST-ONLY: installs (or, with null, removes) the {@link SourceFitHook}.
     * It is never set in production code.
     *
     * @return the hook it replaces, so a test can restore it
     */
    public static SourceFitHook setSourceFitHookForTesting(SourceFitHook hook) {
        SourceFitHook previous = sourceFitHook;
        sourceFitHook = hook;
        return previous;
    }

    /**
     * Exact superposed offered MMAP with mark provenance, or {@code null}.
     * Keys: kind, method, exact, sources, marks, targets, streams (List of
     * [D0, D1, D11, ...]), matrices (combined or {@code null}), blocking.
     */
    public static Map<String, Object> offeredTraffic(LalModel snapshot, String levelName, boolean materialize) {
        if (!snapshot.getMinSyncs().isEmpty()) return null;
        List<String> names = new ArrayList<String>();
        for (String n : snapshot.agentNames()) if (!n.equals(levelName)) names.add(n);
        if (names.isEmpty()) return null;
        Map<Endpoint, List<Endpoint>> sync = new LinkedHashMap<Endpoint, List<Endpoint>>();
        for (Sync s : snapshot.getSyncs()) sync.put(s.getActive(), s.getPassives());
        List<double[][][]> streams = new ArrayList<double[][][]>();
        List<String> labels = new ArrayList<String>();
        List<String> targets = new ArrayList<String>();
        for (String name : names) {
            AgentRecord agent = snapshot.agent(name);
            List<String> st = agent.getStates();
            for (int i = 0; i < st.size(); i++) if (!st.get(i).equals("phase_" + i)) return null;
            for (Transition t : agent.getTransitions()) if (!t.isActive()) return null;
            LinkedHashSet<String> actionSet = new LinkedHashSet<String>();
            for (Transition t : agent.getTransitions()) if (!t.getAction().equals("_phase")) actionSet.add(t.getAction());
            List<String> actions = new ArrayList<String>(actionSet);
            if (actions.isEmpty() || sync.containsKey(new Endpoint(name, "_phase"))) return null;
            for (String action : actions) {
                List<Endpoint> p = sync.get(new Endpoint(name, action));
                if (p == null || p.size() != 1 || !p.get(0).getAgent().equals(levelName)) return null;
            }
            int n = st.size();
            double[][] d0 = new double[n][n];
            LinkedHashMap<String, double[][]> marks = new LinkedHashMap<String, double[][]>();
            for (String a : actions) marks.put(a, new double[n][n]);
            for (Transition t : agent.getTransitions()) {
                int i = agent.stateIndex(t.getSource()), j = agent.stateIndex(t.getTarget());
                if (t.getAction().equals("_phase")) {
                    if (i != j) d0[i][j] += t.getValue();
                } else {
                    marks.get(t.getAction())[i][j] += t.getValue();
                }
            }
            for (int i = 0; i < n; i++) {
                double s = 0;
                for (int j = 0; j < n; j++) s += d0[i][j];
                for (double[][] mk : marks.values()) for (int j = 0; j < n; j++) s += mk[i][j];
                d0[i][i] = -s;
            }
            double[][][] stream = new double[2 + actions.size()][][];
            stream[0] = d0;
            double[][] total = new double[n][n];
            int k = 2;
            for (double[][] mk : marks.values()) {
                addInPlace(total, mk);
                stream[k++] = mk;
            }
            stream[1] = total;
            streams.add(stream);
            for (String a : actions) labels.add(name + "." + a);
            for (String a : actions) targets.add(sync.get(new Endpoint(name, a)).get(0).getAction());
        }
        for (Map.Entry<Endpoint, List<Endpoint>> e : sync.entrySet()) {
            String name = e.getKey().getAgent(), action = e.getKey().getAction();
            if (name.equals(levelName) || !names.contains(name) || action.equals("_phase")) return null;
            if (e.getValue().size() != 1 || !e.getValue().get(0).getAgent().equals(levelName)) return null;
        }
        for (double[][][] s : streams) if (!mmapIsFeasible(s)) return null;
        double[][][] combined = null;
        if (materialize) {
            combined = streams.get(0);
            for (int i = 1; i < streams.size(); i++) combined = mmapSuper(combined, streams.get(i));
            if (!mmapIsFeasible(combined)) return null;
        }
        Map<String, Object> out = new LinkedHashMap<String, Object>();
        out.put("kind", "offered");
        out.put("method", "mmap_super");
        out.put("exact", Boolean.TRUE);
        out.put("sources", Collections.unmodifiableList(names));
        out.put("marks", Collections.unmodifiableList(labels));
        out.put("targets", Collections.unmodifiableList(targets));
        out.put("streams", Collections.unmodifiableList(streams));
        out.put("matrices", combined);
        out.put("blocking", "Excluded: accepted traffic depends on queue state.");
        return out;
    }

    /** Outcome of {@link #fitTraffic}. */
    public static final class Fit {
        public double[][][] fitted;
        public double[] beforeRate, afterRate;
        public double[][] beforeCov, afterCov;
        public double rateError, covarianceError;
    }

    /** Whether the off-diagonal of a mark is negligible relative to the mark itself. */
    private static boolean diagonalMark(double[][] mark) {
        double scl = Math.max(Double.MIN_NORMAL, maxAbs(mark));
        for (int i = 0; i < mark.length; i++) for (int j = 0; j < mark[i].length; j++) {
            if (i != j && Math.abs(mark[i][j]) > 1e-12 * scl) return false;
        }
        return true;
    }

    /** Factor that brings a largest rate outside [1e-8, 1e8] back to unit scale. */
    private static double rateFactor(double largest) {
        return (largest < 1e-8 || largest > 1e8) ? largest : 1.0;
    }

    private static double[][][] scaleAll(double[][][] mmap, double s) {
        double[][][] out = new double[mmap.length][][];
        for (int k = 0; k < mmap.length; k++) out[k] = scale(mmap[k], s);
        return out;
    }

    private static double maxAbsAll(double[][][] mmap) {
        double m = 0;
        for (double[][] x : mmap) m = Math.max(m, maxAbs(x));
        return m;
    }

    /**
     * Marked count rates and covariance over {@code duration} using a scale-free
     * block exponential (Python {@code _count_statistics}). Returns
     * {@code {rates}} in element 0 and the covariance rows after it.
     */
    public static double[][] countStatistics(double[][][] stream, double duration) {
        double[][] q = add(stream[0], stream[1]);
        int n = q.length;
        int k = stream.length - 2;
        double[] pi = stationaryGenerator(q);
        double[] ones = new double[n];
        java.util.Arrays.fill(ones, 1.0);
        double[] rates = new double[k];
        for (int c = 0; c < k; c++) rates[c] = dot(vm(pi, stream[c + 2]), ones);
        double[][] gen = new double[3 * n][3 * n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) gen[i][j] = q[i][j] * duration;
            gen[i][n + i] = 1.0;
            gen[n + i][2 * n + i] = 1.0;
        }
        if (!allFinite(gen)) throw refuse("Numerical", "Traffic count window exceeds numerical limits.");
        double[][] e = toArray(new Matrix(gen).expm());
        double[][] integral = new double[n][n];
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) integral[i][j] = e[i][2 * n + j];
        double[][][] scaled = new double[k][][];
        double[] means = new double[k];
        for (int c = 0; c < k; c++) {
            scaled[c] = scale(stream[c + 2], duration);
            means[c] = rates[c] * duration;
        }
        double[][] out = new double[k + 1][];
        out[0] = rates;
        for (int i = 0; i < k; i++) {
            out[i + 1] = new double[k];
            for (int j = 0; j < k; j++) {
                double lr = dot(vm(vm(vm(pi, scaled[i]), integral), scaled[j]), ones);
                double rl = dot(vm(vm(vm(pi, scaled[j]), integral), scaled[i]), ones);
                out[i + 1][j] = lr + rl - means[i] * means[j] + (i == j ? means[i] : 0.0);
            }
        }
        return out;
    }

    private static double[][] covarianceOf(double[][] stats) {
        double[][] cov = new double[stats.length - 1][];
        for (int i = 1; i < stats.length; i++) cov[i - 1] = stats[i];
        return cov;
    }

    private static double[] rowVector(Matrix m) {
        double[] out = new double[m.getNumElements()];
        for (int i = 0; i < out.length; i++) out[i] = m.get(i);
        return out;
    }

    /** Fit offered marked streams and enforce a finite-time counting budget. */
    @SuppressWarnings("unchecked")
    public static Fit fitTraffic(Map<String, Object> traffic, double[][][] original, String method,
                                 String compressMethod, double fitTime, double fitTolerance) {
        if (Double.isNaN(fitTime) || Double.isInfinite(fitTime) || fitTime <= 0) {
            throw new IllegalArgumentException("lal_fit_time must be finite and positive");
        }
        if (Double.isNaN(fitTolerance) || Double.isInfinite(fitTolerance) || fitTolerance < 0) {
            throw new IllegalArgumentException("lal_fit_tolerance must be finite and nonnegative");
        }
        if ("compress".equals(method) && original == null) {
            throw refuse("Model", "Compression requires the original superposed MMAP within its storage limit.");
        }
        List<double[][][]> streams = (List<double[][][]>) traffic.get("streams");
        List<String> marks = (List<String>) traffic.get("marks");
        for (double[][][] stream : streams) {
            if (!irreducible(add(stream[0], stream[1]))) {
                throw refuse("Model", "Traffic fitting requires irreducible offered phase processes.");
            }
            boolean positive = false;
            for (double[] r : stream[1]) for (double x : r) if (x > 0) positive = true;
            if (!positive) throw refuse("Model", "Traffic fitting does not support an entirely zero-rate source.");
        }
        double largestRate = 0;
        for (double[][][] stream : streams) largestRate = Math.max(largestRate, maxAbsAll(stream));
        final double factor = rateFactor(largestRate);
        if (Double.isNaN(factor) || Double.isInfinite(factor) || factor <= 0
                || Double.isInfinite(fitTime * factor) || fitTime * factor == 0) {
            throw refuse("Model", "Traffic fitting time scale exceeds numerical limits.");
        }
        List<double[][][]> fittingStreams = new ArrayList<double[][][]>();
        for (double[][][] stream : streams) fittingStreams.add(scaleAll(stream, 1.0 / factor));
        double[][][] fittingOriginal = original == null ? null : scaleAll(original, 1.0 / factor);
        double fittingTime = fitTime * factor;
        double[][][] fitted;
        if ("compress".equals(method)) {
            CompressHook hook = compressHook;
            fitted = hook != null ? hook.compress(fittingOriginal, compressMethod)
                    : compress(fittingOriginal, compressMethod);
        } else if ("interpos".equals(method)) {
            if (streams.size() < 2) {
                throw refuse("Model", "Interposition requires at least two independent marked sources.");
            }
            final List<double[][][]> fs = new ArrayList<double[][][]>();
            for (double[][][] source : fittingStreams) {
                boolean keep = source[0].length <= 2;
                for (int k = 2; keep && k < source.length; k++) keep = diagonalMark(source[k]);
                if (keep) {
                    fs.add(source);
                } else {
                    double localFactor = rateFactor(maxAbsAll(source));
                    double localTime = fittingTime * localFactor;
                    if (Double.isNaN(localTime) || Double.isInfinite(localTime) || localTime <= 0) {
                        throw refuse("Model", "An interposition source has an unsupported time scale.");
                    }
                    double[][][] normalized = scaleAll(source, 1.0 / localFactor);
                    SourceFitHook hook = sourceFitHook;
                    double[][][] fittedSource = hook != null ? hook.fit(normalized, "exact_delta", localTime, 1e6)
                            : fromArray(M3pp2m_fitc_theoretical.m3pp2m_fitc_theoretical(
                                    toCell(normalized), "exact_delta", localTime, 1e6));
                    fs.add(scaleAll(fittedSource, localFactor));
                }
            }
            for (double[][][] s : fs) {
                if (s[0].length != 1 && s[0].length != 2) {
                    throw refuse("Model", "Interposition requires one- or two-phase fitted source processes.");
                }
            }
            List<Integer> order = new ArrayList<Integer>();
            List<Integer> poisson = new ArrayList<Integer>();
            for (int i = 0; i < fs.size(); i++) {
                if (fs.get(i)[0].length == 2) order.add(i); else poisson.add(i);
            }
            // Stable descending sort, as Python sorted(..., reverse=True).
            Collections.sort(order, new Comparator<Integer>() {
                @Override
                public int compare(Integer a, Integer b) {
                    return Double.compare(fs.get(b)[0][0][1], fs.get(a)[0][0][1]);
                }
            });
            double[][][] combined;
            if (!order.isEmpty()) {
                List<MatrixCell> in = new ArrayList<MatrixCell>();
                for (int i : order) in.add(toCell(fs.get(i)));
                combined = fromCell(M3pp2m_interleave.m3pp2m_interleave(in));
            } else {
                combined = new double[][][]{{{0}}, {{0}}};
            }
            Map<Integer, List<double[][]>> slices = new HashMap<Integer, List<double[][]>>();
            int offset = 2;
            for (int i : order) {
                int count = fs.get(i).length - 2;
                List<double[][]> sl = new ArrayList<double[][]>();
                for (int c = 0; c < count; c++) sl.add(combined[offset + c]);
                slices.put(i, sl);
                offset += count;
            }
            int n = combined[0].length;
            double addedRate = 0;
            for (int i : poisson) {
                List<double[][]> sl = new ArrayList<double[][]>();
                double[][][] src = fs.get(i);
                for (int c = 2; c < src.length; c++) sl.add(scale(eye(n), src[c][0][0]));
                for (int c = 2; c < src.length; c++) addedRate += src[c][0][0];
                slices.put(i, sl);
            }
            List<double[][]> out = new ArrayList<double[][]>();
            out.add(sub(combined[0], scale(eye(n), addedRate)));
            out.add(add(combined[1], scale(eye(n), addedRate)));
            for (int i = 0; i < fs.size(); i++) out.addAll(slices.get(i));
            fitted = out.toArray(new double[0][][]);
        } else {
            throw new IllegalArgumentException("Unknown LAL traffic fitting method");
        }
        fitted = scaleAll(fitted, factor);
        double fittedScale = Math.max(Double.MIN_NORMAL, maxAbsAll(fitted));
        boolean bad = fitted.length != marks.size() + 2;
        for (int k = 0; !bad && k < fitted.length; k++) bad = !allFinite(fitted[k]);
        if (bad || !mmapIsFeasible(fitted, 1e-10 * fittedScale)) {
            throw refuse("Model", "The fitted marked process is infeasible or lost mark matrices.");
        }
        int fn = fitted[0].length;
        boolean negative = false;
        for (int i = 0; i < fn; i++) {
            for (int j = 0; j < fn; j++) {
                if (i != j && fitted[0][i][j] < 0) negative = true;
            }
            if (fitted[0][i][i] > 0) negative = true;
        }
        for (int k = 1; k < fitted.length; k++) if (min(fitted[k]) < 0) negative = true;
        if (negative) throw refuse("Model", "The fitted marked process contains negative transition rates.");
        for (int i = 0; i < fn; i++) {
            double rowError = 0, rowScale = 0;
            for (int j = 0; j < fn; j++) {
                rowError += fitted[0][i][j] + fitted[1][i][j];
                rowScale += Math.abs(fitted[0][i][j]) + Math.abs(fitted[1][i][j]);
            }
            if (Math.abs(rowError) > 1e-10 * Math.max(rowScale, Double.MIN_NORMAL)) {
                throw refuse("Model", "The fitted marked process has invalid generator row sums.");
            }
        }
        for (int i = 0; i < fn; i++) {
            for (int j = 0; j < fn; j++) {
                double markSum = 0;
                for (int k = 2; k < fitted.length; k++) markSum += fitted[k][i][j];
                double ms = Math.max(Math.max(Math.abs(fitted[1][i][j]), Math.abs(markSum)), Double.MIN_NORMAL);
                if (Math.abs(fitted[1][i][j] - markSum) > 1e-10 * ms) {
                    throw refuse("Model", "The fitted aggregate event matrix does not match its marks.");
                }
            }
        }
        if (!irreducible(add(fitted[0], fitted[1]))) {
            throw refuse("Model", "The fitted offered phase process is reducible.");
        }
        List<Double> br = new ArrayList<Double>();
        List<double[][]> covs = new ArrayList<double[][]>();
        for (double[][][] stream : streams) {
            double[][] stats = countStatistics(stream, fitTime);
            for (double x : stats[0]) br.add(x);
            covs.add(covarianceOf(stats));
        }
        double[] beforeRate = new double[br.size()];
        for (int i = 0; i < beforeRate.length; i++) beforeRate[i] = br.get(i);
        double[][] beforeCov = blockDiag(covs);
        double[][] afterStats = countStatistics(fitted, fitTime);
        double[] afterRate = afterStats[0];
        double[][] afterCov = covarianceOf(afterStats);
        if (!allFinite(beforeRate) || !allFinite(afterRate) || !allFinite(beforeCov) || !allFinite(afterCov)) {
            throw refuse("Model", "Traffic fit counting statistics are not finite.");
        }
        // Every check is RELATIVE to the magnitude of its reference quantity;
        // the floor only keeps an all-zero reference from dividing by zero.
        double tiny = Double.MIN_NORMAL;
        for (double[][] cov : new double[][][]{beforeCov, afterCov}) {
            double scl = Math.max(tiny, maxAbs(cov));
            double[][] ct = transpose(cov);
            double[][] sym = scale(add(cov, ct), 0.5);
            if (!allclose(cov, ct, 0, 1e-8 * scl) || minEigSym(sym) < -1e-8 * scl) {
                throw refuse("Model", "Traffic fit count covariance is numerically invalid.");
            }
        }
        // Check every mark, rather than allowing a large class to mask the loss
        // of a low-rate one. Cross-covariances are scaled by the geometric mean
        // of the two reference variances, which stays meaningful when the
        // original cross-covariance is zero.
        double rateFloor = Math.max(tiny, maxAbs(beforeRate) * 1e-12);
        double rateError = 0;
        for (int i = 0; i < beforeRate.length; i++) {
            double s = Math.abs(beforeRate[i]) > 0 ? Math.abs(beforeRate[i]) : rateFloor;
            rateError = Math.max(rateError, Math.abs(afterRate[i] - beforeRate[i]) / s);
        }
        double covFloor = Math.max(tiny, maxAbs(beforeCov) * 1e-12);
        int nc = beforeCov.length;
        double[] sd = new double[nc];
        for (int i = 0; i < nc; i++) sd[i] = Math.sqrt(Math.max(beforeCov[i][i], 0));
        double covarianceError = 0;
        for (int i = 0; i < nc; i++) {
            for (int j = 0; j < nc; j++) {
                double s = sd[i] * sd[j];
                if (!(s > 0)) s = covFloor;
                covarianceError = Math.max(covarianceError, Math.abs(afterCov[i][j] - beforeCov[i][j]) / s);
            }
        }
        if (Math.max(rateError, covarianceError) > fitTolerance) {
            throw refuse("Model", "Traffic fit error exceeds lal_fit_tolerance: rate=" + g(rateError)
                    + ", count covariance=" + g(covarianceError) + ".");
        }
        Fit f = new Fit();
        f.fitted = fitted;
        f.beforeRate = beforeRate;
        f.afterRate = afterRate;
        f.beforeCov = beforeCov;
        f.afterCov = afterCov;
        f.rateError = rateError;
        f.covarianceError = covarianceError;
        return f;
    }

    /** Method names accepted by Python {@code mmap_compress} besides "exponential". */
    private static final Set<String> COMPRESS_METHODS = Collections.unmodifiableSet(new LinkedHashSet<String>(
            java.util.Arrays.asList("default", "mixture", "mixture.order1", "mixture.order2", "mamap2",
                    "mamap2.fb", "m3pp.approx_cov", "m3pp.approx_ag", "m3pp.exact_delta", "m3pp.approx_delta")));

    /** Python {@code mmap_compress(D0, [D1, D11, ...], method)}, normalised. */
    static double[][][] compress(double[][][] original, String compressMethod) {
        if ("exponential".equals(compressMethod)) {
            int k = original.length - 2;
            double lambda = Map_lambda.map_lambda(new Matrix(original[0]), new Matrix(original[1]));
            double[] p;
            if (k == 0) {
                p = new double[]{1.0};
            } else {
                p = rowVector(Mmap_pc.mmap_pc(toCell(original)));
            }
            double[][][] out = new double[2 + k][][];
            out[0] = new double[][]{{-lambda}};
            out[1] = new double[][]{{lambda}};
            for (int c = 0; c < k; c++) out[2 + c] = new double[][]{{p[c] * lambda}};
            return mmapNormalize(out);
        }
        // Python mmap_compress matches the method name exactly (case-sensitive) and raises
        // ValueError("Unknown compression method: ...") otherwise. Mmap_compress lower-cases the
        // name and returns an unknown one uncompressed, which would silently skip the fit, so
        // the name is validated here before dispatch.
        if (compressMethod == null || !COMPRESS_METHODS.contains(compressMethod)) {
            throw new IllegalArgumentException("Unknown compression method: " + compressMethod);
        }
        Matrix[] res = Mmap_compress.mmap_compress(toMatrices(original), compressMethod);
        return mmapNormalize(fromArray(res));
    }

    /**
     * Explicitly fit independent offered streams, then solve the reduced QBD.
     * Original source phase probabilities and internal transition rates have no
     * generally valid inverse mapping and are reported as NaN ("not computed").
     */
    @SuppressWarnings("unchecked")
    public static LalMamResult solveReduced(Composition model, String levelName, String method, String compressMethod,
                                            double fitTime, double fitTolerance, long maxPhases, long maxStates,
                                            int maxIter, double tol) {
        if (Double.isNaN(fitTime) || Double.isInfinite(fitTime) || fitTime <= 0) {
            throw new IllegalArgumentException("lal_fit_time must be finite and positive");
        }
        if (Double.isNaN(fitTolerance) || Double.isInfinite(fitTolerance) || fitTolerance < 0) {
            throw new IllegalArgumentException("lal_fit_tolerance must be finite and nonnegative");
        }
        LalModel snapshot = model.getModel();
        Map<String, AgentRecord> agents = snapshot.getAgents();
        double phaseOrder = 1;
        long labelCount = 0;
        double localBytes = 0;
        for (Map.Entry<String, AgentRecord> e : agents.entrySet()) {
            if (e.getKey().equals(levelName)) continue;
            AgentRecord a = e.getValue();
            phaseOrder *= a.getStates().size();
            Set<String> act = new LinkedHashSet<String>();
            for (Transition t : a.getTransitions()) if (t.isActive()) act.add(t.getAction());
            labelCount += act.size();
            localBytes += (double) a.getStates().size() * a.getStates().size() * (2 + act.size()) * 8;
        }
        boolean materialize = phaseOrder * phaseOrder * (labelCount + 2) * 8 <= 32.0 * MIB;
        if ("compress".equals(method) && !materialize) {
            throw refuse("Model", "The original offered MMAP exceeds the 32 MiB compression diagnostics limit; use interposition.");
        }
        if (localBytes > 32.0 * MIB || labelCount > 64) {
            throw refuse("Model", "The individual offered streams or their mark statistics exceed the fit-diagnostics limit.");
        }
        Map<String, Object> traffic = offeredTraffic(snapshot, levelName, materialize);
        if (traffic == null) {
            throw refuse("Model", "Traffic fitting requires independent marked sources synchronized only with the chosen level agent.");
        }
        double[][][] original = materialize ? (double[][][]) traffic.get("matrices") : null;
        Fit fit = fitTraffic(traffic, original, method, compressMethod, fitTime, fitTolerance);
        double[][][] fitted = fit.fitted;
        Agent levelBuilder = null;
        for (Agent a : model.getAgents()) if (a.getName().equals(levelName)) { levelBuilder = a; break; }
        String syntheticName = "_MAMTraffic";
        if (agents.containsKey(syntheticName)) {
            throw refuse("Model", "Agent name _MAMTraffic is reserved for reduced traffic analysis.");
        }
        List<String> markLabels = (List<String>) traffic.get("marks");
        List<String> targets = (List<String>) traffic.get("targets");
        LinkedHashMap<String, double[][]> markMap = new LinkedHashMap<String, double[][]>();
        for (int i = 0; i < markLabels.size(); i++) markMap.put("mark_" + i, fitted[i + 2]);
        Agent synthetic = jline.lang.lal.LalRecords.mmap(syntheticName, fitted[0], markMap, 0, null);
        Composition reduced = new Composition(synthetic, levelBuilder);
        for (int i = 0; i < targets.size(); i++) {
            reduced.synchronize(synthetic.action("mark_" + i), levelBuilder.action(targets.get(i)));
        }
        LalMamResult result;
        boolean unbounded = levelBuilder.record().isUnboundedQueue();
        if (unbounded) {
            result = LalInfiniteQbd.solveComposition(reduced, maxPhases, maxStates, levelName, maxIter, tol);
        } else {
            result = LalQbd.solveComposition(reduced, maxPhases, maxStates, levelName);
        }
        Map<String, String> labelMap = new HashMap<String, String>();
        for (int i = 0; i < markLabels.size(); i++) labelMap.put(syntheticName + ".mark_" + i, markLabels.get(i));
        Map<String, Double> values = new HashMap<String, Double>();
        for (int r = 0; r < result.actionTable.getNumRows(); r++) {
            String label = result.actionTable.getString(r, "Action");
            if (label.equals(syntheticName + "._phase")) continue;
            String mapped = labelMap.containsKey(label) ? labelMap.get(label) : label;
            values.put(mapped, result.actionTable.getDouble(r, "Throughput"));
        }
        List<String> labels;
        if (agents.get(levelName).isUnboundedQueue()) {
            labels = LalCore.eventKernel(LalInfiniteQbd.boundedTemplate(snapshot, levelName)).getLabels();
        } else {
            labels = LalCore.eventKernel(snapshot).getLabels();
        }
        LalTable actionTable = new LalTable("Action", "Throughput");
        for (String l : labels) actionTable.addRow(l, values.containsKey(l) ? values.get(l) : Double.NaN);
        LalTable stateTable = new LalTable("Agent", "State", "Probability");
        for (Map.Entry<String, AgentRecord> e : agents.entrySet()) {
            if (e.getKey().equals(levelName)) {
                for (int r = 0; r < result.stateTable.getNumRows(); r++) {
                    if (levelName.equals(result.stateTable.getString(r, "Agent"))) {
                        stateTable.addRow(result.stateTable.getRow(r));
                    }
                }
            } else {
                for (String s : e.getValue().getStates()) stateTable.addRow(e.getKey(), s, Double.NaN);
            }
        }
        result.actionTable = actionTable;
        result.stateTable = stateTable;
        result.exact = false;
        result.truncated = Boolean.TRUE.equals(model.getSourceTruncated());
        Map<String, Object> tr = new LinkedHashMap<String, Object>();
        tr.put("kind", "offered");
        tr.put("method", method);
        tr.put("compression", "compress".equals(method) ? compressMethod : null);
        tr.put("feasible", Boolean.TRUE);
        tr.put("exact", Boolean.FALSE);
        tr.put("marks", markLabels);
        tr.put("original_matrices", original);
        tr.put("original_streams", traffic.get("streams"));
        tr.put("fitted_matrices", fitted);
        tr.put("fit_time", fitTime);
        tr.put("fit_tolerance", fitTolerance);
        tr.put("original_rates", fit.beforeRate);
        tr.put("fitted_rates", fit.afterRate);
        tr.put("original_count_covariance", fit.beforeCov);
        tr.put("fitted_count_covariance", fit.afterCov);
        tr.put("rate_error", fit.rateError);
        tr.put("count_covariance_error", fit.covarianceError);
        tr.put("unavailable", "Original source phase probabilities and internal action throughputs.");
        result.traffic = tr;
        for (LalTable t : new LalTable[]{stateTable, actionTable}) {
            t.setAttr("method", result.method);
            t.setAttr("exact", Boolean.FALSE);
            t.setAttr("truncated", result.truncated);
            t.setAttr("traffic_method", method);
            t.setAttr("fit_time", fitTime);
            t.setAttr("fit_tolerance", fitTolerance);
        }
        return result;
    }
}
