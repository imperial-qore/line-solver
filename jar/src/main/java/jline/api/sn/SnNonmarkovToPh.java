/**
 * @file Non-Markovian to Phase-Type Distribution Converter.
 *
 * @since LINE 3.0
 */
package jline.api.sn;

import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Map;
import java.util.Set;
import java.util.function.DoubleUnaryOperator;

import jline.api.mam.Aph_bernstein;
import jline.api.mam.Map_erlang;
import jline.api.mam.Map_pie;
import jline.api.mam.Map_scale;
import jline.io.ErrorId;
import jline.io.InputOutput;
import jline.lang.Event;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.Sync;
import jline.lang.constant.EventType;
import jline.lang.constant.NodeType;
import jline.lang.constant.ProcessType;
import jline.lang.Mode;
import jline.lang.nodeparam.TransitionNodeParam;
import jline.lang.nodes.ServiceStation;
import jline.lang.nodes.Source;
import jline.lang.nodes.Station;
import jline.lang.nodes.StatefulNode;
import jline.lang.nodes.Transition;
import jline.lang.processes.Distribution;
import jline.lang.processes.Gamma;
import jline.lang.processes.Lognormal;
import jline.lang.processes.LogLogistic;
import jline.lang.processes.MassAtOrigin;
import jline.api.mam.HyperexpFitLongtail;
import jline.lang.processes.ContinuousDistribution;
import jline.lang.processes.Pareto;
import jline.lang.processes.Uniform;
import jline.lang.processes.Weibull;
import jline.solvers.SolverOptions;
import jline.util.Pair;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

public final class SnNonmarkovToPh {
    private SnNonmarkovToPh() {}

    private static final Set<ProcessType> SKIP_BERNSTEIN_CONVERSION = new HashSet<ProcessType>(Arrays.asList(
            ProcessType.EXP,
            ProcessType.ERLANG,
            ProcessType.HYPEREXP,
            ProcessType.PH,
            ProcessType.APH,
            ProcessType.MAP,
            ProcessType.DMAP,
            ProcessType.MMAP,
            ProcessType.BMAP,
            ProcessType.ME,
            ProcessType.RAP,
            ProcessType.COXIAN,
            ProcessType.COX2,
            ProcessType.MMPP2,
            ProcessType.IMMEDIATE,
            // see _kb/03-api-layer.md for rationale
            ProcessType.NHPP, ProcessType.MAPT, ProcessType.PHT, ProcessType.NNPP,
            // The marked families are already exact matrix representations, so
            // the Bernstein conversion has nothing to add and would drop the marks.
            ProcessType.MPH, ProcessType.MMAPT, ProcessType.MPHT,
            ProcessType.DISABLED));

    public static NetworkStruct snNonmarkovToPh(NetworkStruct snInput, SolverOptions options) {
        // Default follows MATLAB sn_nonmarkov_toph: every converted process is tagged
        // PH (or ME when the surrogate is not a phase-type) and no local-variable
        // column is added. The MAM steady-state analyzer asks for keepDetTag=true
        // explicitly so it can still dispatch to the exact MAP/D/c / D/M/c solvers.
        return snNonmarkovToPh(snInput, options, false);
    }

    /**
     * @param keepDetTag when true (MAM only), a converted DET keeps procid=DET (MAM
     *   needs this for exact deterministic dispatch) and other surrogates are tagged
     *   MAP with a phase-tracking local variable; when false (the default, matching
     *   MATLAB), the converted process is tagged PH like every other converted
     *   distribution, so the state-space generator treats its renewal-PH
     *   representation as a proper multi-phase process.
     */
    public static NetworkStruct snNonmarkovToPh(NetworkStruct snInput, SolverOptions options, boolean keepDetTag) {
        return snNonmarkovToPh(snInput, options, keepDetTag, null);
    }

    /**
     * @param preserveDetOverride the resolved value of {@code options.config.preserveDet},
     *   or null to read the option itself (treating an unset option as false, which is
     *   what every caller but the MAM steady-state analyzer wants). The MAM analyzer
     *   passes the value explicitly rather than assigning it into {@code options.config}
     *   because {@code options} is a shared reference here where MATLAB's struct is a
     *   value, so a mutation would leak into later solves on the same solver.
     */
    public static NetworkStruct snNonmarkovToPh(NetworkStruct snInput, SolverOptions options, boolean keepDetTag,
                                                Boolean preserveDetOverride) {
        String nonmkvMethod = (options.config != null && options.config.nonmkv != null) ? options.config.nonmkv : "bernstein";

        if (nonmkvMethod.equalsIgnoreCase("none")) {
            return snInput;
        }

        int nPhases = (options.config != null) ? options.config.nonmkvorder : 20;
        String phfit = (options.config != null && options.config.phfit != null)
                ? options.config.phfit.toLowerCase() : "cme";
        boolean preserveDet = (preserveDetOverride != null)
                ? preserveDetOverride.booleanValue()
                : ((options.config != null) && Boolean.TRUE.equals(options.config.preserveDet));

        for (int ist = 0; ist < snInput.nstations; ist++) {
            Station station = snInput.stations.get(ist);
            for (int r = 0; r < snInput.nclasses; r++) {
                JobClass jobClass = snInput.jobclasses.get(r);

                Map<JobClass, ProcessType> stProcid = snInput.procid.get(station);
                if (stProcid == null) continue;
                ProcessType procType = stProcid.get(jobClass);
                if (procType == null) continue;

                if (SKIP_BERNSTEIN_CONVERSION.contains(procType)) continue;
                if (preserveDet && procType == ProcessType.DET) continue;

                // MATLAB: targetMean = 1 / sn.rates(ist, r), no guard on the rate
                final double targetMean = 1.0 / snInput.rates.get(ist, r);

                String distName = ProcessType.toText(procType);
                InputOutput.line_warning(
                        "snNonmarkovToPh",
                        "Distribution " + distName + " at station " + ist + " class " + r
                                + " is non-Markovian and will be converted to PH (" + nPhases + " phases).");

                Map<JobClass, MatrixCell> stProc = snInput.proc.get(station);
                if (stProc == null) continue;
                MatrixCell origProc = stProc.get(jobClass);
                if (origProc == null) continue;

                MatrixCell map;
                // The DECLARED law's own density, when the station still holds it.
                //
                // The five branches below read raw parameters out of origProc, which
                // is what MATLAB's sn.proc carries for these families. THIS PORT'S
                // sn.proc DOES NOT: refreshProcessRepresentations replaces them by an
                // Erlang MAP approximation, so a Gamma of mean 1 arrived here as
                // {-1, 1} and `new Gamma(-1, 1)` threw NotStrictlyPositiveException,
                // which made SolverMAM refuse every M/Gamma/1 model outright. Reading
                // the density off the distribution needs no parameter layout at all.
                Distribution declared = declaredLaw(snInput, ist, jobClass);
                DoubleUnaryOperator declaredPdf = declaredPdf(declared);
                if (procType == ProcessType.MASSATORIGIN) {
                    // The atom at zero has no density, so neither the Bernstein fit nor
                    // the Erlang carrier refreshProcessRepresentations left behind (which
                    // cannot exceed SCV 1) describes it. A two-moment APH matches the
                    // mean and SCV, which is all the M/G/1 mean depends on.
                    double scv = snInput.scv != null ? snInput.scv.get(ist, r) : 1.0;
                    if (declared instanceof MassAtOrigin) {
                        scv = ((MassAtOrigin) declared).getSCV();
                    }
                    map = jline.lang.processes.APH.fitMeanAndSCV(targetMean, scv).getProcess();
                } else if (procType == ProcessType.LOGLOGISTIC && !"hyperexp".equals(phfit)
                        && (map = logLogisticSurrogate(declared, targetMean)) != null) {
                    // assigned in the condition: a two-moment APH, or the long-tail fit
                } else if (declaredPdf != null && RAW_PARAM_FAMILIES.contains(procType)) {
                    map = fitShapeOrMoments(declaredPdf, declaredCcdf(declared), targetMean,
                            snInput.scv != null ? snInput.scv.get(ist, r) : 1.0, nPhases, phfit);
                } else if (procType == ProcessType.GAMMA) {
                    final double shape = origProc.get(0).toDouble();
                    final double scale = origProc.get(1).toDouble();
                    DoubleUnaryOperator pdfFunc = new DoubleUnaryOperator() {
                        @Override
                        public double applyAsDouble(double x) {
                            if (x <= 0) return 0.0;
                            return new Gamma(shape, scale).evalPDF(x);
                        }
                    };
                    map = fitShapeOrMoments(pdfFunc, targetMean,
                            snInput.scv != null ? snInput.scv.get(ist, r) : 1.0, nPhases, phfit);
                } else if (procType == ProcessType.WEIBULL) {
                    final double shapeParam = origProc.get(0).toDouble();
                    final double scaleParam = origProc.get(1).toDouble();
                    DoubleUnaryOperator pdfFunc = new DoubleUnaryOperator() {
                        @Override
                        public double applyAsDouble(double x) {
                            if (x <= 0) return 0.0;
                            return new Weibull(shapeParam, scaleParam).evalPDF(x);
                        }
                    };
                    map = fitShapeOrMoments(pdfFunc, targetMean,
                            snInput.scv != null ? snInput.scv.get(ist, r) : 1.0, nPhases, phfit);
                } else if (procType == ProcessType.LOGLOGISTIC) {
                    final LogLogistic law = new LogLogistic(origProc.get(0).toDouble(), origProc.get(1).toDouble());
                    DoubleUnaryOperator pdfFunc = new DoubleUnaryOperator() {
                        @Override
                        public double applyAsDouble(double x) {
                            return x <= 0 ? 0.0 : law.evalPDF(x);
                        }
                    };
                    map = fitShapeOrMoments(pdfFunc, declaredCcdf(law), targetMean,
                            snInput.scv != null ? snInput.scv.get(ist, r) : 1.0, nPhases, phfit);
                } else if (procType == ProcessType.LOGNORMAL) {
                    final double mu = origProc.get(0).toDouble();
                    final double sigma = origProc.get(1).toDouble();
                    DoubleUnaryOperator pdfFunc = new DoubleUnaryOperator() {
                        @Override
                        public double applyAsDouble(double x) {
                            if (x <= 0) return 0.0;
                            return new Lognormal(mu, sigma).evalPDF(x);
                        }
                    };
                    map = fitShapeOrMoments(pdfFunc, targetMean,
                            snInput.scv != null ? snInput.scv.get(ist, r) : 1.0, nPhases, phfit);
                } else if (procType == ProcessType.PARETO) {
                    final double shapeParam = origProc.get(0).toDouble();
                    final double scaleParam = origProc.get(1).toDouble();
                    DoubleUnaryOperator pdfFunc = new DoubleUnaryOperator() {
                        @Override
                        public double applyAsDouble(double x) {
                            if (x < scaleParam) return 0.0;
                            return shapeParam * Math.pow(scaleParam, shapeParam) / Math.pow(x, shapeParam + 1);
                        }
                    };
                    map = fitShapeOrMoments(pdfFunc, targetMean,
                            snInput.scv != null ? snInput.scv.get(ist, r) : 1.0, nPhases, phfit);
                } else if (procType == ProcessType.UNIFORM) {
                    final double minVal = origProc.get(0).toDouble();
                    final double maxVal = origProc.get(1).toDouble();
                    DoubleUnaryOperator pdfFunc = new DoubleUnaryOperator() {
                        @Override
                        public double applyAsDouble(double x) {
                            if (x >= minVal && x <= maxVal) return 1.0 / (maxVal - minVal);
                            return 0.0;
                        }
                    };
                    map = fitShapeOrMoments(pdfFunc, targetMean,
                            snInput.scv != null ? snInput.scv.get(ist, r) : 1.0, nPhases, phfit);
                } else if (procType == ProcessType.DET) {
                    // Deterministic: ERLANG ONLY, never the CME fitter, whatever phfit
                    // asks for (mirrors sn_nonmarkov_toph.m). A concentrated ME matches
                    // the first two moments better but is not a Markovian generator, so
                    // a CTMC built from it does not describe the model.
                    map = Map_erlang.map_erlang(targetMean, nPhases);
                } else {
                    double targetScv = snInput.scv != null ? snInput.scv.get(ist, r) : 1.0;
                    map = fitConcentratedSurrogate(targetMean, targetScv, nPhases, phfit);
                }

                int actualPhases = map.get(0).getNumRows();
                updateSnForMAP(snInput, station, jobClass, ist, r, map, actualPhases, procType, keepDetTag);
            }
        }

        convertTransitionFiringDistributions(snInput, nPhases, preserveDet);

        return snInput;
    }


    /**
     * The LogLogistic surrogate that does not go through the Bernstein fit, or null
     * to fall through to it (mirrors the LOGLOGISTIC case of sn_nonmarkov_toph.m).
     *
     * <p>With a finite mean and a finite SCV of at least 1 the two-moment APH is
     * exact on both moments, hence on the Pollaczek-Khinchine mean, which the
     * Bernstein fit is not. With an infinite SCV (beta &lt;= 2) no two-moment fit
     * exists, and the hyperexponential fitted to the ccdf across decades
     * (Feldmann and Whitt) is the only family that follows the power-law tail.
     * An SCV below 1 (beta large) is left to the Bernstein / CME path.
     */
    private static MatrixCell logLogisticSurrogate(Distribution declared, double targetMean) {
        if (!(declared instanceof LogLogistic)) {
            return null;
        }
        LogLogistic law = (LogLogistic) declared;
        double mean = law.getMean();
        double scv = law.getSCV();
        if (!(mean > 0) || !Double.isFinite(mean) || !(targetMean > 0) || !Double.isFinite(targetMean)) {
            return null;
        }
        if (Double.isFinite(scv) && scv >= 1.0) {
            return jline.lang.processes.APH.fitMeanAndSCV(targetMean, scv).getProcess();
        }
        if (Double.isInfinite(scv)) {
            return fitLongTailSurrogate(declaredCcdf(law), targetMean);
        }
        return null;
    }

    /** The families whose branches below read raw parameters out of sn.proc. */
    private static final Set<ProcessType> RAW_PARAM_FAMILIES = new HashSet<ProcessType>(
            Arrays.asList(ProcessType.GAMMA, ProcessType.WEIBULL, ProcessType.LOGNORMAL,
                    ProcessType.PARETO, ProcessType.UNIFORM, ProcessType.LOGLOGISTIC));

    /**
     * The density of a declared law, or null when it has none to offer here.
     *
     * `evalPDF` is declared per family rather than on `Distribution`, so the
     * dispatch is written out. The five are exactly `RAW_PARAM_FAMILIES`.
     */
    private static DoubleUnaryOperator declaredPdf(Distribution d) {
        if (d instanceof Gamma) {
            final Gamma law = (Gamma) d;
            return new DoubleUnaryOperator() {
                @Override
                public double applyAsDouble(double x) {
                    return x <= 0 ? 0.0 : law.evalPDF(x);
                }
            };
        }
        if (d instanceof Weibull) {
            final Weibull law = (Weibull) d;
            return new DoubleUnaryOperator() {
                @Override
                public double applyAsDouble(double x) {
                    return x <= 0 ? 0.0 : law.evalPDF(x);
                }
            };
        }
        if (d instanceof LogLogistic) {
            final LogLogistic law = (LogLogistic) d;
            return new DoubleUnaryOperator() {
                @Override
                public double applyAsDouble(double x) {
                    return x <= 0 ? 0.0 : law.evalPDF(x);
                }
            };
        }
        if (d instanceof Lognormal) {
            final Lognormal law = (Lognormal) d;
            return new DoubleUnaryOperator() {
                @Override
                public double applyAsDouble(double x) {
                    return x <= 0 ? 0.0 : law.evalPDF(x);
                }
            };
        }
        if (d instanceof Pareto) {
            final Pareto law = (Pareto) d;
            return new DoubleUnaryOperator() {
                @Override
                public double applyAsDouble(double x) {
                    return x <= 0 ? 0.0 : law.evalPDF(x);
                }
            };
        }
        if (d instanceof Uniform) {
            final Uniform law = (Uniform) d;
            return new DoubleUnaryOperator() {
                @Override
                public double applyAsDouble(double x) {
                    return x <= 0 ? 0.0 : law.evalPDF(x);
                }
            };
        }
        return null;
    }

    /**
     * The law a station declares for a class, service or arrival, or null.
     *
     * Null whenever the struct was not built from a live Network (a struct read
     * back from JSON, say), which is why every caller keeps its parameter path.
     */
    private static Distribution declaredLaw(NetworkStruct sn, int ist, JobClass jobClass) {
        // explicit guard instead of the former catch (Exception) around an NPE on a JSON-built struct
        if (sn.stations == null || ist < 0 || ist >= sn.stations.size()) {
            return null;
        }
        Station station = sn.stations.get(ist);
        if (station instanceof Source) {
            return ((Source) station).getArrivalDistribution(jobClass);
        }
        if (station instanceof ServiceStation) {
            return ((ServiceStation) station).getServiceProcess(jobClass);
        }
        return null;
    }

    /**
     * Builds the Markovian surrogate of a concrete distribution.
     *
     * With {@code phfit="cme"} the surrogate is a concentrated matrix exponential
     * convolved with an exponential (see {@link jline.lang.processes.MEFit}): under a
     * budget of {@code nPhases} it reaches an SCV of O(1/nPhases^2), where an Erlang of
     * the same order stops at 1/nPhases. With {@code phfit="ph"} the Erlang is kept,
     * which is what SSA, Fluid and JMT need since they cannot consume a matrix
     * exponential.
     */
    private static MatrixCell fitConcentratedSurrogate(double targetMean, double targetScv,
                                                       int nPhases, String phfit) {
        if ("cme".equals(phfit)) {
            // A Det has SCV 0, which no ME attains; the budget-limited branch of the
            // fitter then returns the most concentrated member that fits.
            double scv = Math.max(targetScv, 1e-12);
            if (scv < 1.0) {
                jline.lang.processes.ME fitted = jline.lang.processes.MEFit.fitMeanAndSCV(
                        targetMean, Math.min(scv, 1.0 - 1e-12), nPhases);
                return fitted.getProcess();
            }
        }
        return Map_erlang.map_erlang(targetMean, nPhases);
    }

    /**
     * Chooses between the shape-preserving Bernstein fit and the two-moment ME fit.
     *
     * A concentrated ME matching the first two moments EXACTLY reproduces the
     * Pollaczek-Khinchine mean, which the Bernstein fit does not: on M/Gamma/1 at rho 0.5
     * the shape fit lands 2.7e-2 away from the exact mean queue length while the
     * two-moment ME lands on it. The Bernstein path is kept for phfit="ph", where it
     * carries shape information a two-moment fit cannot.
     */
    private static MatrixCell fitShapeOrMoments(DoubleUnaryOperator pdfFunc, double targetMean,
                                                double targetScv, int nPhases, String phfit) {
        return fitShapeOrMoments(pdfFunc, null, targetMean, targetScv, nPhases, phfit);
    }

    /**
     * The same, with the declared law's complementary cdf when one is available.
     *
     * <p>{@code phfit="hyperexp"} fits a mixture of exponentials to that ccdf
     * ITSELF at points spread over decades of time scale
     * (Hyperexp_fit_longtail, Feldmann and Whitt 1998), which is the only one of
     * the three families that says anything about a LONG TAIL: a Pareto with
     * tail index below 2 has no finite variance, so a two-moment fit does not
     * exist at all, and even where the moments are finite they say nothing about
     * the several orders of magnitude over which such a law acts.
     *
     * @param pdfFunc    the declared density
     * @param ccdfFunc   the declared complementary cdf, or null
     * @param targetMean the mean to rescale to
     * @param targetScv  the SCV recorded in the struct
     * @param nPhases    the phase budget
     * @param phfit      the surrogate family
     * @return the fitted MAP pair
     */
    private static MatrixCell fitShapeOrMoments(DoubleUnaryOperator pdfFunc,
                                                DoubleUnaryOperator ccdfFunc, double targetMean,
                                                double targetScv, int nPhases, String phfit) {
        if ("hyperexp".equals(phfit) && ccdfFunc != null) {
            MatrixCell lt = fitLongTailSurrogate(ccdfFunc, targetMean);
            if (lt != null) {
                return lt;
            }
        }
        if ("cme".equals(phfit) && targetScv >= 0.0 && targetScv < 1.0) {
            return fitConcentratedSurrogate(targetMean, targetScv, nPhases, phfit);
        }
        Pair<Matrix, Matrix> dd = Aph_bernstein.aph_bernstein(pdfFunc, nPhases);
        return Map_scale.map_scale(pairToMatrixCell(dd.getLeft(), dd.getRight()), targetMean);
    }

    /**
     * A hyperexponential fitted to the ccdf across decades (Feldmann and Whitt
     * 1998), returned as its MAP pair and rescaled to the mean the struct
     * carries.
     *
     * <p>Null when the recursion declines the law: the components have to
     * dominate one another at their own time scales, which a light-tailed law
     * does not provide, and answering with a fit that does not hold is worse
     * than falling through to the two-moment surrogate.
     *
     * @param ccdfFunc   F^c(t) of the declared law
     * @param targetMean the mean to rescale to
     * @return the MAP pair, or null
     */
    private static MatrixCell fitLongTailSurrogate(DoubleUnaryOperator ccdfFunc, double targetMean) {
        Map<String, Object> fit;
        try {
            fit = HyperexpFitLongtail.hyperexp_fit_longtail(ccdfFunc);
        } catch (RuntimeException e) {
            return null;
        }
        double[] p = (double[]) fit.get("p");
        double[] lambda = (double[]) fit.get("lambda");
        if (p == null || lambda == null || p.length == 0) {
            return null;
        }
        int n = p.length;
        Matrix D0 = new Matrix(n, n);
        Matrix D1 = new Matrix(n, n);
        for (int i = 0; i < n; i++) {
            if (!Double.isFinite(lambda[i]) || lambda[i] <= 0) {
                return null;
            }
            D0.set(i, i, -lambda[i]);
            for (int j = 0; j < n; j++) {
                D1.set(i, j, lambda[i] * p[j]);
            }
        }
        return Map_scale.map_scale(pairToMatrixCell(D0, D1), targetMean);
    }

    /**
     * The declared law's complementary cdf, for the families whose tail the
     * long-tail fit is stated for. Null for every other law, which is what makes
     * {@code phfit="hyperexp"} fall through to the two-moment surrogate there.
     *
     * @param d the declared law
     * @return F^c(t), or null
     */
    private static DoubleUnaryOperator declaredCcdf(final Distribution d) {
        if (d instanceof Gamma || d instanceof Weibull || d instanceof Lognormal
                || d instanceof Pareto || d instanceof LogLogistic) {
            final ContinuousDistribution law = (ContinuousDistribution) d;
            return new DoubleUnaryOperator() {
                @Override
                public double applyAsDouble(double x) {
                    return x <= 0 ? 1.0 : 1.0 - law.evalCDF(x);
                }
            };
        }
        return null;
    }

    /**
     * Walk every Transition node and convert non-Markovian firing distributions
     * (Det / Gamma / Weibull / Pareto / Uniform / Lognormal) to a phase-type
     * approximation. Mirrors the per-station loop above, and the SPN section of
     * sn_nonmarkov_toph.m:152-249. Without this an SPN firing time collapses to
     * the single exponential phase that Station.getServiceRates leaves in place,
     * so a Det or Gamma firing was solved as if it were exponential.
     */
    /**
     * Refuse a law that {@code config.nonmkv = "none"} left without a phase-type
     * representation. The conversion returns early under "none", so a Gamma,
     * Weibull, Det, ... keeps its raw parameters, and a CTMC has no phases to
     * enumerate for it. The refusal names the law by its FeatureSet name
     * ({@code LINE:unsupported:Gamma}, ...), as MATLAB, python and C++ do.
     *
     * @param sn     the struct the CTMC is about to solve
     * @param caller the refusing solver, for the error message
     */
    public static void refuseUnconverted(NetworkStruct sn, String caller) {
        for (int ist = 0; ist < sn.nstations; ist++) {
            Station station = sn.stations.get(ist);
            Map<JobClass, ProcessType> stProcid = sn.procid.get(station);
            if (stProcid == null) continue;
            for (int r = 0; r < sn.nclasses; r++) {
                ProcessType procType = stProcid.get(sn.jobclasses.get(r));
                if (procType == null || SKIP_BERNSTEIN_CONVERSION.contains(procType)
                        || ProcessType.isMarkedSchedule(procType)) continue;
                String nm = ProcessType.toText(procType);
                InputOutput.line_error(ErrorId.unsupported(nm), caller,
                        "config.nonmkv='none' leaves the " + nm + " service of class '" + sn.classnames.get(r)
                                + "' at station '" + station.getName() + "' without a phase-type representation, "
                                + "which a CTMC cannot carry; use nonmkv='bernstein' or declare a phase-type law.");
            }
        }
        if (sn.nodeparam == null || sn.nodeparam.isEmpty()) return;
        for (int ind = 0; ind < sn.nnodes; ind++) {
            if (sn.nodetype.get(ind) != NodeType.Transition) continue;
            Object rawParam = sn.nodeparam.get(sn.nodes.get(ind));
            if (!(rawParam instanceof TransitionNodeParam)) continue;
            TransitionNodeParam transParam = (TransitionNodeParam) rawParam;
            if (transParam.firingprocid == null) continue;
            Transition transition = (Transition) sn.nodes.get(ind);
            for (int m = 0; m < transParam.nmodes; m++) {
                if (transParam.firingphases != null && transParam.firingphases.length() > m) {
                    double phasesM = transParam.firingphases.get(m);
                    if (!Double.isNaN(phasesM) && phasesM > 0) continue;
                }
                ProcessType procType = transParam.firingprocid.get(transition.getModes().get(m));
                if (procType == null || SKIP_BERNSTEIN_CONVERSION.contains(procType)) continue;
                String nm = ProcessType.toText(procType);
                InputOutput.line_error(ErrorId.unsupported(nm), caller,
                        "config.nonmkv='none' leaves the " + nm + " firing law of mode " + (m + 1)
                                + " of transition '" + sn.nodenames.get(ind) + "' without a phase-type "
                                + "representation, which a CTMC cannot carry; use nonmkv='bernstein' or declare a "
                                + "phase-type law.");
            }
        }
    }

    private static void convertTransitionFiringDistributions(NetworkStruct sn, int nPhases, boolean preserveDet) {
        if (sn.nodeparam == null || sn.nodeparam.isEmpty()) return;

        for (int ind = 0; ind < sn.nnodes; ind++) {
            if (sn.nodetype.get(ind) != NodeType.Transition) continue;
            Object rawParam = sn.nodeparam.get(sn.nodes.get(ind));
            if (!(rawParam instanceof TransitionNodeParam)) continue;
            TransitionNodeParam transParam = (TransitionNodeParam) rawParam;
            if (transParam.firingproc == null || transParam.firingprocid == null) continue;

            Transition transition = (Transition) sn.nodes.get(ind);
            for (int m = 0; m < transParam.nmodes; m++) {
                Mode modeObj = transition.getModes().get(m);

                // Markovian modes (Exp/Erlang/HyperExp/PH/APH/...) are populated with a
                // valid (D0,D1) PH and a finite firingphases by refreshPetriNetNodes.
                if (transParam.firingphases != null && transParam.firingphases.length() > m) {
                    double phasesM = transParam.firingphases.get(m);
                    if (!Double.isNaN(phasesM) && phasesM > 0) continue;
                }

                ProcessType procType = transParam.firingprocid.get(modeObj);
                if (procType == null) continue;
                if (SKIP_BERNSTEIN_CONVERSION.contains(procType)) continue;

                MatrixCell origProc = transParam.firingproc.get(modeObj);
                if (origProc == null || origProc.isEmpty()) continue;

                String distName = ProcessType.toText(procType);
                InputOutput.line_warning(
                        "snNonmarkovToPh",
                        "Firing distribution " + distName + " at Transition node " + ind + " mode " + m
                                + " is non-Markovian and will be converted to PH (" + nPhases + " phases).");

                final double targetMean;
                DoubleUnaryOperator pdfFunc;
                if (procType == ProcessType.GAMMA) {
                    final double shape = origProc.get(0).toDouble();
                    final double scale = origProc.get(1).toDouble();
                    targetMean = new Gamma(shape, scale).getMean();
                    pdfFunc = new DoubleUnaryOperator() {
                        @Override
                        public double applyAsDouble(double x) {
                            if (x <= 0) return 0.0;
                            return new Gamma(shape, scale).evalPDF(x);
                        }
                    };
                } else if (procType == ProcessType.WEIBULL) {
                    // Stored order matches Weibull.getProcess: {r (shape), alpha (scale)}
                    final double shapeParam = origProc.get(0).toDouble();
                    final double scaleParam = origProc.get(1).toDouble();
                    targetMean = new Weibull(shapeParam, scaleParam).getMean();
                    pdfFunc = new DoubleUnaryOperator() {
                        @Override
                        public double applyAsDouble(double x) {
                            if (x <= 0) return 0.0;
                            return new Weibull(shapeParam, scaleParam).evalPDF(x);
                        }
                    };
                } else if (procType == ProcessType.LOGLOGISTIC) {
                    // Stored order matches LogLogistic.getProcess: {beta (shape), alpha (scale)}
                    final LogLogistic law = new LogLogistic(origProc.get(0).toDouble(), origProc.get(1).toDouble());
                    targetMean = law.getMean();
                    pdfFunc = new DoubleUnaryOperator() {
                        @Override
                        public double applyAsDouble(double x) {
                            return x <= 0 ? 0.0 : law.evalPDF(x);
                        }
                    };
                } else if (procType == ProcessType.LOGNORMAL) {
                    final double mu = origProc.get(0).toDouble();
                    final double sigma = origProc.get(1).toDouble();
                    targetMean = new Lognormal(mu, sigma).getMean();
                    pdfFunc = new DoubleUnaryOperator() {
                        @Override
                        public double applyAsDouble(double x) {
                            if (x <= 0) return 0.0;
                            return new Lognormal(mu, sigma).evalPDF(x);
                        }
                    };
                } else if (procType == ProcessType.PARETO) {
                    final double shapeParam = origProc.get(0).toDouble();
                    final double scaleParam = origProc.get(1).toDouble();
                    // Undefined for alpha <= 1; MATLAB yields NaN and falls back below.
                    targetMean = (shapeParam > 1.0)
                            ? shapeParam * scaleParam / (shapeParam - 1.0)
                            : Double.NaN;
                    pdfFunc = new DoubleUnaryOperator() {
                        @Override
                        public double applyAsDouble(double x) {
                            if (x < scaleParam) return 0.0;
                            return shapeParam * Math.pow(scaleParam, shapeParam) / Math.pow(x, shapeParam + 1);
                        }
                    };
                } else if (procType == ProcessType.UNIFORM) {
                    final double minVal = origProc.get(0).toDouble();
                    final double maxVal = origProc.get(1).toDouble();
                    targetMean = (minVal + maxVal) / 2.0;
                    pdfFunc = new DoubleUnaryOperator() {
                        @Override
                        public double applyAsDouble(double x) {
                            if (x >= minVal && x <= maxVal) return 1.0 / (maxVal - minVal);
                            return 0.0;
                        }
                    };
                } else if (procType == ProcessType.DET) {
                    if (preserveDet) continue;
                    updateNodeparamForMAP(transParam, modeObj, m,
                            Map_erlang.map_erlang(origProc.get(0).toDouble(), nPhases));
                    continue;
                } else {
                    continue;
                }

                MatrixCell map;
                if (!isFinitePositive(targetMean)) {
                    map = Map_erlang.map_erlang(1.0, nPhases);
                } else {
                    try {
                        Pair<Matrix, Matrix> dd = Aph_bernstein.aph_bernstein(pdfFunc, nPhases);
                        map = Map_scale.map_scale(pairToMatrixCell(dd.getLeft(), dd.getRight()), targetMean);
                    } catch (RuntimeException e) {
                        map = Map_erlang.map_erlang(targetMean, nPhases);
                    }
                }
                updateNodeparamForMAP(transParam, modeObj, m, map);
            }
        }
    }

    private static boolean isFinitePositive(double v) {
        return !Double.isNaN(v) && !Double.isInfinite(v) && v > 0;
    }

    /**
     * Update a Transition mode's firing process to a phase-type representation.
     * Mirrors updateNodeparamForMAP in sn_nonmarkov_toph.m.
     */
    private static void updateNodeparamForMAP(TransitionNodeParam transParam, Mode modeObj, int m, MatrixCell map) {
        int actualPhases = map.get(0).getNumRows();
        transParam.firingproc.put(modeObj, map);
        transParam.firingpie.put(modeObj, Map_pie.map_pie(map));
        transParam.firingprocid.put(modeObj, ProcessType.MAP);
        if (transParam.firingphases != null && transParam.firingphases.length() > m) {
            transParam.firingphases.set(m, actualPhases);
        }
    }

    private static MatrixCell pairToMatrixCell(Matrix d0, Matrix d1) {
        MatrixCell cell = new MatrixCell();
        cell.set(0, d0);
        cell.set(1, d1);
        return cell;
    }

    private static void updateSnForMAP(NetworkStruct sn, Station station, JobClass jobClass,
                                       int ist, int r, MatrixCell map, int nPhases, ProcessType origProcType,
                                       boolean keepDetTag) {
        Matrix d0 = map.get(0);
        Matrix d1 = map.get(1);

        int oldPhases = (int) sn.phasessz.get(ist, r);

        Map<JobClass, MatrixCell> stProc = sn.proc.get(station);
        if (stProc != null) stProc.put(jobClass, map);
        // A concentrated-ME surrogate is NOT a phase-type: it is tagged ME and sn.isph
        // records it, so the CTMC assembles a rational generator (keeping the negative
        // off-diagonal entries and the signed stationary vector) and the PH-only
        // consumers refuse it. SnIsPhaseType is the single test.
        boolean isPhaseType = SnIsPhaseType.snIsPhaseType(map);
        if (sn.isph != null) {
            Map<JobClass, Boolean> stIsph = sn.isph.get(station);
            if (stIsph != null) {
                stIsph.put(jobClass, isPhaseType);
            }
        }

        Map<JobClass, ProcessType> stProcid = sn.procid.get(station);
        if (stProcid != null) {
            if (keepDetTag && origProcType == ProcessType.DET) {
                // MAM's DET tag selects the EXACT M/D/c (Crommelin) and D/M/c (Smith)
                // dispatch: overriding it replaced a closed form with a QBD over the
                // surrogate and moved the Hillier-Yu reference values by 1.3%.
            } else if (!isPhaseType) {
                // Mirrors sn_nonmarkov_toph.m: a non-phase-type surrogate is tagged ME on
                // EVERY path, so MAM reaches the exact RAP/RAP/1 analysis instead of
                // feeding a signed representation to MMAPPH1FCFS as if it were a MAP.
                stProcid.put(jobClass, ProcessType.ME);
            } else if (keepDetTag) {
                // MAM path (matrix-analytic, uses the proc D0/D1 directly): tag MAP
                stProcid.put(jobClass, ProcessType.MAP);
            } else {
                // MATLAB sn_nonmarkov_toph: the conversion methods always produce a
                // renewal PH, so the converted process is tagged PH.
                stProcid.put(jobClass, ProcessType.PH);
            }
        }

        sn.phases.set(ist, r, (double) nPhases);
        sn.phasessz.set(ist, r, (double) Math.max(nPhases, 1));

        double cumSum = 0.0;
        sn.phaseshift.set(ist, 0, 0.0);
        for (int c = 0; c < sn.nclasses; c++) {
            cumSum += sn.phasessz.get(ist, c);
            if (c + 1 < sn.phaseshift.getNumCols()) {
                sn.phaseshift.set(ist, c + 1, cumSum);
            }
        }

        Matrix muMatrix = new Matrix(nPhases, 1);
        for (int i = 0; i < nPhases; i++) {
            muMatrix.set(i, 0, -d0.get(i, i));
        }
        if (sn.mu.get(station) == null) {
            sn.mu.put(station, new HashMap<JobClass, Matrix>());
        }
        sn.mu.get(station).put(jobClass, muMatrix);

        Matrix phiMatrix = new Matrix(nPhases, 1);
        for (int i = 0; i < nPhases; i++) {
            double d1RowSum = 0.0;
            for (int j = 0; j < d1.getNumCols(); j++) {
                d1RowSum += d1.get(i, j);
            }
            double d0Diag = -d0.get(i, i);
            phiMatrix.set(i, 0, d0Diag != 0.0 ? d1RowSum / d0Diag : 0.0);
        }
        if (sn.phi.get(station) == null) {
            sn.phi.put(station, new HashMap<JobClass, Matrix>());
        }
        sn.phi.get(station).put(jobClass, phiMatrix);

        Matrix pieMatrix = Map_pie.map_pie(map);
        if (sn.pie.get(station) == null) {
            sn.pie.put(station, new HashMap<JobClass, Matrix>());
        }
        sn.pie.get(station).put(jobClass, pieMatrix);

        int ind = (int) sn.stationToNode.get(ist);
        // MATLAB adds no local-variable column (renewal PH has no phase memory across
        // jobs); the phase-tracking nvar column is only kept behind the MAM-specific
        // keepDetTag option, where the surrogate is tagged MAP.
        boolean addNvar = keepDetTag;
        if (addNvar) {
            sn.nvars.set(ind, r, sn.nvars.get(ind, r) + 1);
        }

        // MATLAB skips the state expansion for Sources (sched == EXT), which have no local state
        if (sn.sched.get(station) != jline.lang.constant.SchedStrategy.EXT) {
            expandStateForMAP(sn, ind, r, oldPhases, nPhases, addNvar);
        }

        if (nPhases > 1) {
            addPhaseSyncIfNeeded(sn, ind, r);
        }
    }

    private static void expandStateForMAP(NetworkStruct sn, int ind, int r, int oldPhases, int newPhases, boolean addNvar) {
        int isf = (int) sn.nodeToStateful.get(ind);
        if (isf < 0 || sn.state.isEmpty()) return;

        StatefulNode statefulNode = null;
        for (Map.Entry<StatefulNode, Matrix> entry : sn.state.entrySet()) {
            if (entry.getKey() != null && entry.getKey().getStatefulIndex() == isf) {
                statefulNode = entry.getKey();
                break;
            }
        }
        if (statefulNode == null) return;

        Matrix stateMatrix = sn.state.get(statefulNode);
        if (stateMatrix == null || stateMatrix.isEmpty()) return;

        int ist = (int) sn.nodeToStation.get(ind);
        int nRows = stateMatrix.getNumRows();

        int V = (int) sn.nvars.getRow(ind).elementSum();
        // see _kb/03-api-layer.md for rationale
        int V_old = addNvar ? V - 1 : V;

        int sumK_new = (int) sn.phasessz.getRow(ist).elementSum();
        int sumK_old = 0;
        for (int c = 0; c < sn.nclasses; c++) {
            sumK_old += (c == r) ? oldPhases : (int) sn.phasessz.get(ist, c);
        }

        int currentCols = stateMatrix.getNumCols();
        int bufSize = currentCols - sumK_old - V_old;
        if (bufSize < 0) bufSize = 0;

        Matrix spaceBuf = (bufSize > 0)
                ? Matrix.extract(stateMatrix, 0, nRows, 0, bufSize)
                : new Matrix(nRows, 0);

        Matrix spaceSrv = (sumK_old > 0)
                ? Matrix.extract(stateMatrix, 0, nRows, bufSize, bufSize + sumK_old)
                : new Matrix(nRows, 0);

        Matrix spaceVar = (V_old > 0)
                ? Matrix.extract(stateMatrix, 0, nRows, bufSize + sumK_old, currentCols)
                : new Matrix(nRows, 0);

        int phasesToAdd = newPhases - oldPhases;
        Matrix spaceSrvNew;
        if (phasesToAdd > 0 && spaceSrv.getNumCols() > 0) {
            int insertPos = 0;
            for (int c = 0; c < r; c++) {
                insertPos += (c == r) ? oldPhases : (int) sn.phasessz.get(ist, c);
            }
            insertPos += oldPhases;

            Matrix expanded = new Matrix(nRows, spaceSrv.getNumCols() + phasesToAdd);
            expanded.zero();
            for (int row = 0; row < nRows; row++) {
                for (int col = 0; col < insertPos; col++) {
                    if (col < spaceSrv.getNumCols()) {
                        expanded.set(row, col, spaceSrv.get(row, col));
                    }
                }
                for (int col = insertPos; col < spaceSrv.getNumCols(); col++) {
                    expanded.set(row, col + phasesToAdd, spaceSrv.get(row, col));
                }
            }
            spaceSrvNew = expanded;
        } else {
            spaceSrvNew = spaceSrv;
        }

        // MAP mode appends a phase-tracking nvar column (initialized to phase 1);
        // server-phase mode leaves the local-variable block unchanged.
        Matrix spaceVarNew;
        if (addNvar) {
            spaceVarNew = new Matrix(nRows, spaceVar.getNumCols() + 1);
            for (int row = 0; row < nRows; row++) {
                for (int col = 0; col < spaceVar.getNumCols(); col++) {
                    spaceVarNew.set(row, col, spaceVar.get(row, col));
                }
                spaceVarNew.set(row, spaceVar.getNumCols(), 1.0);
            }
        } else {
            spaceVarNew = spaceVar;
        }

        Matrix newState = Matrix.concatColumns(spaceBuf, spaceSrvNew, null);
        Matrix finalState = Matrix.concatColumns(newState, spaceVarNew, null);
        sn.state.put(statefulNode, finalState);
    }

    private static void addPhaseSyncIfNeeded(NetworkStruct sn, int ind, int r) {
        int local = sn.nnodes;

        for (Sync syncEntry : sn.sync.values()) {
            if (syncEntry != null && syncEntry.active != null && !syncEntry.active.isEmpty()) {
                Event activeEvent = syncEntry.active.get(0);
                if (activeEvent != null
                        && activeEvent.getEvent() == EventType.PHASE
                        && activeEvent.getNode() == ind
                        && activeEvent.getJobClass() == r) {
                    return;
                }
            }
        }

        Sync newSync = new Sync();
        Event activeEvent = new Event(EventType.PHASE, ind, r);
        Event passiveEvent = new Event(EventType.LOCAL, local, r);
        passiveEvent.setProb(1.0);
        newSync.active.put(0, activeEvent);
        newSync.passive.put(0, passiveEvent);

        int nextKey = sn.sync.size();
        sn.sync.put(nextKey, newSync);
    }
}
