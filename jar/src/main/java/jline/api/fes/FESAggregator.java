package jline.api.fes;

import jline.api.mc.Dtmc_stochcomp;
import jline.api.pfqn.ld.Ljd;
import jline.api.pfqn.mva.Pfqn_mvams;
import jline.io.Ret;
import jline.lang.ClosedClass;
import jline.lang.JobClass;
import jline.lang.Network;
import jline.lang.NetworkStruct;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodes.Delay;
import jline.lang.nodes.Queue;
import jline.lang.nodes.Station;
import jline.lang.processes.Disabled;
import jline.lang.processes.Exp;
import jline.util.Utils;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedList;
import java.util.List;

import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
import jline.lang.nodes.Node;
import jline.lang.processes.Distribution;
import jline.solvers.NetworkSolver;
import jline.solvers.SolverResult;

import static jline.io.InputOutput.line_error;
import static jline.io.InputOutput.mfilename;
/**
 * Flow-Equivalent Server (FES) Aggregation (Internal Implementation).
 *
 * @deprecated Use jline.lang.ModelAdapter.aggregateFES() for public API
 */
@Deprecated
public final class FESAggregator {

    private FESAggregator() {
    }

    public static FESResult aggregateFES(Network model, List<Station> stationSubset) {
        return aggregateFES(model, stationSubset, FESOptions.defaults());
    }

    public static FESResult aggregateFES(Network model, List<Station> stationSubset, FESOptions options) {
        validateInputs(model, stationSubset);

        NetworkStruct sn = model.getStruct(true);
        int M = sn.nstations;
        int K = sn.nclasses;

        List<Station> modelStations = model.getStations();
        int[] subsetIndices = new int[stationSubset.size()];
        for (int i = 0; i < stationSubset.size(); i++) {
            for (int j = 0; j < M; j++) {
                if (stationSubset.get(i) == modelStations.get(j)) {
                    subsetIndices[i] = j;
                    break;
                }
            }
        }

        List<Integer> subsetList = new ArrayList<Integer>();
        for (int x : subsetIndices) subsetList.add(x);
        List<Integer> complementList = new ArrayList<Integer>();
        for (int i = 0; i < M; i++) {
            if (!subsetList.contains(i)) complementList.add(i);
        }
        int[] complementIndices = new int[complementList.size()];
        for (int i = 0; i < complementList.size(); i++) complementIndices[i] = complementList.get(i);

        Matrix cutoffs;
        if (options.getCutoffs() != null) {
            cutoffs = options.getCutoffs();
        } else {
            cutoffs = new Matrix(1, K);
            for (int k = 0; k < K; k++) {
                cutoffs.set(0, k, sn.njobs.get(k));
            }
        }
        if (cutoffs.getNumRows() != 1) {
            cutoffs = cutoffs.transpose();
        }
        String solverName = options.getSolver() == null ? "mva" : options.getSolver().toLowerCase();
        List<Matrix> measured = options.getThroughputTable();
        boolean hasMeasured = measured != null && !measured.isEmpty();
        if (!hasMeasured && !(solverName.equals("mva") || solverName.equals("ctmc")
                || solverName.equals("ssa") || solverName.equals("jmt") || solverName.equals("ldes"))) {
            line_error(ErrorId.input("Option"), mfilename(new Object() {}), String.format(
                    "options.solver '%s' is not supported: use 'mva', 'ctmc', 'ssa', 'jmt' or 'ldes'.",
                    solverName));
        }

        Matrix rt = sn.rt;

        List<Integer> subsetRtIndices = new ArrayList<Integer>();
        for (int i : subsetIndices) {
            int isf = (int) sn.stationToStateful.get(i);
            for (int k = 0; k < K; k++) {
                subsetRtIndices.add(isf * K + k);
            }
        }

        List<Integer> complementRtIndices = new ArrayList<Integer>();
        for (int i : complementIndices) {
            int isf = (int) sn.stationToStateful.get(i);
            for (int k = 0; k < K; k++) {
                complementRtIndices.add(isf * K + k);
            }
        }

        Matrix stochCompSubset = Dtmc_stochcomp.dtmc_stochcomp(rt, new ArrayList<Integer>(subsetRtIndices));
        Matrix stochCompComplement = Dtmc_stochcomp.dtmc_stochcomp(rt, new ArrayList<Integer>(complementRtIndices));

        Network isolatedModel = buildIsolatedModel(model, stationSubset, stochCompSubset, sn);

        // see _kb/03-api-layer.md for rationale
        double[][] pexit = new double[K][subsetIndices.length];
        for (int k = 0; k < K; k++) {
            for (int a = 0; a < subsetIndices.length; a++) {
                int isf_j = (int) sn.stationToStateful.get(subsetIndices[a]);
                double s = 0.0;
                for (int i : complementIndices) {
                    int isf_i = (int) sn.stationToStateful.get(i);
                    int ri = isf_j * K + k, ci = isf_i * K + k;
                    if (ri < rt.getNumRows() && ci < rt.getNumCols()) s += rt.get(ri, ci);
                }
                pexit[k][a] = s;
            }
        }

        // Three sources of the FES rates, in order of precedence: a measured
        // table, a non-product-form solve of the isolated subnetwork, or the
        // product-form recursion on its demands. Mirrors aggregateFES.m.
        List<Matrix> Qtab = new ArrayList<Matrix>();
        List<Matrix> Utab = new ArrayList<Matrix>();
        List<Matrix> givenTable = null;
        String fesSource;
        if (hasMeasured) {
            givenTable = fesMeasuredTable(measured, cutoffs, K);
            fesSource = "measured";
        } else if (solverName.equals("mva")) {
            fesSource = "mva";
        } else {
            List<Matrix> Pk = new ArrayList<Matrix>();
            Matrix visitsIso = isolatedRoutingAndVisits(stochCompSubset, subsetIndices.length, K, Pk);
            givenTable = fesSolvedTables(model, subsetIndices, Pk, visitsIso, cutoffs, solverName,
                    options, Qtab, Utab);
            fesSource = solverName;
        }
        List<Matrix> throughputTable = computeThroughputs(isolatedModel, cutoffs, options, pexit,
                givenTable, !"measured".equals(fesSource));

        Network fesModel = new Network(model.getName() + "_FES");

        HashMap<Integer, Station> stationMap = new HashMap<Integer, Station>();
        for (int i : complementIndices) {
            Station origStation = modelStations.get(i);
            Station newStation;
            if (origStation instanceof Queue) {
                Queue q = new Queue(fesModel, origStation.getName(), ((Queue) origStation).getSchedStrategy());
                if (!Utils.isInf((double) ((Queue) origStation).getNumberOfServers())) {
                    q.setNumberOfServers(((Queue) origStation).getNumberOfServers());
                }
                newStation = q;
            } else if (origStation instanceof Delay) {
                newStation = new Delay(fesModel, origStation.getName());
            } else {
                throw new LineUnsupportedException(ErrorId.unsupported("StationType"), "Unsupported station type: " + origStation.getClass());
            }
            stationMap.put(i, newStation);
        }

        Queue fesStation = new Queue(fesModel, "FES", SchedStrategy.PS);
        fesStation.setNumberOfServers(1);

        Station refStation;
        if (complementIndices.length > 0) {
            refStation = stationMap.get(complementIndices[0]);
        } else {
            refStation = fesStation;
        }

        ArrayList<ClosedClass> newClasses = new ArrayList<ClosedClass>();
        for (int k = 0; k < K; k++) {
            JobClass origClass = model.getClasses().get(k);
            int population = (int) sn.njobs.get(k);
            ClosedClass newClass = new ClosedClass(fesModel, origClass.getName(), population, refStation, 0);
            newClasses.add(newClass);
        }

        for (int i : complementIndices) {
            Station newStation = stationMap.get(i);
            for (int k = 0; k < K; k++) {
                double rate = sn.rates.get(i, k);
                if (rate > 0 && !Double.isNaN(rate)) {
                    newStation.setService(newClasses.get(k), new Exp(rate));
                } else {
                    newStation.setService(newClasses.get(k), new Disabled());
                }
            }
        }

        for (int k = 0; k < K; k++) {
            fesStation.setService(newClasses.get(k), new Exp(1.0));
        }

        int tableSize = computeTableSize(cutoffs);
        List<Matrix> scalingTables = new ArrayList<Matrix>();
        for (int k = 0; k < K; k++) {
            Matrix stTable = new Matrix(1, tableSize);
            for (int idx = 0; idx < tableSize; idx++) {
                double tput = throughputTable.get(k).get(0, idx);
                // see _kb/03-api-layer.md for rationale
                stTable.set(0, idx, (tput > 1e-10) ? tput : 1e-10);
            }
            scalingTables.add(stTable);
        }

        // see _kb/03-api-layer.md for rationale
        FesBetaFunction fesBeta = new FesBetaFunction(scalingTables, cutoffs);
        // see _kb/03-api-layer.md for rationale
        int Kfes = (int) cutoffs.getNumElements();
        int[] fesNK = new int[Kfes];
        for (int r = 0; r < Kfes; r++) fesNK[r] = (int) Math.round(cutoffs.get(r));
        double fesPeak = jline.api.pfqn.ld.CdPeakScaling.cd_peak_scaling(fesBeta, fesNK, Kfes);
        Matrix fesPeakVec = new Matrix(1, 1);
        fesPeakVec.set(0, 0, fesPeak);
        fesStation.setClassDependence(fesBeta, fesPeakVec);

        List<jline.lang.nodes.Node> nodes = fesModel.getNodes();
        int nNodes = nodes.size();

        int fesNodeIdx = 0;
        for (int n = 0; n < nNodes; n++) {
            if (nodes.get(n) == fesStation) {
                fesNodeIdx = n;
                break;
            }
        }

        HashMap<Integer, Integer> complementNodeMap = new HashMap<Integer, Integer>();
        for (int i : complementIndices) {
            Station station = stationMap.get(i);
            for (int n = 0; n < nNodes; n++) {
                if (nodes.get(n) == station) {
                    complementNodeMap.put(i, n);
                    break;
                }
            }
        }

        Object P = fesModel.initRoutingMatrix();

        for (int k = 0; k < K; k++) {
            Matrix Pk = new Matrix(nNodes, nNodes);

            for (int i : complementIndices) {
                if (!complementNodeMap.containsKey(i)) continue;
                int iNode = complementNodeMap.get(i);
                int isf_i = (int) sn.stationToStateful.get(i);

                for (int j : complementIndices) {
                    if (!complementNodeMap.containsKey(j)) continue;
                    int jNode = complementNodeMap.get(j);

                    // see _kb/03-api-layer.md for rationale
                    int isf_jc = (int) sn.stationToStateful.get(j);
                    int rtIdx_i = isf_i * K + k;
                    int rtIdx_j = isf_jc * K + k;

                    if (rtIdx_i < rt.getNumRows() && rtIdx_j < rt.getNumCols()) {
                        double prob = rt.get(rtIdx_i, rtIdx_j);
                        if (prob > 1e-10) {
                            Pk.set(iNode, jNode, prob);
                        }
                    }
                }

                for (int j : subsetIndices) {
                    int isf_j = (int) sn.stationToStateful.get(j);
                    int rtIdx_i = isf_i * K + k;
                    int rtIdx_j = isf_j * K + k;

                    if (rtIdx_i < rt.getNumRows() && rtIdx_j < rt.getNumCols()) {
                        double prob = rt.get(rtIdx_i, rtIdx_j);
                        if (prob > 1e-10) {
                            Pk.set(iNode, fesNodeIdx, Pk.get(iNode, fesNodeIdx) + prob);
                        }
                    }
                }
            }

            // see _kb/03-api-layer.md for rationale
            double[] visitRatios = classVisitRatios(stochCompSubset, subsetIndices.length, K, k);

            for (int j : complementIndices) {
                if (!complementNodeMap.containsKey(j)) continue;
                int jNode = complementNodeMap.get(j);
                int isf_j = (int) sn.stationToStateful.get(j);

                double probSum = 0.0;
                for (int p = 0; p < subsetIndices.length; p++) {
                    int isf_i = (int) sn.stationToStateful.get(subsetIndices[p]);
                    int rtIdx_i = isf_i * K + k;
                    int rtIdx_j = isf_j * K + k;

                    if (rtIdx_i < rt.getNumRows() && rtIdx_j < rt.getNumCols()) {
                        probSum += visitRatios[p] * rt.get(rtIdx_i, rtIdx_j);
                    }
                }

                if (probSum > 1e-10) {
                    Pk.set(fesNodeIdx, jNode, probSum);
                }
            }

            for (int n = 0; n < nNodes; n++) {
                double rowSum = 0.0;
                for (int m = 0; m < nNodes; m++) {
                    rowSum += Pk.get(n, m);
                }
                if (rowSum > 1e-10) {
                    for (int m = 0; m < nNodes; m++) {
                        Pk.set(n, m, Pk.get(n, m) / rowSum);
                    }
                }
            }

            ((jline.lang.RoutingMatrix) P).set(newClasses.get(k), Pk);
        }

        fesModel.link((jline.lang.RoutingMatrix) P);

        FESDeaggInfo deaggInfo = new FESDeaggInfo(
                model, stationSubset, subsetIndices, complementIndices,
                throughputTable, cutoffs, stochCompSubset, stochCompComplement,
                isolatedModel, fesNodeIdx, fesSource, Qtab, Utab);

        return new FESResult(fesModel, fesStation, deaggInfo);
    }

    /**
     * Per-class visit ratios of the subset stations: the stationary vector
     * (pi = pi * P) of the class-k routing among subset stations extracted from
     * the stochastic complement. Mirrors fes_build_isolated.m. Scale is
     * irrelevant since the FES out-routing row is normalized by the caller.
     */
    private static double[] classVisitRatios(Matrix stochCompS, int M_sub, int K, int k) {
        double[][] Pk = new double[M_sub][M_sub];
        for (int i = 0; i < M_sub; i++) {
            double rowSum = 0.0;
            for (int j = 0; j < M_sub; j++) {
                int r = i * K + k, c = j * K + k;
                double p = (r < stochCompS.getNumRows() && c < stochCompS.getNumCols())
                        ? stochCompS.get(r, c) : 0.0;
                if (p < 0) p = 0.0;
                Pk[i][j] = p;
                rowSum += p;
            }
            if (rowSum > 1e-10) {
                for (int j = 0; j < M_sub; j++) Pk[i][j] /= rowSum;
            } else {
                Pk[i][i] = 1.0; // no outgoing routing: route to self
            }
        }
        // see _kb/03-api-layer.md for rationale
        double[] pi = new double[M_sub];
        java.util.Arrays.fill(pi, 1.0 / M_sub);
        double[] next = new double[M_sub];
        for (int iter = 0; iter < 10000; iter++) {
            double sum = 0.0, diff = 0.0;
            for (int j = 0; j < M_sub; j++) {
                double acc = 0.0;
                for (int i = 0; i < M_sub; i++) acc += pi[i] * Pk[i][j];
                next[j] = 0.5 * pi[j] + 0.5 * acc;
                sum += next[j];
            }
            for (int j = 0; j < M_sub; j++) {
                double v = (sum > 0) ? next[j] / sum : 1.0 / M_sub;
                diff += Math.abs(v - pi[j]);
                pi[j] = v;
            }
            if (diff < 1e-15) break;
        }
        return pi;
    }

    /** Outcome of {@link #fes_validate}: validity flag and error message (empty when valid). */
    public static final class FesValidation {
        public final boolean isValid;
        public final String errorMsg;

        FesValidation(boolean isValid, String errorMsg) {
            this.isValid = isValid;
            this.errorMsg = errorMsg;
        }
    }

    /**
     * Validates the inputs of the FES aggregation. Java port of
     * {@code fes_validate.m}: returns (isValid, errorMsg) instead of throwing,
     * with the same checks in the same order (empty subset, open classes,
     * proper subset, station membership/type, duplicate stations).
     */
    public static FesValidation fes_validate(Network model, List<Station> stationSubset) {
        if (model == null) {
            return new FesValidation(false, "First argument must be a network model.");
        }
        if (stationSubset == null) {
            return new FesValidation(false, "Station subset must be a list of stations.");
        }
        if (stationSubset.isEmpty()) {
            return new FesValidation(false, "Station subset cannot be empty.");
        }

        NetworkStruct sn = model.getStruct(true);
        for (int k = 0; k < sn.nclasses; k++) {
            if (Utils.isInf(sn.njobs.get(k))) {
                return new FesValidation(false,
                        "FES aggregation only applies to closed queueing networks. Model contains open classes.");
            }
        }

        List<Station> modelStations = model.getStations();
        int M = modelStations.size();
        if (stationSubset.size() >= M) {
            return new FesValidation(false,
                    "Cannot aggregate all stations. The subset must be a proper subset of the network.");
        }

        for (Station station : stationSubset) {
            boolean found = false;
            for (Station ms : modelStations) {
                if (station == ms) {
                    found = true;
                    break;
                }
            }
            if (!found) {
                return new FesValidation(false, "Station " + (station == null ? "null" : station.getName())
                        + " is invalid. Must be a station of the model.");
            }
            if (!(station instanceof Queue) && !(station instanceof Delay)) {
                return new FesValidation(false, "Station " + station.getName() + " has type "
                        + station.getClass().getSimpleName()
                        + ". FES aggregation only supports Queue and Delay stations.");
            }
        }

        // length(unique(subset)) ~= length(subset)
        for (int i = 0; i < stationSubset.size(); i++) {
            for (int j = i + 1; j < stationSubset.size(); j++) {
                if (stationSubset.get(i) == stationSubset.get(j)) {
                    return new FesValidation(false, "Station subset contains duplicate stations.");
                }
            }
        }

        return new FesValidation(true, "");
    }

    private static void validateInputs(Network model, List<Station> stationSubset) {
        // as @ModelAdapter/aggregateFES.m: line_error(errorMsg) when not valid
        FesValidation v = fes_validate(model, stationSubset);
        if (!v.isValid) {
            throw new IllegalArgumentException(v.errorMsg);
        }
    }

    private static Network buildIsolatedModel(Network model, List<Station> stationSubset,
                                                Matrix stochCompS, NetworkStruct sn) {
        Network isolatedModel = new Network(model.getName() + "_isolated");
        int K = sn.nclasses;
        int M_sub = stationSubset.size();

        List<Station> modelStations = model.getStations();
        int[] subsetIndices = new int[M_sub];
        for (int i = 0; i < M_sub; i++) {
            for (int j = 0; j < sn.nstations; j++) {
                if (stationSubset.get(i) == modelStations.get(j)) {
                    subsetIndices[i] = j;
                    break;
                }
            }
        }

        ArrayList<Station> newStations = new ArrayList<Station>();
        for (int i = 0; i < M_sub; i++) {
            Station origStation = stationSubset.get(i);
            Station newStation;
            if (origStation instanceof Queue) {
                Queue q = new Queue(isolatedModel, origStation.getName(), ((Queue) origStation).getSchedStrategy());
                if (!Utils.isInf((double) ((Queue) origStation).getNumberOfServers())) {
                    q.setNumberOfServers(((Queue) origStation).getNumberOfServers());
                }
                newStation = q;
            } else if (origStation instanceof Delay) {
                newStation = new Delay(isolatedModel, origStation.getName());
            } else {
                throw new LineUnsupportedException(ErrorId.unsupported("StationType"), "Unsupported station type");
            }
            newStations.add(newStation);
        }

        Station refStation = newStations.get(0);
        ArrayList<ClosedClass> newClasses = new ArrayList<ClosedClass>();
        for (int k = 0; k < K; k++) {
            JobClass origClass = model.getClasses().get(k);
            ClosedClass newClass = new ClosedClass(isolatedModel, origClass.getName(), 1, refStation, 0);
            newClasses.add(newClass);
        }

        for (int i = 0; i < M_sub; i++) {
            int origIdx = subsetIndices[i];
            Station newStation = newStations.get(i);

            for (int k = 0; k < K; k++) {
                double rate = sn.rates.get(origIdx, k);
                if (rate > 0 && !Double.isNaN(rate)) {
                    newStation.setService(newClasses.get(k), new Exp(rate));
                } else {
                    newStation.setService(newClasses.get(k), new Disabled());
                }
            }
        }

        Object P = isolatedModel.initRoutingMatrix();
        List<jline.lang.nodes.Node> nodes = isolatedModel.getNodes();
        int nNodes = nodes.size();

        int[] stationToNode = new int[M_sub];
        for (int i = 0; i < M_sub; i++) {
            for (int n = 0; n < nNodes; n++) {
                if (nodes.get(n) == newStations.get(i)) {
                    stationToNode[i] = n;
                    break;
                }
            }
        }

        for (int k = 0; k < K; k++) {
            Matrix Pk = new Matrix(nNodes, nNodes);

            for (int i = 0; i < M_sub; i++) {
                int rowIdx = i * K + k;
                int iNode = stationToNode[i];

                for (int j = 0; j < M_sub; j++) {
                    int colIdx = j * K + k;
                    int jNode = stationToNode[j];

                    if (rowIdx < stochCompS.getNumRows() && colIdx < stochCompS.getNumCols()) {
                        double prob = stochCompS.get(rowIdx, colIdx);
                        if (prob > 1e-10) {
                            Pk.set(iNode, jNode, prob);
                        }
                    }
                }

                double rowSum = 0.0;
                for (int n = 0; n < nNodes; n++) {
                    rowSum += Pk.get(iNode, n);
                }
                if (rowSum > 1e-10) {
                    for (int n = 0; n < nNodes; n++) {
                        Pk.set(iNode, n, Pk.get(iNode, n) / rowSum);
                    }
                } else {
                    Pk.set(iNode, iNode, 1.0);
                }
            }

            ((jline.lang.RoutingMatrix) P).set(newClasses.get(k), Pk);
        }

        isolatedModel.link((jline.lang.RoutingMatrix) P);
        return isolatedModel;
    }

    /** Demands, servers, delay flags and rates of the isolated subnetwork (stations in subset order). */
    private static final class IsolatedData {
        Matrix L;
        Matrix mi;
        boolean[] isDelay;
        Matrix rates;
    }

    /**
     * (L, mi, isDelay) of the isolated subnetwork, read from its network
     * structure: L(i,k) = visits(i,k)/rates(i,k) with the visits normalised at
     * the first subset station (the isolated model's reference station), as
     * {@code fes_build_isolated.m} produces them; mi(i) = Inf for Delay
     * stations and max(1, nservers) otherwise.
     */
    private static IsolatedData isolatedData(Network isolatedModel) {
        NetworkStruct si = isolatedModel.getStruct(true);
        int M = si.nstations;
        int K = si.nclasses;
        Matrix visits = new Matrix(M, K);
        for (Integer c : si.visits.keySet()) {
            Matrix vc = si.visits.get(c);
            for (int i = 0; i < M; i++) {
                for (int k = 0; k < K; k++) {
                    double v = vc.get(i, k);
                    if (Double.isFinite(v)) {
                        visits.set(i, k, visits.get(i, k) + v);
                    }
                }
            }
        }
        IsolatedData d = new IsolatedData();
        d.L = new Matrix(M, K);
        d.mi = new Matrix(1, M);
        d.isDelay = new boolean[M];
        d.rates = new Matrix(M, K);
        for (int i = 0; i < M; i++) {
            int nodeIdx = (int) si.stationToNode.get(i);
            d.isDelay[i] = si.nodetype.get(nodeIdx) == jline.lang.constant.NodeType.Delay;
            if (d.isDelay[i]) {
                d.mi.set(0, i, Double.POSITIVE_INFINITY);
            } else {
                double ns = si.nservers.get(i);
                if (Double.isNaN(ns) || ns < 1) {
                    ns = 1;
                }
                d.mi.set(0, i, ns);
            }
            for (int k = 0; k < K; k++) {
                double rate = si.rates.get(i, k);
                d.rates.set(i, k, rate);
                if (Double.isNaN(rate) || rate <= 0 || Double.isInfinite(rate)) {
                    d.L.set(i, k, 0.0);
                } else {
                    d.L.set(i, k, visits.get(i, k) / rate);
                }
            }
        }
        for (int k = 0; k < K; k++) {
            if (visits.get(0, k) > 0) {
                for (int i = 0; i < M; i++) {
                    d.L.set(i, k, d.L.get(i, k) / visits.get(0, k));
                }
            }
        }
        return d;
    }

    /**
     * Throughputs of the isolated subnetwork at every population state. Java
     * port of {@code fes_compute_throughputs.m}: breadth-first over the
     * population lattice, exact MVA ({@code pfqn_mvams}) with the Delay
     * stations folded into Z, and the closed form N(k)/Z(k) when there are no
     * Queue stations. A solver failure is NOT caught (a zero table would be a
     * wrong aggregate), as in MATLAB.
     *
     * @param L       (M_sub x K) service demands
     * @param mi      (1 x M_sub) number of servers (Inf for Delay stations)
     * @param isDelay (M_sub) Delay station flags
     * @param cutoffs (1 x K) per-class population cutoffs
     * @param verbose print progress
     * @return K tables, each (1 x prod(cutoffs+1)) indexed by {@link Ljd#ljd_linearize}
     */
    public static List<Matrix> fes_compute_throughputs(Matrix L, Matrix mi, boolean[] isDelay,
                                                       Matrix cutoffs, boolean verbose) {
        int M_sub = L.getNumRows();
        int K = L.getNumCols();

        List<Integer> queueIdx = new ArrayList<Integer>();
        List<Integer> delayIdx = new ArrayList<Integer>();
        for (int i = 0; i < M_sub; i++) {
            if (isDelay[i]) {
                delayIdx.add(i);
            } else {
                queueIdx.add(i);
            }
        }
        int M_queue = queueIdx.size();

        Matrix L_queue = new Matrix(M_queue, K);
        Matrix mi_queue = new Matrix(M_queue, 1);
        for (int a = 0; a < M_queue; a++) {
            int i = queueIdx.get(a);
            for (int k = 0; k < K; k++) {
                L_queue.set(a, k, L.get(i, k));
            }
            mi_queue.set(a, 0, mi.get(i));
        }
        Matrix Z = new Matrix(1, K);
        for (int i : delayIdx) {
            for (int k = 0; k < K; k++) {
                Z.set(0, k, Z.get(0, k) + L.get(i, k));
            }
        }

        int tableSize = computeTableSize(cutoffs);
        List<Matrix> scalingTable = new ArrayList<Matrix>();
        for (int k = 0; k < K; k++) {
            scalingTable.add(new Matrix(1, tableSize));
        }

        if (verbose) {
            System.out.printf("Computing FES throughputs for %d states (%d Queue, %d Delay stations)...%n",
                    tableSize, M_queue, delayIdx.size());
        }

        LinkedList<int[]> stateQueue = new LinkedList<int[]>();
        stateQueue.add(new int[K]); // Start with zero population
        boolean[] visited = new boolean[tableSize];
        int nStates = 0;

        while (!stateQueue.isEmpty()) {
            int[] nvec = stateQueue.poll();

            Matrix nvecMatrix = new Matrix(1, K);
            int totalPop = 0;
            for (int k = 0; k < K; k++) {
                nvecMatrix.set(0, k, (double) nvec[k]);
                totalPop += nvec[k];
            }
            int idx = Ljd.ljd_linearize(nvecMatrix, cutoffs);
            if (visited[idx]) {
                continue;
            }
            visited[idx] = true;
            nStates++;

            if (totalPop == 0) {
                for (int k = 0; k < K; k++) {
                    scalingTable.get(k).set(0, idx, 0.0);
                }
            } else {
                double[] XN = new double[K];
                if (M_queue > 0) {
                    Ret.pfqnMVA ret = Pfqn_mvams.pfqn_mvams(new Matrix(1, K), L_queue, nvecMatrix, Z,
                            Matrix.ones(M_queue, 1), mi_queue);
                    for (int k = 0; k < K; k++) {
                        XN[k] = ret.X.get(k);
                    }
                } else {
                    for (int k = 0; k < K; k++) {
                        if (nvec[k] > 0 && Z.get(0, k) > 0) {
                            XN[k] = nvec[k] / Z.get(0, k);
                        }
                    }
                }
                for (int k = 0; k < K; k++) {
                    scalingTable.get(k).set(0, idx, nvec[k] > 0 ? XN[k] : 0.0);
                }
            }

            for (int k = 0; k < K; k++) {
                if (nvec[k] < (int) cutoffs.get(k)) {
                    int[] newState = nvec.clone();
                    newState[k] = newState[k] + 1;
                    Matrix newStateMatrix = new Matrix(1, K);
                    for (int j = 0; j < K; j++) {
                        newStateMatrix.set(0, j, (double) newState[j]);
                    }
                    int newIdx = Ljd.ljd_linearize(newStateMatrix, cutoffs);
                    if (!visited[newIdx]) {
                        stateQueue.add(newState);
                    }
                }
            }
        }

        if (verbose) {
            System.out.printf("Computed throughputs for %d states.%n", nStates);
        }
        return scalingTable;
    }

    private static List<Matrix> computeThroughputs(Network isolatedModel, Matrix cutoffs, FESOptions options, double[][] pexit,
                                                   List<Matrix> givenTable, boolean applyEscape) {
        IsolatedData d = isolatedData(isolatedModel);
        int K = d.L.getNumCols();
        List<Matrix> throughputTable = (givenTable != null) ? givenTable
                : fes_compute_throughputs(d.L, d.mi, d.isDelay, cutoffs, options.isVerbose());
        // a measured table is already an exit rate: scaling it again would
        // count the escape twice
        if (!applyEscape) {
            return throughputTable;
        }

        // Norton escape factors per class, as @ModelAdapter/aggregateFES.m:
        // escape(r) = sum_a V(a,r) * P_r(a -> complement), V(a,r) = L(a,r)*rates(a,r)
        for (int k = 0; k < K; k++) {
            double escape = 0.0;
            for (int a = 0; a < pexit[k].length && a < d.L.getNumRows(); a++) {
                double Vjr = d.L.get(a, k) * d.rates.get(a, k);
                if (Double.isFinite(Vjr)) {
                    escape += Vjr * pexit[k][a];
                }
            }
            if (escape > jline.GlobalConstants.FineTol) {
                Matrix tk = throughputTable.get(k);
                for (int idx = 0; idx < tk.getNumCols(); idx++) {
                    tk.set(0, idx, tk.get(0, idx) * escape);
                }
            }
        }
        return throughputTable;
    }

    /**
     * Per-class row-stochastic routing among the subset stations and their
     * visit ratios, as fes_build_isolated.m returns them in Pk and visits: rows
     * of the stochastic complement renormalized when they do not sum to one and
     * turned into a self-loop when empty, and pi = pi*P_k solved directly as
     * (I - P_k' + e*e'/M) pi' = e/M, normalized to sum one.
     *
     * @param PkOut receives one (M_sub x M_sub) matrix per class
     * @return the (M_sub x K) visit ratios
     */
    static Matrix isolatedRoutingAndVisits(Matrix stochCompS, int M_sub, int K, List<Matrix> PkOut) {
        double fineTol = jline.GlobalConstants.FineTol;
        Matrix visits = new Matrix(M_sub, K);
        for (int k = 0; k < K; k++) {
            Matrix P = new Matrix(M_sub, M_sub);
            for (int i = 0; i < M_sub; i++) {
                int r = i * K + k;
                for (int j = 0; j < M_sub; j++) {
                    int c = j * K + k;
                    if (r < stochCompS.getNumRows() && c < stochCompS.getNumCols()) {
                        P.set(i, j, stochCompS.get(r, c));
                    }
                }
            }
            for (int i = 0; i < M_sub; i++) {
                double rowSum = 0.0;
                for (int j = 0; j < M_sub; j++) {
                    rowSum += P.get(i, j);
                }
                if (rowSum > fineTol && Math.abs(rowSum - 1) > fineTol) {
                    for (int j = 0; j < M_sub; j++) {
                        P.set(i, j, P.get(i, j) / rowSum);
                    }
                } else if (rowSum < fineTol) {
                    P.set(i, i, 1.0);
                }
            }
            // A = I - P' + e*e'/M, b = e/M
            double[][] A = new double[M_sub][M_sub + 1];
            for (int i = 0; i < M_sub; i++) {
                for (int j = 0; j < M_sub; j++) {
                    A[i][j] = (i == j ? 1.0 : 0.0) - P.get(j, i) + 1.0 / M_sub;
                }
                A[i][M_sub] = 1.0 / M_sub;
            }
            double[] pi = solveDense(A, M_sub);
            double sum = 0.0;
            if (pi != null) {
                for (int i = 0; i < M_sub; i++) {
                    pi[i] = Math.max(pi[i], 0.0);
                    sum += pi[i];
                }
            }
            for (int i = 0; i < M_sub; i++) {
                visits.set(i, k, (pi != null && sum > 0) ? pi[i] / sum : 1.0 / M_sub);
            }
            PkOut.add(P);
        }
        return visits;
    }

    /** Gaussian elimination with partial pivoting on the augmented A; null when singular. */
    private static double[] solveDense(double[][] A, int n) {
        for (int c = 0; c < n; c++) {
            int piv = c;
            for (int r = c + 1; r < n; r++) {
                if (Math.abs(A[r][c]) > Math.abs(A[piv][c])) {
                    piv = r;
                }
            }
            if (Math.abs(A[piv][c]) < 1e-14) {
                return null;
            }
            double[] tmp = A[c];
            A[c] = A[piv];
            A[piv] = tmp;
            for (int r = c + 1; r < n; r++) {
                double f = A[r][c] / A[c][c];
                for (int j = c; j <= n; j++) {
                    A[r][j] -= f * A[c][j];
                }
            }
        }
        double[] x = new double[n];
        for (int r = n - 1; r >= 0; r--) {
            double acc = A[r][n];
            for (int j = r + 1; j < n; j++) {
                acc -= A[r][j] * x[j];
            }
            x[r] = acc / A[r][r];
        }
        return x;
    }

    /** MATLAB's mat2str of a row vector: "6" for a scalar, "[2 3]" otherwise. */
    private static String mat2str(Matrix v) {
        int n = (int) v.getNumElements();
        StringBuilder sb = new StringBuilder();
        for (int i = 0; i < n; i++) {
            if (i > 0) {
                sb.append(' ');
            }
            double x = v.get(i);
            sb.append(x == Math.rint(x) && !Double.isInfinite(x) ? String.valueOf((long) x) : String.valueOf(x));
        }
        return n == 1 ? sb.toString() : "[" + sb + "]";
    }

    /**
     * Validate a caller-supplied (measured) FES rate table. Lazowska et al.
     * (1984, 8.3) allow the FESC rates to come from measurement, simulation or
     * a special-purpose model as well as from a queueing solve; this is that
     * entry point. A wrong-sized or non-finite table is refused rather than
     * padded. Mirrors fes_measured_table in aggregateFES.m.
     */
    private static List<Matrix> fesMeasuredTable(List<Matrix> tab, Matrix cutoffs, int K) {
        int tableSize = computeTableSize(cutoffs);
        if (tab.size() != K) {
            line_error(ErrorId.input("Option"), mfilename(new Object() {}), String.format(
                    "options.throughputTable must be a cell array with one vector per class (%d).", K));
        }
        List<Matrix> out = new ArrayList<Matrix>();
        for (int r = 0; r < K; r++) {
            Matrix v = tab.get(r);
            int n = v == null ? 0 : (int) v.getNumElements();
            if (n != tableSize) {
                line_error(ErrorId.input("Option"), mfilename(new Object() {}), String.format(
                        "options.throughputTable{%d} has %d entries; the cutoffs %s need prod(cutoffs+1) = %d,"
                                + " indexed by ljd_linearize.", r + 1, n, mat2str(cutoffs), tableSize));
            }
            Matrix row = new Matrix(1, tableSize);
            for (int idx = 0; idx < tableSize; idx++) {
                double x = v.get(idx);
                if (Double.isNaN(x) || Double.isInfinite(x) || x < 0) {
                    line_error(ErrorId.input("Option"), mfilename(new Object() {}), String.format(
                            "options.throughputTable{%d} must hold finite non-negative throughputs.", r + 1));
                }
                row.set(0, idx, x);
            }
            // a class with no job in the subnetwork has no throughput there,
            // whatever the measurement recorded
            for (int idx = 0; idx < tableSize; idx++) {
                Matrix nvec = Ljd.ljd_delinearize(idx, cutoffs);
                if (nvec.get(r) == 0) {
                    row.set(0, idx, 0.0);
                }
            }
            out.add(row);
        }
        return out;
    }

    /**
     * FES rates from a non-product-form solve of the subnetwork. The subset is
     * rebuilt as a closed Network with its original stations (so a priority or
     * a non-exponential FCFS station keeps the behaviour that breaks product
     * form) and the stochastic-complement routing, and solved once per
     * population state. The rate is reported per unit visit with the visits
     * normalized at the first subset station, so it is interchangeable with the
     * 'mva' table and the Norton escape factor applies to it unchanged.
     * Mirrors fes_solved_tables in aggregateFES.m.
     */
    private static List<Matrix> fesSolvedTables(Network model, int[] subsetIndices, List<Matrix> Pk,
                                                Matrix visits, Matrix cutoffs, String solverName,
                                                FESOptions options, List<Matrix> Qtab, List<Matrix> Utab) {
        int K = (int) cutoffs.getNumElements();
        int M_sub = subsetIndices.length;
        int tableSize = computeTableSize(cutoffs);
        Matrix vnorm = visits.copy();
        for (int k = 0; k < K; k++) {
            if (visits.get(0, k) > 0) {
                for (int i = 0; i < M_sub; i++) {
                    vnorm.set(i, k, visits.get(i, k) / visits.get(0, k));
                }
            }
        }
        List<Matrix> scalingTable = new ArrayList<Matrix>();
        for (int k = 0; k < K; k++) {
            scalingTable.add(new Matrix(1, tableSize));
        }
        Object[] solverArgs = fesSolverArgs(options.getSolverOptions());
        for (int idx = 0; idx < tableSize; idx++) {
            Qtab.add(new Matrix(M_sub, K));
            Utab.add(new Matrix(M_sub, K));
            Matrix nvec = Ljd.ljd_delinearize(idx, cutoffs);
            double total = 0;
            for (int k = 0; k < K; k++) {
                total += nvec.get(k);
            }
            if (total == 0) {
                continue; // an empty subnetwork holds nothing and serves nothing
            }
            Network iso = fesIsolatedNetwork(model, subsetIndices, Pk, visits, nvec);
            NetworkSolver solver;
            if ("ctmc".equals(solverName)) {
                solver = new jline.solvers.ctmc.SolverCTMC(iso, solverArgs);
            } else if ("ssa".equals(solverName)) {
                solver = new jline.solvers.ssa.SolverSSA(iso, solverArgs);
            } else if ("jmt".equals(solverName)) {
                solver = new jline.solvers.wrappers.jmt.SolverJMT(iso, solverArgs);
            } else {
                solver = new jline.solvers.ldes.SolverLDES(iso, solverArgs);
            }
            SolverResult res = solver.getAvg();
            Matrix Q = finiteOrZero(res.QN, M_sub, K);
            Matrix U = finiteOrZero(res.UN, M_sub, K);
            Matrix T = finiteOrZero(res.TN, M_sub, K);
            Qtab.set(idx, Q);
            Utab.set(idx, U);
            for (int k = 0; k < K; k++) {
                double vs = 0.0;
                double ts = 0.0;
                for (int i = 0; i < M_sub; i++) {
                    vs += vnorm.get(i, k);
                    ts += T.get(i, k);
                }
                if (nvec.get(k) > 0 && vs > 0) {
                    scalingTable.get(k).set(0, idx, ts / vs);
                }
            }
            if (options.isVerbose()) {
                StringBuilder sb = new StringBuilder();
                for (int k = 0; k < K; k++) {
                    sb.append(k > 0 ? " " : "").append(String.format("%.4g", scalingTable.get(k).get(0, idx)));
                }
                System.out.printf("FES %s solve at population %s: X = [%s]%n", solverName, mat2str(nvec), sb);
            }
        }
        return scalingTable;
    }

    /** The subsystem solver's options, with verbose off unless the caller set it (one solve per state). */
    private static Object[] fesSolverArgs(Object[] given) {
        if (given == null || given.length == 0) {
            return new Object[]{"verbose", false};
        }
        if (given.length == 1 && given[0] instanceof jline.solvers.SolverOptions) {
            return given;
        }
        for (int i = 0; i + 1 < given.length; i += 2) {
            if ("verbose".equals(given[i])) {
                return given;
            }
        }
        Object[] out = new Object[given.length + 2];
        out[0] = "verbose";
        out[1] = false;
        System.arraycopy(given, 0, out, 2, given.length);
        return out;
    }

    private static Matrix finiteOrZero(Matrix A, int M, int K) {
        Matrix out = new Matrix(M, K);
        if (A == null) {
            return out;
        }
        for (int i = 0; i < M && i < A.getNumRows(); i++) {
            for (int k = 0; k < K && k < A.getNumCols(); k++) {
                double x = A.get(i, k);
                out.set(i, k, (Double.isNaN(x) || Double.isInfinite(x)) ? 0.0 : x);
            }
        }
        return out;
    }

    /**
     * The subset as a closed Network holding population nvec. Every class is
     * kept (a class with no job here has population zero), so class indices,
     * and with them any class- or joint-dependent rate handle, carry over
     * unchanged. A station feature that is not copied here is refused, not
     * dropped. Mirrors fes_isolated_network in aggregateFES.m.
     */
    private static Network fesIsolatedNetwork(Network model, int[] subsetIndices, List<Matrix> Pk,
                                              Matrix visits, Matrix nvec) {
        List<Station> stations = model.getStations();
        List<JobClass> classes = model.getClasses();
        int K = classes.size();
        int M_sub = subsetIndices.length;
        Network iso = new Network(model.getName() + "_FESsub");
        List<Station> nodes = new ArrayList<Station>();
        for (int a = 0; a < M_sub; a++) {
            Station st = stations.get(subsetIndices[a]);
            fesCheckCopyable(st, classes);
            if (st instanceof Delay) {
                nodes.add(new Delay(iso, st.getName()));
            } else if (st instanceof Queue) {
                Queue q = new Queue(iso, st.getName(), ((Queue) st).getSchedStrategy());
                if (!Utils.isInf((double) st.getNumberOfServers())) {
                    q.setNumberOfServers(st.getNumberOfServers());
                }
                if (st.hasFiniteCap()) {
                    q.setCapacity((int) st.getCap());
                }
                nodes.add(q);
            } else {
                line_error(ErrorId.unsupported("Node"), mfilename(new Object() {}),
                        "Unsupported station type " + st.getClass().getSimpleName() + ".");
            }
        }
        List<ClosedClass> isoClasses = new ArrayList<ClosedClass>();
        for (int k = 0; k < K; k++) {
            int ref = 0;
            for (int i = 1; i < M_sub; i++) {
                if (visits.get(i, k) > visits.get(ref, k)) {
                    ref = i;
                }
            }
            isoClasses.add(new ClosedClass(iso, classes.get(k).getName(), (int) Math.round(nvec.get(k)),
                    nodes.get(ref), classes.get(k).getPriority()));
        }
        for (int a = 0; a < M_sub; a++) {
            Queue st = (Queue) stations.get(subsetIndices[a]);
            Queue node = (Queue) nodes.get(a);
            for (int k = 0; k < K; k++) {
                Distribution dist = st.getService(classes.get(k));
                if (dist == null || dist instanceof Disabled) {
                    node.setService(isoClasses.get(k), Disabled.getInstance());
                } else if (st instanceof Delay) {
                    node.setService(isoClasses.get(k), dist);
                } else {
                    double w = 1.0;
                    double par = st.getSchedStrategyPar(classes.get(k));
                    if (par > 0) {
                        w = par;
                    }
                    node.setService(isoClasses.get(k), dist, w);
                }
            }
            if (st.getLimitedLoadDependence() != null && !st.getLimitedLoadDependence().isEmpty()) {
                node.setLimitedLoadDependence(st.getLimitedLoadDependence());
            }
            if (st.getLimitedClassDependence() != null) {
                if (st.getLimitedClassDependencePeak() != null) {
                    node.setLimitedClassDependence(st.getLimitedClassDependence(), st.getLimitedClassDependencePeak());
                } else {
                    node.setLimitedClassDependence(st.getLimitedClassDependence());
                }
            }
            if (st.getLimitedJointDependence() != null) {
                if (st.getLimitedJointDependencePeak() != null) {
                    node.setLimitedJointDependence(st.getLimitedJointDependence(), st.getLimitedJointDependencePeak());
                } else {
                    node.setLimitedJointDependence(st.getLimitedJointDependence());
                }
            }
        }
        jline.lang.RoutingMatrix P = iso.initRoutingMatrix();
        List<Node> isoNodes = iso.getNodes();
        int nNodes = isoNodes.size();
        for (int k = 0; k < K; k++) {
            Matrix Pn = new Matrix(nNodes, nNodes);
            for (int a = 0; a < M_sub; a++) {
                int an = isoNodes.indexOf(nodes.get(a));
                for (int b = 0; b < M_sub; b++) {
                    int bn = isoNodes.indexOf(nodes.get(b));
                    Pn.set(an, bn, Pk.get(k).get(a, b));
                }
            }
            P.set(isoClasses.get(k), isoClasses.get(k), Pn);
        }
        iso.link(P);
        return iso;
    }

    /** Refuse a station whose behaviour the isolated rebuild would not reproduce. */
    private static void fesCheckCopyable(Station station, List<JobClass> classes) {
        String bad = "";
        if (station instanceof Queue) {
            Queue st = (Queue) station;
            if (st.getSchedStrategy() == SchedStrategy.POLLING) {
                bad = "polling";
            } else if (st.getServiceRateFunction() != null) {
                bad = "a pass-and-swap service rate function";
            } else if (st.isHeterogeneous()) {
                bad = "heterogeneous servers";
            } else if (st.hasServerParallelism()) {
                bad = "server parallelism";
            } else if (st.hasImmediateFeedback()) {
                bad = "immediate feedback";
            } else if (st.hasBreakdown()) {
                bad = "breakdowns";
            } else {
                for (int k = 0; k < classes.size(); k++) {
                    JobClass c = classes.get(k);
                    if (st.hasPatience(c) || st.hasBalking(c) || st.hasRetrial(c)) {
                        bad = "impatience, balking or retrial";
                    } else if (st.getSetupTime(c) != null) {
                        bad = "setup times";
                    }
                    if (!bad.isEmpty()) {
                        break;
                    }
                }
            }
        }
        if (!bad.isEmpty()) {
            line_error(ErrorId.unsupported("Structure"), mfilename(new Object() {}), String.format(
                    "Station %s has %s, which the isolated subnetwork rebuilt for options.solver does not"
                            + " carry; aggregate it with a measured options.throughputTable instead.",
                    station.getName(), bad));
        }
    }

    private static int computeTableSize(Matrix cutoffs) {
        int size = 1;
        for (int k = 0; k < cutoffs.getNumCols(); k++) {
            size *= ((int) cutoffs.get(0, k) + 1);
        }
        return size;
    }

    /** Per-population queue lengths and utilizations of the isolated subnetwork. */
    public static final class ConditionalMetrics {
        /** Indexed by the linearized population state; each (M_sub x K). */
        public final List<Matrix> QN;
        /** Indexed by the linearized population state; each (M_sub x K). */
        public final List<Matrix> UN;

        ConditionalMetrics(List<Matrix> QN, List<Matrix> UN) {
            this.QN = QN;
            this.UN = UN;
        }
    }

    /**
     * Per-station queue lengths and utilizations of the isolated subnetwork at
     * every population state. Java port of {@code fes_compute_metrics.m}: exact
     * MVA ({@code pfqn_mvams}) on the Queue stations with the Delay stations
     * folded into Z, then U = X.*L/max(1,mi) for Queue stations and Q = X.*L,
     * U = Q for Delay stations. A solver failure is not caught, as in MATLAB.
     *
     * @param L       (M_sub x K) service demands
     * @param mi      (1 x M_sub) number of servers (Inf for Delay stations)
     * @param isDelay (M_sub) Delay station flags
     * @param cutoffs (1 x K) per-class population cutoffs
     * @return the per-population tables indexed by {@link Ljd#ljd_linearize}
     */
    public static ConditionalMetrics fes_compute_metrics(Matrix L, Matrix mi, boolean[] isDelay, Matrix cutoffs) {
        int M_sub = L.getNumRows();
        int K = L.getNumCols();
        List<Integer> queueIdx = new ArrayList<Integer>();
        List<Integer> delayIdx = new ArrayList<Integer>();
        for (int i = 0; i < M_sub; i++) {
            if (isDelay[i]) {
                delayIdx.add(i);
            } else {
                queueIdx.add(i);
            }
        }
        int M_queue = queueIdx.size();
        Matrix L_queue = new Matrix(M_queue, K);
        Matrix mi_queue = new Matrix(M_queue, 1);
        for (int a = 0; a < M_queue; a++) {
            int i = queueIdx.get(a);
            for (int k = 0; k < K; k++) {
                L_queue.set(a, k, L.get(i, k));
            }
            mi_queue.set(a, 0, mi.get(i));
        }
        Matrix Z = new Matrix(1, K);
        for (int i : delayIdx) {
            for (int k = 0; k < K; k++) {
                Z.set(0, k, Z.get(0, k) + L.get(i, k));
            }
        }

        int tableSize = computeTableSize(cutoffs);
        ArrayList<Matrix> QN = new ArrayList<Matrix>();
        ArrayList<Matrix> UN = new ArrayList<Matrix>();
        for (int idx = 0; idx < tableSize; idx++) {
            QN.add(new Matrix(M_sub, K));
            UN.add(new Matrix(M_sub, K));
        }
        for (int idx = 0; idx < tableSize; idx++) {
            Matrix nvec = Ljd.ljd_delinearize(idx, cutoffs);
            double total = 0;
            for (int k = 0; k < K; k++) total += nvec.get(0, k);
            if (total == 0) {
                continue; // an empty subnetwork holds nothing and serves nothing
            }
            double[] XN = new double[K];
            Matrix QNq = null;
            if (M_queue > 0) {
                Ret.pfqnMVA ret = Pfqn_mvams.pfqn_mvams(new Matrix(1, K), L_queue, nvec, Z,
                        Matrix.ones(M_queue, 1), mi_queue);
                for (int k = 0; k < K; k++) {
                    XN[k] = ret.X.get(k);
                }
                QNq = ret.Q;
            } else {
                for (int k = 0; k < K; k++) {
                    if (nvec.get(0, k) > 0 && Z.get(0, k) > 0) {
                        XN[k] = nvec.get(0, k) / Z.get(0, k);
                    }
                }
            }
            Matrix Q = new Matrix(M_sub, K);
            Matrix U = new Matrix(M_sub, K);
            for (int a = 0; a < M_queue; a++) {
                int i = queueIdx.get(a);
                for (int k = 0; k < K; k++) {
                    Q.set(i, k, QNq.get(a, k));
                    U.set(i, k, XN[k] * L_queue.get(a, k) / Math.max(1.0, mi_queue.get(a, 0)));
                }
            }
            for (int i : delayIdx) {
                for (int k = 0; k < K; k++) {
                    Q.set(i, k, XN[k] * L.get(i, k));
                    U.set(i, k, Q.get(i, k));
                }
            }
            QN.set(idx, Q);
            UN.set(idx, U);
        }
        return new ConditionalMetrics(QN, UN);
    }

    /**
     * Per-station metrics of the ISOLATED subnetwork at every population state.
     *
     * <p>The companion of {@code computeThroughputs}. That returns the aggregate
     * throughput X(n) that becomes the flow-equivalent server's rate, which is
     * all the REDUCED model needs; it is not enough to report the COLLAPSED
     * stations' own metrics. Those are recovered by conditioning on the FES
     * population, E[Q_i] = sum_n P(N_fes = n) * Q_i(n) -- the Chandy-Herzog-Woo
     * hierarchical decomposition, exact when the subnetwork is product-form.
     * This supplies the Q_i(n) and U_i(n) that sum is taken over, indexed by
     * {@code Ljd.ljd_linearize} exactly as the throughput table is, via
     * {@link #fes_compute_metrics} on the isolated (L, mi, isDelay).</p>
     *
     * @param isolatedModel the isolated subnetwork built by the transform
     * @param cutoffs per-class population cutoffs
     * @return the per-population tables
     */
    public static ConditionalMetrics computeConditionalMetrics(Network isolatedModel,
                                                               Matrix cutoffs) {
        IsolatedData d = isolatedData(isolatedModel);
        return fes_compute_metrics(d.L, d.mi, d.isDelay, cutoffs);
    }
}
