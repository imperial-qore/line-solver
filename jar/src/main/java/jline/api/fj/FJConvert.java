/**
 * @file Convert LINE distributions to FJ_codes format
 *
 * @since LINE 3.0
 */
package jline.api.fj;

import java.util.ArrayList;
import java.util.List;

import jline.api.mam.Map_lambda;
import jline.api.mam.Map_pie;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.NodeType;
import jline.lang.constant.ProcessType;
import jline.lang.nodes.Station;
import jline.lib.fjcodes.FJArrival;
import jline.lib.fjcodes.FJService;
import jline.util.Pair;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import static jline.io.InputOutput.line_warning;

import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
public final class FJConvert {
    private FJConvert() {}

    /**
     * Extract Fork-Join parameters from network structure (port of MATLAB
     * fj_extract_params): the arrival MAP of every class is read from the
     * station of the Source node, the service PH from the station of the first
     * parallel queue (all queues are homogeneous), both converted with
     * {@link #fj_dist2fj}. A class whose arrival rate is not below its service
     * rate raises a warning, as in MATLAB.
     *
     * @param sn     network structure (after sn_nonmarkov_toph conversion)
     * @param fjInfo FJ topology info from {@link FJValidation#isHomogeneous}
     * @return the per-class arrival and service descriptors
     */
    public static Pair<List<FJArrival>, List<FJService>> extractFJParams(NetworkStruct sn, FJInfo fjInfo) {
        List<FJArrival> arrivals = new ArrayList<FJArrival>();
        List<FJService> services = new ArrayList<FJService>();

        // Find Source node to extract arrival process (take the first source)
        int sourceIdx = -1;
        for (int i = 0; i < sn.nnodes; i++) {
            if (sn.nodetype.get(i) == NodeType.Source) {
                sourceIdx = i;
                break;
            }
        }
        if (sourceIdx < 0) {
            throw new IllegalArgumentException("No Source node found in network.");
        }
        int sourceStat = (int) sn.nodeToStation.get(sourceIdx);
        Station sourceStation = sn.stations.get(sourceStat);

        int firstQueue = fjInfo.getQueueIndices()[0];
        int firstQueueStat = (int) sn.nodeToStation.get(firstQueue);
        Station queueStation = sn.stations.get(firstQueueStat);

        for (int r = 0; r < sn.nclasses; r++) {
            JobClass jobClassR = sn.jobclasses.get(r);

            // ===== ARRIVAL PROCESS =====
            MatrixCell arrivalMAP = (sn.proc != null && sn.proc.get(sourceStation) != null)
                    ? sn.proc.get(sourceStation).get(jobClassR) : null;
            if (!isValidProc(arrivalMAP)) {
                throw new IllegalArgumentException(String.format(
                        "Source has no valid arrival process for class %d.", r + 1));
            }
            FJArrival arrival = fj_dist2fj_arrival(arrivalMAP, sn, sourceStat, r);
            arrivals.add(arrival);

            // ===== SERVICE PROCESS =====
            MatrixCell serviceMAP = (sn.proc != null && sn.proc.get(queueStation) != null)
                    ? sn.proc.get(queueStation).get(jobClassR) : null;
            if (!isValidProc(serviceMAP)) {
                throw new IllegalArgumentException(String.format(
                        "Queue %d has no valid service process for class %d.", firstQueue + 1, r + 1));
            }
            FJService service = fj_dist2fj_service(serviceMAP, sn, firstQueueStat, r);
            services.add(service);

            // ===== STABILITY CHECK ===== (MATLAB warns, it does not stop)
            if (arrival.lambda >= service.mu) {
                line_warning("fj_extract_params", "Class %d may be unstable: arrival rate (%.4f) >= service rate (%.4f). "
                        + "FJ_codes requires stable systems (rho = lambda/mu < 1).", r + 1, arrival.lambda, service.mu);
            }
        }

        return new Pair<List<FJArrival>, List<FJService>>(arrivals, services);
    }

    private static boolean isValidProc(MatrixCell ph) {
        return ph != null && ph.size() >= 2 && ph.get(0) != null && ph.get(1) != null
                && !ph.get(0).isEmpty() && !Double.isNaN(ph.get(0).get(0, 0));
    }

    /**
     * Convert a LINE MAP representation {D0, D1} to FJ_codes format (port of
     * MATLAB fj_dist2fj). Supported laws are Exp, 2-phase HyperExp, 2-phase
     * Erlang and (arrivals only) 2-state MAP; more than 2 phases or any other
     * process type is an error.
     *
     * @param lineMAP  LINE MAP representation {D0, D1}
     * @param distType "arrival" or "service"
     * @param sn       network structure (for the process type)
     * @param ist      station index
     * @param r        class index
     * @return an {@link FJArrival} for "arrival", an {@link FJService} otherwise
     */
    public static Object fj_dist2fj(MatrixCell lineMAP, String distType, NetworkStruct sn, int ist, int r) {
        if ("arrival".equals(distType)) {
            return fj_dist2fj_arrival(lineMAP, sn, ist, r);
        }
        return fj_dist2fj_service(lineMAP, sn, ist, r);
    }

    /** The "arrival" branch of {@link #fj_dist2fj}. */
    public static FJArrival fj_dist2fj_arrival(MatrixCell lineMAP, NetworkStruct sn, int ist, int r) {
        ProcessType procType = procTypeOf(sn, ist, r);
        Matrix D0 = lineMAP.get(0);
        Matrix D1 = lineMAP.get(1);
        int nPhases = D0.getNumRows();
        if (nPhases > 2) {
            throw new LineUnsupportedException(ErrorId.unsupported("Distribution"), String.format(
                    "FJ_codes only supports distributions with at most 2 phases. Found %d phases.", nPhases));
        }
        double lambda = Map_lambda.map_lambda(D0, D1);

        // Arrival choice: 1=Exp, 2=HE2, 3=ER2, 4=MAP2
        int arrChoice;
        if (procType == ProcessType.EXP) {
            arrChoice = 1;
        } else if (procType == ProcessType.HYPEREXP && nPhases == 2) {
            arrChoice = 2;
        } else if (procType == ProcessType.ERLANG && nPhases == 2) {
            arrChoice = 3;
        } else if (procType == ProcessType.MAP && nPhases == 2) {
            arrChoice = 4;
        } else {
            throw new LineUnsupportedException(ErrorId.unsupported("Distribution"), String.format(
                    "Unsupported arrival distribution type: %s with %d phases.", String.valueOf(procType), nPhases));
        }
        return new FJArrival(lambda, D0, D1, arrChoice);
    }

    /** The "service" branch of {@link #fj_dist2fj}. */
    public static FJService fj_dist2fj_service(MatrixCell lineMAP, NetworkStruct sn, int ist, int r) {
        ProcessType procType = procTypeOf(sn, ist, r);
        Matrix D0 = lineMAP.get(0);
        Matrix D1 = lineMAP.get(1);
        int nPhases = D0.getNumRows();
        if (nPhases > 2) {
            throw new LineUnsupportedException(ErrorId.unsupported("Distribution"), String.format(
                    "FJ_codes only supports distributions with at most 2 phases. Found %d phases.", nPhases));
        }
        double lambda = Map_lambda.map_lambda(D0, D1);

        // The initial distribution for service is the stationary distribution
        Matrix pie = Map_pie.map_pie(D0, D1);
        Matrix St = D0.scale(-1.0).mult(Matrix.ones(nPhases, 1)); // exit vector
        // FJService.tau_st is a COLUMN in this port (FJ_codes keeps a row): BuildSA, FJStateSpace,
        // BuildServiceH and ReturnRT1 all read it as one
        Matrix tau = new Matrix(nPhases, 1);
        for (int i = 0; i < nPhases; i++) {
            tau.set(i, 0, pie.get(i));
        }

        // Service choice: 1=Exp, 2=HE2, 3=ER2
        int serChoice;
        if (procType == ProcessType.EXP) {
            serChoice = 1;
        } else if (procType == ProcessType.HYPEREXP && nPhases == 2) {
            serChoice = 2;
        } else if (procType == ProcessType.ERLANG && nPhases == 2) {
            serChoice = 3;
        } else {
            throw new LineUnsupportedException(ErrorId.unsupported("Distribution"), String.format(
                    "Unsupported service distribution type: %s with %d phases.", String.valueOf(procType), nPhases));
        }
        return new FJService(lambda, D0, St, tau, serChoice);
    }

    private static ProcessType procTypeOf(NetworkStruct sn, int ist, int r) {
        Station station = sn.stations.get(ist);
        JobClass jobClass = sn.jobclasses.get(r);
        return (sn.procid != null && sn.procid.get(station) != null) ? sn.procid.get(station).get(jobClass) : null;
    }

    /**
     * Convert LINE MAP to FJ arrival format
     */
    public static FJArrival convertToFJArrival(Matrix D0, Matrix D1) {
        int n = D0.getNumRows();

        double lambda = Map_lambda.map_lambda(D0, D1);

        return new FJArrival(lambda, D0, D1, (n == 1) ? 1 : 2);
    }

    /**
     * Convert LINE PH to FJ service format
     */
    public static FJService convertToFJService(Matrix S, Matrix s, Matrix tau) {
        int n = S.getNumRows();

        Matrix negSinv = S.scale(-1.0).inv();
        Matrix ones = Matrix.ones(n, 1);
        Matrix tauRow = tau.getNumRows() == 1 ? tau : tau.transpose();
        double meanServiceTime = tauRow.mult(negSinv).mult(ones).get(0, 0);
        double mu = 1.0 / meanServiceTime;

        // FJService.tau_st is a column
        return new FJService(mu, S, s, tauRow.transpose(), (n == 1) ? 1 : 2);
    }

    /**
     * Convert LINE process cell {D0, D1} to FJ service format.
     */
    public static FJService convertToFJServiceFromProc(MatrixCell proc) {
        Matrix D0 = proc.get(0);
        Matrix D1 = proc.get(1);
        int n = D0.getNumRows();

        Matrix ones = Matrix.ones(n, 1);
        Matrix s = D0.scale(-1.0).mult(ones);

        Matrix tau = Map_pie.map_pie(D0, D1);

        Matrix negSinv = D0.scale(-1.0).inv();
        double meanServiceTime = tau.mult(negSinv).mult(ones).get(0, 0);
        double mu = 1.0 / meanServiceTime;

        // map_pie returns a row; FJService.tau_st is a column
        return new FJService(mu, D0, s, tau.transpose(), (n == 1) ? 1 : 2);
    }
}
