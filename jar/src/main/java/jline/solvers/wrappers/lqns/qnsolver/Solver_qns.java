package jline.solvers.wrappers.lqns.qnsolver;

import jline.io.LineExternalException;
import jline.io.ErrorId;
import java.io.File;
import java.util.LinkedHashMap;
import java.util.Map;
import jline.lang.constant.NodeType;

import jline.GlobalConstants;
import jline.VerboseLevel;
import jline.api.sn.SnDeaggregateChainResults;
import jline.api.sn.SnGetDemandsChain;
import jline.io.SysUtils;
import jline.io.Ret;
import jline.lang.NetworkStruct;
import jline.solvers.SolverOptions;
import jline.solvers.wrappers.jmt.SolverJMT;
import jline.solvers.SolverResult;
import jline.util.matrix.Matrix;

/**
 * Core handler for the qnsolver path of SolverLQNS.
 */
public class Solver_qns {
    private final NetworkStruct sn;
    private final SolverOptions options;
    private String actualMethod;

    public Solver_qns(NetworkStruct sn, SolverOptions options) {
        this.sn = sn;
        this.options = options;
        this.actualMethod = (options.method != null) ? options.method : "default";
    }

    public SolverResult solve() {
        int M = sn.nstations;
        int K = sn.nclasses;
        Matrix QN = Matrix.zeros(M, K);
        Matrix UN = Matrix.zeros(M, K);
        Matrix RN = Matrix.zeros(M, K);
        Matrix TN = Matrix.zeros(M, K);
        Matrix AN = Matrix.zeros(M, K);
        Matrix WN = Matrix.zeros(M, K);
        Matrix CN = Matrix.zeros(1, K);
        Matrix XN = Matrix.zeros(1, K);

        actualMethod = (options.method != null) ? options.method : "default";

        if ("conway".equals(options.method)) options.config.multiserver = "conway";
        else if ("reiser".equals(options.method)) options.config.multiserver = "reiser";
        else if ("rolia".equals(options.method)) options.config.multiserver = "rolia";
        else if ("zhou".equals(options.method)) options.config.multiserver = "zhou";
        else if ("suri".equals(options.method)) options.config.multiserver = "suri";
        else if ("schmidt".equals(options.method)) options.config.multiserver = "schmidt";

        String tempDirPath;
        try {
            tempDirPath = SysUtils.lineTempName("qns", false);
        } catch (java.io.IOException ex) {
            throw new RuntimeException("QNS: Cannot allocate temp directory", ex);
        }
        File tempDir = new File(tempDirPath);

        try {
            File modelFile = new File(tempDir, "model.jmva");
            jline.io.LineConsole.step("writing the JMVA model file");
            writeJMVAFile(modelFile);
            File resultFile = new File(tempDir, "result.jmva");
            File logFile = new File(tempDir, "console.out");
            String cmd = buildCommand(modelFile, resultFile, logFile);
            if (GlobalConstants.Verbose == VerboseLevel.DEBUG) {
                System.out.println("SolverLQNS qnsolver command: " + cmd);
            }
            jline.io.LineConsole.step("running the qnsolver binary as a subprocess");
            File devNull = new File(isWindows() ? "NUL" : "/dev/null");
            int exitCode;
            if (isWindows()) {
                Process process = new ProcessBuilder("cmd", "/c", cmd)
                        .directory(tempDir)
                        .redirectOutput(devNull)
                        .redirectError(devNull)
                        .start();
                exitCode = waitBounded(process);
            } else {
                Process process = new ProcessBuilder("sh", "-c", cmd)
                        .directory(tempDir)
                        .redirectOutput(devNull)
                        .redirectError(devNull)
                        .start();
                exitCode = waitBounded(process);
            }
            if (exitCode != 0) {
                String logContent = logFile.exists() ? readFile(logFile) : "No log file";
                throw new LineExternalException(ErrorId.external("LQNS"), "QNS solver failed with exit code: " + exitCode + "\nLog: " + logContent);
            }
            jline.io.LineConsole.step("parsing the qnsolver output");

            ParsedResults parsed = parseResults(resultFile, sn.nchains, logFile);
            Ret.snGetDemands demandResults = SnGetDemandsChain.snGetDemandsChain(sn);
            Matrix Lchain = demandResults.Dchain;
            Matrix STchain = demandResults.STchain;
            Matrix Vchain = demandResults.Vchain;
            Matrix alpha = demandResults.alpha;
            Matrix Xchain = Matrix.zeros(1, sn.nchains);
            for (int c = 0; c < sn.nchains; c++) {
                // sn.refstat is indexed by CLASS, so the chain's reference station comes
                // from SnGetRefstatChain, as writeJMVA and snGetDemandsChain both do.
                // Indexing it with the chain number lands on an unrelated class's reference
                // station once class switching makes the two index spaces differ.
                int refstat = (int) demandResults.refstatchain.get(c, 0);
                double tChainRefstat = parsed.Tchain.get(refstat, c);
                if (tChainRefstat > 0) Xchain.set(0, c, tChainRefstat);
                else {
                    for (int i = 0; i < sn.nstations; i++) {
                        if (Vchain.get(i, c) > 0 && parsed.Tchain.get(i, c) > 0) {
                            Xchain.set(0, c, parsed.Tchain.get(i, c) / Vchain.get(i, c));
                            break;
                        }
                    }
                }
            }
            // The Source is not written to the JMVA file, so qnsolver reports no row for it and its
            // chain throughput read 0: the Source row vanished and every ArvR derived from it was 0.
            for (int c = 0; c < sn.nchains; c++) {
                for (int i = 0; i < sn.nstations; i++) {
                    if (parsed.Tchain.get(i, c) == 0 && Vchain.get(i, c) > 0) {
                        parsed.Tchain.set(i, c, Xchain.get(0, c) * Vchain.get(i, c));
                    }
                }
            }
            Matrix Rchain = parsed.Wchain.copy();
            Rchain.removeNaN();
            for (int i = 0; i < sn.nstations; i++) {
                double servers = sn.nservers.get(i);
                if (!Double.isInfinite(servers) && servers > 1) {
                    for (int c = 0; c < sn.nchains; c++) {
                        parsed.Uchain.set(i, c, parsed.Uchain.get(i, c) / servers);
                    }
                }
            }
            Ret.snDeaggregateChainResults results = SnDeaggregateChainResults.snDeaggregateChainResults(
                    sn, Lchain, null, STchain, Vchain, alpha, parsed.Qchain, parsed.Uchain, Rchain, parsed.Tchain, null, Xchain);
            QN.setTo(results.Q);
            UN.setTo(results.U);
            RN.setTo(results.R);
            TN.setTo(results.T);
            CN.setTo(results.C);
            XN.setTo(results.X);
            WN.setTo(results.R);
        } catch (Exception ex) {
            if (ex instanceof RuntimeException) throw (RuntimeException) ex;
            throw new RuntimeException(ex);
        } finally {
            deleteDirectory(tempDir);
        }
        return result(QN, UN, RN, TN, AN, WN, CN, XN, 0.0, actualMethod, 0);
    }

    private static String readFile(File f) {
        try {
            return new String(java.nio.file.Files.readAllBytes(f.toPath()));
        } catch (java.io.IOException e) {
            // a missing or unreadable qnsolver output parses as no rows, as before
            return "";
        }
    }

    private void writeJMVAFile(File modelFile) {
        SolverJMT.writeJMVA(sn, modelFile.getAbsolutePath(), options);
    }

    private String buildCommand(File modelFile, File resultFile, File logFile) {
        StringBuilder cmd = new StringBuilder();
        cmd.append("qnsolver");
        cmd.append(" -l ").append(modelFile.getAbsolutePath());
        if (hasMultiServer() && options.config.multiserver != null) {
            String ms = options.config.multiserver;
            // suri/schmidt have no -m flag: running without one answered the reiser numbers under their label
            String reason = jline.solvers.wrappers.lqns.SolverLQNS.qnsMultiserverRefusal(sn, ms);
            if (!reason.isEmpty()) {
                throw new jline.io.LineUnsupportedException(jline.io.ErrorId.unsupported("Method"), reason);
            }
            if ("default".equals(ms) || "conway".equals(ms)) {
                cmd.append(" -mconway");
                actualMethod = "conway";
            } else if ("reiser".equals(ms)) {
                cmd.append(" -mreiser");
                actualMethod = "reiser";
            } else if ("rolia".equals(ms)) {
                cmd.append(" -mrolia");
                actualMethod = "rolia";
            } else if ("zhou".equals(ms)) {
                cmd.append(" -mzhou");
                actualMethod = "zhou";
            }
        }
        cmd.append(" -o ").append(resultFile.getAbsolutePath());
        cmd.append(" > ").append(logFile.getAbsolutePath()).append(" 2>&1");
        return cmd.toString();
    }


    private boolean hasMultiServer() {
        for (int i = 0; i < sn.nstations; i++) {
            int servers = (int) sn.nservers.get(i);
            if (servers > 1 && servers != Integer.MAX_VALUE) return true;
        }
        return false;
    }

    private boolean isWindows() {
        return System.getProperty("os.name").toLowerCase().contains("win");
    }

    private ParsedResults parseResults(File resultFile, int nchains, File logFile) {
        Matrix Uchain = new Matrix(sn.nstations, nchains);
        Matrix Qchain = new Matrix(sn.nstations, nchains);
        Matrix Wchain = new Matrix(sn.nstations, nchains);
        Matrix Tchain = new Matrix(sn.nstations, nchains);
        Matrix[] metrics = {Qchain, Wchain, Uchain, Tchain};
        // writeJMVA exports only queues and delays. Source throughput is derived later.
        Map<String, Integer> expected = new LinkedHashMap<>();
        for (int i = 0; i < sn.nstations; i++) {
            int node = (int) sn.stationToNode.get(i);
            NodeType type = sn.nodetype.get(node);
            if (type == NodeType.Queue || type == NodeType.Delay) {
                expected.put(sn.nodenames.get(node), i);
            }
        }
        int stride = nchains == 1 ? 1 : nchains + 1;
        if (!resultFile.exists()) {
            // qnsolver exits 0 on a parse error, so the exit-code branch never fires and its
            // own message is the only evidence of what it rejected. Carry it here or a build
            // that cannot read an <ldstation> reads as an unexplained missing file.
            String logContent = (logFile != null && logFile.exists()) ? readFile(logFile).trim() : "";
            throw new LineExternalException(ErrorId.external("LQNS"), "QNS result file not found: " + resultFile.getAbsolutePath()
                    + (logContent.isEmpty() ? "" : "\nqnsolver said: " + logContent));
        }
        try (java.io.BufferedReader reader = new java.io.BufferedReader(new java.io.FileReader(resultFile))) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.trim().isEmpty()) {
                    continue;
                }
                String[] fields = line.split(",", -1);
                String station = fields[0].trim();
                if ("Station".equals(station) && fields.length > 1 && fields[1].trim().startsWith("$Q")
                        && "$X".equals(fields[fields.length - 1].trim())) {
                    continue;
                }
                int firstValue = fields.length - metrics.length * stride;
                if (firstValue > 1) {
                    // qnsolver writes the station label verbatim, including embedded commas.
                    station = String.join(",", java.util.Arrays.copyOf(fields, firstValue)).trim();
                }
                Integer index = expected.remove(station);
                if (index == null || firstValue < 1) {
                    throw new LineExternalException(ErrorId.external("LQNS"),
                            "Unexpected, duplicate or incomplete qnsolver row: " + line);
                }
                for (int metric = 0; metric < metrics.length; metric++) {
                    for (int col = 0; col < stride; col++) {
                        String field = fields[firstValue + metric * stride + col].trim();
                        // The native solver writes 'inf' for an unbounded queue or response time.
                        double value;
                        if ("inf".equalsIgnoreCase(field) || "infinity".equalsIgnoreCase(field)) {
                            value = Double.POSITIVE_INFINITY;
                        } else {
                            try {
                                value = Double.parseDouble(field);
                            } catch (NumberFormatException e) {
                                throw new LineExternalException(ErrorId.external("LQNS"),
                                        "Invalid qnsolver value '" + field + "' for " + station, e);
                            }
                            if (!Double.isFinite(value)) {
                                throw new LineExternalException(ErrorId.external("LQNS"),
                                        "Invalid qnsolver value '" + field + "' for " + station);
                            }
                        }
                        if (col < nchains) {
                            metrics[metric].set(index, col, value);
                        }
                    }
                }
            }
        } catch (java.io.IOException e) {
            throw new LineExternalException(ErrorId.external("LQNS"), "Cannot read " + resultFile, e);
        }
        if (!expected.isEmpty()) {
            throw new LineExternalException(ErrorId.external("LQNS"),
                    "Missing qnsolver results for stations " + expected.keySet());
        }
        return new ParsedResults(Uchain, Qchain, Wchain, Tchain);
    }

    private boolean deleteDirectory(File dir) {
        if (dir.isDirectory()) {
            File[] children = dir.listFiles();
            if (children != null) for (File child : children) deleteDirectory(child);
        }
        return dir.delete();
    }

    private static final class ParsedResults {
        final Matrix Uchain;
        final Matrix Qchain;
        final Matrix Wchain;
        final Matrix Tchain;
        ParsedResults(Matrix Uchain, Matrix Qchain, Matrix Wchain, Matrix Tchain) {
            this.Uchain = Uchain; this.Qchain = Qchain; this.Wchain = Wchain; this.Tchain = Tchain;
        }
    }

    /** A SolverResult carrying the given averages, runtime, method label and iteration count. */
    static SolverResult result(Matrix QN, Matrix UN, Matrix RN, Matrix TN, Matrix AN, Matrix WN,
                               Matrix CN, Matrix XN, double runtime, String method, int iter) {
        SolverResult r = new SolverResult();
        r.QN = QN;
        r.UN = UN;
        r.RN = RN;
        r.TN = TN;
        r.AN = AN;
        r.WN = WN;
        r.CN = CN;
        r.XN = XN;
        r.runtime = runtime;
        r.method = method;
        r.iter = iter;
        return r;
    }

    /**
     * Waits for qnsolver, bounded by the remaining armed budget plus a 30 s
     * grace when one is armed. qnsolver has no cooperative stop and writes no
     * interim result, so a kill raises LINE:numerical:Timeout.
     */
    private static int waitBounded(Process process) throws InterruptedException {
        double remaining = jline.util.LineTimeout.remaining();
        if (Double.isInfinite(remaining)) {
            return process.waitFor();
        }
        long millis = (long) Math.ceil((Math.max(remaining, 0.0) + 30.0) * 1000.0);
        if (!process.waitFor(millis, java.util.concurrent.TimeUnit.MILLISECONDS)) {
            process.destroyForcibly();
            throw jline.util.LineTimeout.timeoutError("qnsolver overran the wall-clock time budget "
                    + "(options.timeout) and was killed; it wrote no results.");
        }
        return process.exitValue();
    }
}
