package jline.lib.qmam;

import jline.util.matrix.Matrix;

/**
 * Result of MAP/M/c queue analysis.
 */
public final class MAPMcResult {
    public final Matrix queueLength;
    public final Matrix waitAlpha; // nullable
    public final Matrix Smat;      // nullable
    public final double meanL;     // closed form, not truncated like queueLength
    public final double meanLq;

    public MAPMcResult(Matrix queueLength, Matrix waitAlpha, Matrix Smat, double meanL, double meanLq) {
        this.queueLength = queueLength;
        this.waitAlpha = waitAlpha;
        this.Smat = Smat;
        this.meanL = meanL;
        this.meanLq = meanLq;
    }

    public Matrix getQueueLength() { return queueLength; }
    public Matrix getWaitAlpha() { return waitAlpha; }
    public Matrix getSmat() { return Smat; }
    public double getMeanL() { return meanL; }
    public double getMeanLq() { return meanLq; }
}
