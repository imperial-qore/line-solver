package jline.lib.qmam;

import java.util.List;

import jline.util.matrix.Matrix;

/**
 * Per-type and overall queue length, waiting time and sojourn time distributions of the
 * discrete-time MMAP[K]/PH[K]/1/FCFS queue. Every distribution is a 1 x n row vector, entry i
 * being the probability of the value i (queue length, or number of slots).
 */
public final class DTMMAPKPHK1Result {
    public final List<Matrix> ql;
    public final Matrix qlT;
    public final List<Matrix> wait;
    public final Matrix waitT;
    public final List<Matrix> soj;
    public final Matrix sojT;

    public DTMMAPKPHK1Result(List<Matrix> ql, Matrix qlT, List<Matrix> wait, Matrix waitT,
                             List<Matrix> soj, Matrix sojT) {
        this.ql = ql;
        this.qlT = qlT;
        this.wait = wait;
        this.waitT = waitT;
        this.soj = soj;
        this.sojT = sojT;
    }

    public List<Matrix> getQl() { return ql; }
    public Matrix getQlT() { return qlT; }
    public List<Matrix> getWait() { return wait; }
    public Matrix getWaitT() { return waitT; }
    public List<Matrix> getSoj() { return soj; }
    public Matrix getSojT() { return sojT; }
}
