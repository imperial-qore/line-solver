/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.sn;

import java.util.Map;
import java.util.function.DoubleUnaryOperator;

import org.apache.commons.math3.complex.Complex;

import jline.api.mam.Map_pie;
import jline.lang.JobClass;
import jline.lang.NetworkStruct;
import jline.lang.constant.ProcessType;
import jline.lang.nodes.Station;
import jline.util.SerializableFunction;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

/**
 * LST of the class-1 renewal law of a station, or null if it is not renewal.
 *
 * <p>Returns a handle LA(s) = E[exp(-s A)] for the class-1 law A of station
 * IST (the interarrival time of a Source, the service time of any other
 * station) when successive draws are independent and identically distributed,
 * and null otherwise. A Markovian process {D0, D1} is renewal when D1 has rank
 * one (a PH renewal process); then A is PH with initial vector the
 * arrival-epoch law pie = map_pie({D0,D1}) and LA(s) = pie (sI - D0)^-1 D1 1.
 * A non-Markovian law is taken from sn.lst when it holds a handle there. A MAP
 * with correlated draws returns null, since the GI/M/c closed form
 * (Qsys_gimc) needs independent interarrival times.
 *
 * <p>Java twin of {@code matlab/src/api/sn/sn_renewal_lst.m}.
 */
public final class SnRenewalLst {

    private SnRenewalLst() {}

    /**
     * @param sn  the network struct
     * @param ist the station index (0-based)
     * @return the real LST of the class-1 renewal law, or null
     */
    public static DoubleUnaryOperator snRenewalLst(NetworkStruct sn, int ist) {
        Station st = sn.stations.get(ist);
        JobClass jc = sn.jobclasses.get(0);
        ProcessType pt = null;
        if (sn.procid != null && sn.procid.get(st) != null) {
            pt = sn.procid.get(st).get(jc);
        }
        if (pt != null && ProcessType.isMarkovian(pt)) {
            MatrixCell ph = null;
            if (sn.proc != null && sn.proc.get(st) != null) {
                ph = sn.proc.get(st).get(jc);
            }
            if (ph != null && ph.size() >= 2 && ph.get(0) != null && ph.get(1) != null) {
                final Matrix D0 = ph.get(0);
                final Matrix D1 = ph.get(1);
                if (D0.getNumRows() == D0.getNumCols() && D0.getNumRows() == D1.getNumRows()
                        && D0.getNumCols() == D1.getNumCols() && !D0.hasNaN() && D1.rank() <= 1) {
                    final int n = D0.getNumRows();
                    final Matrix pie = Map_pie.map_pie(D0, D1);
                    final Matrix e1 = D1.mult(Matrix.ones(n, 1));
                    return new DoubleUnaryOperator() {
                        @Override
                        public double applyAsDouble(double s) {
                            Matrix A = Matrix.eye(n).scale(s).sub(D0);
                            Matrix x = A.leftMatrixDivide(e1);
                            double v = 0.0;
                            for (int i = 0; i < n; i++) {
                                v += pie.get(i) * x.get(i);
                            }
                            return v;
                        }
                    };
                }
            }
            return null;
        }
        if (sn.lst != null) {
            Map<JobClass, SerializableFunction<Complex, Complex>> inner = sn.lst.get(st);
            if (inner != null && inner.get(jc) != null) {
                final SerializableFunction<Complex, Complex> h = inner.get(jc);
                return new DoubleUnaryOperator() {
                    @Override
                    public double applyAsDouble(double s) {
                        return h.apply(new Complex(s, 0.0)).getReal();
                    }
                };
            }
        }
        return null;
    }
}
