package jline.api.trace;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeSet;

import jline.util.matrix.Matrix;

public final class Mtrace_backward_moment {
    private Mtrace_backward_moment() {}

    /**
     * Backward moments of a marked trace with the MATLAB default NORM = 1
     * (the 3-argument form of mtrace_backward_moment.m): each class moment is
     * divided by the class probability.
     *
     * @param T      inter-arrival times
     * @param A      class marks
     * @param orders moment orders
     * @return matrix B(c,i), classes in ascending mark order
     */
    public static Matrix mtrace_backward_moment(double[] T, int[] A, int[] orders) {
        return mtrace_backward_moment(T, A, orders, 1);
    }

    /**
     * Backward moments of a marked trace as defined by the MATLAB reference
     * (m3a/mtrace/mtrace_backward_moment.m): B(c,i) = E[T^k ; mark = c], divided by
     * the class probability when norm is nonzero.
     *
     * @param T      inter-arrival times
     * @param A      class marks
     * @param orders moment orders
     * @param norm   0 for the unnormalized moments, 1 to divide by the class probability
     * @return matrix B(c,i), classes in ascending mark order
     */
    public static Matrix mtrace_backward_moment(double[] T, int[] A, int[] orders, int norm) {
        TreeSet<Integer> uniq = new TreeSet<Integer>();
        for (int v : A) {
            uniq.add(v);
        }
        Integer[] marks = uniq.toArray(new Integer[0]);
        double[][] M = new double[marks.length][orders.length];
        for (int j = 0; j < orders.length; j++) {
            for (int c = 0; c < marks.length; c++) {
                double sum = 0.0;
                int count = 0;
                for (int i = 0; i < T.length; i++) {
                    if (A[i] == marks[c].intValue()) {
                        sum += Math.pow(T[i], orders[j]);
                        count++;
                    }
                }
                M[c][j] = sum / T.length;
                if (norm != 0) {
                    M[c][j] = M[c][j] * T.length / count;
                }
            }
        }
        return new Matrix(M);
    }

    /**
     * Computes conditional backward moments given the forward recurrence time.
     */
    public static double mtrace_backward_moment_conditional(double[] interArrivalTimes, int[] classLabels,
                                                             int conditioningClass, int order) {
        List<Double> conditionalBackwardTimes = new ArrayList<Double>();
        double cumulativeTime = 0.0;
        Map<Integer, List<Double>> classArrivalTimes = new HashMap<Integer, List<Double>>();

        for (int i = 0; i < interArrivalTimes.length; i++) {
            cumulativeTime += interArrivalTimes[i];
            int currentClass = classLabels[i];

            List<Double> existing = classArrivalTimes.get(Integer.valueOf(currentClass));
            if (existing == null) {
                existing = new ArrayList<Double>();
                classArrivalTimes.put(Integer.valueOf(currentClass), existing);
            }
            existing.add(Double.valueOf(cumulativeTime));
        }

        List<Double> conditioningArrivals = classArrivalTimes.get(Integer.valueOf(conditioningClass));
        if (conditioningArrivals == null) {
            return 0.0;
        }

        for (int ci = 0; ci < conditioningArrivals.size(); ci++) {
            double conditioningTime = conditioningArrivals.get(ci).doubleValue();
            for (Map.Entry<Integer, List<Double>> entry : classArrivalTimes.entrySet()) {
                int classIdx = entry.getKey().intValue();
                List<Double> arrivalTimes = entry.getValue();
                if (classIdx != conditioningClass) {
                    Double recentArrival = null;
                    for (int k = 0; k < arrivalTimes.size(); k++) {
                        double t = arrivalTimes.get(k).doubleValue();
                        if (t < conditioningTime) {
                            if (recentArrival == null || t > recentArrival.doubleValue()) {
                                recentArrival = Double.valueOf(t);
                            }
                        }
                    }
                    if (recentArrival != null) {
                        conditionalBackwardTimes.add(Double.valueOf(conditioningTime - recentArrival.doubleValue()));
                    }
                }
            }
        }

        if (conditionalBackwardTimes.isEmpty()) {
            return 0.0;
        }

        if (order == 1) {
            double sum = 0.0;
            for (int i = 0; i < conditionalBackwardTimes.size(); i++) {
                sum += conditionalBackwardTimes.get(i).doubleValue();
            }
            return sum / conditionalBackwardTimes.size();
        } else {
            double sum = 0.0;
            for (int i = 0; i < conditionalBackwardTimes.size(); i++) {
                sum += Math.pow(conditionalBackwardTimes.get(i).doubleValue(), (double) order);
            }
            return sum / conditionalBackwardTimes.size();
        }
    }
}
