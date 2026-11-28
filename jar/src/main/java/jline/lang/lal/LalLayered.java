package jline.lang.lal;

import jline.lang.constant.SchedStrategy;
import jline.lang.layered.Activity;
import jline.lang.layered.Entry;
import jline.lang.layered.LayeredNetwork;
import jline.lang.layered.Processor;
import jline.lang.layered.Task;
import jline.lang.processes.Exp;

import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * Experimental declarations for the introductory layered model (Python
 * {@code line_solver.lal.layered}). Declarations: {@code processor NAME MULT
 * SCHED}, {@code task NAME MULT SCHED PROCESSOR}, {@code think TASK MEAN},
 * {@code entry NAME TASK}, {@code activity NAME TASK MEAN}, {@code bind ACT
 * ENTRY}, {@code call ACT ENTRY MEAN}, {@code reply ACT ENTRY}.
 */
public final class LalLayered {
    private LalLayered() {}

    /** Python {@code build_layered(text)}. */
    public static LayeredNetwork buildLayered(String text) {
        List<Object[]> rows = LalShlex.rows(text, false);
        if (rows.isEmpty() || ((String[]) rows.get(0)[1]).length != 2
                || !((String[]) rows.get(0)[1])[0].equals("layered")) {
            throw new IllegalArgumentException("expected layered NAME");
        }
        LayeredNetwork model = new LayeredNetwork(((String[]) rows.get(0)[1])[1]);
        Map<String, Object> objects = new HashMap<String, Object>();
        for (Object[] row : rows.subList(1, rows.size())) {
            int line = (Integer) row[0];
            String[] w = (String[]) row[1];
            try {
                if (w[0].equals("processor") && w.length == 4) {
                    objects.put(w[1], new Processor(model, w[1], LalShlex.toInt(w[2]),
                            LalShlex.enumAttr(SchedStrategy.class, w[3])));
                } else if (w[0].equals("task") && w.length == 5) {
                    Task t = new Task(model, w[1], multiplicity(w[2]), LalShlex.enumAttr(SchedStrategy.class, w[3]));
                    objects.put(w[1], t.on(get(objects, w[4], Processor.class)));
                } else if (w[0].equals("think") && w.length == 3) {
                    get(objects, w[1], Task.class).setThinkTime(Exp.fitMean(LalShlex.toFloat(w[2])));
                } else if (w[0].equals("entry") && w.length == 3) {
                    objects.put(w[1], new Entry(model, w[1]).on(get(objects, w[2], Task.class)));
                } else if (w[0].equals("activity") && w.length == 4) {
                    Activity a = new Activity(model, w[1], Exp.fitMean(LalShlex.toFloat(w[3])));
                    objects.put(w[1], a.on(get(objects, w[2], Task.class)));
                } else if (w[0].equals("bind") && w.length == 3) {
                    get(objects, w[1], Activity.class).boundTo(get(objects, w[2], Entry.class));
                } else if (w[0].equals("call") && w.length == 4) {
                    get(objects, w[1], Activity.class).synchCall(get(objects, w[2], Entry.class), LalShlex.toFloat(w[3]));
                } else if (w[0].equals("reply") && w.length == 3) {
                    get(objects, w[1], Activity.class).repliesTo(get(objects, w[2], Entry.class));
                } else {
                    throw new IllegalArgumentException("unknown or invalid declaration");
                }
            } catch (IllegalArgumentException e) {
                throw new IllegalArgumentException("line " + line + ": " + e.getMessage(), e);
            }
        }
        // LAL admits Markovian specifications only (LINE:unsupported:NonMarkovian)
        LalMarkov.checkLayered(model);
        return model;
    }

    /**
     * Python passes {@code float(token)} to Task; the JAR Task takes an int, so
     * {@code inf} maps to {@link Integer#MAX_VALUE} (the JAR convention for an
     * infinite-server task) and a finite value must be integral.
     */
    private static int multiplicity(String token) {
        double v = LalShlex.toFloat(token);
        if (Double.isInfinite(v) && v > 0) return Integer.MAX_VALUE;
        if (Double.isNaN(v) || v != Math.rint(v) || v < 0 || v > Integer.MAX_VALUE) {
            throw new IllegalArgumentException("task multiplicity must be a non-negative integer or inf, got " + token);
        }
        return (int) v;
    }

    private static <T> T get(Map<String, Object> objects, String name, Class<T> type) {
        Object o = objects.get(name);
        if (o == null) throw LalShlex.keyError(name);
        if (!type.isInstance(o)) {
            throw new IllegalArgumentException(LalParser.pyRepr(name) + " is a " + o.getClass().getSimpleName()
                    + ", not a " + type.getSimpleName());
        }
        return type.cast(o);
    }
}
