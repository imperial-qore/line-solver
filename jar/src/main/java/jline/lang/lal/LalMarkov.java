package jline.lang.lal;

import jline.io.ErrorId;
import jline.io.LineUnsupportedException;
import jline.lang.Element;
import jline.lang.Environment;
import jline.lang.JobClass;
import jline.lang.Model;
import jline.lang.Network;
import jline.lang.NetworkStruct;
import jline.lang.Region;
import jline.lang.layered.ItemEntry;
import jline.lang.layered.LayeredNetwork;
import jline.lang.layered.LayeredNetworkElement;
import jline.lang.nodes.Cache;
import jline.lang.nodes.Fork;
import jline.lang.nodes.Node;
import jline.lang.nodes.Place;
import jline.lang.nodes.Source;
import jline.lang.processes.APH;
import jline.lang.processes.Cox2;
import jline.lang.processes.Coxian;
import jline.lang.processes.DMAP;
import jline.lang.processes.Disabled;
import jline.lang.processes.DiscreteDistribution;
import jline.lang.processes.Distribution;
import jline.lang.processes.Erlang;
import jline.lang.processes.Exp;
import jline.lang.processes.HyperExp;
import jline.lang.processes.Immediate;
import jline.lang.processes.MAP;
import jline.lang.processes.ME;
import jline.lang.processes.MMDP;
import jline.lang.processes.MMPP2;
import jline.lang.processes.MarkedMAP;
import jline.lang.processes.MarkedMMPP;
import jline.lang.processes.PH;
import jline.lang.processes.RAP;
import jline.lang.processes.Replayer;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import java.lang.reflect.Array;
import java.lang.reflect.Field;
import java.lang.reflect.Modifier;
import java.util.ArrayList;
import java.util.Collection;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;

/**
 * Markovian admission check for LAL compositions (Python {@code lal/markov.py}).
 *
 * <p>LAL captures the Markovian models LINE can declare, and nothing else. Every
 * law that reaches a composition, declared by hand or carried by an embedded
 * LINE object, is classified here, and anything outside the accepted set is
 * refused with {@code LINE:unsupported:NonMarkovian} rather than fitted.
 *
 * <p>The accepted set is explicit and deliberately narrower than
 * {@code ProcessType.isMarkovian}, which also admits ME and RAP
 * (matrix-exponential laws with no CTMC representation in general), DMAP
 * (discrete time) and the time-inhomogeneous marked schedules. Classification
 * reads the declared distribution object, never {@code sn.proc}, which stores
 * an Erlang mean-fit of non-Markovian laws.
 */
public final class LalMarkov {
    /** The error id of every refusal. */
    public static final String ERROR_ID = "LINE:unsupported:NonMarkovian";

    private LalMarkov() {}

    /** Short readable name of a law for refusal messages. */
    public static String lawName(Object dist) {
        return dist.getClass().getSimpleName();
    }

    /**
     * Classify one law as {@code timed}, {@code immediate} or {@code disabled};
     * any law outside the accepted set is refused.
     */
    public static String classify(Distribution dist) {
        if (dist instanceof Immediate) return "immediate";
        if (dist instanceof Disabled) return "disabled";
        // ME (with CME), RAP, DMAP and MMDP subclass Markovian but are refused
        if (dist instanceof ME || dist instanceof RAP || dist instanceof DMAP || dist instanceof MMDP) {
            throw refusal(dist, null);
        }
        if (dist instanceof Exp || dist instanceof Erlang || dist instanceof HyperExp || dist instanceof PH
                || dist instanceof APH || dist instanceof Coxian || dist instanceof Cox2 || dist instanceof MAP
                || dist instanceof MMPP2 || dist instanceof MarkedMAP || dist instanceof MarkedMMPP) {
            return "timed";
        }
        throw refusal(dist, null);
    }

    /** Classify {@code dist} and name {@code where} in the refusal when it is refused. */
    public static String checkMarkovian(Distribution dist, String where) {
        try {
            return classify(dist);
        } catch (LineUnsupportedException exc) {
            throw refusal(dist, where);
        }
    }

    private static LineUnsupportedException refusal(Object dist, String where) {
        String place = where == null || where.isEmpty() ? "" : " at " + where;
        return new LineUnsupportedException(ErrorId.unsupported("NonMarkovian"),
                "LAL admits only Markovian specifications; " + lawName(dist) + place + " is not Markovian "
                        + "(accepted: Exp, Erlang, HyperExp, PH, APH, Coxian, Cox2, MAP, MMPP, MMPP2, BMAP, "
                        + "MMAP, MarkedMMPP, MPH, Immediate, Disabled).");
    }

    private static LineUnsupportedException unsupported(String message) {
        return new LineUnsupportedException(ErrorId.unsupported("NonMarkovian"), message);
    }

    /** A law found in an object: its path and the distribution. */
    public static final class Found {
        public final String path;
        public final Distribution dist;

        Found(String path, Distribution dist) {
            this.path = path;
            this.dist = dist;
        }
    }

    /**
     * Every distribution an object holds, through its fields and the plain
     * containers and holder objects they reference. Model objects (nodes,
     * classes, networks, layered elements) are not descended into: each is
     * walked from its own entry so that back-references do not loop.
     */
    public static List<Found> objectLaws(Object obj, String prefix) {
        List<Found> out = new ArrayList<Found>();
        IdentityHashMap<Object, Boolean> seen = new IdentityHashMap<Object, Boolean>();
        seen.put(obj, Boolean.TRUE);
        for (Class<?> c = obj.getClass(); c != null && c != Object.class; c = c.getSuperclass()) {
            for (Field f : c.getDeclaredFields()) {
                if (Modifier.isStatic(f.getModifiers()) || f.isSynthetic()) continue;
                walk(read(f, obj), prefix + "." + f.getName(), out, 0, seen);
            }
        }
        return out;
    }

    private static Object read(Field f, Object obj) {
        try {
            f.setAccessible(true);
            return f.get(obj);
        } catch (Exception e) {
            return null;
        }
    }

    private static boolean isModelObject(Object v) {
        return v instanceof Node || v instanceof JobClass || v instanceof Model || v instanceof LayeredNetworkElement
                || v instanceof Region || v instanceof NetworkStruct || v instanceof Matrix || v instanceof MatrixCell
                || v instanceof jline.lang.processes.Process;
    }

    private static String keyLabel(Object key) {
        if (key instanceof Element) return ((Element) key).getName();
        if (key instanceof Model) return ((Model) key).getName();
        return String.valueOf(key);
    }

    private static void walk(Object value, String path, List<Found> out, int depth, IdentityHashMap<Object, Boolean> seen) {
        if (value == null || depth > 6 || seen.containsKey(value)) return;
        if (value instanceof Distribution) {
            out.add(new Found(path, (Distribution) value));
            return;
        }
        Class<?> cls = value.getClass();
        if (value instanceof Map) {
            seen.put(value, Boolean.TRUE);
            for (Map.Entry<?, ?> e : ((Map<?, ?>) value).entrySet()) {
                walk(e.getValue(), path + "[" + keyLabel(e.getKey()) + "]", out, depth + 1, seen);
            }
            return;
        }
        if (value instanceof Collection) {
            seen.put(value, Boolean.TRUE);
            int i = 0;
            for (Object item : (Collection<?>) value) walk(item, path + "[" + (i++) + "]", out, depth + 1, seen);
            return;
        }
        if (cls.isArray()) {
            if (cls.getComponentType().isPrimitive()) return;
            seen.put(value, Boolean.TRUE);
            for (int i = 0; i < Array.getLength(value); i++) walk(Array.get(value, i), path + "[" + i + "]", out, depth + 1, seen);
            return;
        }
        // holder objects of the model (service and input sections, node parameters):
        // jline classes that are not model objects, enums, lambdas or synthetic
        if (isModelObject(value) || cls.isEnum() || cls.isSynthetic() || cls.getName().contains("$$")
                || !cls.getName().startsWith("jline.")) {
            return;
        }
        seen.put(value, Boolean.TRUE);
        for (Class<?> c = cls; c != null && c != Object.class; c = c.getSuperclass()) {
            for (Field f : c.getDeclaredFields()) {
                if (Modifier.isStatic(f.getModifiers()) || f.isSynthetic()) continue;
                walk(read(f, value), path + "." + f.getName(), out, depth + 1, seen);
            }
        }
    }

    /**
     * Refuse a {@code Network} holding any non-Markovian specification (Python
     * {@code check_network}). Every node and job class is walked, so service,
     * arrival, setup, delay-off, patience, retrial, switchover, breakdown,
     * heterogeneous-server and Petri-net mode laws are all covered without
     * naming each field. Batch arrivals and fluid places are refused as well.
     */
    public static void checkNetwork(Network network) {
        checkNetwork(network, null);
    }

    /** {@link #checkNetwork(Network)} naming the network {@code where} in messages. */
    public static void checkNetwork(Network network, String where) {
        String label = where != null ? where : (network.getName() != null ? network.getName() : "Network");
        for (Node node : network.getNodes()) {
            String name = node.getName();
            // a cache draws its item popularity, and a fork its tasks per link,
            // from discrete laws that are not holding times; a trace is refused
            boolean countLaws = node instanceof Cache || node instanceof Fork;
            if (node instanceof Place && ((Place) node).isFluid()) {
                throw unsupported("LAL admits only Markovian specifications; place " + name + " of " + label
                        + " is a fluid place.");
            }
            if (node instanceof Source) {
                for (JobClass jc : network.getClasses()) {
                    if (((Source) node).getArrivalBatch(jc) != null) {
                        throw unsupported("LAL admits only Markovian specifications; source " + name + " of " + label
                                + " declares batch arrivals with a discrete batch-size law (use a BMAP for Markovian batches).");
                    }
                }
            }
            for (Found f : objectLaws(node, label + "." + name)) {
                if (countLaws && f.dist instanceof DiscreteDistribution && !(f.dist instanceof Replayer)) continue;
                checkMarkovian(f.dist, f.path);
            }
        }
        for (JobClass jc : network.getClasses()) {
            for (Found f : objectLaws(jc, label + "." + jc.getName())) checkMarkovian(f.dist, f.path);
        }
    }

    /** Refuse a {@code LayeredNetwork} with a non-Markovian demand, think time or arrival. */
    public static void checkLayered(LayeredNetwork lqn) {
        String label = lqn.getName() != null ? lqn.getName() : "LayeredNetwork";
        List<Element> elements = new ArrayList<Element>();
        elements.addAll(lqn.getHosts().values());
        elements.addAll(lqn.getTasks().values());
        elements.addAll(lqn.getEntries().values());
        elements.addAll(lqn.getActivities().values());
        IdentityHashMap<Object, Boolean> seen = new IdentityHashMap<Object, Boolean>();
        for (Element e : elements) {
            if (e == null || seen.containsKey(e)) continue;
            seen.put(e, Boolean.TRUE);
            String base = label + "." + e.getName();
            // an ItemEntry draws the item a cache access reads from a discrete
            // popularity law, as a network Cache does (checkNetwork): it is not
            // a holding time; a trace is still refused
            boolean itemEntry = e instanceof ItemEntry;
            for (Found f : objectLaws(e, base)) {
                if (itemEntry && f.path.equals(base + ".popularity")
                        && f.dist instanceof DiscreteDistribution && !(f.dist instanceof Replayer)) continue;
                checkMarkovian(f.dist, f.path);
            }
        }
    }

    /** Refuse an {@code Environment} with a non-Markovian holding law or stage model. */
    public static void checkEnvironment(Environment env) {
        String label = env.getName() != null ? env.getName() : "Environment";
        for (Found f : objectLaws(env, label)) checkMarkovian(f.dist, f.path);
        for (Network stage : env.getEnsemble()) checkNetwork(stage);
    }
}
