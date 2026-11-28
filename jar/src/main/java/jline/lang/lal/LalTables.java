package jline.lang.lal;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.lang.constant.EventType;

import java.util.ArrayList;
import java.util.List;
import java.util.Set;

/**
 * Label lookups on LAL action tables, behind {@code getAvgAct} and
 * {@code getActAvg} (Python {@code lal/tables.py}). An action is named in one
 * of four ways:
 * <ul>
 * <li>a label string, exactly as it appears in {@code getActTable()} (a trailing
 * {@code [*]} sums an index family, e.g. {@code "Queue1.DEP[*]"});</li>
 * <li>an {@link ActionRef} of a hand-declared agent ({@code agent.action("x")});</li>
 * <li>a {@link NodeRef} from {@link Composition#action}, whose open class sums the
 * family over classes;</li>
 * <li>{@code (node, EventType[, jobclass])}, resolved through {@link Composition#action}.</li>
 * </ul>
 */
public final class LalTables {
    private LalTables() {}

    /** A resolved action: an exact label, or a prefix summing a family. */
    public static final class Resolved {
        public final String label;
        public final boolean family;

        Resolved(String label, boolean family) {
            this.label = label;
            this.family = family;
        }
    }

    private static LineInputException argument(String message) {
        return new LineInputException(ErrorId.input("Argument"), message);
    }

    /**
     * Resolve an action name (Python {@code resolve_labels}).
     *
     * @param mode Petri-net mode for a {@code (node, EventType)} form, or {@code null}
     * @param args one label, {@link ActionRef} or {@link NodeRef}, or {@code node, EventType[, jobclass]}
     */
    public static Resolved resolveLabels(Composition composition, String mode, Object... args) {
        if (args.length == 1 && args[0] instanceof String) {
            String s = (String) args[0];
            if (s.endsWith("[*]")) return new Resolved(s.substring(0, s.length() - 3), true);
            return new Resolved(s, false);
        }
        if (args.length == 1 && args[0] instanceof ActionRef) {
            ActionRef ref = (ActionRef) args[0];
            Set<String> labels = ref.getAgent().actionLabels(ref.getName());
            if (labels.size() != 1) {
                throw argument(ref.getAgent().getName() + "." + ref.getName() + " has no single event label.");
            }
            return new Resolved(labels.iterator().next(), false);
        }
        NodeEvent key;
        if (args.length == 1 && args[0] instanceof NodeRef) {
            key = ((NodeRef) args[0]).getKey();
        } else if (args.length == 2 || args.length == 3) {
            EventType event = LalEmbed.asEvent(args[1]);
            Object jobclass = args.length == 3 ? args[2] : null;
            key = composition.action(args[0], event, jobclass, mode, null).getKey();
        } else {
            throw argument("name an action by label, agent action, node action, or (node, EventType[, class]).");
        }
        return new Resolved(key.label(), key.getIndex() == null);
    }

    /** Throughput of one action, or the sum over an open index family (Python {@code act_value}). */
    public static double actValue(Composition composition, LalTable table, String mode, Object... args) {
        Resolved r = resolveLabels(composition, mode, args);
        double sum = 0;
        boolean any = false;
        for (int i = 0; i < table.getNumRows(); i++) {
            String row = String.valueOf(table.get(i, "Action"));
            if (row.equals(r.label) || (r.family && row.startsWith(r.label + "["))) {
                any = true;
                sum += table.getDouble(i, "Throughput");
            }
        }
        if (!any) throw argument("no action '" + r.label + "' in this composition; see getActTable().");
        return sum;
    }

    /**
     * Throughputs of several actions (Python {@code getActAvg}); each element
     * is a single name or an {@code Object[]} tuple of the arguments of
     * {@code getAvgAct}.
     */
    public static List<Double> actValues(Composition composition, LalTable table, List<?> actions) {
        List<Double> out = new ArrayList<Double>();
        for (Object a : actions) {
            Object[] args = a instanceof Object[] ? (Object[]) a : new Object[]{a};
            out.add(actValue(composition, table, null, args));
        }
        return out;
    }
}
