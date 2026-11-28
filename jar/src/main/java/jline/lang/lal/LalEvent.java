package jline.lang.lal;

import java.util.Collections;
import java.util.List;

/**
 * One enabled joint event (Python {@code core.Event}): the successor joint
 * state, the event labels it credits, its rate (its weight when immediate),
 * whether it is immediate and its priority.
 */
public final class LalEvent {
    public final int[] target;
    public final List<String> labels;
    public final double rate;
    public final boolean immediate;
    public final int priority;

    public LalEvent(int[] target, List<String> labels, double rate, boolean immediate, int priority) {
        this.target = target;
        this.labels = Collections.unmodifiableList(labels);
        this.rate = rate;
        this.immediate = immediate;
        this.priority = priority;
    }
}
