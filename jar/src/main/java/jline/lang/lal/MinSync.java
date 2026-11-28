package jline.lang.lal;

import java.io.Serializable;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;

/**
 * A minimum synchronization: two or more active endpoints fire together at the
 * minimum of their total enabled rates, with optional passive partners. The
 * first active endpoint names the event.
 */
public final class MinSync implements Serializable {
    private static final long serialVersionUID = 1L;
    private final List<Endpoint> actives;
    private final List<Endpoint> passives;

    public MinSync(List<Endpoint> actives, List<Endpoint> passives) {
        this.actives = Collections.unmodifiableList(new ArrayList<Endpoint>(actives));
        this.passives = Collections.unmodifiableList(new ArrayList<Endpoint>(passives));
    }

    public List<Endpoint> getActives() { return actives; }
    public List<Endpoint> getPassives() { return passives; }

    /** All endpoints, actives first. */
    public List<Endpoint> endpoints() {
        List<Endpoint> all = new ArrayList<Endpoint>(actives);
        all.addAll(passives);
        return all;
    }

    @Override
    public String toString() {
        return "(" + LalFormat.tuple(actives) + ", " + LalFormat.tuple(passives) + ")";
    }
}
