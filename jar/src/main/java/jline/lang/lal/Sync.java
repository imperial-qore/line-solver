package jline.lang.lal;

import java.io.Serializable;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;

/** An ordinary synchronization: one active endpoint and one or more passive endpoints. */
public final class Sync implements Serializable {
    private static final long serialVersionUID = 1L;
    private final Endpoint active;
    private final List<Endpoint> passives;

    public Sync(Endpoint active, List<Endpoint> passives) {
        this.active = active;
        this.passives = Collections.unmodifiableList(new ArrayList<Endpoint>(passives));
    }

    public Endpoint getActive() { return active; }
    public List<Endpoint> getPassives() { return passives; }

    @Override
    public String toString() {
        StringBuilder sb = new StringBuilder("(").append(active).append(", ");
        if (passives.size() == 1) {
            sb.append(passives.get(0));
        } else {
            sb.append(LalFormat.tuple(passives));
        }
        return sb.append(")").toString();
    }
}
