package jline.api.sn;

import jline.lang.NetworkStruct;
import jline.lang.NodeParam;
import jline.lang.constant.PollingOrder;
import jline.lang.constant.PollingTimer;
import jline.lang.constant.SchedStrategy;
import jline.lang.nodeparam.QueueNodeParam;
import jline.lang.nodes.Station;

public final class SnPollingExtension {
    private SnPollingExtension() {}

    /**
     * The first polling extension a POLLING station of the model carries, as its
     * registry name ("PollingTable", "PollingOrder" or "PollingTimer"), or "" if
     * every polling station is a plain cyclic one.
     *
     * The three settings come from Queue.setPollingTable, setPollingOrder and
     * setPollingTimer and live in sn.nodeparam (refreshStruct copies them only
     * when set). Engines that read the polling type alone (the SSA NRM, the JMT
     * writer) ask this predicate to refuse instead of answering the cyclic system.
     *
     * @param sn - NetworkStruct object for the queueing network model
     * @return the extension name, or the empty string
     */
    public static String snPollingExtension(NetworkStruct sn) {
        if (sn == null || sn.sched == null || sn.nodeparam == null || sn.stations == null) {
            return "";
        }
        for (int ist = 0; ist < sn.nstations; ist++) {
            Station station = sn.stations.get(ist);
            if (sn.sched.get(station) != SchedStrategy.POLLING) {
                continue;
            }
            int ind = (int) sn.stationToNode.get(ist);
            NodeParam np = sn.nodeparam.get(sn.nodes.get(ind));
            if (!(np instanceof QueueNodeParam)) {
                continue;
            }
            QueueNodeParam qnp = (QueueNodeParam) np;
            if (qnp.pollingTable != null && !qnp.pollingTable.isEmpty()) {
                return "PollingTable";
            }
            if (qnp.pollingOrder != null && qnp.pollingOrder != PollingOrder.CYCLIC) {
                return "PollingOrder";
            }
            if (qnp.pollingTimerScope != null && qnp.pollingTimerScope != PollingTimer.NONE) {
                return "PollingTimer";
            }
        }
        return "";
    }
}
