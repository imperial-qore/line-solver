package jline.api.sn;

import jline.lang.NetworkStruct;
import jline.lang.constant.SchedStrategy;

public final class SnHasLPS {
    private SnHasLPS() {}

    /**
     * Checks if any station in the network uses Limited Processor Sharing (LPS) scheduling.
     *
     * @param sn NetworkStruct object for the queueing network model
     * @return true if any station uses LPS scheduling
     */
    public static boolean snHasLPS(NetworkStruct sn) {
        return sn.sched.containsValue(SchedStrategy.LPS);
    }
}
