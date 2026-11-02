package jline.api.sn;

import jline.lang.NetworkStruct;
import jline.lang.constant.SchedStrategy;

public final class SnHasSETF {
    private SnHasSETF() {}

    /**
     * Checks if any station in the network uses Shortest Elapsed Time First (SETF) scheduling.
     *
     * @param sn NetworkStruct object for the queueing network model
     * @return true if any station uses SETF scheduling
     */
    public static boolean snHasSETF(NetworkStruct sn) {
        return sn.sched.containsValue(SchedStrategy.SETF);
    }
}
