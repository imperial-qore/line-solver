/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.lang.constant;

/**
 * Visit-ordering rule of a polling server (Haverkort section 16.2.4).
 * <ul>
 * <li>CYCLIC - fixed order: 1..R, or the polling table of Queue.setPollingTable</li>
 * <li>SKIPEMPTY - next non-empty buffer in cyclic order, the buffer just left last</li>
 * <li>LQF - longest queue first, ties in cyclic order after the buffer just left</li>
 * <li>THRESHOLD - threshold priority policy (Lee and Sengupta): the priority
 *     class whenever its buffer holds more than L jobs, else SKIPEMPTY</li>
 * </ul>
 * Twin of MATLAB PollingOrder.m; the ids and wire names agree.
 */
public enum PollingOrder {
    CYCLIC(0),
    SKIPEMPTY(1),
    LQF(2),
    THRESHOLD(3);

    private final int value;

    PollingOrder(int value) {
        this.value = value;
    }

    public int getValue() {
        return value;
    }

    public static PollingOrder fromValue(int value) {
        for (PollingOrder o : values()) {
            if (o.value == value) {
                return o;
            }
        }
        throw new RuntimeException("Unable to return a PollingOrder for value: " + value);
    }

    public static String toText(PollingOrder type) {
        switch (type) {
            case CYCLIC:
                return "Cyclic";
            case SKIPEMPTY:
                return "SkipEmpty";
            case LQF:
                return "LongestQueueFirst";
            case THRESHOLD:
                return "Threshold";
            default:
                throw new RuntimeException("Unknown PollingOrder: " + type);
        }
    }

    /** Canonical name used on the JSON wire. */
    public static String toName(PollingOrder type) {
        return type.name();
    }

    /** Inverse of {@link #toName}, case-insensitive. */
    public static PollingOrder fromName(String name) {
        for (PollingOrder o : values()) {
            if (o.name().equalsIgnoreCase(name)) {
                return o;
            }
        }
        throw new RuntimeException("Unable to return a PollingOrder for name: " + name);
    }
}
