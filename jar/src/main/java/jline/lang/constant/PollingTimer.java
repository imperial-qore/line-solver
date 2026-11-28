/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.lang.constant;

/**
 * Time-limited polling visits (Haverkort sections 9.5, 9.6 and 16.2.2).
 * <ul>
 * <li>NONE - visits are bounded by the polling type only</li>
 * <li>LOCAL - a holding timer starts at each visit and bounds it</li>
 * <li>GLOBAL - timed token: a per-buffer rotation timer restarts at each
 *     token arrival, and a visit may last only what it has left</li>
 * </ul>
 * Twin of MATLAB PollingTimer.m; the ids and wire names agree.
 */
public enum PollingTimer {
    NONE(0),
    LOCAL(1),
    GLOBAL(2);

    private final int value;

    PollingTimer(int value) {
        this.value = value;
    }

    public int getValue() {
        return value;
    }

    public static PollingTimer fromValue(int value) {
        for (PollingTimer o : values()) {
            if (o.value == value) {
                return o;
            }
        }
        throw new RuntimeException("Unable to return a PollingTimer for value: " + value);
    }

    public static String toText(PollingTimer type) {
        switch (type) {
            case NONE:
                return "None";
            case LOCAL:
                return "Local";
            case GLOBAL:
                return "Global";
            default:
                throw new RuntimeException("Unknown PollingTimer: " + type);
        }
    }

    /** Canonical name used on the JSON wire. */
    public static String toName(PollingTimer type) {
        return type.name();
    }

    /** Inverse of {@link #toName}, case-insensitive. */
    public static PollingTimer fromName(String name) {
        for (PollingTimer o : values()) {
            if (o.name().equalsIgnoreCase(name)) {
                return o;
            }
        }
        throw new RuntimeException("Unable to return a PollingTimer for name: " + name);
    }
}
