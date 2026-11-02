/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.api.sn;

import jline.lang.NetworkStruct;
import jline.lang.NodeParam;
import jline.lang.constant.NodeType;
import jline.lang.nodeparam.PlaceNodeParam;

/**
 * True when node ind (0-based) is a FLUID place (FSPN), i.e. a Place declared with
 * {@code Place.setFluid(true)}.
 */
public final class SnIsFluidPlace {
    private SnIsFluidPlace() {
    }

    public static boolean snIsFluidPlace(NetworkStruct sn, int ind) {
        if (sn.nodetype.get(ind) != NodeType.Place || sn.nodeparam == null || sn.nodes == null) {
            return false;
        }
        NodeParam np = sn.nodeparam.get(sn.nodes.get(ind));
        return np instanceof PlaceNodeParam && ((PlaceNodeParam) np).fluid;
    }
}
