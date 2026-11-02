/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.api.sn;

import jline.lang.NetworkStruct;
import jline.lang.NodeParam;
import jline.lang.constant.NodeType;
import jline.lang.nodeparam.PlaceNodeParam;
import jline.lang.nodeparam.TransitionNodeParam;
import jline.util.matrix.Matrix;

import java.util.List;

/**
 * True when the model is a fluid stochastic Petri net: it holds a fluid place, or a transition mode
 * declares a fluid flow, guard, impulse or fluid rate dependence.
 */
public final class SnHasFluidPlaces {
    private SnHasFluidPlaces() {
    }

    public static boolean snHasFluidPlaces(NetworkStruct sn) {
        if (sn.nodeparam == null || sn.nodes == null) {
            return false;
        }
        for (int ind = 0; ind < sn.nnodes; ind++) {
            NodeParam np = sn.nodeparam.get(sn.nodes.get(ind));
            if (sn.nodetype.get(ind) == NodeType.Place) {
                if (np instanceof PlaceNodeParam && ((PlaceNodeParam) np).fluid) {
                    return true;
                }
            } else if (sn.nodetype.get(ind) == NodeType.Transition && np instanceof TransitionNodeParam) {
                TransitionNodeParam tp = (TransitionNodeParam) np;
                if (anyRows(tp.fluidrate) || anyRows(tp.fluidguard) || anyRows(tp.fluidimpulse)) {
                    return true;
                }
                if (anyEntries(tp.fluiddep) || anyEntries(tp.fluidflowdep)) {
                    return true;
                }
            }
        }
        return false;
    }

    private static boolean anyEntries(List<? extends List<?>> L) {
        if (L == null) {
            return false;
        }
        for (List<?> d : L) {
            if (d != null && !d.isEmpty()) {
                return true;
            }
        }
        return false;
    }

    private static boolean anyRows(List<Matrix> L) {
        if (L == null) {
            return false;
        }
        for (Matrix A : L) {
            if (A != null && A.getNumRows() > 0) {
                return true;
            }
        }
        return false;
    }
}
