/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.api.sn;

import jline.lang.FluidFlowDependence;
import jline.lang.FluidRateDependence;
import jline.lang.Mode;
import jline.lang.NetworkStruct;
import jline.lang.NodeParam;
import jline.lang.constant.NodeType;
import jline.lang.constant.ProcessType;
import jline.lang.constant.TimingStrategy;
import jline.lang.nodeparam.TransitionNodeParam;
import jline.lang.nodes.StatefulNode;
import jline.lang.nodes.Transition;
import jline.util.matrix.Matrix;

import java.util.ArrayList;
import java.util.List;

/**
 * Structural checks of a fluid stochastic Petri net (FSPN) that every solver shares. A fluid place
 * holds a level, not tokens, so it may carry no initial marking, receive no Source, and be touched by
 * no token arc; an immediate mode may carry no flow; every fluid arc must name a fluid place; and a
 * fluid rate dependence needs an exponential clock. Returns "" when the net passes, else the reason.
 */
public final class SnFluidRefusal {
    private SnFluidRefusal() {
    }

    public static String snFluidRefusal(NetworkStruct sn) {
        boolean[] fluid = new boolean[sn.nnodes];
        for (int ind = 0; ind < sn.nnodes; ind++) {
            fluid[ind] = SnIsFluidPlace.snIsFluidPlace(sn, ind);
        }
        for (int ind = 0; ind < sn.nnodes; ind++) {
            if (!fluid[ind]) {
                continue;
            }
            if (sn.state != null && sn.nodes.get(ind) instanceof StatefulNode) {
                Matrix st = sn.state.get((StatefulNode) sn.nodes.get(ind));
                if (st != null && st.getNumElements() > 0 && st.elementMax() > 0) {
                    return String.format("fluid place %s holds an initial token marking; a fluid place holds a level, "
                            + "set with setFluidLevel", sn.nodenames.get(ind));
                }
            }
            for (int src = 0; src < sn.nnodes; src++) {
                if (sn.nodetype.get(src) == NodeType.Source && sn.connmatrix.get(src, ind) != 0) {
                    return String.format("Source %s is routed into fluid place %s; a fluid place receives fluid only "
                            + "through setFluidRate and setFluidImpulse", sn.nodenames.get(src), sn.nodenames.get(ind));
                }
            }
        }
        for (int ind = 0; ind < sn.nnodes; ind++) {
            if (sn.nodetype.get(ind) != NodeType.Transition) {
                continue;
            }
            NodeParam raw = sn.nodeparam.get(sn.nodes.get(ind));
            if (!(raw instanceof TransitionNodeParam) || ((TransitionNodeParam) raw).fluidrate == null) {
                continue;
            }
            TransitionNodeParam np = (TransitionNodeParam) raw;
            List<Mode> modes = (sn.nodes.get(ind) instanceof Transition)
                    ? ((Transition) sn.nodes.get(ind)).getModes() : new ArrayList<Mode>();
            for (int m = 0; m < np.nmodes; m++) {
                String mname = np.modenames.get(m);
                String[] arcNames = {"enabling", "inhibiting", "firing"};
                List<List<Matrix>> arcs = new ArrayList<List<Matrix>>();
                arcs.add(np.enabling);
                arcs.add(np.inhibiting);
                arcs.add(np.firing);
                for (int a = 0; a < arcs.size(); a++) {
                    Matrix A = arcs.get(a).get(m);
                    for (int p = 0; p < sn.nnodes; p++) {
                        if (!fluid[p] || p >= A.getNumRows()) {
                            continue;
                        }
                        for (int k = 0; k < A.getNumCols(); k++) {
                            double v = A.get(p, k);
                            if (Double.isFinite(v) && v != 0) {
                                return String.format("mode %s of transition %s has a token %s arc on fluid place %s; a fluid "
                                                + "place is read through setFluidGuard and moved through setFluidRate/setFluidImpulse",
                                        mname, sn.nodenames.get(ind), arcNames[a], sn.nodenames.get(p));
                            }
                        }
                    }
                }
                boolean isimm = np.timing.get(m) == TimingStrategy.IMMEDIATE;
                if (isimm && np.fluidrate.get(m).getNumRows() > 0) {
                    return String.format("immediate mode %s of transition %s carries a fluid flow; an immediate mode "
                            + "runs for zero time, so its flow moves nothing. Use setFluidImpulse", mname, sn.nodenames.get(ind));
                }
                List<Integer> named = new ArrayList<Integer>();
                addNodes(named, np.fluidrate.get(m));
                addNodes(named, np.fluidguard.get(m));
                addNodes(named, np.fluidimpulse.get(m));
                List<FluidRateDependence> dep = np.fluiddep.get(m);
                for (FluidRateDependence d : dep) {
                    named.add(d.node);
                }
                List<FluidFlowDependence> fld = (np.fluidflowdep != null && m < np.fluidflowdep.size())
                        ? np.fluidflowdep.get(m) : new ArrayList<FluidFlowDependence>();
                for (FluidFlowDependence d : fld) {
                    boolean flows = false;
                    Matrix fr = np.fluidrate.get(m);
                    for (int r = 0; r < fr.getNumRows(); r++) {
                        flows = flows || (int) fr.get(r, 0) == d.node;
                    }
                    if (!flows) {
                        return String.format("mode %s of transition %s has a fluid flow dependence on place %s but no "
                                        + "flow into or out of it; set the flow with setFluidRate first", mname,
                                sn.nodenames.get(ind), sn.nodenames.get(d.node));
                    }
                    for (int p : d.read) {
                        if (p < 0 || p >= sn.nnodes || sn.nodetype.get(p) != NodeType.Place || fluid[p]) {
                            return String.format("mode %s of transition %s has a fluid flow dependence reading a node that "
                                    + "is not a token place; a flow multiplier reads the marking, and a level is read by "
                                    + "setFluidRateDependence", mname, sn.nodenames.get(ind));
                        }
                    }
                }
                for (int p : named) {
                    if (p < 0 || p >= sn.nnodes || !fluid[p]) {
                        return String.format("mode %s of transition %s has a fluid arc on place %s, which is not a fluid "
                                        + "place; declare it with setFluid(true)", mname, sn.nodenames.get(ind),
                                (p >= 0 && p < sn.nnodes) ? sn.nodenames.get(p) : String.valueOf(p));
                    }
                }
                if (!dep.isEmpty()) {
                    ProcessType pt = (np.firingprocid != null && m < modes.size()) ? np.firingprocid.get(modes.get(m)) : null;
                    if (pt != ProcessType.EXP) {
                        return String.format("mode %s of transition %s has a fluid rate dependence on a non-exponential "
                                + "firing time; only an exponential clock can be re-timed by the level", mname, sn.nodenames.get(ind));
                    }
                }
            }
        }
        return "";
    }

    private static void addNodes(List<Integer> out, Matrix A) {
        for (int r = 0; r < A.getNumRows(); r++) {
            out.add((int) A.get(r, 0));
        }
    }
}
