package jline.lang.nodeparam;

import jline.lang.FluidFlowDependence;
import jline.lang.FluidRateDependence;
import jline.lang.Mode;
import jline.lang.NodeParam;
import jline.lang.constant.ProcessType;
import jline.lang.constant.TimingStrategy;
import jline.util.SerializableFunction;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import java.util.List;
import java.util.Map;

public class TransitionNodeParam extends ServiceNodeParam {
    public List<Matrix> enabling;
    public List<Matrix> inhibiting;
    public List<String> modenames;
    public Matrix nmodeservers;
    public List<TimingStrategy> timing;
    public Map<Mode, ProcessType> firingprocid;
    public Map<Mode, MatrixCell> firingproc;
    public Map<Mode, Matrix> firingpie;
    public Matrix firingphases;
    public List<Matrix> firing;
    public Matrix firingprio;
    public Matrix fireweight;
    // Marking-dependent firing-rate multiplier g_mode(marking) per mode; a null
    // entry == unit multiplier. Argument is the node-indexed input-place marking.
    public List<SerializableFunction<Matrix, Double>> firingdep;
    // Fluid arcs (FSPN) per mode, rows with 0-based place node indices: flows [node, rate per running server],
    // guards [node, sgn (+1 '>=', -1 '<='), threshold], impulses on firing [node, delta], and fluid-dependent
    // firing multipliers. See Transition.setFluidRate.
    public List<Matrix> fluidrate;
    public List<Matrix> fluidguard;
    public List<Matrix> fluidimpulse;
    public List<List<FluidRateDependence>> fluiddep;
    // Marking-dependent flow multipliers per mode; read is resolved at refresh to the mode's input places
    // when the user named none. See Transition.setFluidFlowDependence.
    public List<List<FluidFlowDependence>> fluidflowdep;
    public int nmodes;

    @Override
    public boolean isEmpty() {
        return super.isEmpty() &&
                (enabling == null || enabling.isEmpty()) &&
                (inhibiting == null || inhibiting.isEmpty()) &&
                (modenames == null || modenames.isEmpty()) &&
                nmodeservers == null &&
                (timing == null || timing.isEmpty()) &&
                (firingprocid == null || firingprocid.isEmpty()) &&
                (firingproc == null || firingproc.isEmpty()) &&
                (firingpie == null || firingpie.isEmpty()) &&
                firingphases == null &&
                (firing == null || firing.isEmpty()) &&
                firingprio == null &&
                fireweight == null &&
                (firingdep == null || firingdep.isEmpty()) &&
                (fluidrate == null || fluidrate.isEmpty()) &&
                nmodes == 0;
    }
}
