/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.api.wfn;

import java.util.ArrayList;
import java.util.List;

/**
 * Result of {@link WorkflowNet#checkSoundness(int, double)}.
 *
 * <p>Markings are arrays over the places of the net, in place order. The
 * fields mirror the report struct of the MATLAB twin
 * ({@code matlab/src/api/wfn/WorkflowNet.m}, {@code checkSoundness}).</p>
 */
public class SoundnessReport {

    /** Verdict of a net whose reachability graph is complete and sound */
    public static final String SOUND = "sound";

    /** Verdict of a net with at least one defect */
    public static final String UNSOUND = "unsound";

    /** Verdict when the state cap was reached first */
    public static final String UNKNOWN = "unknown";

    /** Number of tokens put in the source place */
    public int k;

    /** One of {@link #SOUND}, {@link #UNSOUND}, {@link #UNKNOWN} */
    public String verdict = UNKNOWN;

    /** Number of reachable markings explored */
    public int stateSpaceSize = 0;

    /** Reachable markings, other than the final one, that enable no transition */
    public List<int[]> deadlocks = new ArrayList<int[]>();

    /** Reachable markings from which the final marking is unreachable */
    public List<int[]> noOptionToComplete = new ArrayList<int[]>();

    /** Reachable markings with k tokens in the sink together with other tokens */
    public List<int[]> improperCompletion = new ArrayList<int[]>();

    /** Names of the transitions that fire in no reachable marking */
    public List<String> deadTransitions = new ArrayList<String>();

    /** True if a reachable marking strictly covers one of its ancestors */
    public boolean unbounded = false;

    /** The covering marking proving unboundedness, or null */
    public int[] unboundedWitness = null;

    /** True if the state cap stopped the exploration */
    public boolean unboundedOrTooLarge = false;

    /** Readable one-line descriptions of each defect */
    public List<String> witnesses = new ArrayList<String>();

    /** @return true if the verdict is {@link #SOUND} */
    public boolean isSound() {
        return SOUND.equals(verdict);
    }

    @Override
    public String toString() {
        return WorkflowNet.formatReport(this);
    }
}
