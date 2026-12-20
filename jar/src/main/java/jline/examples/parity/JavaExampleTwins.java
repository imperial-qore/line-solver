/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.examples.parity;

import java.lang.reflect.Method;
import java.lang.reflect.Modifier;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.Map;

/**
 * Register the example suite already in {@code jline.examples.java} as parity twins.
 *
 * <p>WHY THESE ARE NOT TRANSCRIBED AGAIN. The classes below are the JAR's own
 * transcription of the reference example gallery, and 119 of their methods
 * already carry the REFERENCE SCRIPT'S OWN NAME -- {@code cqn_oneline()} is
 * {@code cqn_oneline.py} -- which is the key the shared goldens are filed under.
 * What they lacked was not the computation but the ATTRIBUTION: they printed a
 * table and nothing said which solver produced it. {@link jline.io.LineResultRecorder}
 * supplies that from inside the getter, so registering these methods is all that
 * stands between the JAR and a measured parity row for each of them.
 *
 * <p>REGISTRATION IS SWEPT, NOT LISTED. Every {@code public static void} method
 * of no arguments in a holder class is registered under its own name, so an
 * example added to one of these classes is a parity twin the day it lands. A
 * hand-kept list of 119 names is a list that silently stops matching the corpus.
 *
 * <p>A name a golden does not carry costs nothing: the parity suite asks for the
 * goldened names and ignores the rest.
 */
public final class JavaExampleTwins {

    /**
     * The classes swept for twins.
     *
     * <p>Named rather than discovered: a classpath scan would also reach the
     * demo, benchmark and visualisation classes, whose methods open windows and
     * read stdin. Add a class here when it gains examples named after reference
     * scripts.
     */
    private static final String[] HOLDERS = {
            "jline.examples.java.advanced.AgentModelExamples",
            "jline.examples.java.advanced.CDFRespTExamples",
            "jline.examples.java.advanced.CyclicPollingExamples",
            "jline.examples.java.advanced.FCRegionExamples",
            "jline.examples.java.advanced.InitStateExamples",
            "jline.examples.java.advanced.LayeredCQExamples",
            "jline.examples.java.advanced.LoadDependentExamples",
            "jline.examples.java.advanced.RandomEnvExamples",
            "jline.examples.java.advanced.StateDepRoutingExamples",
            "jline.examples.java.advanced.StateProbabilitiesExamples",
            "jline.examples.java.advanced.SwitchoverTimesExamples",
            "jline.examples.java.basic.CacheExamples",
            "jline.examples.java.basic.CacheRetrievalSystemExamples",
            "jline.examples.java.basic.ClassSwitchExamples",
            "jline.examples.java.basic.ClosedExamples",
            "jline.examples.java.basic.ForkJoinExamples",
            "jline.examples.java.basic.LayeredExamples",
            "jline.examples.java.basic.MatchingExamples",
            "jline.examples.java.basic.MixedExamples",
            "jline.examples.java.basic.OpenExamples",
            "jline.examples.java.basic.PrioExamples",
            "jline.examples.java.basic.StochPetriNetExamples",
            "jline.examples.java.discrete.DiscreteExamples",
            "jline.examples.java.inference.InferenceExamples",
            "jline.examples.java.GettingStarted",
    };

    private JavaExampleTwins() {
    }

    /**
     * Add every swept twin to {@code reg}, leaving an existing name alone.
     *
     * <p>A HAND-WRITTEN TWIN WINS. The twins in this package exist for the
     * examples goldened on a quantity no result table carries, and those print
     * and record the derivation itself; the gallery method of the same name would
     * answer only the tables around it.
     */
    public static void register(Map<String, ParityExample> reg) {
        for (int h = 0; h < HOLDERS.length; h++) {
            Class<?> holder;
            try {
                holder = Class.forName(HOLDERS[h]);
            } catch (ClassNotFoundException e) {
                // A holder that is not on this classpath is a build that excluded the
                // examples, not a corrupt registry; the parity row for its names then
                // skips BY NAME, which is the outcome an absent twin must have.
                continue;
            }
            final String group = holder.getName().substring(0, holder.getName().lastIndexOf('.'));
            Method[] methods = holder.getDeclaredMethods();
            Arrays.sort(methods, new Comparator<Method>() {
                @Override
                public int compare(Method a, Method b) {
                    return a.getName().compareTo(b.getName());
                }
            });
            for (int i = 0; i < methods.length; i++) {
                final Method method = methods[i];
                if (!Modifier.isPublic(method.getModifiers())
                        || !Modifier.isStatic(method.getModifiers())
                        || method.getParameterTypes().length != 0
                        || !method.getReturnType().equals(Void.TYPE)
                        || method.getName().equals("main")) {
                    continue;
                }
                if (reg.containsKey(method.getName())) {
                    continue;
                }
                reg.put(method.getName(), new ParityExample(group, method.getName(),
                        new ParityExample.Body() {
                            @Override
                            public void run() throws Exception {
                                try {
                                    method.invoke(null);
                                } catch (java.lang.reflect.InvocationTargetException e) {
                                    // The twin's OWN failure, not the reflection's: rethrow the
                                    // cause so a refusal reads as the solver's and not as
                                    // "InvocationTargetException: null".
                                    Throwable cause = e.getCause();
                                    if (cause instanceof Exception) {
                                        throw (Exception) cause;
                                    }
                                    if (cause instanceof Error) {
                                        throw (Error) cause;
                                    }
                                    throw e;
                                }
                            }
                        }));
            }
        }
    }

    /** The names this sweep would register, for a diagnostic. */
    public static List<String> holders() {
        return Arrays.asList(HOLDERS);
    }
}
