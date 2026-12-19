/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */

package jline.examples.parity;

import java.lang.reflect.Method;
import java.lang.reflect.Modifier;
import java.util.Arrays;
import java.util.Comparator;
import java.util.Map;

import jline.lang.Network;
import jline.solvers.mva.MVA;

/**
 * Register the model gallery as the {@code test_gallery_*} parity twins.
 *
 * <p>WHAT THE REFERENCE DOES. Every one of the 57 {@code test_gallery_*.py}
 * scripts is the same three lines: import {@code gallery_<name>}, build it, and
 * print {@code MVA(model).getAvgTable()}. No script pins a method, a seed or a
 * run length, and none of them runs a second solver -- verified across all 57 on
 * 2026-08-26. So the twin is that same shape, and the only thing that varies is
 * which builder it calls.
 *
 * <p>WHY REFLECTION. {@code jline.examples.java.Gallery} already carries the JAR's
 * transcription of those models, one {@code public static Network
 * gallery_<name>()} each, and the golden is filed under {@code test_} plus that
 * name. Sweeping the class registers every model it holds and keeps registering
 * them as the gallery grows; a hand-kept list of 48 names is a list that stops
 * matching the corpus the first time one is added.
 *
 * <p>Only the NO-ARGUMENT builders are swept. An overload that takes a parameter
 * is a family of models rather than the one the reference script names, and
 * choosing an argument here would silently answer a different network.
 */
public final class GalleryTwins {

    /** The class swept for gallery models. */
    // The file sits in jline/examples/java/ but DECLARES package
    // jline.examples.java.models; the declaration is what Class.forName needs.
    private static final String GALLERY = "jline.examples.java.models.Gallery";

    /** The prefix a reference script adds to a gallery model's own name. */
    private static final String PREFIX = "test_";

    private GalleryTwins() {
    }

    /** Add every gallery model to {@code reg}, leaving an existing name alone. */
    public static void register(Map<String, ParityExample> reg) {
        Class<?> gallery;
        try {
            gallery = Class.forName(GALLERY);
        } catch (ClassNotFoundException e) {
            // A build without the examples: the names then skip BY NAME in the parity
            // suite, which is the outcome an absent twin must have.
            return;
        }
        Method[] methods = gallery.getDeclaredMethods();
        Arrays.sort(methods, new Comparator<Method>() {
            @Override
            public int compare(Method a, Method b) {
                return a.getName().compareTo(b.getName());
            }
        });
        for (int i = 0; i < methods.length; i++) {
            final Method builder = methods[i];
            if (!Modifier.isPublic(builder.getModifiers())
                    || !Modifier.isStatic(builder.getModifiers())
                    || builder.getParameterTypes().length != 0
                    || !Network.class.isAssignableFrom(builder.getReturnType())
                    || !builder.getName().startsWith("gallery_")) {
                continue;
            }
            String name = PREFIX + builder.getName();
            if (reg.containsKey(name)) {
                continue;
            }
            reg.put(name, new ParityExample("gallery", name, new ParityExample.Body() {
                @Override
                public void run() throws Exception {
                    Network model;
                    try {
                        model = (Network) builder.invoke(null);
                    } catch (java.lang.reflect.InvocationTargetException e) {
                        Throwable cause = e.getCause();
                        if (cause instanceof Exception) {
                            throw (Exception) cause;
                        }
                        if (cause instanceof Error) {
                            throw (Error) cause;
                        }
                        throw e;
                    }
                    System.out.println("Model: " + model.getName());
                    new MVA(model).getAvgTable().print();
                }
            }));
        }
    }
}
