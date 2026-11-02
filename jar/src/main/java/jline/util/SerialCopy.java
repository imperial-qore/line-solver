package jline.util;

import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.ObjectInputStream;
import java.io.ObjectOutputStream;
import java.io.ObjectStreamClass;
import java.io.OutputStream;
import java.util.ArrayList;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Set;

/**
 * Deep copy of an object graph by Java serialization, resolving classes against the loaders that
 * defined them.
 *
 * <p>A plain ObjectInputStream resolves every class through the nearest user-defined loader on the
 * stack, which for a copy made inside LINE is the loader of jline.jar. A lambda or anonymous class
 * defined in user code loaded by a child loader (the JDK single-file source launcher, a notebook
 * kernel, an IDE runner, MATLAB's dynamic class path) is invisible to that loader, so copying a model
 * that carried such a handle (e.g. a class-dependence function) failed with "cannot assign instance
 * of java.lang.invoke.SerializedLambda". The writer here records the loader of every class it
 * describes, including the capturing class of a serialized lambda, and the reader tries them in
 * turn after the default resolution, then the thread context loader.
 *
 * Copyright (c) 2012-2026, Imperial College London
 * All rights reserved.
 */
public final class SerialCopy {

    private SerialCopy() {
    }

    /**
     * Returns a deep copy of {@code obj}.
     *
     * @param obj a serializable object graph
     * @param <T> its type
     * @return an independent copy
     * @throws IOException            if some reachable object is not serializable
     * @throws ClassNotFoundException if a class of the graph cannot be resolved on read
     */
    @SuppressWarnings("unchecked")
    public static <T> T deepCopy(T obj) throws IOException, ClassNotFoundException {
        ByteArrayOutputStream bos = new ByteArrayOutputStream();
        RecordingOutputStream out = new RecordingOutputStream(bos);
        out.writeObject(obj);
        out.close();
        ResolvingInputStream in = new ResolvingInputStream(new ByteArrayInputStream(bos.toByteArray()), out.loaders);
        try {
            return (T) in.readObject();
        } finally {
            in.close();
        }
    }

    private static final class RecordingOutputStream extends ObjectOutputStream {
        private final Set<ClassLoader> loaders = new LinkedHashSet<ClassLoader>();

        RecordingOutputStream(OutputStream out) throws IOException {
            super(out);
        }

        @Override
        protected void annotateClass(Class<?> cl) throws IOException {
            ClassLoader loader = cl.getClassLoader();
            if (loader != null) {
                loaders.add(loader);
            }
        }
    }

    private static final class ResolvingInputStream extends ObjectInputStream {
        private final List<ClassLoader> loaders;

        ResolvingInputStream(InputStream in, Set<ClassLoader> recorded) throws IOException {
            super(in);
            this.loaders = new ArrayList<ClassLoader>(recorded);
            ClassLoader ctx = Thread.currentThread().getContextClassLoader();
            if (ctx != null && !recorded.contains(ctx)) {
                this.loaders.add(ctx);
            }
        }

        @Override
        protected Class<?> resolveClass(ObjectStreamClass desc) throws IOException, ClassNotFoundException {
            try {
                return super.resolveClass(desc);
            } catch (ClassNotFoundException e) {
                for (ClassLoader loader : loaders) {
                    try {
                        return Class.forName(desc.getName(), false, loader);
                    } catch (ClassNotFoundException ignored) {
                        // not defined by this loader, try the next one
                    }
                }
                throw e;
            }
        }
    }
}
