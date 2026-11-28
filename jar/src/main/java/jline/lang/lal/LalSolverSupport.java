package jline.lang.lal;

import jline.lang.constant.SolverType;
import jline.solvers.SolverOptions;
import jline.util.matrix.Matrix;

import java.lang.reflect.Field;
import java.lang.reflect.Modifier;
import java.util.Arrays;
import java.util.Collection;
import java.util.Comparator;
import java.util.Map;

/**
 * Option checks and cache keys shared by the Composition modes of SolverCTMC
 * and SolverSSA. Python compares {@code repr} strings of the snapshot and of
 * the options; this class builds the Java equivalent from the public fields.
 */
public final class LalSolverSupport {

    private LalSolverSupport() {}

    /** True when the composition carries a truncated source CTMC. */
    public static boolean truncated(Composition model) {
        return Boolean.TRUE.equals(model.getSourceTruncated());
    }

    /**
     * True when {@code options.config} differs from the defaults of
     * {@code type} in any public field, other than those named in
     * {@code ignore}, or holds a key set through {@code Config.put}. This is
     * the Java reading of Python's truthy {@code options.config}.
     */
    public static boolean configIsSet(SolverOptions options, SolverType type, Collection<String> ignore) {
        if (options.config == null) return false;
        SolverOptions.Config defaults = new SolverOptions(type).config;
        for (Field f : sortedFields(SolverOptions.Config.class)) {
            if (ignore != null && ignore.contains(f.getName())) continue;
            if (!render(read(f, options.config)).equals(render(read(f, defaults)))) return true;
        }
        Object extras = configExtras(options.config);
        return extras instanceof Map && !((Map<?, ?>) extras).isEmpty();
    }

    /** A text rendering of every public option field, including the config block, for cache keys. */
    public static String optionsKey(SolverOptions options) {
        StringBuilder sb = new StringBuilder();
        for (Field f : sortedFields(options.getClass())) {
            if ("config".equals(f.getName())) continue;
            sb.append(f.getName()).append('=').append(render(read(f, options))).append(';');
        }
        if (options.config != null) {
            sb.append("config{");
            for (Field f : sortedFields(SolverOptions.Config.class)) {
                sb.append(f.getName()).append('=').append(render(read(f, options.config))).append(';');
            }
            sb.append(render(configExtras(options.config))).append('}');
        }
        return sb.toString();
    }

    private static Field[] sortedFields(Class<?> cls) {
        Field[] all = cls.getFields();
        Field[] keep = new Field[all.length];
        int n = 0;
        for (Field f : all) if (!Modifier.isStatic(f.getModifiers())) keep[n++] = f;
        Field[] out = Arrays.copyOf(keep, n);
        Arrays.sort(out, new Comparator<Field>() {
            public int compare(Field a, Field b) { return a.getName().compareTo(b.getName()); }
        });
        return out;
    }

    private static Object read(Field f, Object obj) {
        try {
            return f.get(obj);
        } catch (IllegalAccessException e) {
            throw new IllegalStateException(e);
        }
    }

    private static Object configExtras(SolverOptions.Config c) {
        try {
            Field f = SolverOptions.Config.class.getDeclaredField("additionalParams");
            f.setAccessible(true);
            return f.get(c);
        } catch (ReflectiveOperationException e) {
            return null;
        }
    }

    private static String render(Object v) {
        if (v == null) return "null";
        if (v.getClass().isArray()) return Arrays.deepToString(new Object[]{v});
        if (v instanceof Matrix) {
            Matrix m = (Matrix) v;
            StringBuilder sb = new StringBuilder("M").append(m.getNumRows()).append('x').append(m.getNumCols()).append('[');
            for (int i = 0; i < m.getNumRows(); i++) {
                for (int j = 0; j < m.getNumCols(); j++) sb.append(m.get(i, j)).append(',');
            }
            return sb.append(']').toString();
        }
        if (v instanceof String || v instanceof Number || v instanceof Boolean || v instanceof Enum
                || v instanceof Character) {
            return String.valueOf(v);
        }
        if (v instanceof Collection || v instanceof Map) return String.valueOf(v);
        // nested option objects (e.g. ODESolvers): their public fields
        StringBuilder sb = new StringBuilder(v.getClass().getSimpleName()).append('{');
        for (Field f : sortedFields(v.getClass())) {
            Object inner = read(f, v);
            if (inner == v) continue;
            sb.append(f.getName()).append('=');
            sb.append(inner != null && !inner.getClass().isArray() && !(inner instanceof Matrix)
                    && inner.getClass().getName().startsWith("jline.solvers.SolverOptions")
                    ? inner.getClass().getSimpleName() : render(inner));
            sb.append(';');
        }
        return sb.append('}').toString();
    }
}
