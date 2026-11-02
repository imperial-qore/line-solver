/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.solvers;

import jline.io.ErrorId;
import jline.io.LineInputException;
import jline.io.LineUnsupportedException;
import jline.util.matrix.Matrix;

import java.lang.reflect.Field;
import java.lang.reflect.Modifier;
import java.lang.reflect.ParameterizedType;
import java.lang.reflect.Type;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/**
 * Validates and sets {@code options.config} keys against the cross-codebase schema
 * ({@code doc/line-config.schema.json}, generated into {@link ConfigSchema}).
 *
 * <p>The contract is the same in MATLAB, the JAR, Python and C++. For a key name:</p>
 * <ol>
 *   <li>not a schema name or alias: {@code LINE:input:ConfigUnknown}, with a did-you-mean;</li>
 *   <li>Java placement {@code config}: set the typed {@link SolverOptions.Config} field of that name,
 *       or the additional-parameter map entry when no such field exists;
 *       {@code config:a+b}: set the Config fields a, b from a {@code {a, b}} pair;</li>
 *   <li>Java placement {@code option:[Class.]field}: set that public field of the options object, which
 *       must be an instance of Class, else {@code LINE:input:ConfigMisplaced} naming the solver;</li>
 *   <li>empty Java placement: accepted (and ignored) only when the value is null or the schema default,
 *       else {@code LINE:unsupported:ConfigKey} naming the codebases that implement it.</li>
 * </ol>
 *
 * <p>A placement may list several comma-separated spellings; the first that applies wins. The public
 * Config field names that no schema key spells (e.g. {@code rate_traj_tgrid}, carried by
 * {@code rate_traj}) are accepted as Java spellings and set directly.</p>
 *
 * <p>Typed fields are set reflectively, converting from String, Number, Boolean, arrays, Lists and
 * {@link Matrix}, so every typed Config field can be set from a {@code ("config.x", value)} pair.</p>
 */
public final class ConfigValidator {

    /** Public instance fields of {@link SolverOptions.Config}, by name. */
    private static final Map<String, Field> CONFIG_FIELDS;

    static {
        Map<String, Field> fields = new LinkedHashMap<String, Field>();
        for (Field f : SolverOptions.Config.class.getFields()) {
            if (!Modifier.isStatic(f.getModifiers())) {
                fields.put(f.getName(), f);
            }
        }
        CONFIG_FIELDS = Collections.unmodifiableMap(fields);
    }

    private ConfigValidator() {
    }

    /**
     * Validates config key {@code name} and sets it to {@code value} on {@code options}, creating
     * {@code options.config} when absent.
     *
     * @throws jline.io.LineException input (ConfigUnknown, ConfigMisplaced, ConfigInvalid) or unsupported (ConfigKey)
     */
    public static void apply(SolverOptions options, String name, Object value) {
        if (options.config == null) {
            options.config = new SolverOptions.Config();
        }
        set(options, options.config, name, value);
    }

    /**
     * Checks the values already held by {@code options.config}, so that a field written directly
     * ({@code options.config.nonmkv = "foo"}) is refused exactly as the {@code ("config.nonmkv", "foo")}
     * setter refuses it. MATLAB validates a whole options struct on solver construction
     * ({@code lineConfigValidate}); this is that check for the typed Java fields. Every schema key the
     * JAR places in a typed String field that lists its admissible values is checked against the list.
     *
     * @param options the options a solver is about to adopt; null or a null config is accepted
     * @throws LineInputException {@code LINE:input:ConfigInvalid} for a value outside the key's list
     */
    public static void validate(SolverOptions options) {
        if (options == null || options.config == null) {
            return;
        }
        for (ConfigSchema.Key key : ConfigSchema.keys().values()) {
            if (key.values.length == 0) {
                continue;
            }
            String java = key.java == null ? "" : key.java.trim();
            for (String raw : java.split(",")) {
                String p = raw.trim();
                Object target = null;
                Field f = null;
                if (p.equals("config")) {
                    f = CONFIG_FIELDS.get(key.name);
                    for (int i = 0; f == null && i < key.aliases.length; i++) {
                        f = CONFIG_FIELDS.get(key.aliases[i]);
                    }
                    target = options.config;
                } else if (p.startsWith("option:")) {
                    String spec = p.substring("option:".length());
                    int dot = spec.indexOf('.');
                    String cls = dot < 0 ? null : spec.substring(0, dot);
                    if (cls != null && !isA(options.getClass(), cls)) {
                        continue;
                    }
                    try {
                        f = options.getClass().getField(dot < 0 ? spec : spec.substring(dot + 1));
                    } catch (NoSuchFieldException e) {
                        f = null;   // set() reports a schema/field mismatch when the key is written
                    }
                    target = options;
                }
                if (f == null || f.getType() != String.class || Modifier.isStatic(f.getModifiers())) {
                    continue;
                }
                try {
                    checkValue(key, key.name, f.get(target));
                } catch (IllegalAccessException e) {
                    throw new IllegalStateException("cannot read " + f.getDeclaringClass().getSimpleName()
                            + "." + f.getName() + ": " + e, e);
                }
                break;
            }
        }
    }

    /** The {@link SolverOptions.Config#put} path, where no options object is at hand. */
    static void put(SolverOptions.Config cfg, String name, Object value) {
        set(null, cfg, name, value);
    }

    /**
     * The schema key spelled {@code name} (canonical or alias).
     *
     * @throws LineInputException {@code LINE:input:ConfigUnknown} when no key has that spelling
     */
    public static ConfigSchema.Key resolve(String name) {
        ConfigSchema.Key key = name == null ? null : ConfigSchema.lookup(name);
        if (key == null) {
            throw unknown(name);
        }
        return key;
    }

    /**
     * The closest accepted spelling of {@code name}: a case-insensitive match, else the nearest one
     * within Levenshtein distance 2; null when none is that close.
     */
    public static String suggest(String name) {
        if (name == null) {
            return null;
        }
        Set<String> candidates = new LinkedHashSet<String>();
        for (ConfigSchema.Key k : ConfigSchema.keys().values()) {
            candidates.add(k.name);
            candidates.addAll(Arrays.asList(k.aliases));
        }
        candidates.addAll(CONFIG_FIELDS.keySet());
        for (String c : candidates) {
            if (c.equalsIgnoreCase(name)) {
                return c;
            }
        }
        String best = null;
        int bestDist = 3;
        String lower = name.toLowerCase();
        for (String c : candidates) {
            int d = levenshtein(lower, c.toLowerCase());
            if (d < bestDist) {
                bestDist = d;
                best = c;
            }
        }
        return best;
    }

    private static void set(SolverOptions options, SolverOptions.Config cfg, String name, Object value) {
        ConfigSchema.Key key = name == null ? null : ConfigSchema.lookup(name);
        if (key == null) {
            Field f = name == null ? null : CONFIG_FIELDS.get(name);
            if (f == null) {
                throw unknown(name);
            }
            setField(cfg, f, name, value);
            return;
        }
        String java = key.java == null ? "" : key.java.trim();
        if (java.isEmpty()) {
            checkUnsupported(key, name, value);
            return;
        }
        String misplacedAt = null;
        for (String raw : java.split(",")) {
            String p = raw.trim();
            if (p.equals("config")) {
                checkValue(key, name, value);
                setConfigKey(cfg, key, name, value);
                return;
            }
            if (p.startsWith("config:")) {
                checkValue(key, name, value);
                setCarried(cfg, name, p.substring("config:".length()).split("\\+"), value);
                return;
            }
            if (p.startsWith("option:")) {
                String spec = p.substring("option:".length());
                int dot = spec.indexOf('.');
                String cls = dot < 0 ? null : spec.substring(0, dot);
                String fieldName = dot < 0 ? spec : spec.substring(dot + 1);
                if (options != null && (cls == null || isA(options.getClass(), cls))) {
                    checkValue(key, name, value);
                    setField(options, optionField(options.getClass(), fieldName, key), name, value);
                    return;
                }
                misplacedAt = (cls == null ? "SolverOptions" : cls) + "." + fieldName;
                continue;
            }
            throw new IllegalStateException("ConfigSchema gives key '" + key.name
                    + "' the unrecognised Java placement '" + p + "'.");
        }
        throw misplaced(key, name, misplacedAt, options);
    }

    /** Placement {@code config}: the typed field of that name (or of an alias), else the map entry. */
    private static void setConfigKey(SolverOptions.Config cfg, ConfigSchema.Key key, String name, Object value) {
        Field f = CONFIG_FIELDS.get(key.name);
        for (int i = 0; f == null && i < key.aliases.length; i++) {
            f = CONFIG_FIELDS.get(key.aliases[i]);
        }
        if (f != null) {
            setField(cfg, f, name, value);
        } else {
            cfg.putValidated(key.name, coerceUntyped(value, key.defaultValue));
        }
    }

    /** Placement {@code config:a+b}: the value is the pair (or n-tuple) {a, b}. */
    private static void setCarried(SolverOptions.Config cfg, String name, String[] fieldNames, Object value) {
        List<Field> fields = new ArrayList<Field>();
        for (String fn : fieldNames) {
            Field f = CONFIG_FIELDS.get(fn.trim());
            if (f == null) {
                throw new IllegalStateException("ConfigSchema carries '" + name + "' by Config field '" + fn
                        + "', which SolverOptions.Config does not declare.");
            }
            fields.add(f);
        }
        if (value == null) {
            for (Field f : fields) {
                setField(cfg, f, name, null);
            }
            return;
        }
        List<Object> parts = asList(value);
        if (parts == null || parts.size() != fields.size()) {
            throw invalid(name, value, "a " + fields.size() + "-element list {"
                    + String.join(", ", fieldNames) + "}");
        }
        for (int i = 0; i < fields.size(); i++) {
            setField(cfg, fields.get(i), name, parts.get(i));
        }
    }

    private static void checkUnsupported(ConfigSchema.Key key, String name, Object value) {
        if (value == null || equalsDefault(value, key.defaultValue)) {
            return;
        }
        List<String> where = new ArrayList<String>();
        if (key.matlab != null && !key.matlab.isEmpty()) {
            where.add("MATLAB");
        }
        if (key.python != null && !key.python.isEmpty()) {
            where.add("Python");
        }
        if (key.cpp != null && !key.cpp.isEmpty()) {
            where.add("C++");
        }
        String impl = where.isEmpty() ? "no codebase implements it" : "it is implemented in " + String.join(", ", where);
        throw new LineUnsupportedException(ErrorId.unsupported("ConfigKey"), "options.config." + name
                + " is not implemented by the JAR (" + impl + "); only its default ("
                + describe(key.defaultValue) + ") is accepted here, got " + describe(value) + ".");
    }

    private static boolean equalsDefault(Object value, Object def) {
        if (def == null) {
            return false;
        }
        if (def instanceof Number) {
            Double v = value instanceof Boolean ? Double.valueOf(((Boolean) value) ? 1.0 : 0.0) : tryDouble(value);
            return v != null && (v.doubleValue() == ((Number) def).doubleValue()
                    || (v.isNaN() && Double.isNaN(((Number) def).doubleValue())));
        }
        if (def instanceof Boolean) {
            Boolean b = tryBoolean(value);
            return b != null && b.equals(def);
        }
        if (def instanceof String) {
            return value instanceof CharSequence && def.equals(value.toString());
        }
        return def.equals(value);
    }

    /** Top-level option names: a config key spelling one is misplaced, not unknown (manual 4.3.5). */
    private static final java.util.Set<String> TOP_LEVEL_OPTIONS = new java.util.HashSet<String>(java.util.Arrays.asList(
            "cache", "confint", "cutoff", "force", "init_sol", "iter_max", "iter_tol", "keep", "lang", "method",
            "samples", "seed", "timeout", "timespan", "tol", "tranfilter", "verbose"));

    private static LineInputException unknown(String name) {
        if (TOP_LEVEL_OPTIONS.contains(name)) {
            return new LineInputException(ErrorId.input("ConfigMisplaced"), "options.config." + name
                    + " is not a config key: '" + name + "' is a top-level option; set options." + name + " instead.");
        }
        String s = suggest(name);
        return new LineInputException(ErrorId.input("ConfigUnknown"), "Unknown options.config key '" + name + "'."
                + (s != null ? " Did you mean '" + s + "'?" : "")
                + " The accepted keys are listed in doc/line-config.schema.json.");
    }

    private static LineInputException misplaced(ConfigSchema.Key key, String name, String at, SolverOptions options) {
        List<String> solvers = new ArrayList<String>();
        for (String s : key.solvers) {
            if (!"*".equals(s)) {
                solvers.add("Solver" + s);
            }
        }
        String owner = solvers.isEmpty() ? "another solver" : String.join(", ", solvers);
        String have = options == null ? "the SolverOptions.Config map" : options.getClass().getSimpleName();
        return new LineInputException(ErrorId.input("ConfigMisplaced"), "options.config." + name + " belongs to "
                + owner + " (the JAR reads it from " + at + "), but it was given to " + have
                + "; pass it to " + owner + " instead.");
    }

    /** A string value of a key that lists its admissible values must be one of them (case-insensitively). */
    private static void checkValue(ConfigSchema.Key key, String name, Object value) {
        if (key.values.length == 0 || !(value instanceof String) || ((String) value).isEmpty()) {
            return;
        }
        for (String v : key.values) {
            if (v.equalsIgnoreCase((String) value)) {
                return;
            }
        }
        throw invalid(name, value, "one of '" + String.join("', '", key.values) + "'");
    }

    private static LineInputException invalid(String name, Object value, String expected) {
        return new LineInputException(ErrorId.input("ConfigInvalid"), "options.config." + name + " expects "
                + expected + ", got " + describe(value) + ".");
    }

    private static String describe(Object v) {
        if (v == null) {
            return "null";
        }
        if (v instanceof CharSequence) {
            return "'" + v + "'";
        }
        if (v instanceof double[]) {
            return Arrays.toString((double[]) v);
        }
        return v + " (" + v.getClass().getSimpleName() + ")";
    }

    private static boolean isA(Class<?> c, String simpleName) {
        for (Class<?> k = c; k != null; k = k.getSuperclass()) {
            if (k.getSimpleName().equals(simpleName)) {
                return true;
            }
        }
        return false;
    }

    private static Field optionField(Class<?> c, String fieldName, ConfigSchema.Key key) {
        try {
            Field f = c.getField(fieldName);
            if (!Modifier.isStatic(f.getModifiers())) {
                return f;
            }
        } catch (NoSuchFieldException e) {
            // reported below: the schema names a field the options class does not declare
        }
        throw new IllegalStateException("ConfigSchema places key '" + key.name + "' at " + c.getSimpleName()
                + "." + fieldName + ", which is not a public instance field of that class.");
    }

    private static void setField(Object target, Field f, String name, Object value) {
        Object v = convert(value, f.getType(), f.getGenericType(), name);
        try {
            f.set(target, v);
        } catch (IllegalAccessException e) {
            throw new IllegalStateException("cannot set " + f.getDeclaringClass().getSimpleName() + "."
                    + f.getName() + ": " + e, e);
        }
    }

    /** Converts {@code v} to the type of a typed field, or throws {@code LINE:input:ConfigInvalid}. */
    static Object convert(Object v, Class<?> t, Type generic, String name) {
        if (v == null) {
            if (t.isPrimitive()) {
                throw invalid(name, null, "a " + t.getName());
            }
            return null;
        }
        if (t == double.class || t == Double.class) {
            Double d = tryDouble(v);
            if (d == null) {
                throw invalid(name, v, "a number");
            }
            return d;
        }
        if (t == int.class || t == Integer.class || t == long.class || t == Long.class) {
            Long l = tryLong(v);
            boolean isInt = t == int.class || t == Integer.class;
            if (l == null || (isInt && (l < Integer.MIN_VALUE || l > Integer.MAX_VALUE))) {
                throw invalid(name, v, isInt ? "an integer" : "a long integer");
            }
            return isInt ? (Object) Integer.valueOf(l.intValue()) : (Object) l;
        }
        if (t == boolean.class || t == Boolean.class) {
            Boolean b = tryBoolean(v);
            if (b == null) {
                throw invalid(name, v, "a boolean");
            }
            return b;
        }
        if (t == String.class) {
            if (v instanceof CharSequence) {
                return v.toString();
            }
            if (v instanceof char[]) {
                return new String((char[]) v);
            }
            throw invalid(name, v, "a string");
        }
        if (List.class.isAssignableFrom(t)) {
            return toList(v, elementType(generic), name);
        }
        if (t == double[].class) {
            double[] a = tryDoubleArray(v);
            if (a == null) {
                throw invalid(name, v, "a numeric vector");
            }
            return a;
        }
        if (t == Matrix.class) {
            if (v instanceof Matrix) {
                return v;
            }
            double[][] a = tryDoubleArray2D(v);
            if (a == null) {
                throw invalid(name, v, "a matrix");
            }
            return new Matrix(a);
        }
        if (t == double[][].class) {
            if (v instanceof Matrix) {
                return ((Matrix) v).toArray2D();
            }
            double[][] a = tryDoubleArray2D(v);
            if (a == null) {
                throw invalid(name, v, "a numeric matrix");
            }
            return a;
        }
        if (t.isInstance(v)) {
            return v;
        }
        throw invalid(name, v, "a " + t.getSimpleName());
    }

    private static Class<?> elementType(Type generic) {
        if (generic instanceof ParameterizedType) {
            Type[] args = ((ParameterizedType) generic).getActualTypeArguments();
            if (args.length == 1 && args[0] instanceof Class) {
                return (Class<?>) args[0];
            }
        }
        return null;
    }

    private static List<?> toList(Object v, Class<?> elem, String name) {
        if (elem == Double.class) {
            double[] a = tryDoubleArray(v);
            if (a == null) {
                throw invalid(name, v, "a numeric vector");
            }
            List<Double> out = new ArrayList<Double>(a.length);
            for (double d : a) {
                out.add(d);
            }
            return out;
        }
        if (elem == Integer.class) {
            double[] a = tryDoubleArray(v);
            List<Integer> out = new ArrayList<Integer>();
            for (int i = 0; a != null && i < a.length; i++) {
                Long l = tryLong(a[i]);
                if (l == null || l < Integer.MIN_VALUE || l > Integer.MAX_VALUE) {
                    a = null;
                } else {
                    out.add(l.intValue());
                }
            }
            if (a == null) {
                throw invalid(name, v, "an integer vector");
            }
            return out;
        }
        if (elem == String.class) {
            List<String> out = new ArrayList<String>();
            if (v instanceof CharSequence) {
                for (String s : v.toString().split(",")) {
                    if (!s.trim().isEmpty()) {
                        out.add(s.trim());
                    }
                }
                return out;
            }
            List<Object> parts = asList(v);
            if (parts == null) {
                throw invalid(name, v, "a list of strings");
            }
            for (Object o : parts) {
                if (!(o instanceof CharSequence)) {
                    throw invalid(name, v, "a list of strings");
                }
                out.add(o.toString());
            }
            return out;
        }
        if (v instanceof List) {
            return (List<?>) v;
        }
        throw invalid(name, v, "a list");
    }

    /** A List, Object[] or primitive array as a list of its elements; null for anything else. */
    private static List<Object> asList(Object v) {
        if (v instanceof List) {
            return new ArrayList<Object>((List<?>) v);
        }
        if (v instanceof Object[]) {
            return new ArrayList<Object>(Arrays.asList((Object[]) v));
        }
        if (v != null && v.getClass().isArray()) {
            int n = java.lang.reflect.Array.getLength(v);
            List<Object> out = new ArrayList<Object>(n);
            for (int i = 0; i < n; i++) {
                out.add(java.lang.reflect.Array.get(v, i));
            }
            return out;
        }
        return null;
    }

    private static Double tryDouble(Object v) {
        if (v instanceof Number) {
            return ((Number) v).doubleValue();
        }
        if (v instanceof CharSequence) {
            String s = v.toString().trim().toLowerCase();
            if (s.equals("inf") || s.equals("+inf") || s.equals("infinity") || s.equals("+infinity")) {
                return Double.POSITIVE_INFINITY;
            }
            if (s.equals("-inf") || s.equals("-infinity")) {
                return Double.NEGATIVE_INFINITY;
            }
            if (s.equals("nan")) {
                return Double.NaN;
            }
            try {
                return Double.parseDouble(s);
            } catch (NumberFormatException e) {
                return null;
            }
        }
        if (v instanceof double[] && ((double[]) v).length == 1) {
            return ((double[]) v)[0];
        }
        return null;
    }

    private static Long tryLong(Object v) {
        if (v instanceof Integer || v instanceof Long || v instanceof Short || v instanceof Byte) {
            return ((Number) v).longValue();
        }
        if (v instanceof CharSequence) {
            try {
                return Long.parseLong(v.toString().trim());
            } catch (NumberFormatException e) {
                // fall through: "1e3" or "2.0" are integral numbers too
            }
        }
        Double d = tryDouble(v);
        if (d == null || Double.isNaN(d) || Double.isInfinite(d) || d != Math.rint(d)
                || Math.abs(d) > (double) Long.MAX_VALUE) {
            return null;
        }
        return (long) d.doubleValue();
    }

    private static Boolean tryBoolean(Object v) {
        if (v instanceof Boolean) {
            return (Boolean) v;
        }
        if (v instanceof Number) {
            double d = ((Number) v).doubleValue();
            return d == 1.0 ? Boolean.TRUE : d == 0.0 ? Boolean.FALSE : null;
        }
        if (v instanceof CharSequence) {
            String s = v.toString().trim().toLowerCase();
            if (s.equals("true") || s.equals("on") || s.equals("yes") || s.equals("1")) {
                return Boolean.TRUE;
            }
            if (s.equals("false") || s.equals("off") || s.equals("no") || s.equals("0")) {
                return Boolean.FALSE;
            }
        }
        return null;
    }

    private static double[] tryDoubleArray(Object v) {
        if (v instanceof double[]) {
            return ((double[]) v).clone();
        }
        if (v instanceof Number) {
            return new double[]{((Number) v).doubleValue()};
        }
        if (v instanceof Matrix) {
            Matrix m = (Matrix) v;
            return m.getNumRows() == 1 || m.getNumCols() == 1 ? m.toArray1D() : null;
        }
        if (v instanceof CharSequence) {
            String s = v.toString().trim();
            if (s.startsWith("[") && s.endsWith("]")) {
                s = s.substring(1, s.length() - 1).trim();
            }
            if (s.isEmpty()) {
                return new double[0];
            }
            String[] parts = s.split("[,;\\s]+");
            double[] out = new double[parts.length];
            for (int i = 0; i < parts.length; i++) {
                Double d = tryDouble(parts[i]);
                if (d == null) {
                    return null;
                }
                out[i] = d;
            }
            return out;
        }
        if (v instanceof double[][]) {
            double[][] a = (double[][]) v;
            if (a.length == 1) {
                return a[0].clone();
            }
            double[] out = new double[a.length];
            for (int i = 0; i < a.length; i++) {
                if (a[i].length != 1) {
                    return null;
                }
                out[i] = a[i][0];
            }
            return out;
        }
        List<Object> parts = asList(v);
        if (parts == null) {
            return null;
        }
        double[] out = new double[parts.size()];
        for (int i = 0; i < out.length; i++) {
            Object o = parts.get(i);
            if (!(o instanceof Number)) {
                return null;
            }
            out[i] = ((Number) o).doubleValue();
        }
        return out;
    }

    private static double[][] tryDoubleArray2D(Object v) {
        if (v instanceof double[][]) {
            return (double[][]) v;
        }
        if (v instanceof int[][]) {
            int[][] src = (int[][]) v;
            double[][] dst = new double[src.length][];
            for (int i = 0; i < src.length; i++) {
                dst[i] = new double[src[i].length];
                for (int j = 0; j < src[i].length; j++) {
                    dst[i][j] = src[i][j];
                }
            }
            return dst;
        }
        if (v instanceof Number) {
            return new double[][]{{((Number) v).doubleValue()}};
        }
        if (v instanceof double[]) {
            double[] a = (double[]) v;
            double[][] col = new double[a.length][1];
            for (int i = 0; i < a.length; i++) {
                col[i][0] = a[i];
            }
            return col;
        }
        return null;
    }

    /**
     * A map entry has no declared type, so a String value (as {@code parseOptions} receives it) is
     * read as the schema default's type, or as a number or boolean when it parses as one.
     */
    private static Object coerceUntyped(Object value, Object def) {
        if (!(value instanceof CharSequence) || def instanceof String) {
            return value;
        }
        if (def instanceof Boolean) {
            Boolean b = tryBoolean(value);
            return b != null ? b : value;
        }
        if (def instanceof Integer) {
            Long l = tryLong(value);
            return l != null && l >= Integer.MIN_VALUE && l <= Integer.MAX_VALUE ? (Object) l.intValue() : value;
        }
        if (def instanceof Number) {
            Double d = tryDouble(value);
            return d != null ? d : value;
        }
        String s = value.toString().trim();
        if (s.equalsIgnoreCase("true") || s.equalsIgnoreCase("false")) {
            return Boolean.valueOf(s.toLowerCase());
        }
        try {
            return Integer.valueOf(Integer.parseInt(s));
        } catch (NumberFormatException e) {
            // not an int: try a double below
        }
        Double d = tryDouble(s);
        return d != null && !s.equalsIgnoreCase("nan") && !s.toLowerCase().contains("inf") ? d : value;
    }

    private static int levenshtein(String a, String b) {
        int[] prev = new int[b.length() + 1];
        int[] cur = new int[b.length() + 1];
        for (int j = 0; j <= b.length(); j++) {
            prev[j] = j;
        }
        for (int i = 1; i <= a.length(); i++) {
            cur[0] = i;
            for (int j = 1; j <= b.length(); j++) {
                int cost = a.charAt(i - 1) == b.charAt(j - 1) ? 0 : 1;
                cur[j] = Math.min(Math.min(cur[j - 1] + 1, prev[j] + 1), prev[j - 1] + cost);
            }
            int[] tmp = prev;
            prev = cur;
            cur = tmp;
        }
        return prev[b.length()];
    }
}
