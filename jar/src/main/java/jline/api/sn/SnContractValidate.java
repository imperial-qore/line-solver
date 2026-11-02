/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.sn;

import jline.io.ErrorId;
import jline.io.LineInternalException;
import jline.lang.NetworkStruct;
import jline.util.matrix.Matrix;
import jline.util.matrix.MatrixCell;

import java.lang.reflect.Field;
import java.lang.reflect.Modifier;
import java.util.ArrayList;
import java.util.Collection;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * Checks a {@link NetworkStruct} against its contract, {@link SnContract}: the JAR twin of MATLAB's
 * {@code sn_validate}.
 *
 * <p>Four kinds of violation are reported, one string each: a required field is missing, a field is not
 * in the contract at all (a misspelled or undeclared field), a value has a type the contract does not
 * admit, and a non-empty value has a shape none of the field's shapes admits. A null value is an empty
 * one and is not checked further.</p>
 *
 * <p>The check runs on a name-to-value snapshot of the struct ({@link #snapshot}), so a test can drop or
 * inject a field exactly as the MATLAB test does with rmfield. {@code Network.getStruct} runs it once per
 * rebuild at {@code VerboseLevel.DEBUG} or with {@code LINE_VALIDATE_SN=1}, and warns.</p>
 */
public final class SnContractValidate {

    private static final Pattern TERM = Pattern.compile("^(\\d*)([A-Z]*)$");

    private SnContractValidate() {
    }

    /** True when the session asks getStruct to validate: debug verbosity or LINE_VALIDATE_SN=1. */
    public static boolean requested() {
        return jline.GlobalConstants.getVerbose() == jline.VerboseLevel.DEBUG
                || "1".equals(System.getenv("LINE_VALIDATE_SN"));
    }

    /** Every instance field of the struct, by its JAR name, in declaration order. */
    public static Map<String, Object> snapshot(NetworkStruct sn) {
        Map<String, Object> out = new LinkedHashMap<String, Object>();
        for (Field f : NetworkStruct.class.getDeclaredFields()) {
            if (Modifier.isStatic(f.getModifiers()) || f.isSynthetic()) {
                continue;
            }
            try {
                f.setAccessible(true);
                out.put(f.getName(), f.get(sn));
            } catch (IllegalAccessException e) {
                throw new LineInternalException(ErrorId.internal("Contract"),
                        "cannot read NetworkStruct." + f.getName() + ": " + e.getMessage());
            }
        }
        return out;
    }

    /** The violations of a struct, empty when it conforms. */
    public static List<String> validate(NetworkStruct sn) {
        return validate(snapshot(sn), false);
    }

    /** As {@link #validate(NetworkStruct)}; with {@code error} true, raises LINE:internal:Contract instead. */
    public static List<String> validate(NetworkStruct sn, boolean error) {
        return validate(snapshot(sn), error);
    }

    /** The violations of a snapshot; with {@code error} true, raises LINE:internal:Contract on any. */
    public static List<String> validate(Map<String, Object> fields, boolean error) {
        List<String> v = new ArrayList<String>();
        Map<Character, Double> dims = new HashMap<Character, Double>();
        dims.put('M', dim(fields, "nstations"));
        dims.put('K', dim(fields, "nclasses"));
        dims.put('N', dim(fields, "nnodes"));
        dims.put('S', dim(fields, "nstateful"));
        dims.put('C', dim(fields, "nchains"));
        dims.put('R', dim(fields, "nregions"));

        for (SnContract.Field c : SnContract.fields().values()) {
            if (c.isRequired() && !fields.containsKey(c.javaName)) {
                v.add(String.format("required field sn.%s is missing", c.javaName));
            }
        }
        for (Map.Entry<String, Object> e : fields.entrySet()) {
            String name = e.getKey();
            Object value = e.getValue();
            SnContract.Field c = SnContract.byJavaName(name);
            Class<?>[] types;
            String[] shapes;
            if (c != null) {
                types = c.types;
                shapes = c.shapes;
            } else if (SnContract.nativeFields().containsKey(name)) {
                types = SnContract.nativeFields().get(name);
                shapes = new String[0];
            } else {
                v.add(String.format("sn.%s is not in sn_contract: misspelled, or a new field that was never declared",
                        name));
                continue;
            }
            if (value == null) {
                continue;
            }
            if (!admitsType(value, types)) {
                v.add(String.format("sn.%s is a %s, but the contract admits %s", name,
                        value.getClass().getSimpleName(), typeNames(types)));
                continue;
            }
            if (shapes.length == 0 || isEmpty(value)) {
                continue;
            }
            boolean ok = false;
            for (String s : shapes) {
                if (shapeAdmits(value, s, dims)) {
                    ok = true;
                    break;
                }
            }
            if (!ok) {
                v.add(String.format("sn.%s is %s, but the contract admits %s", name, describe(value),
                        String.join(" or ", shapes)));
            }
        }
        if (error && !v.isEmpty()) {
            throw new LineInternalException(ErrorId.internal("Contract"),
                    "NetworkStruct violates its contract:\n  " + String.join("\n  ", v));
        }
        return v;
    }

    private static double dim(Map<String, Object> fields, String name) {
        Object o = fields.get(name);
        return (o instanceof Number) ? ((Number) o).doubleValue() : Double.NaN;
    }

    private static boolean admitsType(Object value, Class<?>[] types) {
        if (types.length == 0) {
            return true;
        }
        for (Class<?> t : types) {
            if (t.isInstance(value)) {
                return true;
            }
        }
        return false;
    }

    private static String typeNames(Class<?>[] types) {
        List<String> n = new ArrayList<String>();
        for (Class<?> t : types) {
            n.add(t.getSimpleName());
        }
        return String.join(" or ", n);
    }

    private static boolean isEmpty(Object value) {
        if (value instanceof Matrix) {
            return ((Matrix) value).isEmpty();
        }
        if (value instanceof MatrixCell) {
            return ((MatrixCell) value).size() == 0;
        }
        if (value instanceof Map) {
            return ((Map<?, ?>) value).isEmpty();
        }
        if (value instanceof Collection) {
            return ((Collection<?>) value).isEmpty();
        }
        return false;
    }

    /** The 1-D extent of a value: a container's size or a vector's length; -1 when it has none. */
    private static int extent(Object value) {
        if (value instanceof Matrix) {
            Matrix m = (Matrix) value;
            return (m.getNumRows() == 1 || m.getNumCols() == 1) ? m.getNumElements() : -1;
        }
        if (value instanceof MatrixCell) {
            return ((MatrixCell) value).size();
        }
        if (value instanceof Map) {
            return ((Map<?, ?>) value).size();
        }
        if (value instanceof Collection) {
            return ((Collection<?>) value).size();
        }
        return -1;
    }

    private static Collection<?> elements(Object value) {
        if (value instanceof Map) {
            return ((Map<?, ?>) value).values();
        }
        if (value instanceof Collection) {
            return (Collection<?>) value;
        }
        if (value instanceof MatrixCell) {
            MatrixCell c = (MatrixCell) value;
            List<Object> out = new ArrayList<Object>();
            for (int i = 0; i < c.size(); i++) {
                out.add(c.get(i));
            }
            return out;
        }
        return null;
    }

    static boolean shapeAdmits(Object value, String shape, Map<Character, Double> dims) {
        String[] parts = shape.split("x", -1);
        if (parts.length == 1) {
            return extentAdmits(parts[0], extent(value), dims);
        }
        if (parts.length != 2) {
            return false;
        }
        if (value instanceof Matrix) {
            Matrix m = (Matrix) value;
            return extentAdmits(parts[0], m.getNumRows(), dims) && extentAdmits(parts[1], m.getNumCols(), dims);
        }
        Collection<?> el = elements(value);
        if (el == null || !extentAdmits(parts[0], el.size(), dims)) {
            return false;
        }
        for (Object x : el) {
            if (x != null && !isEmpty(x) && !extentAdmits(parts[1], extent(x), dims)) {
                return false;
            }
        }
        return true;
    }

    /** '*' admits any extent; a trailing '?' makes the extent an upper bound. */
    static boolean extentAdmits(String tok, int n, Map<Character, Double> dims) {
        if (n < 0) {
            return false;
        }
        boolean upper = tok.endsWith("?");
        if (upper) {
            tok = tok.substring(0, tok.length() - 1);
        }
        if ("*".equals(tok)) {
            return true;
        }
        double total = 0;
        for (String term : tok.split("\\+")) {
            Matcher m = TERM.matcher(term);
            if (!m.matches() || (m.group(1).isEmpty() && m.group(2).isEmpty())) {
                return false;
            }
            double f = m.group(1).isEmpty() ? 1 : Double.parseDouble(m.group(1));
            for (char ch : m.group(2).toCharArray()) {
                Double d = dims.get(ch);
                f *= (d == null) ? Double.NaN : d;
            }
            total += f;
        }
        return upper ? n <= total : n == total;
    }

    private static String describe(Object value) {
        if (value instanceof Matrix) {
            Matrix m = (Matrix) value;
            return "[" + m.getNumRows() + " " + m.getNumCols() + "]";
        }
        Collection<?> el = elements(value);
        if (el == null) {
            return "of size " + extent(value);
        }
        List<String> inner = new ArrayList<String>();
        for (Object x : el) {
            String s = (x == null) ? "null" : String.valueOf(extent(x));
            if (!inner.contains(s)) {
                inner.add(s);
            }
        }
        return "of size " + el.size() + " (element extents " + String.join(",", inner) + ")";
    }
}
