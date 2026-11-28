package jline.lang.lal;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/**
 * A small column-named result table with provenance attributes, the Java
 * counterpart of the pandas {@code DataFrame} (and its {@code attrs}) returned
 * by the Python LAL solvers. Attribute keys keep the Python spelling
 * ({@code method}, {@code exact}, {@code truncated}, {@code fallback_reason},
 * {@code converged}, ...).
 */
public class LalTable {
    private final List<String> columns;
    private final List<Object[]> rows = new ArrayList<Object[]>();
    private final LinkedHashMap<String, Object> attrs = new LinkedHashMap<String, Object>();

    public LalTable(String... columns) {
        this.columns = Collections.unmodifiableList(new ArrayList<String>(Arrays.asList(columns)));
    }

    public LalTable(List<String> columns) {
        this.columns = Collections.unmodifiableList(new ArrayList<String>(columns));
    }

    /** Append one row; its length must match the column count. */
    public LalTable addRow(Object... values) {
        if (values.length != columns.size()) {
            throw new IllegalArgumentException("row has " + values.length + " values for " + columns.size() + " columns");
        }
        rows.add(values.clone());
        return this;
    }

    public List<String> getColumns() { return columns; }
    public int getNumRows() { return rows.size(); }
    public int size() { return rows.size(); }
    public boolean isEmpty() { return rows.isEmpty(); }

    public int columnIndex(String column) {
        int k = columns.indexOf(column);
        if (k < 0) throw new IllegalArgumentException("Unknown column " + column);
        return k;
    }

    public Object get(int row, String column) { return rows.get(row)[columnIndex(column)]; }
    public Object[] getRow(int row) { return rows.get(row).clone(); }

    public double getDouble(int row, String column) {
        Object v = get(row, column);
        return v == null ? Double.NaN : ((Number) v).doubleValue();
    }

    public String getString(int row, String column) {
        Object v = get(row, column);
        return v == null ? null : v.toString();
    }

    public List<Object> getColumn(String column) {
        int k = columnIndex(column);
        List<Object> out = new ArrayList<Object>();
        for (Object[] r : rows) out.add(r[k]);
        return out;
    }

    public double[] getDoubleColumn(String column) {
        int k = columnIndex(column);
        double[] out = new double[rows.size()];
        for (int i = 0; i < out.length; i++) {
            Object v = rows.get(i)[k];
            out[i] = v == null ? Double.NaN : ((Number) v).doubleValue();
        }
        return out;
    }

    /** First row whose {@code keyColumn} equals {@code key}, or -1. */
    public int findRow(String keyColumn, Object key) {
        int k = columnIndex(keyColumn);
        for (int i = 0; i < rows.size(); i++) {
            Object v = rows.get(i)[k];
            if (v == null ? key == null : v.equals(key)) return i;
        }
        return -1;
    }

    /** First row whose two key columns equal the two keys, or -1. */
    public int findRow(String keyColumn1, Object key1, String keyColumn2, Object key2) {
        int k1 = columnIndex(keyColumn1), k2 = columnIndex(keyColumn2);
        for (int i = 0; i < rows.size(); i++) {
            Object[] r = rows.get(i);
            if (key1.equals(r[k1]) && key2.equals(r[k2])) return i;
        }
        return -1;
    }

    /** Value of {@code column} in the row keyed by {@code keyColumn == key}. */
    public double lookup(String keyColumn, Object key, String column) {
        int i = findRow(keyColumn, key);
        if (i < 0) throw new IllegalArgumentException("No row with " + keyColumn + " = " + key);
        return getDouble(i, column);
    }

    /** Mutable provenance attributes (Python {@code DataFrame.attrs}). */
    public Map<String, Object> getAttrs() { return attrs; }
    public Object getAttr(String key) { return attrs.get(key); }
    public LalTable setAttr(String key, Object value) { attrs.put(key, value); return this; }

    /** Deep copy of the rows and a shallow copy of the attributes. */
    public LalTable copy() {
        LalTable t = new LalTable(columns);
        for (Object[] r : rows) t.rows.add(r.clone());
        t.attrs.putAll(attrs);
        return t;
    }

    @Override
    public String toString() {
        int n = columns.size();
        String[][] cells = new String[rows.size() + 1][n];
        int[] width = new int[n];
        for (int j = 0; j < n; j++) cells[0][j] = columns.get(j);
        for (int i = 0; i < rows.size(); i++) {
            for (int j = 0; j < n; j++) {
                Object v = rows.get(i)[j];
                cells[i + 1][j] = v instanceof Double ? LalFormat.pyFloat((Double) v) : String.valueOf(v);
            }
        }
        for (String[] r : cells) for (int j = 0; j < n; j++) width[j] = Math.max(width[j], r[j].length());
        StringBuilder sb = new StringBuilder();
        for (String[] r : cells) {
            for (int j = 0; j < n; j++) {
                if (j > 0) sb.append("  ");
                sb.append(String.format("%" + width[j] + "s", r[j]));
            }
            sb.append('\n');
        }
        return sb.toString();
    }

    public void print() { System.out.print(toString()); }
}
