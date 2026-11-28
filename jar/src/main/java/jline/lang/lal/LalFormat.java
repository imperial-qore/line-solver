package jline.lang.lal;

import java.util.List;

/** Python-compatible formatting helpers used in messages and model signatures. */
public final class LalFormat {
    private LalFormat() {}

    /** Python {@code repr(float)}: shortest round-trip digits, {@code inf}/{@code nan}. */
    public static String pyFloat(double v) {
        if (Double.isNaN(v)) return "nan";
        if (Double.isInfinite(v)) return v > 0 ? "inf" : "-inf";
        if (v == Math.rint(v) && Math.abs(v) < 1e16) {
            String s = Long.toString((long) v);
            if (v == 0 && 1.0 / v < 0) s = "-0";
            return s + ".0";
        }
        String s = Double.toString(v);
        int e = s.indexOf('E');
        if (e < 0) return s;
        String mant = s.substring(0, e);
        int exp = Integer.parseInt(s.substring(e + 1));
        if (mant.endsWith(".0")) mant = mant.substring(0, mant.length() - 2);
        if (exp >= -4 && exp < 16) {
            return new java.math.BigDecimal(s).toPlainString();
        }
        return mant + "e" + (exp < 0 ? "-" : "+") + (Math.abs(exp) < 10 ? "0" : "") + Math.abs(exp);
    }

    /** Python tuple representation of a list of objects (one-element tuples keep the comma). */
    public static String tuple(List<?> items) {
        StringBuilder sb = new StringBuilder("(");
        for (int i = 0; i < items.size(); i++) {
            if (i > 0) sb.append(", ");
            sb.append(items.get(i));
        }
        if (items.size() == 1) sb.append(",");
        return sb.append(")").toString();
    }

    /** Python {@code format(v, 'g')}: six significant digits, trailing zeros removed. */
    public static String pyG(double v) {
        if (Double.isNaN(v)) return "nan";
        if (Double.isInfinite(v)) return v > 0 ? "inf" : "-inf";
        if (v == 0) return (1.0 / v < 0) ? "-0" : "0";
        java.math.BigDecimal bd = new java.math.BigDecimal(v).round(new java.math.MathContext(6, java.math.RoundingMode.HALF_EVEN));
        int exp = bd.precision() - bd.scale() - 1;
        if (exp < -4 || exp >= 6) {
            java.math.BigDecimal mant = bd.movePointLeft(exp).stripTrailingZeros();
            String m = mant.toPlainString();
            return m + "e" + (exp < 0 ? "-" : "+") + (Math.abs(exp) < 10 ? "0" : "") + Math.abs(exp);
        }
        String plain = bd.stripTrailingZeros().toPlainString();
        return plain;
    }
}
