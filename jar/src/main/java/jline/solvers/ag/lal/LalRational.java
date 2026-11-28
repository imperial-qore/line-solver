package jline.solvers.ag.lal;

import java.math.BigDecimal;
import java.math.BigInteger;
import java.math.MathContext;

/**
 * Exact rational number over {@link BigInteger}, the Java twin of Python's
 * {@code fractions.Fraction} as the LAL RCAT certificate uses it: exact
 * conversion from a binary double, field arithmetic in lowest terms and
 * {@code limit_denominator}.
 */
public final class LalRational implements Comparable<LalRational> {
    public static final LalRational ZERO = new LalRational(BigInteger.ZERO, BigInteger.ONE);
    public static final LalRational ONE = new LalRational(BigInteger.ONE, BigInteger.ONE);

    private final BigInteger num;
    private final BigInteger den;

    private LalRational(BigInteger num, BigInteger den) {
        this.num = num;
        this.den = den;
    }

    /** n/d in lowest terms with a positive denominator. */
    public static LalRational of(BigInteger n, BigInteger d) {
        if (d.signum() == 0) throw new ArithmeticException("Fraction(" + n + ", 0)");
        if (d.signum() < 0) {
            n = n.negate();
            d = d.negate();
        }
        BigInteger g = n.gcd(d);
        if (g.signum() != 0 && !g.equals(BigInteger.ONE)) {
            n = n.divide(g);
            d = d.divide(g);
        }
        return new LalRational(n, d);
    }

    public static LalRational of(long n, long d) {
        return of(BigInteger.valueOf(n), BigInteger.valueOf(d));
    }

    public static LalRational of(long n) {
        return new LalRational(BigInteger.valueOf(n), BigInteger.ONE);
    }

    /** Exact value of a finite binary double (Python {@code Fraction.from_float}). */
    public static LalRational fromDouble(double x) {
        if (Double.isNaN(x) || Double.isInfinite(x)) {
            throw new IllegalArgumentException("cannot convert " + x + " to a rational");
        }
        if (x == 0) return ZERO;
        long bits = Double.doubleToLongBits(x);
        int sign = (bits >> 63) == 0 ? 1 : -1;
        int exponent = (int) ((bits >> 52) & 0x7ffL);
        long mantissa = bits & 0x000fffffffffffffL;
        if (exponent == 0) {
            exponent = 1;
        } else {
            mantissa |= 1L << 52;
        }
        exponent -= 1075;
        BigInteger n = BigInteger.valueOf(sign * mantissa);
        if (exponent >= 0) return of(n.shiftLeft(exponent), BigInteger.ONE);
        return of(n, BigInteger.ONE.shiftLeft(-exponent));
    }

    public BigInteger numerator() { return num; }
    public BigInteger denominator() { return den; }
    public int signum() { return num.signum(); }
    public boolean isZero() { return num.signum() == 0; }

    public LalRational add(LalRational o) {
        if (den.equals(o.den)) return of(num.add(o.num), den);
        return of(num.multiply(o.den).add(o.num.multiply(den)), den.multiply(o.den));
    }

    public LalRational subtract(LalRational o) {
        if (den.equals(o.den)) return of(num.subtract(o.num), den);
        return of(num.multiply(o.den).subtract(o.num.multiply(den)), den.multiply(o.den));
    }

    public LalRational multiply(LalRational o) {
        if (num.signum() == 0 || o.num.signum() == 0) return ZERO;
        return of(num.multiply(o.num), den.multiply(o.den));
    }

    public LalRational divide(LalRational o) {
        if (o.num.signum() == 0) throw new ArithmeticException("Fraction division by zero");
        return of(num.multiply(o.den), den.multiply(o.num));
    }

    public LalRational negate() { return new LalRational(num.negate(), den); }
    public LalRational abs() { return num.signum() < 0 ? negate() : this; }

    /**
     * Closest rational with denominator at most {@code maxDenominator}
     * (Python {@code Fraction.limit_denominator}, same tie rule).
     */
    public LalRational limitDenominator(long maxDenominator) {
        if (maxDenominator < 1) throw new IllegalArgumentException("max_denominator should be at least 1");
        BigInteger maxD = BigInteger.valueOf(maxDenominator);
        if (den.compareTo(maxD) <= 0) return this;
        BigInteger p0 = BigInteger.ZERO, q0 = BigInteger.ONE, p1 = BigInteger.ONE, q1 = BigInteger.ZERO;
        BigInteger n = num, d = den;
        while (true) {
            BigInteger a = floorDiv(n, d);
            BigInteger q2 = q0.add(a.multiply(q1));
            if (q2.compareTo(maxD) > 0) break;
            BigInteger np0 = p1, nq0 = q1, np1 = p0.add(a.multiply(p1));
            p0 = np0;
            q0 = nq0;
            p1 = np1;
            q1 = q2;
            BigInteger nd = n.subtract(a.multiply(d));
            n = d;
            d = nd;
        }
        BigInteger k = floorDiv(maxD.subtract(q0), q1);
        BigInteger qk = q0.add(k.multiply(q1));
        if (BigInteger.valueOf(2).multiply(d).multiply(qk).compareTo(den) <= 0) {
            return of(p1, q1);
        }
        return of(p0.add(k.multiply(p1)), qk);
    }

    private static BigInteger floorDiv(BigInteger a, BigInteger b) {
        BigInteger[] qr = a.divideAndRemainder(b);
        if (qr[1].signum() != 0 && (qr[1].signum() != b.signum())) return qr[0].subtract(BigInteger.ONE);
        return qr[0];
    }

    /** Nearest double (Python {@code float(Fraction)}). */
    public double doubleValue() {
        if (num.signum() == 0) return 0.0;
        return new BigDecimal(num).divide(new BigDecimal(den), new MathContext(64)).doubleValue();
    }

    @Override
    public int compareTo(LalRational o) {
        return num.multiply(o.den).compareTo(o.num.multiply(den));
    }

    @Override
    public boolean equals(Object o) {
        if (!(o instanceof LalRational)) return false;
        LalRational r = (LalRational) o;
        return num.equals(r.num) && den.equals(r.den);
    }

    @Override
    public int hashCode() { return 31 * num.hashCode() + den.hashCode(); }

    /** Python {@code str(Fraction)}: {@code n} or {@code n/d}. */
    @Override
    public String toString() {
        return den.equals(BigInteger.ONE) ? num.toString() : num + "/" + den;
    }
}
