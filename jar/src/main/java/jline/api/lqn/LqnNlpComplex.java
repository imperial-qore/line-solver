/*
 * Copyright (c) 2012-2026, QORE Lab, Imperial College London
 * All rights reserved.
 */
package jline.api.lqn;

/**
 * An immutable complex scalar for the COMPLEX-STEP derivatives of the NLP program.
 *
 * <p>The program differentiates its rate functions and its fork closure by complex
 * step: f(x + ih) has imaginary part h*f'(x) + O(h^3), which is exact to machine
 * precision for an analytic f. Only the handful of operations the program and the
 * queue-dependent rate grammar ({@link LqnLld}) need are here, written so that an
 * argument with a zero imaginary part goes through exactly the real arithmetic
 * (python's complex arithmetic, which this mirrors, has the same property).</p>
 *
 * <p>{@code cplx} records whether the value is of COMPLEX TYPE in python's sense:
 * once a complex operand enters an expression the result stays complex even if its
 * imaginary part happens to cancel, and a few operations (python's {@code max},
 * {@code min}, {@code math.*}) refuse a complex argument whatever its value.</p>
 */
public final class LqnNlpComplex {

    public final double re;
    public final double im;
    public final boolean cplx;

    public LqnNlpComplex(double re, double im, boolean cplx) {
        this.re = re;
        this.im = im;
        this.cplx = cplx;
    }

    /** A real number. */
    public static LqnNlpComplex real(double x) {
        return new LqnNlpComplex(x, 0.0, false);
    }

    /** A complex number, complex-typed whatever its imaginary part. */
    public static LqnNlpComplex of(double re, double im) {
        return new LqnNlpComplex(re, im, true);
    }

    public boolean isComplex() {
        return cplx;
    }

    public LqnNlpComplex add(LqnNlpComplex b) {
        return new LqnNlpComplex(re + b.re, im + b.im, cplx || b.cplx);
    }

    public LqnNlpComplex sub(LqnNlpComplex b) {
        return new LqnNlpComplex(re - b.re, im - b.im, cplx || b.cplx);
    }

    public LqnNlpComplex neg() {
        return new LqnNlpComplex(-re, -im, cplx);
    }

    public LqnNlpComplex mul(LqnNlpComplex b) {
        if (!cplx && !b.cplx) {
            return real(re * b.re);
        }
        return new LqnNlpComplex(re * b.re - im * b.im, re * b.im + im * b.re, true);
    }

    public LqnNlpComplex mul(double s) {
        if (!cplx) {
            return real(re * s);
        }
        return new LqnNlpComplex(re * s, im * s, true);
    }

    /**
     * Division as CPython's {@code _Py_c_quot}: scaled by the larger component of
     * the divisor, so a real divisor divides exactly.
     *
     * @throws ArithmeticException on a zero divisor, as python raises ZeroDivisionError
     */
    public LqnNlpComplex div(LqnNlpComplex b) {
        if (!cplx && !b.cplx) {
            if (b.re == 0.0) {
                throw new ArithmeticException("ZeroDivisionError: float division by zero");
            }
            return real(re / b.re);
        }
        double abr = Math.abs(b.re);
        double abi = Math.abs(b.im);
        if (abr == 0.0 && abi == 0.0) {
            throw new ArithmeticException("ZeroDivisionError: complex division by zero");
        }
        if (abr >= abi) {
            double ratio = b.im / b.re;
            double denom = b.re + b.im * ratio;
            return of((re + im * ratio) / denom, (im - re * ratio) / denom);
        }
        double ratio = b.re / b.im;
        double denom = b.re * ratio + b.im;
        return of((re * ratio + im) / denom, (im * ratio - re) / denom);
    }

    public LqnNlpComplex exp() {
        if (!cplx) {
            return real(Math.exp(re));
        }
        double e = Math.exp(re);
        return of(e * Math.cos(im), e * Math.sin(im));
    }

    /** Principal logarithm; a negative real argument gives NaN, as numpy's real log does. */
    public LqnNlpComplex log() {
        if (!cplx) {
            return real(re < 0 ? Double.NaN : Math.log(re));
        }
        return of(Math.log(Math.hypot(re, im)), Math.atan2(im, re));
    }

    /** Principal square root; a negative real argument gives NaN, as numpy's real sqrt does. */
    public LqnNlpComplex sqrt() {
        if (!cplx) {
            return real(re < 0 ? Double.NaN : Math.sqrt(re));
        }
        if (re == 0.0 && im == 0.0) {
            return of(0.0, im);
        }
        double r = Math.hypot(re, im);
        double s = Math.sqrt(0.5 * (r + Math.abs(re)));
        if (re >= 0) {
            return of(s, im / (2.0 * s));
        }
        return of(Math.abs(im) / (2.0 * s), Math.copySign(s, im));
    }

    public LqnNlpComplex sin() {
        if (!cplx) {
            return real(Math.sin(re));
        }
        return of(Math.sin(re) * Math.cosh(im), Math.cos(re) * Math.sinh(im));
    }

    public LqnNlpComplex cos() {
        if (!cplx) {
            return real(Math.cos(re));
        }
        return of(Math.cos(re) * Math.cosh(im), -Math.sin(re) * Math.sinh(im));
    }

    public LqnNlpComplex tanh() {
        if (!cplx) {
            return real(Math.tanh(re));
        }
        if (Math.abs(re) > 350.0) {
            // cosh(2a) has overflowed: tanh is +-1 to every digit, with a vanishing imaginary part
            return of(Math.copySign(1.0, re), 2.0 * Math.sin(2.0 * im) * Math.exp(-2.0 * Math.abs(re)));
        }
        double d = Math.cosh(2.0 * re) + Math.cos(2.0 * im);
        return of(Math.sinh(2.0 * re) / d, Math.sin(2.0 * im) / d);
    }

    /** The modulus, a REAL number: python's abs of a complex is a float. */
    public LqnNlpComplex abs() {
        if (!cplx) {
            return real(Math.abs(re));
        }
        return real(Math.hypot(re, im));
    }

    /**
     * Python's {@code **}. Two reals take the real power, except that a negative
     * base under a fractional exponent turns complex as python's does. A complex
     * operand with an integral real exponent of modulus at most 100 is raised by
     * repeated multiplication (CPython's {@code c_powi}); anything else is
     * exp(y*log(x)).
     */
    public LqnNlpComplex pow(LqnNlpComplex y) {
        if (!cplx && !y.cplx) {
            if (re < 0 && y.re != Math.rint(y.re)) {
                return of(re, 0.0).pow(of(y.re, 0.0));
            }
            if (re == 0.0 && y.re < 0) {
                throw new ArithmeticException("ZeroDivisionError: 0.0 cannot be raised to a negative power");
            }
            return real(Math.pow(re, y.re));
        }
        if (y.im == 0.0 && y.re == Math.rint(y.re) && Math.abs(y.re) <= 100.0) {
            long k = (long) y.re;
            if (k == 0) {
                return of(1.0, 0.0);
            }
            LqnNlpComplex p = powu(Math.abs(k));
            return k > 0 ? p : of(1.0, 0.0).div(p);
        }
        if (y.re == 0.0 && y.im == 0.0) {
            return of(1.0, 0.0);
        }
        if (re == 0.0 && im == 0.0) {
            if (y.im != 0.0 || y.re < 0.0) {
                throw new ArithmeticException("ZeroDivisionError: 0.0 to a negative or complex power");
            }
            return of(0.0, 0.0);
        }
        double vabs = Math.hypot(re, im);
        double len = Math.pow(vabs, y.re);
        double at = Math.atan2(im, re);
        double phase = at * y.re;
        if (y.im != 0.0) {
            len /= Math.exp(at * y.im);
            phase += y.im * Math.log(vabs);
        }
        return of(len * Math.cos(phase), len * Math.sin(phase));
    }

    /** CPython's {@code c_powu}: binary exponentiation by squaring. */
    private LqnNlpComplex powu(long n) {
        LqnNlpComplex r = of(1.0, 0.0);
        LqnNlpComplex p = of(re, im);
        long mask = 1;
        while (mask > 0 && n >= mask) {
            if ((n & mask) != 0) {
                r = r.mul(p);
            }
            mask <<= 1;
            p = p.mul(p);
        }
        return r;
    }

    @Override
    public String toString() {
        if (!cplx) {
            return LqnLld.pyRepr(re);
        }
        String r = re == 0.0 && 1.0 / re > 0 ? "" : LqnLld.pyRepr(re);
        String i = LqnLld.pyRepr(im);
        if (r.isEmpty()) {
            return i + "j";
        }
        return "(" + r + (im >= 0 || Double.isNaN(im) ? "+" : "") + i + "j)";
    }
}
