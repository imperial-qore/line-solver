/**
 * @file Laplace-Stieltjes Transform functional interface
 *
 * @since LINE 3.0
 */
package jline.api.aoi;

import org.apache.commons.math3.complex.Complex;

import jline.io.ErrorId;
import jline.io.LineUnsupportedException;

/**
 * Functional interface for Laplace-Stieltjes Transform evaluation.
 *
 * <p>Evaluates the LST at a point s of the complex plane, as MATLAB's
 * {@code @(s)} handles and the Python callables do: {@link #evaluate(double)}
 * at a real point, {@link #evaluate(Complex)} at a complex one, and the array
 * overloads elementwise over a vector of points.</p>
 *
 * <p>The real method is the single abstract one, so a lambda still defines an
 * LST. Such a lambda is real-only: its complex evaluation accepts a point on
 * the real axis and refuses any other by name
 * ({@code LINE:unsupported:ComplexArgument}). Every LST the AoI API builds
 * (the {@code aoi_lst_*} factories and every {@code lstAoI} it returns)
 * overrides the complex method and evaluates exactly at complex arguments, as
 * long as the transforms it was built from do.</p>
 */
public interface LstFunction {
    /**
     * Evaluate the LST at a real point s.
     *
     * @param s The point at which to evaluate the LST
     * @return The value of the LST at s
     */
    double evaluate(double s);

    /**
     * Evaluate the LST at a complex point s.
     *
     * @param s The point at which to evaluate the LST
     * @return The value of the LST at s
     */
    default Complex evaluate(Complex s) {
        if (s.getImaginary() == 0.0) {
            return new Complex(evaluate(s.getReal()));
        }
        throw new LineUnsupportedException(ErrorId.unsupported("ComplexArgument"),
                "this LstFunction defines only its real evaluation, so it cannot be evaluated at the complex point "
                + s + "; override evaluate(Complex) to extend it to the complex plane");
    }

    /**
     * Evaluate the LST elementwise over a vector of real points.
     */
    default double[] evaluate(double[] s) {
        double[] out = new double[s.length];
        for (int i = 0; i < s.length; i++) {
            out[i] = evaluate(s[i]);
        }
        return out;
    }

    /**
     * Evaluate the LST elementwise over a vector of complex points.
     */
    default Complex[] evaluate(Complex[] s) {
        Complex[] out = new Complex[s.length];
        for (int i = 0; i < s.length; i++) {
            out[i] = evaluate(s[i]);
        }
        return out;
    }
}
