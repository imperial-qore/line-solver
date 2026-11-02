/**
 * @file Result of fj_order_stat: CDF and expected value of the k-th order statistic
 *
 * @since LINE 3.0
 */
package jline.api.fj;

import java.util.Objects;

/**
 * [F_Yk, E_Yk] of {@link FJ_order_stat#fj_order_stat(double, int, int, java.util.function.DoubleUnaryOperator)}.
 */
public final class OrderStatResult {
    /** CDF of the k-th order statistic at y */
    public final double F_Yk;
    /** Expected value of the k-th order statistic */
    public final double E_Yk;

    public OrderStatResult(double F_Yk, double E_Yk) {
        this.F_Yk = F_Yk;
        this.E_Yk = E_Yk;
    }

    public double getF_Yk() { return F_Yk; }
    public double getE_Yk() { return E_Yk; }

    public double component1() { return F_Yk; }
    public double component2() { return E_Yk; }

    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (!(o instanceof OrderStatResult)) return false;
        OrderStatResult that = (OrderStatResult) o;
        return Double.compare(that.F_Yk, F_Yk) == 0
                && Double.compare(that.E_Yk, E_Yk) == 0;
    }

    @Override
    public int hashCode() {
        return Objects.hash(F_Yk, E_Yk);
    }

    @Override
    public String toString() {
        return "OrderStatResult(F_Yk=" + F_Yk + ", E_Yk=" + E_Yk + ")";
    }
}
