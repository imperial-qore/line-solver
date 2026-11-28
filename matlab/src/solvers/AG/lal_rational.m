classdef lal_rational
    % LAL_RATIONAL Exact rational number backed by java.math.BigInteger
    %
    % Scalar value class used by the SolverAG LAL RCAT certificate in place of
    % Python's fractions.Fraction. The value num/den is kept normalized:
    % gcd(num, den) = 1 and den > 0. Arithmetic accepts a lal_rational or a
    % double on either side; a double is converted EXACTLY (fromDouble), as
    % Fraction.from_float does.
    %
    % Copyright (c) 2012-2026, Imperial College London
    % All rights reserved.

    properties (SetAccess = private)
        num   % java.math.BigInteger
        den   % java.math.BigInteger, positive
    end

    methods
        function r = lal_rational(num, den)
            % R = LAL_RATIONAL(NUM, DEN) integers (double or BigInteger)
            if nargin < 1, num = 0; end
            if nargin < 2, den = 1; end
            n = lal_rational.big(num);
            d = lal_rational.big(den);
            if d.signum() == 0
                error('LINE:internal:Rational', 'Rational with a zero denominator');
            end
            if d.signum() < 0
                n = n.negate(); d = d.negate();
            end
            g = n.gcd(d);
            if g.signum() ~= 0 && g.compareTo(java.math.BigInteger.ONE) ~= 0
                n = n.divide(g); d = d.divide(g);
            end
            r.num = n;
            r.den = d;
        end

        function c = plus(a, b)
            a = lal_rational.of(a); b = lal_rational.of(b);
            c = lal_rational(a.num.multiply(b.den).add(b.num.multiply(a.den)), a.den.multiply(b.den));
        end

        function c = minus(a, b)
            a = lal_rational.of(a); b = lal_rational.of(b);
            c = lal_rational(a.num.multiply(b.den).subtract(b.num.multiply(a.den)), a.den.multiply(b.den));
        end

        function c = uminus(a)
            c = lal_rational(a.num.negate(), a.den);
        end

        function c = times(a, b)
            a = lal_rational.of(a); b = lal_rational.of(b);
            c = lal_rational(a.num.multiply(b.num), a.den.multiply(b.den));
        end

        function c = mtimes(a, b)
            c = times(a, b);
        end

        function c = rdivide(a, b)
            a = lal_rational.of(a); b = lal_rational.of(b);
            if b.num.signum() == 0
                error('LINE:internal:Rational', 'Rational division by zero');
            end
            c = lal_rational(a.num.multiply(b.den), a.den.multiply(b.num));
        end

        function c = mrdivide(a, b)
            c = rdivide(a, b);
        end

        function c = abs(a)
            c = lal_rational(a.num.abs(), a.den);
        end

        function s = sign(a)
            s = double(a.num.signum());
        end

        function k = cmp(a, b)
            % K = CMP(A, B) -1, 0 or 1
            a = lal_rational.of(a); b = lal_rational.of(b);
            k = double(a.num.multiply(b.den).compareTo(b.num.multiply(a.den)));
            k = sign(k);
        end

        function tf = eq(a, b)
            a = lal_rational.of(a); b = lal_rational.of(b);
            tf = a.num.equals(b.num) && a.den.equals(b.den);
        end

        function tf = ne(a, b)
            tf = ~eq(a, b);
        end

        function tf = gt(a, b)
            tf = cmp(a, b) > 0;
        end

        function tf = ge(a, b)
            tf = cmp(a, b) >= 0;
        end

        function tf = lt(a, b)
            tf = cmp(a, b) < 0;
        end

        function tf = le(a, b)
            tf = cmp(a, b) <= 0;
        end

        function tf = iszero(a)
            tf = a.num.signum() == 0;
        end

        function x = double(a)
            % X = DOUBLE(A) nearest double (60 significant decimal digits first)
            mc = java.math.MathContext(60);
            q = java.math.BigDecimal(a.num).divide(java.math.BigDecimal(a.den), mc);
            x = q.doubleValue();
        end

        function n = bitLength(a)
            % N = BITLENGTH(A) the larger of the numerator and denominator bit lengths
            n = max(double(a.num.abs().bitLength()), double(a.den.bitLength()));
        end

        function s = char(a)
            % S = CHAR(A) 'n' or 'n/d', as str(Fraction)
            if a.den.equals(java.math.BigInteger.ONE)
                s = char(a.num.toString());
            else
                s = [char(a.num.toString()) '/' char(a.den.toString())];
            end
        end

        function r = limitDenominator(self, maxDen)
            % R = LIMITDENOMINATOR(SELF, MAXDEN) closest rational with den <= MAXDEN
            %
            % Port of fractions.Fraction.limit_denominator.
            if maxDen < 1
                error('LINE:input:Argument', 'max_denominator should be at least 1');
            end
            md = lal_rational.big(maxDen);
            if self.den.compareTo(md) <= 0
                r = self;
                return
            end
            p0 = java.math.BigInteger.ZERO; q0 = java.math.BigInteger.ONE;
            p1 = java.math.BigInteger.ONE; q1 = java.math.BigInteger.ZERO;
            n = self.num; d = self.den;
            while true
                a = lal_rational.floordiv(n, d);
                q2 = q0.add(a.multiply(q1));
                if q2.compareTo(md) > 0
                    break
                end
                np0 = p1; nq0 = q1; np1 = p0.add(a.multiply(p1)); nq1 = q2;
                p0 = np0; q0 = nq0; p1 = np1; q1 = nq1;
                nd = n.subtract(a.multiply(d));
                n = d; d = nd;
            end
            k = lal_rational.floordiv(md.subtract(q0), q1);
            bound1 = lal_rational(p0.add(k.multiply(p1)), q0.add(k.multiply(q1)));
            bound2 = lal_rational(p1, q1);
            if le(abs(minus(bound2, self)), abs(minus(bound1, self)))
                r = bound2;
            else
                r = bound1;
            end
        end
    end

    methods (Static)
        function r = fromDouble(x)
            % R = FROMDOUBLE(X) the exact value of the binary double X
            if ~isfinite(x)
                error('LINE:input:Argument', 'Cannot convert a non-finite value to a rational');
            end
            bd = java.math.BigDecimal(double(x));
            unscaled = bd.unscaledValue();
            scale = double(bd.scale());
            ten = java.math.BigInteger.TEN;
            if scale <= 0
                r = lal_rational(unscaled.multiply(ten.pow(-scale)), java.math.BigInteger.ONE);
            else
                r = lal_rational(unscaled, ten.pow(scale));
            end
        end

        function r = of(x)
            % R = OF(X) lal_rational from a lal_rational or a double
            if isa(x, 'lal_rational')
                r = x;
            else
                r = lal_rational.fromDouble(x);
            end
        end

        function b = big(x)
            % B = BIG(X) java.math.BigInteger from a BigInteger or integral double
            if isa(x, 'java.math.BigInteger')
                b = x;
                return
            end
            x = double(x);
            if x ~= round(x) || ~isfinite(x)
                error('LINE:internal:Rational', 'Rational parts must be integers');
            end
            if abs(x) < 2^53
                b = java.math.BigInteger.valueOf(int64(x));
            else
                b = java.math.BigDecimal(x).toBigInteger();
            end
        end

        function q = floordiv(n, d)
            % Q = FLOORDIV(N, D) Python floor division of BigIntegers
            qr = n.divideAndRemainder(d);
            q = qr(1);
            if qr(2).signum() ~= 0 && (qr(2).signum() ~= d.signum())
                q = q.subtract(java.math.BigInteger.ONE);
            end
        end
    end
end
