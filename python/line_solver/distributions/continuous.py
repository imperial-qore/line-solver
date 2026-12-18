"""
Continuous probability distributions for LINE (pure Python).

This module provides continuous distribution implementations including
exponential, deterministic, Erlang, hyperexponential, and other common
service time distributions.
"""

from typing import Optional, Tuple, Union, List
import numpy as np
from scipy import linalg


class _LazyStats:
    def __getattr__(self, name):
        from scipy import stats as _scipy_stats
        globals()['stats'] = _scipy_stats
        return getattr(_scipy_stats, name)


stats = _LazyStats()

from .base import ContinuousDistribution, Markovian



class Exp(ContinuousDistribution, Markovian):
    """
    Exponential distribution.

    The exponential distribution is the simplest continuous distribution
    for modeling service times in queueing systems. It has the memoryless
    property and SCV = 1.

    Args:
        rate: The rate parameter (lambda = 1/mean).
    """

    def __init__(self, rate: float):
        super().__init__()
        self._name = 'Exp'
        if rate <= 0:
            raise ValueError("Rate must be positive")
        self._rate = rate

    @classmethod
    def fit(cls, mean: float, scv: float = 1.0, skew: float = None) -> 'Exp':
        """
        Fit an exponential to the given moments (MATLAB Exp.fit).

        The exponential has SCV = 1 and skewness 2, so only the mean is used;
        the other moments are accepted for signature compatibility.
        """
        return cls.fit_mean_and_scv(mean, scv)

    @classmethod
    def fit_mean_and_scv(cls, mean: float, scv: float = 1.0) -> 'Exp':
        """
        Fit an exponential to a mean and SCV (MATLAB Exp.fitMeanAndSCV).

        An exponential cannot represent SCV != 1; MATLAB warns and uses SCV = 1,
        which is what happens here.
        """
        import warnings
        if abs(scv - 1.0) > 1e-3:
            warnings.warn('The exponential distribution cannot fit SCV != 1, '
                          'changing SCV to 1.', RuntimeWarning)
        return cls.fit_mean(mean)

    @classmethod
    def fitMeanAndSCV(cls, mean: float, scv: float = 1.0) -> 'Exp':
        """camelCase alias of fit_mean_and_scv (MATLAB/JAR spelling)."""
        return cls.fit_mean_and_scv(mean, scv)

    @classmethod
    def fit_mean(cls, mean: float) -> 'Exp':
        """
        Create an exponential distribution with the given mean.

        THE RATE IS CLAMPED to [GlobalConstants.Zero, GlobalConstants.Immediate],
        which is what MATLAB `Exp.fitMean` and the JAR twin both do
        (`min(Immediate, max(Zero, 1/MEAN))`) and what `fitRate` below already
        did here. Without it a mean BELOW FineTol (1e-8) built a different model
        in each codebase from the same script: `Exp.fit_mean(5e-10)` gave a rate
        of 2e9 where MATLAB gave 1e8, so `lqn_sockshop`, whose bookkeeping
        activities are written `Exp.fitMean(0.0000000005)`, round-tripped
        Python -> MATLAB into a model with 20x smaller demands at those
        activities. It disagreed only where the answer is near zero, which is
        exactly where a RELATIVE comparison is most severe: the JSON parity row
        reported maxrel=1 on QLen.

        Args:
            mean: Target mean.

        Returns:
            Exp distribution with the clamped rate.
        """
        if mean < 0:
            raise ValueError("Mean must be positive")
        from ..constants import GlobalConstants
        # A zero mean is the immediate activity, not a malformed one; MATLAB
        # takes 1/0 = Inf through the same min() and lands on Immediate.
        rate = GlobalConstants.Immediate if mean == 0 else 1.0 / mean
        return cls.fitRate(rate)

    # CamelCase alias
    fitMean = fit_mean

    @property
    def rate(self) -> float:
        """Get the rate parameter."""
        return self._rate

    @rate.setter
    def rate(self, value: float):
        """Set the rate parameter."""
        if value <= 0:
            raise ValueError("Rate must be positive")
        self._rate = value
        

    def getMean(self) -> float:
        """Get the mean (1/rate)."""
        return 1.0 / self._rate

    def getVar(self) -> float:
        """Get the variance (1/rate^2)."""
        return 1.0 / (self._rate ** 2)

    def getSCV(self) -> float:
        """Get the squared coefficient of variation (always 1 for exponential)."""
        return 1.0

    def getSkew(self) -> float:
        """Get the skewness (always 2 for exponential)."""
        return 2.0

    def evalCDF(self, x: float) -> float:
        """Evaluate the CDF at point x; elementwise on an array (smp_stage_cif)."""
        xv = np.asarray(x, dtype=float)
        F = np.where(xv < 0, 0.0, 1.0 - np.exp(-self._rate * np.maximum(xv, 0.0)))
        return float(F) if F.ndim == 0 else F

    def evalPDF(self, x: float) -> float:
        """Evaluate the PDF at point x."""
        if x < 0:
            return 0.0
        return self._rate * np.exp(-self._rate * x)

    def sample(self, n: int = 1, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        """Generate random samples."""
        if rng is None:
            rng = np.random.default_rng()
        return rng.exponential(scale=1.0/self._rate, size=n)

    def getNumberOfPhases(self) -> int:
        """Get the number of phases (1 for exponential)."""
        return 1

    def getD0(self) -> np.ndarray:
        """Get the D0 matrix for MAP representation."""
        return np.array([[-self._rate]])

    def getD1(self) -> np.ndarray:
        """Get the D1 matrix for MAP representation."""
        return np.array([[self._rate]])

    def getMu(self) -> np.ndarray:
        """Get the service rates in each phase."""
        return np.array([self._rate])

    def getPhi(self) -> np.ndarray:
        """Get the completion probabilities from each phase."""
        return np.array([1.0])

    def getInitProb(self) -> np.ndarray:
        """Get the initial probability vector."""
        return np.array([1.0])


    @classmethod
    def fitRate(cls, rate: float) -> 'Exp':
        """
        Create an exponential distribution with the given rate.

        THE RATE IS CLAMPED TO [GlobalConstants.Zero, GlobalConstants.Immediate],
        exactly as MATLAB Exp.fitRate, the JAR twin and the C++ `exp_rate` do. A
        fitter is fed a COMPUTED rate -- an iterate of SolverLN, a refreshed
        arrival rate -- and a rate of zero is a starved element rather than a
        malformed model: raising here aborted the whole layered solve of
        lqn_ofbiz on an activity whose throughput was still zero. A rate the
        caller writes itself still goes through the constructor, which refuses a
        non-positive one.

        Args:
            rate: The rate parameter (lambda).

        Returns:
            Exp distribution with the clamped rate.
        """
        from ..constants import GlobalConstants
        return cls(rate=min(GlobalConstants.Immediate,
                            max(GlobalConstants.Zero, float(rate))))

    # Snake_case alias
    fit_rate = fitRate

    # Aliases
    get_rate = lambda self: self._rate


class Det(ContinuousDistribution):
    """
    Deterministic (constant) distribution.

    All service times are exactly equal to the specified value.
    Has SCV = 0 (no variability).

    Args:
        value: The constant service time value.
    """

    def __init__(self, value: float):
        super().__init__()
        self._name = 'Det'
        if value < 0:
            raise ValueError("Value must be non-negative")
        self._value = value

    @property
    def value(self) -> float:
        """Get the constant value."""
        return self._value

    @value.setter
    def value(self, val: float):
        """Set the constant value."""
        if val < 0:
            raise ValueError("Value must be non-negative")
        self._value = val
        

    def getMean(self) -> float:
        """Get the mean (equals the constant value)."""
        return self._value

    def getVar(self) -> float:
        """Get the variance (always 0)."""
        return 0.0

    def getSCV(self) -> float:
        """Get the SCV (always 0)."""
        return 0.0

    def getSkew(self) -> float:
        """Get the skewness (undefined, return 0)."""
        return 0.0

    def evalCDF(self, x: float) -> float:
        """Evaluate the CDF at point x; elementwise on an array (smp_stage_cif)."""
        F = (np.asarray(x, dtype=float) >= self._value).astype(float)
        return float(F) if F.ndim == 0 else F

    def evalPDF(self, x: float) -> float:
        """Evaluate the PDF at point x (delta function, return inf at value)."""
        return float('inf') if x == self._value else 0.0

    def evalLST(self, s):
        """LST of a deterministic time: exp(-s*t). Matches MATLAB Det.evalLST.
        numpy rather than math, so a COMPLEX argument is admissible: transform
        inversion and root location both need one."""
        val = np.exp(-s * self._value)
        return complex(val) if isinstance(s, complex) else float(np.real(val))

    def sample(self, n: int = 1, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        """Generate random samples (all equal to value)."""
        return np.full(n, self._value)

    def isImmediate(self) -> bool:
        """Check if this is an immediate (zero) service."""
        return self._value == 0.0

    @classmethod
    def fit_mean(cls, mean: float) -> 'Det':
        """
        Create a deterministic distribution with the given mean.

        Since Det has zero variance, the mean equals the constant value.

        Args:
            mean: The mean (and constant value) of the distribution.

        Returns:
            Det distribution with the specified mean.
        """
        return cls(mean)

    # MATLAB-compatible alias
    fitMean = fit_mean


class Immediate(Det):
    """
    Immediate (zero delay) distribution.

    Represents instantaneous service with zero delay.
    """

    _instance = None

    def __init__(self):
        super().__init__(0.0)
        self._name = 'Immediate'

    @classmethod
    def getInstance(cls) -> 'Immediate':
        """Get singleton instance of Immediate distribution."""
        if cls._instance is None:
            cls._instance = cls()
        return cls._instance

    # snake_case alias
    get_instance = getInstance

    def getSCV(self) -> float:
        """SCV of an immediate service, 1 as in MATLAB and the JAR. The variance
        over a zero mean is undefined, and the deterministic 0 that Det returns
        made an Immediate look like a Det service to any SCV-driven fit."""
        return 1.0

    def isImmediate(self) -> bool:
        """Check if this is immediate service."""
        return True


class Disabled(ContinuousDistribution):
    """
    Disabled distribution.

    Represents a disabled service (no service at all).
    Used for nodes that don't serve a particular job class.
    """

    _instance = None

    def __init__(self):
        super().__init__()
        self._name = 'Disabled'

    @classmethod
    def getInstance(cls) -> 'Disabled':
        """Get singleton instance of Disabled distribution."""
        if cls._instance is None:
            cls._instance = cls()
        return cls._instance

    # snake_case alias
    get_instance = getInstance

    def getMean(self) -> float:
        """Get the mean (NaN: a disabled class has no service law at all).

        NaN and not infinity, matching MATLAB `Disabled.getMean` and the JAR's
        `Disabled.getMean`. The difference is load bearing wherever a caller
        selects the served classes with a `getMean() > tol` test: NaN fails that
        test, infinity passes it and admits every disabled class."""
        return float('nan')

    def getVar(self) -> float:
        """Get the variance (NaN, as in MATLAB and the JAR)."""
        return float('nan')

    def getSCV(self) -> float:
        """Get the SCV (NaN, as in MATLAB and the JAR)."""
        return float('nan')

    def getRate(self) -> float:
        """Get the rate (NaN, as in the JAR; not 1/inf = 0)."""
        return float('nan')

    def getSkew(self) -> float:
        """Get the skewness (NaN, as in the JAR)."""
        return float('nan')

    def evalCDF(self, x: float) -> float:
        """Evaluate the CDF (NaN, as in MATLAB and the JAR)."""
        return float('nan')

    def evalLST(self, s: float) -> float:
        """Evaluate the Laplace-Stieltjes transform (NaN, as in the JAR)."""
        return float('nan')

    def sample(self, n: int = 1, rng=None) -> np.ndarray:
        """Draw n samples, all NaN, as in MATLAB and the JAR."""
        return np.full(int(n), float('nan'))

    def isDisabled(self) -> bool:
        """Check if this distribution is disabled."""
        return True



class Erlang(ContinuousDistribution, Markovian):
    """
    Erlang distribution (sum of k exponentials).

    The Erlang distribution is the distribution of the sum of k
    independent exponential random variables with the same rate.
    It has SCV = 1/k.

    Args:
        phase_rate: Rate parameter for each exponential phase (alpha).
        nphases: Number of sequential exponential phases (r).

    Mean = nphases / phase_rate = r / alpha
    """

    def __init__(self, phase_rate: float, nphases: int):
        super().__init__()
        self._name = 'Erlang'
        if phase_rate <= 0:
            raise ValueError("Phase rate must be positive")
        if nphases < 1:
            raise ValueError("Number of phases must be at least 1")
        self._phase_rate = phase_rate
        self._phases = int(round(nphases))
        # Mean = nphases / phase_rate
        self._mean = self._phases / self._phase_rate

    @classmethod
    def fit(cls, mean: float, scv: float, skew: float = None) -> 'Erlang':
        """Fit an Erlang to the given moments (MATLAB Erlang.fit).

        The Erlang has one shape degree of freedom, so the skewness cannot be
        set independently and is ignored, as in MATLAB."""
        return cls.fit_mean_and_scv(mean, scv)

    @classmethod
    def fit_mean_and_scv(cls, mean: float, scv: float) -> 'Erlang':
        """
        Create an Erlang distribution from mean and SCV.

        For Erlang, SCV = 1/k where k is the number of phases, so the order is
        k = ceil(1/SCV): the achievable SCVs are 1, 1/2, 1/3, ... and the fit
        takes the first one AT OR BELOW the request. Rounding instead would
        return a different law -- at SCV=0.4, ceil gives 3 phases and round
        gives 2 -- and every solver downstream would answer a different model
        with no error raised. MATLAB `Erlang.fitMeanAndSCV`, the JAR and the
        C++ port all use ceil.

        Args:
            mean: Target mean.
            scv: Target squared coefficient of variation, which must be <= 1.

        Returns:
            Erlang distribution with the given mean and the closest achievable
            SCV at or below the requested one.
        """
        if scv <= 0:
            raise ValueError("SCV must be positive")
        if mean <= 0:
            raise ValueError("Mean must be positive")
        if scv > 1:
            raise ValueError(
                "The Erlang distribution requires squared coefficient of variation <= 1")
        import math
        phases = int(math.ceil(1.0 / scv))
        phase_rate = phases / mean
        return cls(phase_rate=phase_rate, nphases=phases)

    @classmethod
    def fit_mean_and_order(cls, mean: float, phases: int) -> 'Erlang':
        """
        Create an Erlang distribution from mean and number of phases.

        Args:
            mean: Target mean.
            phases: Number of phases (order).

        Returns:
            Erlang distribution with given mean and phases.
        """
        if mean <= 0:
            raise ValueError("Mean must be positive")
        phase_rate = phases / mean
        return cls(phase_rate=phase_rate, nphases=phases)

    # CamelCase aliases
    fitMeanAndScv = fit_mean_and_scv
    fitMeanAndSCV = fit_mean_and_scv
    fitMeanAndOrder = fit_mean_and_order

    @property
    def phases(self) -> int:
        """Get the number of phases."""
        return self._phases

    def getMean(self) -> float:
        """Get the mean."""
        return self._mean

    def getVar(self) -> float:
        """Get the variance."""
        return self._mean ** 2 / self._phases

    def getSCV(self) -> float:
        """Get the SCV (1/phases)."""
        return 1.0 / self._phases

    def getSkew(self) -> float:
        """Get the skewness."""
        return 2.0 / np.sqrt(self._phases)

    def evalCDF(self, x: float) -> float:
        """Evaluate the CDF at point x."""
        if x <= 0:
            return 0.0
        return stats.gamma.cdf(x, a=self._phases, scale=1.0/self._phase_rate)

    def evalPDF(self, x: float) -> float:
        """Evaluate the PDF at point x."""
        if x < 0:
            return 0.0
        return stats.gamma.pdf(x, a=self._phases, scale=1.0/self._phase_rate)

    def sample(self, n: int = 1, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        """Generate random samples."""
        if rng is None:
            rng = np.random.default_rng()
        return rng.gamma(shape=self._phases, scale=1.0/self._phase_rate, size=n)

    def getNumberOfPhases(self) -> int:
        """Get the number of phases."""
        return self._phases

    def getD0(self) -> np.ndarray:
        """Get the D0 matrix for MAP representation."""
        k = self._phases
        D0 = np.zeros((k, k))
        for i in range(k):
            D0[i, i] = -self._phase_rate
            if i < k - 1:
                D0[i, i + 1] = self._phase_rate
        return D0

    def getD1(self) -> np.ndarray:
        """Get the D1 matrix for MAP representation."""
        k = self._phases
        D1 = np.zeros((k, k))
        D1[k - 1, 0] = self._phase_rate
        return D1

    def getMu(self) -> np.ndarray:
        """Get the service rates in each phase."""
        return np.full(self._phases, self._phase_rate)

    def getPhi(self) -> np.ndarray:
        """Get the completion probabilities from each phase."""
        phi = np.zeros(self._phases)
        phi[-1] = 1.0
        return phi

    def getInitProb(self) -> np.ndarray:
        """Get the initial probability vector."""
        alpha = np.zeros(self._phases)
        alpha[0] = 1.0
        return alpha



class HyperExp(ContinuousDistribution, Markovian):
    """
    Hyperexponential distribution (mixture of exponentials).

    The hyperexponential distribution is a mixture of exponential
    distributions. It has SCV >= 1.

    Supports two calling conventions (matching MATLAB API):
        - HyperExp(p, rate1, rate2): 2-phase with probability p of rate1,
          probability (1-p) of rate2
        - HyperExp(probs, rates): n-phase with vectors of probabilities and rates

    Args:
        p_or_probs: For 2-phase: probability of first component (scalar).
                    For n-phase: list/array of probabilities.
        rate1_or_rates: For 2-phase: rate of first component (scalar).
                        For n-phase: list/array of rates.
        rate2: For 2-phase only: rate of second component.
    """

    def __init__(self, p_or_probs: Union[float, list, np.ndarray],
                 rate1_or_rates: Union[float, list, np.ndarray],
                 rate2: Optional[float] = None):
        super().__init__()
        self._name = 'HyperExp'

        # Determine if this is 2-phase (3 scalar args) or n-phase (2 vector args)
        if rate2 is not None:
            # 2-phase form: HyperExp(p, rate1, rate2)
            p = float(p_or_probs)
            r1 = float(rate1_or_rates)
            r2 = float(rate2)
            if not (0 <= p <= 1):
                raise ValueError("Probability p must be in [0, 1]")
            if r1 <= 0 or r2 <= 0:
                raise ValueError("All rates must be positive")
            self._probs = np.array([p, 1.0 - p], dtype=float)
            self._rates = np.array([r1, r2], dtype=float)
            # which constructor form built it, as MATLAB's isscalar(params{1}): the code generators write it back the same way
            self._scalar_form = True
        else:
            self._scalar_form = False
            # n-phase form: HyperExp(probs, rates)
            self._probs = np.array(p_or_probs, dtype=float)
            self._rates = np.array(rate1_or_rates, dtype=float)

            if len(self._probs) != len(self._rates):
                raise ValueError("Probabilities and rates must have same length")
            if not np.allclose(np.sum(self._probs), 1.0):
                raise ValueError("Probabilities must sum to 1")
            if np.any(self._rates <= 0):
                raise ValueError("All rates must be positive")
            if np.any(self._probs < 0):
                raise ValueError("All probabilities must be non-negative")

        self._means = 1.0 / self._rates

    @classmethod
    def fit(cls, mean, scv: float = None, skew: float = None, **kwargs) -> 'HyperExp':
        """Fit a two-phase hyperexponential to three moments (MATLAB
        HyperExp.fit).

        MATLAB tries a Prony fit of the moment triple first and falls back to
        the two-moment fit when it is infeasible. The fallback is used here,
        which is what MATLAB itself returns whenever the triple is not
        hyperexponential-feasible.

        ``HyperExp.fit(dist, method='feldmannwhitt', ...)`` instead fits the
        ccdf of the distribution ``dist`` ITSELF at points spread over decades
        of time scale, rather than matching moments (hyperexp_fit_longtail,
        Feldmann and Whitt 1998). That is the only form available for a
        long-tail law: a Pareto with tail index below 2 has no finite variance,
        so the moment fit above does not exist at all, and even where the
        moments are finite they say nothing about the orders of magnitude over
        which such a law acts. Any further keyword arguments (``k``, ``c1``,
        ``b``, ``decade``, ``points``) are passed through.
        """
        if hasattr(mean, 'evalCDF') or hasattr(mean, 'eval_cdf'):
            dist = mean
            method = str(kwargs.pop('method', 'feldmannwhitt')).lower()
            if method != 'feldmannwhitt':
                raise ValueError("HyperExp.fit on a distribution supports method "
                                 "'feldmannwhitt' only; '%s' was requested." % method)
            from ..api.mam.hyperexp_longtail import hyperexp_fit_longtail
            cdf = getattr(dist, 'evalCDF', None) or getattr(dist, 'eval_cdf')
            res = hyperexp_fit_longtail(lambda t: 1.0 - float(cdf(t)), **kwargs)
            return cls(np.asarray(res['p'], dtype=float).ravel(),
                       np.asarray(res['lambda'], dtype=float).ravel())
        return cls.fit_mean_and_scv(mean, scv)

    @classmethod
    def fit_mean(cls, mean: float) -> 'HyperExp':
        """Two-phase hyperexponential with both rates 1/mean (MATLAB
        HyperExp.fitMean). Both phases share the rate, so the mixing
        probability is immaterial and is taken as 0.5."""
        return cls(0.5, 1.0 / mean, 1.0 / mean)

    @classmethod
    def fit_rate(cls, rate: float) -> 'HyperExp':
        """Two-phase hyperexponential with both rates equal to rate (MATLAB
        HyperExp.fitRate)."""
        return cls(0.5, rate, rate)

    @classmethod
    def fitMean(cls, mean: float) -> 'HyperExp':
        """camelCase alias of fit_mean (MATLAB/JAR spelling)."""
        return cls.fit_mean(mean)

    @classmethod
    def fitRate(cls, rate: float) -> 'HyperExp':
        """camelCase alias of fit_rate (MATLAB/JAR spelling)."""
        return cls.fit_rate(rate)

    @classmethod
    def fit_mean_and_scv(cls, mean: float, scv: float, p: float = 0.99) -> 'HyperExp':
        """
        Create a 2-phase hyperexponential distribution from mean and SCV.

        Uses the same algorithm as MATLAB's map_hyperexp function.

        Args:
            mean: Target mean (MEAN).
            scv: Target squared coefficient of variation (must be >= 1).
            p: Probability of being served in phase 1 (default: 0.99).

        Returns:
            HyperExp distribution with given mean and SCV.
        """
        if scv < 1.0:
            raise ValueError("HyperExp requires SCV >= 1")
        if mean <= 0:
            raise ValueError("Mean must be positive")

        # Port of MATLAB's map_hyperexp algorithm
        # E2 = (1 + SCV) * MEAN^2
        # grouped as MATLAB evaluates MEAN^2 and p^2, so the fitted rates agree to the bit
        mean2 = mean * mean
        E2 = (1.0 + scv) * mean2

        # Delta = -4*p*MEAN^2 + 4*p^2*MEAN^2 + 2*E2*p - 2*E2*p^2
        Delta = -4.0 * p * mean2 + 4.0 * (p * p) * mean2 + 2.0 * E2 * p - 2.0 * E2 * (p * p)

        if Delta < 0:
            # Try decreasing p if solution not feasible
            if p > 1e-6:
                return cls.fit_mean_and_scv(mean, scv, p / 10.0)
            else:
                raise ValueError(f"Cannot fit HyperExp with mean={mean}, scv={scv}")

        # Try first root
        denom = E2 * p - 2.0 * mean2
        if abs(denom) < 1e-12:
            # Avoid division by zero
            if p > 1e-6:
                return cls.fit_mean_and_scv(mean, scv, p / 10.0)
            else:
                raise ValueError(f"Cannot fit HyperExp with mean={mean}, scv={scv}")

        mu2 = (-2.0 * mean + 2.0 * p * mean + np.sqrt(Delta)) / denom
        denom2 = p - 1.0 + mean * mu2
        if abs(denom2) < 1e-12:
            # Try second root
            mu2 = (-2.0 * mean + 2.0 * p * mean - np.sqrt(Delta)) / denom
            denom2 = p - 1.0 + mean * mu2

        mu1 = mu2 * p / denom2

        # Check feasibility (all rates must be positive)
        if mu1 <= 0 or mu2 <= 0 or p < 0 or p > 1:
            # Try second root
            mu2 = (-2.0 * mean + 2.0 * p * mean - np.sqrt(Delta)) / denom
            denom2 = p - 1.0 + mean * mu2
            if abs(denom2) > 1e-12:
                mu1 = mu2 * p / denom2

            # Still not feasible? Try decreasing p
            if mu1 <= 0 or mu2 <= 0:
                if p > 1e-6:
                    return cls.fit_mean_and_scv(mean, scv, p / 10.0)
                else:
                    raise ValueError(f"Cannot fit HyperExp with mean={mean}, scv={scv}")

        # Return HyperExp with p, mu1, mu2
        return cls(p, mu1, mu2)

    @classmethod
    def fit_mean_and_scv_balanced(cls, mean: float, scv: float) -> 'HyperExp':
        """
        Create a 2-phase hyperexponential distribution with balanced means.

        Uses balanced means representation where p/mu1 = (1-p)/mu2.

        Args:
            mean: Target mean.
            scv: Target squared coefficient of variation (must be >= 1).

        Returns:
            HyperExp distribution with given mean and SCV.
        """
        if scv < 1.0:
            raise ValueError("HyperExp requires SCV >= 1")
        if mean <= 0:
            raise ValueError("Mean must be positive")

        # Port of MATLAB's fitMeanAndSCVBalanced
        mu1 = -(2.0 * (np.sqrt((scv - 1.0) / (scv + 1.0)) / 2.0 - 0.5)) / mean
        p = 0.5 - np.sqrt((scv - 1.0) / (scv + 1.0)) / 2.0

        if mu1 < 0 or p < 0 or p > 1:
            p = np.sqrt((scv - 1.0) / (scv + 1.0)) / 2.0 + 0.5
            mu1 = (2.0 * (np.sqrt((scv - 1.0) / (scv + 1.0)) / 2.0 + 0.5)) / mean

        mu2 = (1.0 - p) / p * mu1

        return cls(float(np.real(p)), float(np.real(mu1)), float(np.real(mu2)))

    # CamelCase alias
    fitMeanAndScvBalanced = fit_mean_and_scv_balanced
    fitMeanAndSCVBalanced = fit_mean_and_scv_balanced

    # CamelCase alias
    fitMeanAndScv = fit_mean_and_scv
    fitMeanAndSCV = fit_mean_and_scv

    @property
    def means(self) -> np.ndarray:
        """Get the means of each component."""
        return self._means

    @property
    def probs(self) -> np.ndarray:
        """Get the probabilities of each component."""
        return self._probs

    @property
    def rates(self) -> np.ndarray:
        """Get the rates of each component."""
        return self._rates

    def getMean(self) -> float:
        """Get the mean."""
        return float(np.sum(self._probs * self._means))

    def getVar(self) -> float:
        """Get the variance."""
        mean = self.getMean()
        second_moment = 2 * np.sum(self._probs * self._means ** 2)
        return second_moment - mean ** 2

    def getSkew(self) -> float:
        """Get the skewness.

        A phase-type mixture has raw moments E[S^k] = k! * sum_i p_i * m_i^k,
        so the third central moment follows in closed form. Without this the
        base-class default returned 0, i.e. a symmetric law, which silently
        understates E[S^3] for every consumer that reconstructs it from the
        skewness (the ForkTail branch variance among them: it read E[S^3] = 13
        instead of 141.55 for the SCV = 4 fit).
        """
        mean = self.getMean()
        var = self.getVar()
        if var <= 0:
            return 0.0
        third_moment = 6 * float(np.sum(self._probs * self._means ** 3))
        return (third_moment - 3 * mean * var - mean ** 3) / var ** 1.5

    def evalCDF(self, x: float) -> float:
        """Evaluate the CDF at point x."""
        if x <= 0:
            return 0.0
        cdf = 0.0
        for p, r in zip(self._probs, self._rates):
            cdf += p * (1.0 - np.exp(-r * x))
        return cdf

    def evalPDF(self, x: float) -> float:
        """Evaluate the PDF at point x."""
        if x < 0:
            return 0.0
        pdf = 0.0
        for p, r in zip(self._probs, self._rates):
            pdf += p * r * np.exp(-r * x)
        return pdf

    def sample(self, n: int = 1, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        """Generate random samples."""
        if rng is None:
            rng = np.random.default_rng()
        components = rng.choice(len(self._means), size=n, p=self._probs)
        samples = np.zeros(n)
        for i, c in enumerate(components):
            samples[i] = rng.exponential(scale=self._means[c])
        return samples

    def getNumberOfPhases(self) -> int:
        """Get the number of phases."""
        return len(self._means)

    def getD0(self) -> np.ndarray:
        """Get the D0 matrix for MAP representation."""
        k = len(self._rates)
        return np.diag(-self._rates)

    def getD1(self) -> np.ndarray:
        """Get the D1 matrix for MAP representation."""
        k = len(self._rates)
        D1 = np.zeros((k, k))
        for i in range(k):
            for j in range(k):
                D1[i, j] = self._rates[i] * self._probs[j]
        return D1

    def getMu(self) -> np.ndarray:
        """Get the service rates in each phase."""
        return self._rates.copy()

    def getPhi(self) -> np.ndarray:
        """Get the completion probabilities from each phase."""
        return np.ones(len(self._rates))

    def getInitProb(self) -> np.ndarray:
        """Get the initial probability vector."""
        return self._probs.copy()



class Gamma(ContinuousDistribution):
    """
    Gamma distribution.

    The gamma distribution is a two-parameter continuous distribution
    that generalizes the exponential and Erlang distributions.

    Args:
        shape: Shape parameter (k or alpha).
        scale: Scale parameter (theta).
    """

    def __init__(self, shape: float, scale: float):
        super().__init__()
        self._name = 'Gamma'
        if shape <= 0:
            raise ValueError("Shape must be positive")
        if scale <= 0:
            raise ValueError("Scale must be positive")
        self._shape = shape
        self._scale = scale

    @property
    def shape(self) -> float:
        """Get the shape parameter."""
        return self._shape

    @property
    def scale(self) -> float:
        """Get the scale parameter."""
        return self._scale

    def getMean(self) -> float:
        """Get the mean (shape * scale)."""
        return self._shape * self._scale

    def getVar(self) -> float:
        """Get the variance (shape * scale^2)."""
        return self._shape * self._scale ** 2

    def getSCV(self) -> float:
        """Get the SCV (1/shape)."""
        return 1.0 / self._shape

    def getSkew(self) -> float:
        """Get the skewness."""
        return 2.0 / np.sqrt(self._shape)

    def evalCDF(self, x: float) -> float:
        """Evaluate the CDF at point x; elementwise on an array (smp_stage_cif)."""
        xv = np.asarray(x, dtype=float)
        F = np.where(xv <= 0, 0.0, stats.gamma.cdf(np.maximum(xv, 0.0), a=self._shape, scale=self._scale))
        return float(F) if F.ndim == 0 else F

    def evalPDF(self, x: float) -> float:
        """Evaluate the PDF at point x."""
        if x < 0:
            return 0.0
        return stats.gamma.pdf(x, a=self._shape, scale=self._scale)

    def evalLST(self, s):
        """
        LST of the Gamma law, (beta/(s+beta))^shape with beta = 1/scale.

        MATLAB, the JAR and the cpp port all carry this closed form; without it
        the base rectangle rule answered here, which is both approximate (3.3e-4
        relative at s = 0.5+1i) and real-only. Being analytic it also serves the
        complex arguments transform inversion needs.
        """
        shape = self._shape
        scale = self._scale
        beta = 1.0 / scale
        val = (beta / (s + beta)) ** shape
        return complex(val) if isinstance(s, complex) else float(np.real(val))

    def sample(self, n: int = 1, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        """Generate random samples."""
        if rng is None:
            rng = np.random.default_rng()
        return rng.gamma(shape=self._shape, scale=self._scale, size=n)

    @classmethod
    def fit_mean_and_scv(cls, mean: float, scv: float) -> 'Gamma':
        """
        Create a Gamma distribution from mean and SCV.

        Args:
            mean: Target mean.
            scv: Target squared coefficient of variation.

        Returns:
            Gamma distribution with given mean and SCV.
        """
        # For Gamma: SCV = 1/shape, mean = shape * scale
        # So: shape = 1/scv, scale = mean * scv
        if scv <= 0:
            raise ValueError("SCV must be positive")
        shape = 1.0 / scv
        scale = mean * scv
        return cls(shape, scale)

    # CamelCase alias
    fitMeanAndSCV = fit_mean_and_scv
    fitMeanAndScv = fit_mean_and_scv


class Lognormal(ContinuousDistribution):
    """
    Lognormal distribution.

    A random variable X has a lognormal distribution if log(X) is
    normally distributed.

    Args:
        mu: Mean of the underlying normal distribution.
        sigma: Standard deviation of the underlying normal distribution.
    """

    def __init__(self, mu: float, sigma: float):
        super().__init__()
        self._name = 'Lognormal'
        if sigma <= 0:
            raise ValueError("Sigma must be positive")
        self._mu = mu
        self._sigma = sigma

    @property
    def mu(self) -> float:
        """Get the mu parameter."""
        return self._mu

    @property
    def sigma(self) -> float:
        """Get the sigma parameter."""
        return self._sigma

    def getMean(self) -> float:
        """Get the mean."""
        return np.exp(self._mu + self._sigma ** 2 / 2)

    def getVar(self) -> float:
        """Get the variance."""
        return (np.exp(self._sigma ** 2) - 1) * np.exp(2 * self._mu + self._sigma ** 2)

    def getSkew(self) -> float:
        """Get the skewness."""
        es2 = np.exp(self._sigma ** 2)
        return (es2 + 2) * np.sqrt(es2 - 1)

    def evalCDF(self, x: float) -> float:
        """Evaluate the CDF at point x; elementwise on an array (smp_stage_cif)."""
        xv = np.asarray(x, dtype=float)
        F = np.where(xv <= 0, 0.0, stats.lognorm.cdf(np.maximum(xv, 0.0), s=self._sigma, scale=np.exp(self._mu)))
        return float(F) if F.ndim == 0 else F

    def evalPDF(self, x: float) -> float:
        """Evaluate the PDF at point x."""
        if x <= 0:
            return 0.0
        return stats.lognorm.pdf(x, s=self._sigma, scale=np.exp(self._mu))

    def evalLST(self, s):
        """Laplace-Stieltjes transform E[e^{-sX}] by converged quadrature, as MATLAB.

        With ``X = exp(mu + sigma z)``, z standard normal,
        ``A*(s) = int_R phi(z) exp(-s exp(mu + sigma z)) dz``, a smooth, bounded
        integrand. The window ``[-40, zhi]`` drops nothing a double can hold:
        ``phi(-40)`` and ``phi(40)`` underflow, and ``zhi`` is lowered to
        ``(log(745/Re(s)) - mu)/sigma``, beyond which the exponential underflows;
        an empty window means the transform is below the underflow floor.
        Adaptive Gauss-Kronrod (QUADPACK) at 1e-12 relative, like MATLAB
        ``integral`` and the JAR. A COMPLEX argument with ``Re(s) >= 0`` is
        admissible: the real and imaginary parts are integrated separately, to an
        absolute tolerance of 1e-13 times ``A*(Re(s))``, which bounds ``|A*(s)|``.
        This replaced a 1000-point right-endpoint rectangle sum truncated at
        ``exp(mu + 5 sigma)``, biased low by the tail it dropped and the O(dx)
        rule.
        """
        if s == 0:
            return 1.0  # A*(0) = 1 exactly; skip the quadrature
        if isinstance(s, complex):
            if s.imag == 0.0:
                return complex(self._lst_quad(s.real, 0.0, 0.0)[0], 0.0)
            bound = self._lst_quad(s.real, 0.0, 0.0)[0]
            re, im = self._lst_quad(s.real, s.imag, 1e-13 * bound)
            return complex(re, im)
        return float(self._lst_quad(float(s), 0.0, 0.0)[0])

    def _lst_quad(self, s_re, s_im, epsabs):
        """Real and imaginary parts of the transform at s_re + i s_im (see evalLST)."""
        import math
        from scipy.integrate import quad
        mu = self._mu
        sigma = self._sigma
        zlo, zhi = -40.0, 40.0
        if s_re > 0.0:
            zhi = min(zhi, (math.log(745.0 / s_re) - mu) / sigma)
        if not zhi > zlo:
            return 0.0, 0.0
        norm = 1.0 / math.sqrt(2.0 * math.pi)

        def re_part(z):
            x = math.exp(mu + sigma * z)
            return norm * math.exp(-0.5 * z * z - s_re * x) * math.cos(s_im * x)

        re = quad(re_part, zlo, zhi, epsabs=epsabs, epsrel=1e-12, limit=200)[0]
        im = 0.0
        if s_im != 0.0:
            def im_part(z):
                x = math.exp(mu + sigma * z)
                return -norm * math.exp(-0.5 * z * z - s_re * x) * math.sin(s_im * x)
            im = quad(im_part, zlo, zhi, epsabs=epsabs, epsrel=1e-12, limit=200)[0]
        return re, im

    def sample(self, n: int = 1, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        """Generate random samples."""
        if rng is None:
            rng = np.random.default_rng()
        return rng.lognormal(mean=self._mu, sigma=self._sigma, size=n)

    @classmethod
    def fit_mean_and_scv(cls, mean: float, scv: float) -> 'Lognormal':
        """
        Construct a Lognormal from a target mean and squared coefficient of
        variation (SCV = variance/mean^2), converting to log-space (mu, sigma).

        Port of MATLAB Lognormal.fitMeanAndSCV.
        """
        if mean <= 0:
            raise ValueError("Mean must be positive")
        if scv <= 0:
            raise ValueError("SCV must be positive")
        c2 = scv  # c = sqrt(scv); c*c == scv
        mu = np.log(mean / np.sqrt(c2 + 1.0))
        sigma = np.sqrt(np.log(c2 + 1.0))
        return cls(float(mu), float(sigma))

    # CamelCase aliases
    fitMeanAndSCV = fit_mean_and_scv
    fitMeanAndScv = fit_mean_and_scv



class Pareto(ContinuousDistribution):
    """
    Pareto distribution.

    The Pareto distribution is a power-law distribution often used
    to model heavy-tailed phenomena.

    Args:
        alpha: Shape parameter (tail index).
        scale: Scale parameter (minimum value).
    """

    def __init__(self, alpha: float, scale: float):
        super().__init__()
        self._name = 'Pareto'
        if alpha <= 0:
            raise ValueError("Alpha must be positive")
        if scale <= 0:
            raise ValueError("Scale must be positive")
        self._alpha = alpha
        self._scale = scale

    @property
    def alpha(self) -> float:
        """Get the alpha parameter."""
        return self._alpha

    @property
    def scale(self) -> float:
        """Get the scale parameter."""
        return self._scale

    def getMean(self) -> float:
        """Get the mean."""
        if self._alpha <= 1:
            return float('inf')
        return self._alpha * self._scale / (self._alpha - 1)

    def getVar(self) -> float:
        """Get the variance."""
        if self._alpha <= 2:
            return float('inf')
        return (self._scale ** 2 * self._alpha) / ((self._alpha - 1) ** 2 * (self._alpha - 2))

    def getSkew(self) -> float:
        """Get the skewness.

        For a Pareto law with shape alpha the third moment exists only when
        alpha > 3, and the skewness is 2*(1+alpha)/(alpha-3)*sqrt((alpha-2)/alpha).
        Without this the base-class default returned 0, i.e. a symmetric law,
        which silently understates E[S^3] for every consumer that reconstructs
        it from the skewness.
        """
        if self._alpha <= 3:
            return float('inf')
        a = self._alpha
        return 2.0 * (1.0 + a) / (a - 3.0) * np.sqrt((a - 2.0) / a)

    def getSupport(self) -> Tuple[float, float]:
        """Get the support [scale, inf)."""
        return (self._scale, float('inf'))

    def evalCDF(self, x: float) -> float:
        """Evaluate the CDF at point x."""
        if x < self._scale:
            return 0.0
        return 1.0 - (self._scale / x) ** self._alpha

    def evalPDF(self, x: float) -> float:
        """Evaluate the PDF at point x."""
        if x < self._scale:
            return 0.0
        return self._alpha * self._scale ** self._alpha / x ** (self._alpha + 1)

    def evalLST(self, s: float) -> float:
        """Laplace-Stieltjes transform E[e^{-sX}] of the Pareto distribution.

        ``A*(s) = int_k^inf e^{-sx} alpha k^alpha x^{-(alpha+1)} dx``. Substituting
        ``x = k/u`` maps the infinite tail onto a unit interval and cancels the
        scale exactly::

            A*(s) = alpha * int_0^1 u^(alpha-1) exp(-s*k/u) du

        This is the same transform as the closed form of Nadarajah & Kotz,
        ``A*(s) = alpha*(s*k)^alpha*Gamma(-alpha, s*k) = alpha*E_{alpha+1}(s*k)``
        (Queueing Syst (2006) 54:243-244, DOI 10.1007/s11134-006-0299-1), but in a
        form that stays accurate as ``s -> 0``, where the incomplete-gamma product
        underflows to 0/inf. Here ``s = 0`` gives ``alpha*int_0^1 u^(alpha-1) du =
        1`` exactly, and the integrand is bounded and C^inf on a FINITE interval
        for ``alpha >= 2`` (the shape floor the constructor enforces).

        Accuracy: adaptive Gauss-Kronrod at 1e-12 relative, matching the MATLAB and
        JAR implementations, verified against mpmath to 1e-15. The previous
        implementation was a 1000-point right-endpoint rectangle sum truncated at
        ``k*1000**(1/alpha)``; it lost the mass beyond the truncation point and
        biased the transform low by ~3.1% at alpha=2.0078 (it returned
        ``A*(0)=0.96914``, not 1).
        """
        from scipy.integrate import quad
        alpha = self._alpha
        k = self._scale
        if s == 0.0:
            return 1.0  # A*(0) = 1 exactly; skip the quadrature

        def integrand(u):
            # u=0 is an essential zero of the integrand (exp(-s*k/u) and all its
            # derivatives vanish there), so the guard only avoids 0/0.
            if u <= 0.0:
                return 0.0
            return (u ** (alpha - 1.0)) * np.exp(-s * k / u)

        # see _kb/11-conventions-and-gotchas.md (Python long-tail low-hit gotchas) for rationale
        if isinstance(s, complex):
            # quad integrates a REAL integrand, so the two parts are taken
            # separately; the interval and the rule are otherwise unchanged.
            re, _ = quad(lambda u: float(np.real(integrand(u))), 0.0, 1.0,
                         epsabs=0.0, epsrel=1e-12, limit=200)
            im, _ = quad(lambda u: float(np.imag(integrand(u))), 0.0, 1.0,
                         epsabs=0.0, epsrel=1e-12, limit=200)
            return alpha * complex(re, im)
        val, _ = quad(integrand, 0.0, 1.0, epsabs=0.0, epsrel=1e-12, limit=200)
        return alpha * val

    def sample(self, n: int = 1, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        """Generate random samples."""
        if rng is None:
            rng = np.random.default_rng()
        return (rng.pareto(a=self._alpha, size=n) + 1) * self._scale

    @classmethod
    def fit_mean_and_scv(cls, mean: float, scv: float) -> 'Pareto':
        """
        Create a Pareto distribution from mean and SCV.

        Args:
            mean: Target mean.
            scv: Target squared coefficient of variation.

        Returns:
            Pareto distribution with given mean and SCV.

        Note:
            For Pareto with alpha > 2:
            mean = alpha * scale / (alpha - 1)
            var = scale^2 * alpha / ((alpha - 1)^2 * (alpha - 2))
            scv = var / mean^2 = 1 / (alpha * (alpha - 2))

            Solving for alpha: alpha = (1 + sqrt(1 + 4*scv)) / (2*scv)
            Then: scale = mean * (alpha - 1) / alpha
        """
        if scv <= 0:
            raise ValueError("SCV must be positive")

        # see _kb/11-conventions-and-gotchas.md (Python long-tail low-hit gotchas) for rationale
        discriminant = 1.0 + 1.0 / scv
        alpha = 1.0 + np.sqrt(discriminant)

        if alpha <= 2:
            # For very high SCV, use minimum alpha = 2.01 to ensure finite variance
            alpha = 2.01

        scale = mean * (alpha - 1) / alpha
        return cls(alpha, scale)

    # CamelCase alias
    fitMeanAndSCV = fit_mean_and_scv
    fitMeanAndScv = fit_mean_and_scv


class Uniform(ContinuousDistribution):
    """
    Uniform distribution on [min, max].

    Args:
        min_val: Minimum value.
        max_val: Maximum value.
    """

    def __init__(self, min_val: float, max_val: float):
        super().__init__()
        self._name = 'Uniform'
        if max_val < min_val:
            raise ValueError("max_val must be >= min_val")
        self._min = min_val
        self._max = max_val

    @property
    def min_val(self) -> float:
        """Get the minimum value."""
        return self._min

    @property
    def max_val(self) -> float:
        """Get the maximum value."""
        return self._max

    def getMean(self) -> float:
        """Get the mean."""
        return (self._min + self._max) / 2

    def getVar(self) -> float:
        """Get the variance."""
        return (self._max - self._min) ** 2 / 12

    def getSkew(self) -> float:
        """Get the skewness (always 0 for uniform)."""
        return 0.0

    def getSupport(self) -> Tuple[float, float]:
        """Get the support [min, max]."""
        return (self._min, self._max)

    def evalCDF(self, x: float) -> float:
        """Evaluate the CDF at point x; elementwise on an array (smp_stage_cif)."""
        F = np.minimum(np.maximum((np.asarray(x, dtype=float) - self._min) / (self._max - self._min), 0.0), 1.0)
        return float(F) if F.ndim == 0 else F

    def evalPDF(self, x: float) -> float:
        """Evaluate the PDF at point x."""
        if x < self._min or x > self._max:
            return 0.0
        return 1.0 / (self._max - self._min)

    def evalLST(self, s: float) -> float:
        """LST of Uniform[min,max]: (e^{-s*min}-e^{-s*max})/(s*(max-min)). Matches
        MATLAB. numpy rather than math, so a COMPLEX argument is admissible."""
        if abs(s) < 1e-14:
            return 1.0
        val = (np.exp(-s * self._min) - np.exp(-s * self._max)) / (s * (self._max - self._min))
        return complex(val) if isinstance(s, complex) else float(np.real(val))

    def sample(self, n: int = 1, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        """Generate random samples."""
        if rng is None:
            rng = np.random.default_rng()
        return rng.uniform(self._min, self._max, size=n)



class Weibull(ContinuousDistribution):
    """
    Weibull distribution.

    The Weibull distribution is commonly used in reliability engineering
    to model time to failure.

    Args:
        shape: Shape parameter (k).
        scale: Scale parameter (lambda).
    """

    @classmethod
    def fit_mean_and_scv(cls, mean: float, scv: float) -> 'Weibull':
        """
        Fit a Weibull to a mean and squared coefficient of variation.

        Port of MATLAB Weibull.fitMeanAndSCV and jline.lang.processes.Weibull.
        The shape comes from the Justus et al. (1976) approximation
        k = CV^(-1.086) with CV = sqrt(scv); the scale then makes the MEAN
        exact, scale = mean / Gamma(1 + 1/k). Only the SCV is approximate: the
        error is below 3% inside the range the approximation was published for
        (k in [1,10], i.e. scv <= 1) and grows quickly outside it (12% at
        scv = 2, 48% at scv = 4).

        Args:
            mean: Target mean.
            scv: Target squared coefficient of variation.
        """
        from scipy.special import gamma as gamma_fn
        c = np.sqrt(scv)
        shape = c ** (-1.086)          # Justus approximation (1976)
        scale = mean / gamma_fn(1 + 1.0 / shape)
        return cls(shape, scale)

    @classmethod
    def fitMeanAndSCV(cls, mean: float, scv: float) -> 'Weibull':
        """camelCase alias of fit_mean_and_scv (MATLAB/JAR spelling)."""
        return cls.fit_mean_and_scv(mean, scv)

    def __init__(self, shape: float, scale: float):
        super().__init__()
        self._name = 'Weibull'
        if shape <= 0:
            raise ValueError("Shape must be positive")
        if scale <= 0:
            raise ValueError("Scale must be positive")
        self._shape = shape
        self._scale = scale

    @property
    def shape(self) -> float:
        """Get the shape parameter."""
        return self._shape

    @property
    def scale(self) -> float:
        """Get the scale parameter."""
        return self._scale

    def getMean(self) -> float:
        """Get the mean."""
        from scipy.special import gamma
        return self._scale * gamma(1 + 1 / self._shape)

    def getVar(self) -> float:
        """Get the variance."""
        from scipy.special import gamma
        g1 = gamma(1 + 1 / self._shape)
        g2 = gamma(1 + 2 / self._shape)
        return self._scale ** 2 * (g2 - g1 ** 2)

    def getSkew(self) -> float:
        """Get the skewness.

        With g_k = Gamma(1 + k/shape), the Weibull third central moment gives
        skew = (g3 - 3*g1*g2 + 2*g1^3) / (g2 - g1^2)^1.5, scale-free. Without
        this the base-class default returned 0, i.e. a symmetric law.
        """
        from scipy.special import gamma
        g1 = gamma(1 + 1 / self._shape)
        g2 = gamma(1 + 2 / self._shape)
        g3 = gamma(1 + 3 / self._shape)
        var_std = g2 - g1 ** 2
        if var_std <= 0:
            return 0.0
        return (g3 - 3 * g1 * g2 + 2 * g1 ** 3) / var_std ** 1.5

    def evalCDF(self, x: float) -> float:
        """Evaluate the CDF at point x; elementwise on an array (smp_stage_cif)."""
        xv = np.asarray(x, dtype=float)
        F = np.where(xv < 0, 0.0, 1.0 - np.exp(-(np.maximum(xv, 0.0) / self._scale) ** self._shape))
        return float(F) if F.ndim == 0 else F

    def evalPDF(self, x: float) -> float:
        """Evaluate the PDF at point x."""
        if x < 0:
            return 0.0
        return (self._shape / self._scale) * (x / self._scale) ** (self._shape - 1) * \
               np.exp(-(x / self._scale) ** self._shape)

    def evalLST(self, s):
        """Laplace-Stieltjes transform E[e^{-sX}] by converged quadrature, as MATLAB.

        With ``y = (x/alpha)^r ~ Exp(1)`` and ``y = exp(t)``,
        ``A*(s) = int_R exp(t - exp(t) - c exp(t/r)) dt`` with ``c = s*alpha``, an
        integrand smooth and bounded for every shape r. The window
        ``[tlo, thi]`` leaves out under 1e-17 relative:
        ``tlo = -40 - r*max(0, log|c|)`` and ``thi = log(745)``, lowered to
        ``r*log(745/Re(c))`` where ``exp(-c exp(t/r))`` underflows. Adaptive
        Gauss-Kronrod (QUADPACK) at 1e-12 relative, like MATLAB ``integral`` and
        the JAR. A COMPLEX argument with ``Re(s) >= 0`` is admissible: the real and
        imaginary parts are integrated separately, to an absolute tolerance of
        1e-13 times ``A*(Re(s))``, which bounds ``|A*(s)|``. This replaced a
        1000-point right-endpoint rectangle sum truncated at
        ``alpha*(-log(1e-10))**(1/r)``, biased low (2.3% at r = 1, s = alpha = 1).
        """
        if s == 0:
            return 1.0  # A*(0) = 1 exactly; skip the quadrature
        if isinstance(s, complex):
            if s.imag == 0.0:
                return complex(self._lst_quad(s.real, 0.0, 0.0)[0], 0.0)
            bound = self._lst_quad(s.real, 0.0, 0.0)[0]
            re, im = self._lst_quad(s.real, s.imag, 1e-13 * bound)
            return complex(re, im)
        return float(self._lst_quad(float(s), 0.0, 0.0)[0])

    def _lst_quad(self, s_re, s_im, epsabs):
        """Real and imaginary parts of the transform at s_re + i s_im (see evalLST)."""
        import math
        from scipy.integrate import quad
        alpha = self._scale  # MATLAB scale param
        r = self._shape      # MATLAB shape param
        c_re = s_re * alpha
        c_im = s_im * alpha
        tlo = -40.0 - r * max(0.0, math.log(math.hypot(c_re, c_im)))
        thi = math.log(745.0)
        if c_re > 0.0:
            thi = min(thi, r * math.log(745.0 / c_re))

        def re_part(t):
            u = math.exp(t / r)
            return math.exp(t - math.exp(t) - c_re * u) * math.cos(c_im * u)

        re = quad(re_part, tlo, thi, epsabs=epsabs, epsrel=1e-12, limit=200)[0]
        im = 0.0
        if c_im != 0.0:
            def im_part(t):
                u = math.exp(t / r)
                return -math.exp(t - math.exp(t) - c_re * u) * math.sin(c_im * u)
            im = quad(im_part, tlo, thi, epsabs=epsabs, epsrel=1e-12, limit=200)[0]
        return re, im

    def sample(self, n: int = 1, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        """Generate random samples."""
        if rng is None:
            rng = np.random.default_rng()
        return self._scale * rng.weibull(a=self._shape, size=n)



class LogLogistic(ContinuousDistribution):
    """
    Log-logistic (Fisk) distribution with scale alpha and shape beta,

        F(t) = 1 / (1 + (t/alpha)^(-beta)),   t >= 0.

    Its hazard rate is decreasing for beta <= 1 and unimodal for beta > 1, a
    shape the Weibull and Gamma families cannot produce. See K. S. Trivedi,
    A. Bobbio, "Reliability and Availability Engineering", Cambridge Univ.
    Press, 2017, Sec. 3.2.7. Port of MATLAB LogLogistic.

    Moment k exists only for k < beta: E[X^k] = alpha^k * b/sin(b), b = k*pi/beta.

    Args:
        shape: Shape parameter beta > 0.
        scale: Scale parameter alpha > 0 (the median).
    """

    def __init__(self, shape: float, scale: float):
        super().__init__()
        self._name = 'LogLogistic'
        if not shape > 0:
            raise ValueError("shape parameter must be > 0.0")
        if not scale > 0:
            raise ValueError("scale parameter must be > 0.0")
        self._shape = float(shape)
        self._scale = float(scale)

    @classmethod
    def fit_mean_and_scv(cls, mean: float, scv: float) -> 'LogLogistic':
        """Fit shape and scale to a mean and an SCV.

        SCV = tan(b)/b - 1 with b = pi/beta rises monotonically from 0 to Inf on
        (0, pi/2), so the shape is a bracketed root and the scale follows from
        the mean, alpha = mean*sin(b)/b. Every positive finite SCV is reachable.
        """
        from scipy.optimize import brentq
        if not (mean > 0) or not (scv > 0) or not np.isfinite(scv):
            raise ValueError("fitMeanAndSCV requires a positive mean and a positive finite SCV")
        f = lambda b: np.tan(b) / b - 1.0 - scv
        hi = np.pi / 2 * (1 - np.finfo(float).eps)
        b = brentq(f, 1e-8, hi, xtol=1e-15, rtol=4 * np.finfo(float).eps, maxiter=500)
        return cls(np.pi / b, mean * np.sin(b) / b)

    @classmethod
    def fitMeanAndSCV(cls, mean: float, scv: float) -> 'LogLogistic':
        """camelCase alias of fit_mean_and_scv (MATLAB/JAR spelling)."""
        return cls.fit_mean_and_scv(mean, scv)

    @property
    def shape(self) -> float:
        return self._shape

    @property
    def scale(self) -> float:
        return self._scale

    def getShape(self) -> float:
        return self._shape

    def getScale(self) -> float:
        return self._scale

    def getMoment(self, k: float) -> float:
        """Raw moment E[X^k], Inf when k >= beta."""
        if k == 0:
            return 1.0
        if k >= self._shape:
            return float('inf')
        b = k * np.pi / self._shape
        return float(self._scale ** k * b / np.sin(b))

    def getMean(self) -> float:
        return self.getMoment(1)

    def getVar(self) -> float:
        if self._shape <= 2:
            return float('inf')
        return self.getMoment(2) - self.getMoment(1) ** 2

    def getSCV(self) -> float:
        if self._shape <= 2:
            return float('inf')
        b = np.pi / self._shape
        return float(np.tan(b) / b - 1.0)

    def evalCDF(self, x):
        xv = np.asarray(x, dtype=float)
        with np.errstate(over='ignore'):
            z = (np.maximum(xv, 0.0) / self._scale) ** self._shape
            F = np.where(np.isinf(z), 1.0, z / (1.0 + z))
        F = np.where(xv < 0, 0.0, F)
        return float(F) if F.ndim == 0 else F

    def evalPDF(self, x):
        xv = np.asarray(x, dtype=float)
        a, bt = self._scale, self._shape
        y = np.maximum(xv, 0.0) / a
        with np.errstate(divide='ignore', over='ignore', invalid='ignore'):
            f = (bt / a) * y ** (bt - 1) / (1.0 + y ** bt) ** 2
        f = np.where(xv < 0, 0.0, np.nan_to_num(f, nan=0.0))
        return float(f) if f.ndim == 0 else f

    def evalLST(self, s):
        """E[exp(-sX)] by quadrature over the quantile, L(s) = int_0^1 exp(-s Q(u)) du.

        The integrand is bounded by 1 and vanishes at u = 1, so the power-law
        tail needs no truncation and L(0) = 1 exactly (as MATLAB).
        """
        from scipy.integrate import quad
        a, bt = self._scale, self._shape

        def one(si):
            if si == 0:
                return 1.0
            g = lambda u: np.exp(-si * a * (u / max(1.0 - u, np.finfo(float).tiny)) ** (1.0 / bt))
            return quad(g, 0.0, 1.0, epsabs=1e-15, epsrel=1e-12, limit=200)[0]

        sv = np.asarray(s, dtype=float)
        if sv.ndim == 0:
            return float(one(float(sv)))
        return np.array([one(float(si)) for si in sv.ravel()]).reshape(sv.shape)

    def sample(self, n: int = 1, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        """Inverse-CDF sampling, X = alpha*(U/(1-U))^(1/beta)."""
        if rng is None:
            rng = np.random.default_rng()
        U = rng.random(n)
        return self._scale * (U / (1.0 - U)) ** (1.0 / self._shape)

    def getProcess(self):
        """Raw parameters [beta, alpha], the same order as MATLAB LogLogistic.getProcess."""
        return [self._shape, self._scale]


def _check_atom_inner(dist, what):
    from .base import Distribution as _Dist
    if not isinstance(dist, _Dist) or not dist.isContinuous():
        raise ValueError('the first argument must be a continuous distribution')
    if dist.getSupport()[0] < 0:
        raise ValueError('the distribution must be supported on [0,Inf)')


class MassAtOrigin(ContinuousDistribution):
    """
    A law that is zero with probability p0 and otherwise distributed as DIST,

        F(t) = p0 + (1 - p0) * G(t),   t >= 0.

    Models failure on demand (a switch that does not close, a standby that does
    not start) or, as a service time, a fraction p0 of jobs that need no work.
    See Trivedi-Bobbio 2017, Sec. 3.2.10. Port of MATLAB MassAtOrigin.

    E[X^k] = (1-p0) E[Y^k];  L(s) = p0 + (1-p0) L_Y(s).
    """

    def __init__(self, dist, p0: float):
        super().__init__()
        self._name = 'MassAtOrigin'
        _check_atom_inner(dist, 'MassAtOrigin')
        if isinstance(dist, Defective):
            raise ValueError('nest MassAtOrigin inside Defective, not the other way round')
        if not (0 <= p0 < 1):
            raise ValueError('p0 must lie in [0,1)')
        self._inner = dist
        self._p0 = float(p0)

    def getInner(self):
        return self._inner

    def getP0(self) -> float:
        return self._p0

    def getMoment(self, k: float) -> float:
        if k == 0:
            return 1.0
        q = 1.0 - self._p0
        if hasattr(self._inner, 'getMoment'):
            return q * self._inner.getMoment(k)
        if k == 1:
            return q * self._inner.getMean()
        if k == 2:
            m = self._inner.getMean()
            return q * (self._inner.getVar() + m * m)
        raise NotImplementedError('moment of order %s of the inner law' % k)

    def getMean(self) -> float:
        return (1.0 - self._p0) * self._inner.getMean()

    def getVar(self) -> float:
        m = self.getMean()
        return self.getMoment(2) - m * m

    def getSCV(self) -> float:
        # E[X^2] = (1-p0)(1+SCV_Y)E[Y]^2  =>  SCV = (1+SCV_Y)/(1-p0) - 1
        return (1.0 + self._inner.getSCV()) / (1.0 - self._p0) - 1.0

    def getSupport(self):
        return (0.0, self._inner.getSupport()[1])

    def sample(self, n: int = 1, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        if rng is None:
            rng = np.random.default_rng()
        X = np.asarray(self._inner.sample(n, rng=rng), dtype=float).ravel().copy()
        X[rng.random(n) < self._p0] = 0.0
        return X

    def evalCDF(self, x):
        xv = np.asarray(x, dtype=float)
        G = np.asarray(_eval_vec(self._inner.evalCDF, xv), dtype=float)
        F = np.where(xv < 0, 0.0, self._p0 + (1.0 - self._p0) * G)
        return float(F) if F.ndim == 0 else F

    def evalLST(self, s):
        Li = 1.0 if s == 0 else self._inner.evalLST(s)
        return self._p0 + (1.0 - self._p0) * Li

    def getProcess(self):
        """Raw parameters [p0, inner process], not a (D0,D1) pair."""
        inner = self._inner.getProcess() if hasattr(self._inner, 'getProcess') else None
        return [self._p0, inner]


class Defective(ContinuousDistribution):
    """
    A law that is infinite with probability pInf and otherwise distributed as DIST,

        F(t) = (1 - pInf) * G(t),   lim_{t->Inf} F(t) = 1 - pInf < 1.

    Models a unit that never fails with probability pInf. See Trivedi-Bobbio
    2017, Sec. 3.2.11. Port of MATLAB Defective. Its mean is Inf whenever
    pInf > 0, so every solver refuses it as a service or interarrival time.
    """

    def __init__(self, dist, pInf: float):
        super().__init__()
        self._name = 'Defective'
        _check_atom_inner(dist, 'Defective')
        if isinstance(dist, Defective):
            raise ValueError('nested Defective laws: combine them into one, pInf = 1-(1-p1)(1-p2)')
        if not (0 <= pInf < 1):
            raise ValueError('pInf must lie in [0,1)')
        self._inner = dist
        self._pinf = float(pInf)

    def getInner(self):
        return self._inner

    def getPInf(self) -> float:
        return self._pinf

    def getMean(self) -> float:
        return float('inf') if self._pinf > 0 else self._inner.getMean()

    def getVar(self) -> float:
        return float('inf') if self._pinf > 0 else self._inner.getVar()

    def getSCV(self) -> float:
        return float('inf') if self._pinf > 0 else self._inner.getSCV()

    def getConditionalMean(self) -> float:
        """E[X | X < Inf], the mean of the inner law."""
        return self._inner.getMean()

    def sample(self, n: int = 1, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        if rng is None:
            rng = np.random.default_rng()
        X = np.asarray(self._inner.sample(n, rng=rng), dtype=float).ravel().copy()
        X[rng.random(n) < self._pinf] = np.inf
        return X

    def evalCDF(self, x):
        xv = np.asarray(x, dtype=float)
        G = np.asarray(_eval_vec(self._inner.evalCDF, xv), dtype=float)
        F = np.where(xv < 0, 0.0, (1.0 - self._pinf) * G)
        return float(F) if F.ndim == 0 else F

    def evalLST(self, s):
        """E[exp(-sX)] with exp(-s*Inf) = 0, so L(0) = 1 - pInf."""
        # exact total mass: numerical inner transforms (Weibull) drift at s = 0
        Li = 1.0 if s == 0 else self._inner.evalLST(s)
        return (1.0 - self._pinf) * Li

    def getProcess(self):
        inner = self._inner.getProcess() if hasattr(self._inner, 'getProcess') else None
        return [self._pinf, inner]


def _eval_vec(fn, xv):
    """Apply a possibly scalar-only CDF elementwise."""
    if xv.ndim == 0:
        v = fn(float(xv))
        return float(np.asarray(v, dtype=float))
    try:
        v = np.asarray(fn(xv), dtype=float)
        if v.shape == xv.shape:
            return v
    except (TypeError, ValueError):
        pass
    return np.array([float(fn(float(t))) for t in xv.ravel()]).reshape(xv.shape)


class Normal(ContinuousDistribution):
    """
    Normal (Gaussian) distribution.

    Note: For queueing applications, a truncated or shifted version
    may be needed since normal distributions can take negative values.

    Args:
        mean: Mean of the distribution.
        std: Standard deviation.
    """

    @classmethod
    def fit_mean_and_scv(cls, mean: float, scv: float) -> 'Normal':
        """
        Fit a normal to a mean and squared coefficient of variation.

        Port of MATLAB Normal.fitMeanAndSCV: var = scv*mean^2, std = sqrt(var),
        floored at the fine tolerance as MATLAB does.
        """
        var = scv * mean ** 2
        return cls(mean, max(1e-8, np.sqrt(var)))

    @classmethod
    def fitMeanAndSCV(cls, mean: float, scv: float) -> 'Normal':
        """camelCase alias of fit_mean_and_scv (MATLAB/JAR spelling)."""
        return cls.fit_mean_and_scv(mean, scv)

    def __init__(self, mean: float, std: float):
        super().__init__()
        self._name = 'Normal'
        if std <= 0:
            raise ValueError("Standard deviation must be positive")
        self._mean_val = mean
        self._std = std

    @property
    def std(self) -> float:
        """Get the standard deviation."""
        return self._std

    def getMean(self) -> float:
        """Get the mean."""
        return self._mean_val

    def getVar(self) -> float:
        """Get the variance."""
        return self._std ** 2

    def getSCV(self) -> float:
        """Get the squared coefficient of variation (var/mean^2)."""
        if self._mean_val == 0:
            return float('inf')
        return (self._std ** 2) / (self._mean_val ** 2)

    def getStd(self) -> float:
        """Get the standard deviation."""
        return self._std

    def getSkew(self) -> float:
        """Get the skewness (always 0 for normal)."""
        return 0.0

    def getSupport(self) -> Tuple[float, float]:
        """Get the support (-inf, inf)."""
        return (float('-inf'), float('inf'))

    def evalCDF(self, x: float) -> float:
        """Evaluate the CDF at point x."""
        return stats.norm.cdf(x, loc=self._mean_val, scale=self._std)

    def evalPDF(self, x: float) -> float:
        """Evaluate the PDF at point x."""
        return stats.norm.pdf(x, loc=self._mean_val, scale=self._std)

    def sample(self, n: int = 1, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        """Generate random samples."""
        if rng is None:
            rng = np.random.default_rng()
        return rng.normal(self._mean_val, self._std, size=n)

    @classmethod
    def fitMean(cls, mean: float, std: float = 1.0) -> 'Normal':
        """Create a Normal distribution with given mean and std."""
        return cls(mean, std)

    @classmethod
    def fitMeanAndStd(cls, mean: float, std: float) -> 'Normal':
        """Create a Normal distribution with given mean and std."""
        return cls(mean, std)

    @classmethod
    def fitMeanAndVar(cls, mean: float, var: float) -> 'Normal':
        """Create a Normal distribution with given mean and variance."""
        return cls(mean, np.sqrt(var))

    def getSkewness(self) -> float:
        """Get the skewness (always 0 for normal)."""
        return 0.0

    # Snake_case aliases
    fit_mean = fitMean
    fit_mean_and_std = fitMeanAndStd
    fit_mean_and_var = fitMeanAndVar
    get_mean = lambda self: self._mean_val
    get_std = getStd
    get_var = getVar
    get_scv = getSCV
    get_skewness = getSkewness
    eval_cdf = evalCDF
    eval_pdf = evalPDF


class MultivariateNormal(ContinuousDistribution):
    """
    Multivariate Normal (Gaussian) distribution.

    Represents a d-dimensional normal distribution with mean vector mu
    and covariance matrix Sigma.

    Args:
        mu: d-dimensional mean vector.
        Sigma: d x d positive definite covariance matrix.
    """

    def __init__(self, mu: Union[list, np.ndarray], Sigma: Union[list, np.ndarray]):
        super().__init__()
        self._name = 'MultivariateNormal'

        self._mu = np.atleast_1d(np.array(mu, dtype=float)).flatten()
        self._Sigma = np.atleast_2d(np.array(Sigma, dtype=float))

        d = len(self._mu)
        if self._Sigma.shape != (d, d):
            raise ValueError(f"Sigma must be {d}x{d} to match mu of length {d}")

        # Check positive definite via Cholesky
        try:
            self._L = linalg.cholesky(self._Sigma, lower=True)
        except linalg.LinAlgError:
            raise ValueError("Sigma must be positive definite")

        self._dimension = d

    @property
    def dimension(self) -> int:
        """Get the dimensionality."""
        return self._dimension

    def getMeanVector(self) -> np.ndarray:
        """Get the mean vector."""
        return self._mu.copy()

    def getCovariance(self) -> np.ndarray:
        """Get the covariance matrix."""
        return self._Sigma.copy()

    def getCorrelation(self) -> np.ndarray:
        """Get the correlation matrix."""
        d = self._dimension
        R = np.zeros((d, d))
        for i in range(d):
            for j in range(d):
                std_i = np.sqrt(self._Sigma[i, i])
                std_j = np.sqrt(self._Sigma[j, j])
                if std_i > 1e-10 and std_j > 1e-10:
                    R[i, j] = self._Sigma[i, j] / (std_i * std_j)
                else:
                    R[i, j] = float(i == j)
        return R

    def getMean(self) -> float:
        """Get the mean of the first component (for compatibility)."""
        return float(self._mu[0])

    def getVar(self) -> float:
        """Get the variance of the first component."""
        return float(self._Sigma[0, 0])

    def getSkew(self) -> float:
        """Get skewness (0 for normal)."""
        return 0.0

    def evalPDF(self, x: Union[list, np.ndarray]) -> Union[float, np.ndarray]:
        """Evaluate the multivariate normal PDF at point(s) x.

        Args:
            x: Single point (1D array of length d) or multiple points (2D array of shape n x d)

        Returns:
            Single float for one point, or numpy array for multiple points.
        """
        x_arr = np.atleast_1d(np.array(x, dtype=float))

        # Handle 2D array (multiple points)
        if x_arr.ndim == 2:
            n_points = x_arr.shape[0]
            if x_arr.shape[1] != self._dimension:
                raise ValueError(f"Each point must have dimension {self._dimension}")

            inv_Sigma = linalg.inv(self._Sigma)
            det_Sigma = linalg.det(self._Sigma)
            norm_const = 1.0 / np.sqrt((2 * np.pi) ** self._dimension * det_Sigma)

            results = np.zeros(n_points)
            for i in range(n_points):
                diff = x_arr[i] - self._mu
                exponent = -0.5 * diff @ inv_Sigma @ diff
                results[i] = norm_const * np.exp(exponent)
            return results

        # Handle 1D array (single point)
        x_arr = x_arr.flatten()
        if len(x_arr) != self._dimension:
            raise ValueError(f"x must have dimension {self._dimension}")

        diff = x_arr - self._mu
        inv_Sigma = linalg.inv(self._Sigma)
        det_Sigma = linalg.det(self._Sigma)

        norm_const = 1.0 / np.sqrt((2 * np.pi) ** self._dimension * det_Sigma)
        exponent = -0.5 * diff @ inv_Sigma @ diff

        return float(norm_const * np.exp(exponent))

    def sample(self, n: int = 1, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        """
        Generate n samples from the multivariate normal.

        Returns:
            n x d matrix of samples.
        """
        if rng is None:
            rng = np.random.default_rng()

        # X = mu + L @ Z where L = chol(Sigma), Z ~ N(0, I)
        Z = rng.standard_normal((self._dimension, n))
        X = (self._mu[:, np.newaxis] + self._L @ Z).T

        return X

    def getMarginal(self, indices: Union[list, np.ndarray]) -> 'MultivariateNormal':
        """Extract a marginal distribution for a subset of dimensions."""
        indices = np.atleast_1d(np.array(indices, dtype=int))
        mu_marg = self._mu[indices]
        Sigma_marg = self._Sigma[np.ix_(indices, indices)]
        return MultivariateNormal(mu_marg, Sigma_marg)

    def getMarginalUniv(self, index: int) -> 'Normal':
        """Extract a univariate marginal distribution."""
        mean_marg = self._mu[index]
        std_marg = np.sqrt(self._Sigma[index, index])
        return Normal(mean_marg, std_marg)

    def getDimension(self) -> int:
        """Get the dimensionality."""
        return self._dimension

    # Snake_case aliases
    def get_dimension(self) -> int:
        """Get the dimensionality."""
        return self._dimension

    def get_mean_vector(self) -> np.ndarray:
        """Get the mean vector."""
        return self._mu.copy()

    def get_covariance(self) -> np.ndarray:
        """Get the covariance matrix."""
        return self._Sigma.copy()

    def get_correlation(self) -> np.ndarray:
        """Get the correlation matrix."""
        return self.getCorrelation()

    def get_marginal(self, indices: Union[list, np.ndarray]) -> 'MultivariateNormal':
        """Extract a marginal distribution for a subset of dimensions."""
        return self.getMarginal(indices)

    def get_marginal_univ(self, index: int) -> 'Normal':
        """Extract a univariate marginal distribution."""
        return self.getMarginalUniv(index)

    def eval_pdf(self, x: Union[list, np.ndarray]) -> Union[float, np.ndarray]:
        """Evaluate the multivariate normal PDF at point(s) x."""
        x_arr = np.atleast_1d(np.array(x, dtype=float))

        # Handle multiple points: if x is 2D (n_points x d)
        if x_arr.ndim == 2:
            results = np.zeros(x_arr.shape[0])
            for i in range(x_arr.shape[0]):
                results[i] = self.evalPDF(x_arr[i])
            return results
        else:
            return self.evalPDF(x_arr)

    @classmethod
    def fitMeanAndCovariance(cls, mu: Union[list, np.ndarray],
                              Sigma: Union[list, np.ndarray]) -> 'MultivariateNormal':
        """Create a MultivariateNormal distribution with given mean and covariance."""
        return cls(mu, Sigma)

    # CamelCase to snake_case alias for fit method
    fit_mean_and_covariance = fitMeanAndCovariance


class Prior(ContinuousDistribution):
    """
    Prior distribution over alternative distributions, in a discrete or a continuous form.

    Prior represents parameter uncertainty. The discrete form,
    ``Prior(distributions, probabilities)``, is a finite set of alternative
    distributions with probabilities. The continuous form,
    ``Prior(param_dist, dist_factory)``, is a density over a scalar parameter
    theta plus a factory theta -> Distribution; it has no alternatives until
    :meth:`discretize` reduces it, which the UQ solver does. Used with the UQ
    solver for Bayesian-style analysis.

    This is NOT a mixture distribution - each alternative represents a
    separate model realization. Moments, CDF and LST are taken over the
    prior-weighted alternatives (an 11-node quantile quadrature for the
    continuous form); sampling a continuous prior draws theta then the variate.

    Args:
        distributions: List of Distribution objects (discrete form), or the
            Distribution of the scalar parameter (continuous form).
        probabilities: List of probabilities summing to 1 (discrete form), or a
            callable theta -> Distribution (continuous form).
    """

    # Quadrature nodes used when a moment or transform of a continuous prior is asked for
    _MOMENT_NODES = 11

    def __init__(self, distributions, probabilities):
        super().__init__()
        self._name = 'Prior'
        self._param_dist = None
        self._dist_factory = None

        if callable(probabilities) and hasattr(distributions, 'evalCDF') and not isinstance(distributions, list):
            # Continuous form
            self._param_dist = distributions
            self._dist_factory = probabilities
            self._distributions = []
            self._probabilities = np.zeros(0)
            return

        if not isinstance(distributions, list) or len(distributions) == 0:
            raise ValueError("distributions must be a non-empty list")

        self._distributions = distributions
        self._probabilities = np.array(probabilities, dtype=float)

        if len(self._distributions) != len(self._probabilities):
            raise ValueError("Number of distributions must match number of probabilities")

        if np.any(self._probabilities < 0):
            raise ValueError("Probabilities must be non-negative")

        if not np.isclose(self._probabilities.sum(), 1.0, atol=1e-6):
            raise ValueError(f"Probabilities must sum to 1 (got {self._probabilities.sum()})")

    @staticmethod
    def fromSample(k: int, s: float, dist_factory=None) -> 'Prior':
        """Continuous prior for a rate estimated from lifetime data.

        Given k i.i.d. observations of an exponential random variable summing to s, the
        Jeffreys improper prior f(lambda) = s/lambda yields the posterior density
        f(lambda|s) = lambda^(k-1) s^k exp(-lambda s) / (k-1)!, an Erlang density with k
        phases and phase rate s (Trivedi and Bobbio, 2017, Eq. 3.71). The posterior has
        mean k/s and variance k/s^2.

        Args:
            k: number of observations (positive integer)
            s: sum of the observed lifetimes (positive)
            dist_factory: callable theta -> Distribution, default ``lambda lam: Exp(lam)``
        """
        if not (np.ndim(k) == 0 and k >= 1 and k == round(k)):
            raise ValueError("k must be a positive integer number of observations")
        if not (np.ndim(s) == 0 and s > 0):
            raise ValueError("s must be a positive sum of observed lifetimes")
        if dist_factory is None:
            dist_factory = lambda lam: Exp(lam)  # noqa: E731
        return Prior(Erlang(s, int(k)), dist_factory)

    @staticmethod
    def quantile(dist, p: float) -> float:
        """Numerical inverse CDF by bisection, using only evalCDF (MATLAB Prior.quantile).

        Bracketing starts from the mean and doubles outward, which terminates for any
        distribution with finite mean.
        """
        if p <= 0 or p >= 1:
            raise ValueError("p must lie strictly between 0 and 1")
        from ..constants import GlobalConstants
        lo = 0.0
        hi = max(float(dist.getMean()), GlobalConstants.FineTol)
        for i in range(1, 201):
            if dist.evalCDF(hi) >= p:
                break
            hi *= 2
            if i == 200:
                raise ValueError("Failed to bracket the requested quantile")
        for _ in range(200):
            mid = (lo + hi) / 2
            if dist.evalCDF(mid) < p:
                lo = mid
            else:
                hi = mid
            if (hi - lo) <= GlobalConstants.FineTol * max(1.0, hi):
                break
        return (lo + hi) / 2

    def isContinuousPrior(self) -> bool:
        """True if the prior is specified by a parameter density (not the support of the law)."""
        return self._param_dist is not None

    @property
    def param_dist(self):
        """Law of the scalar parameter of a continuous prior, None for a discrete one."""
        return self._param_dist

    @property
    def dist_factory(self):
        """Factory theta -> Distribution of a continuous prior, None for a discrete one."""
        return self._dist_factory

    def _assert_discrete(self, caller: str, exc=ValueError) -> None:
        if self.isContinuousPrior():
            raise exc("%s applies to a discrete prior only. A continuous prior has "
                      "no alternatives until discretize() is called." % caller)

    def _weighted(self):
        """The weighted alternatives moments and transforms are taken over (exact if discrete)."""
        if self.isContinuousPrior():
            return self.discretize(self._MOMENT_NODES, 'quad')
        return list(self._distributions), self._probabilities

    @property
    def distributions(self) -> list:
        """Get the alternative distributions."""
        # AttributeError, so hasattr(prior, 'distributions') is False on a continuous prior (duck typing)
        self._assert_discrete('distributions', AttributeError)
        return self._distributions

    @property
    def probabilities(self) -> np.ndarray:
        """Get the probabilities."""
        # AttributeError, so hasattr(prior, 'probabilities') is False on a continuous prior (duck typing)
        self._assert_discrete('probabilities', AttributeError)
        return self._probabilities.copy()

    def getNumAlternatives(self) -> int:
        """Get the number of alternative distributions."""
        self._assert_discrete('getNumAlternatives')
        return len(self._distributions)

    def getAlternative(self, idx: int):
        """Get the distribution at index idx."""
        self._assert_discrete('getAlternative')
        if idx < 0 or idx >= len(self._distributions):
            raise IndexError("Index out of bounds")
        return self._distributions[idx]

    def getProbability(self, idx: int) -> float:
        """Get the probability of alternative idx."""
        self._assert_discrete('getProbability')
        if idx < 0 or idx >= len(self._probabilities):
            raise IndexError("Index out of bounds")
        return float(self._probabilities[idx])

    def discretize(self, n: int = 11, method: str = 'quad', rng=None):
        """Reduce the prior to n weighted alternatives, for both forms (MATLAB Prior.discretize).

        The method is honoured, which is what makes SolverUQ's own 'quad'/'mc'
        methods mean anything:

          'quad'  discrete: the alternatives and probabilities unchanged, n ignored (a
                  discrete set is already exact). Continuous: the stratified quantile
                  midpoints of the parameter law, weights 1/n; each node is the
                  conditional median of an equal-mass stratum, so only evalCDF is needed.
          'mc'    n i.i.d. draws, weights 1/n: of the ALTERNATIVE INDEX against its
                  probabilities (discrete; returning the alternatives unweighted would
                  silently drop the prior), or of the parameter (continuous).

        Args:
            n: number of alternatives (ignored by a discrete 'quad')
            method: 'quad' (default) or 'mc'
            rng: optional numpy Generator, for a reproducible draw

        Returns:
            (dists, weights) with weights summing to 1
        """
        if method not in ('quad', 'mc'):
            raise ValueError("Unknown discretization method: %s" % method)
        n = int(n) if n else 11
        if self.isContinuousPrior():
            if n < 1:
                raise ValueError("discretize needs at least one node")
            if method == 'quad':
                theta = [Prior.quantile(self._param_dist, (i + 1 - 0.5) / n) for i in range(n)]
            else:
                theta = [float(x) for x in np.asarray(self._param_dist.sample(n, rng)).ravel()]
            dists = []
            for th in theta:
                d = self._dist_factory(th)
                if d is None or not hasattr(d, 'getMean'):
                    raise ValueError("dist_factory must return a Distribution object")
                dists.append(d)
            return dists, np.full(n, 1.0 / n)
        if method == 'quad':
            return list(self._distributions), self._probabilities.copy()
        if n < 1:
            raise ValueError("mc needs at least one draw")
        draws = rng if rng is not None else np.random.default_rng()
        cumprob = np.cumsum(self._probabilities)
        dists = []
        for _ in range(n):
            u = float(draws.random())
            idx = int(np.searchsorted(cumprob, u, side='left'))
            idx = min(idx, len(self._distributions) - 1)
            dists.append(self._distributions[idx])
        return dists, np.full(n, 1.0 / n)

    def getMean(self) -> float:
        """Get prior-weighted mean (expected mean over alternatives)."""
        dists, w = self._weighted()
        return float(sum(w[i] * dists[i].getMean() for i in range(len(dists))))

    def getVar(self) -> float:
        """Get prior-weighted variance using law of total variance."""
        dists, w = self._weighted()
        E_mean = 0.0       # E[E[X|D]]
        E_var = 0.0        # E[Var(X|D)]
        E_mean_sq = 0.0    # E[E[X|D]^2]

        for i in range(len(dists)):
            m = dists[i].getMean()
            v = dists[i].getVar()
            E_mean += w[i] * m
            E_var += w[i] * v
            E_mean_sq += w[i] * m ** 2

        # Var(X) = E[Var(X|D)] + Var(E[X|D])
        return E_var + (E_mean_sq - E_mean ** 2)

    def getSCV(self) -> float:
        """Get prior-weighted SCV."""
        mean = self.getMean()
        var = self.getVar()
        return var / mean ** 2 if mean > 0 else 0.0

    def evalCDF(self, t: float) -> float:
        """Evaluate mixture CDF at t."""
        dists, w = self._weighted()
        return float(sum(w[i] * dists[i].evalCDF(t) for i in range(len(dists))))

    def sample(self, n: int = 1, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        """Sample from the prior (mixture sampling; a continuous prior draws theta, then the variate)."""
        if rng is None:
            rng = np.random.default_rng()

        samples = np.zeros(n)
        if self.isContinuousPrior():
            for i in range(n):
                theta = float(np.asarray(self._param_dist.sample(1, rng)).ravel()[0])
                samples[i] = np.asarray(self._dist_factory(theta).sample(1, rng)).ravel()[0]
            return samples

        cumprob = np.cumsum(self._probabilities)
        for i in range(n):
            r = rng.random()
            idx = np.searchsorted(cumprob, r)
            idx = min(idx, len(self._distributions) - 1)
            samples[i] = self._distributions[idx].sample(1, rng)[0]

        return samples

    def isPrior(self) -> bool:
        """Return True (used for detection by UQ solver)."""
        return True

    def isPriorDistribution(self) -> bool:
        """Alias for isPrior (used for detection by UQ solver)."""
        return True

    def getProbabilities(self) -> np.ndarray:
        """Get all probabilities."""
        self._assert_discrete('getProbabilities')
        return self._probabilities.copy()

    # Snake_case aliases
    get_num_alternatives = getNumAlternatives
    get_alternative = getAlternative
    get_probability = getProbability
    get_probabilities = getProbabilities
    is_prior = isPrior
    is_prior_distribution = isPriorDistribution
    is_continuous_prior = isContinuousPrior
    from_sample = fromSample


class Expolynomial(ContinuousDistribution):
    """
    Expolynomial distribution with density f(x) = sum ci * x^ai * exp(-li*x).

    Represents an expolynomial density over a bounded domain [eft, lft],
    matching the GEN expolynomial format of external stochastic Petri net tools.

    Args:
        density: Density expression string in expolynomial (GEN) format.
        eft: Earliest firing time (lower bound of support).
        lft: Latest firing time (upper bound of support, use math.inf for unbounded).
    """

    def __init__(self, density: str, eft: float, lft: float):
        super().__init__()
        self._name = 'Expolynomial'
        self._density = density
        self._eft = float(eft)
        self._lft = float(lft)

    @property
    def density(self) -> str:
        """Get the density expression string."""
        return self._density

    @property
    def eft(self) -> float:
        """Get the earliest firing time."""
        return self._eft

    @property
    def lft(self) -> float:
        """Get the latest firing time."""
        return self._lft

    def getMean(self) -> float:
        """Get the mean (returns NaN - numerical integration not supported in Python)."""
        return float('nan')

    def getVar(self) -> float:
        """Get the variance (returns NaN)."""
        return float('nan')

    def getSCV(self) -> float:
        """Get the squared coefficient of variation (returns NaN)."""
        return float('nan')

    def getRate(self) -> float:
        """Get the rate 1/mean (returns NaN)."""
        return float('nan')

    def getSupport(self):
        """Get the support [eft, lft]."""
        return (self._eft, self._lft)

    def evalCDF(self, x: float) -> float:
        """Evaluate the CDF at point x (returns NaN - not supported)."""
        return float('nan')

    def sample(self, n: int = 1, rng=None) -> np.ndarray:
        """Generate random samples (returns NaN - not supported)."""
        return np.full(n, float('nan'))


class NHPP(ContinuousDistribution):
    """
    Non-homogeneous Poisson process (NHPP) with a piecewise-constant intensity.

    The intensity is a step function of the wall clock: segment i covers
    [breakpoints[i], breakpoints[i+1]) and carries rate rates[i], so breakpoints
    has one more entry than rates. With cyclic=True the schedule repeats,
    giving a cyclic Poisson process.

    Two horizon conventions:
      cyclic     : the schedule repeats with period
                   T = breakpoints[-1] - breakpoints[0]; the active segment at
                   time t follows from (t - breakpoints[0]) % T.
      non-cyclic : the intensity is zero outside
                   [breakpoints[0], breakpoints[-1]), so the process emits
                   nothing once the schedule is exhausted. A non-cyclic NHPP is
                   therefore a transient construct: run to steady state it
                   converges to the empty system, so callers should use a time
                   span within the horizon.

    This is NOT a renewal process. Successive intervals are dependent, because
    the position within the schedule carries over from one event to the next.
    Accordingly the scalar summaries that presuppose an i.i.d. interval
    distribution -- getSCV, getSkew, getVar, evalCDF -- are undefined and return
    NaN rather than a representative exponential value, which would silently
    misreport the process as Poisson. The schedule is the parameterisation: read
    it with getRateSchedule. getMean is well defined and returns the
    arrival-stationary (Palm) mean interval 1/timeAverageRate.

    Solver support: the LDES simulation engine honours the exact schedule in
    both steady state (cyclic only) and transient analysis. SolverFLD honours it
    in getTranAvg, by injecting the intensity as a time-varying rate multiplier
    on the closing ODE; SolverFLD.getAvg uses the time-average rate, which is
    the steady state of a cyclic schedule. Every other solver rejects a model
    using it via the standard unsupported-feature check.

    Args:
        breakpoints: strictly increasing segment boundaries, length n+1.
        rates: non-negative rate on each segment, length n.
        cyclic: whether the schedule repeats with the horizon as period.
    """

    def __init__(self, breakpoints, rates, cyclic: bool = True):
        super().__init__()
        self._name = 'NHPP'
        breakpoints = np.asarray(breakpoints, dtype=float).ravel()
        rates = np.asarray(rates, dtype=float).ravel()
        if rates.size == 0 or breakpoints.size != rates.size + 1:
            raise ValueError(
                "NHPP: breakpoints must be non-empty with one more entry than rates")
        if np.any(np.diff(breakpoints) <= 0):
            raise ValueError("NHPP: breakpoints must be strictly increasing")
        if np.any(rates < 0) or np.any(np.isinf(rates)):
            raise ValueError("NHPP: rates must be finite and non-negative")
        if float(np.sum(rates * np.diff(breakpoints))) <= 0:
            raise ValueError(
                "NHPP: the schedule has zero total intensity, so no event can ever occur")
        self._breakpoints = breakpoints
        self._rates = rates
        self._cyclic = bool(cyclic)
        # Wall-clock position of the next sample; see sample().
        self._sample_clock = float(breakpoints[0])

    @property
    def breakpoints(self) -> np.ndarray:
        """Segment boundaries, length n+1."""
        return self._breakpoints

    @property
    def rates(self) -> np.ndarray:
        """Per-segment rates, length n."""
        return self._rates

    @property
    def cyclic(self) -> bool:
        """Whether the schedule repeats."""
        return self._cyclic

    def getBreakpoints(self) -> np.ndarray:
        """Segment boundaries, length n+1 (MATLAB/JAR accessor name)."""
        return self._breakpoints

    def getRates(self) -> np.ndarray:
        """Per-segment rates, length n (MATLAB/JAR accessor name)."""
        return self._rates

    def isCyclic(self) -> bool:
        """Whether the schedule repeats (MATLAB/JAR accessor name)."""
        return self._cyclic

    def getNumSegments(self) -> int:
        return int(self._rates.size)

    def getPeriod(self) -> float:
        """Horizon length, which is the period when cyclic."""
        return float(self._breakpoints[-1] - self._breakpoints[0])

    def getTimeAverageRate(self) -> float:
        """sum(rates*widths)/sum(widths) over the horizon."""
        return float(np.sum(self._rates * np.diff(self._breakpoints))) / self.getPeriod()

    def getRateAt(self, t: float) -> float:
        """Rate in force at t; zero past a non-cyclic horizon."""
        period = self.getPeriod()
        offset = float(t) - self._breakpoints[0]
        if self._cyclic:
            offset = offset % period
        elif offset < 0.0 or offset >= period:
            return 0.0
        pos = self._breakpoints[0] + offset
        idx = int(np.searchsorted(self._breakpoints[1:], pos, side='right'))
        idx = min(idx, self._rates.size - 1)
        return float(self._rates[idx])

    def getRateSchedule(self) -> dict:
        """The parameterisation of the process; the scalar summaries are not.

        Model compilation recognises a schedule-bearing process by this method
        rather than by class name.
        """
        return {'breakpoints': self._breakpoints, 'rates': self._rates,
                'cyclic': self._cyclic}

    def getMean(self) -> float:
        """Arrival-stationary (Palm) mean interval."""
        return 1.0 / self.getTimeAverageRate()

    def getRate(self) -> float:
        return self.getTimeAverageRate()

    def getVar(self) -> float:
        """NaN; see getSCV."""
        return float('nan')

    def getSCV(self) -> float:
        """NaN: an NHPP is not a renewal process, so there is no i.i.d. interval
        distribution for an SCV to summarise. Returning a representative value
        would report a time-varying process as an exponential one to every
        consumer of sn.scv."""
        return float('nan')

    def getSkew(self) -> float:
        """NaN; see getSCV."""
        return float('nan')

    def getSkewness(self) -> float:
        """NaN; see getSCV (MATLAB/JAR accessor name)."""
        return float('nan')

    def evalCDF(self, x: float) -> float:
        """NaN; see getSCV."""
        return float('nan')

    def evalLST(self, s: float) -> float:
        """NaN: no i.i.d. interval distribution, so no Laplace-Stieltjes
        transform. Overrides the base numerical quadrature, which would
        integrate against an undefined CDF."""
        return float('nan')

    def __repr__(self) -> str:
        return "line_solver.NHPP(%d segments, %s, avgRate=%f)" % (
            self.getNumSegments(),
            "cyclic" if self._cyclic else "non-cyclic",
            self.getTimeAverageRate())

    def getProcess(self):
        return [self._breakpoints, self._rates, self._cyclic]

    def resetSampleClock(self) -> None:
        """Restart the sample path at the schedule start."""
        self._sample_clock = float(self._breakpoints[0])

    def sample(self, n: int = 1, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        """Draw n successive interarrival times along ONE sample path.

        The intensity depends on absolute time, so this advances an internal
        clock across calls: consecutive samples form a realisation of the process
        starting at breakpoints[0], not independent draws from a marginal. Use
        resetSampleClock() to restart. A non-cyclic schedule that runs out
        returns 0 for every remaining sample, the intensity there being zero.
        """
        if rng is None:
            rng = np.random.default_rng()
        out = np.zeros(n, dtype=float)
        for i in range(n):
            residual = float(rng.exponential(1.0))
            interval = self.nextInterval(self._sample_clock, residual)
            out[i] = interval
            if interval <= 0.0:
                break  # horizon exhausted: no further event can occur
            self._sample_clock += interval
        return out

    def nextInterval(self, frm: float, residual: float) -> float:
        """Solve int_{frm}^{frm+x} lambda(u) du = residual for x.

        Walks the schedule forward, consuming the budget segment by segment.
        Returns 0 when a non-cyclic horizon is exhausted first, which callers
        read as "no further event".

        Exact for an NHPP: conditional on no event since the last one, the
        residual is governed by the intensity from the current instant onward, so
        a holding time drawn under a rate that has since changed is not a sample
        from this process.
        """
        period = self.getPeriod()
        offset = float(frm) - self._breakpoints[0]
        if self._cyclic:
            offset = offset % period
        elif offset >= period:
            return 0.0
        elif offset < 0.0:
            offset = 0.0
        pos = self._breakpoints[0] + offset
        idx = 0
        while idx < self._rates.size - 1 and pos >= self._breakpoints[idx + 1]:
            idx += 1
        elapsed = 0.0
        while True:
            remaining = self._breakpoints[idx + 1] - pos
            mass = self._rates[idx] * remaining
            # The rate guard also keeps a zero-rate segment from dividing 0/0 on
            # the measure-zero draw residual == 0.
            if self._rates[idx] > 0.0 and mass >= residual:
                return float(elapsed + residual / self._rates[idx])
            residual -= mass
            elapsed += remaining
            idx += 1
            if idx >= self._rates.size:
                if not self._cyclic:
                    return 0.0
                idx = 0
            pos = self._breakpoints[idx]

    @staticmethod
    def fit(times, T: float, method: str = 'leemis', numSegments: int = 100,
            cyclic: bool = False) -> 'NHPP':
        """Fit an NHPP to ONE sample path of arrival epochs on [0, T].

        ``times`` are the arrival EPOCHS (not inter-arrival times), distinct and
        in (0, T]. The result is an NHPP on [0, T], usable directly as a Source
        arrival process.

        ``method='leemis'`` returns the piecewise-linear integrated rate
        estimator of Leemis (1991) exactly: its rate is constant on every gap
        between consecutive arrivals, so the schedule has the knots
        [0, times, T] as breakpoints and N/((N+1) gap) as rates.
        ``method='powerlaw'`` fits Lambda(t) = (a t)^b by maximum likelihood and
        returns the schedule on ``numSegments`` equal segments whose rates match
        the fitted Lambda exactly at every breakpoint.

        Only the RATE is identified by one path: Nelson and Leemis (2020) show
        that whether the process is Poisson at all cannot be tested from it. To
        see how much a conclusion leans on the Poisson assumption, rerun with an
        NNPP of the same rate and a dispersion ratio swept around 1 (see
        ``NNPP.piecewiseLinear``).
        """
        from ..api.infer.nhpp_fit import infer_nhpp_leemis, infer_nhpp_powerlaw
        m = str(method).lower()
        if m == 'leemis':
            est = infer_nhpp_leemis(times, T)
            return NHPP(est['knots'], est['rates'], cyclic)
        if m == 'powerlaw':
            K = numSegments
            if not (float(K) == int(K) and int(K) >= 1):
                raise ValueError('NHPP.fit: numSegments must be a positive integer')
            K = int(K)
            est = infer_nhpp_powerlaw(times, T)
            bp = np.arange(K + 1) * (float(T) / K)
            cum = (est['scale'] * bp) ** est['shape']
            return NHPP(bp, np.diff(cum) / np.diff(bp), cyclic)
        raise ValueError("NHPP.fit: method must be 'leemis' or 'powerlaw'")


class NNPP(ContinuousDistribution):
    """
    Nonstationary non-Poisson arrival process (NNPP) with a given rate function
    lambda(t) on [0, S] and a constant asymptotic dispersion ratio C.

    Generated by the simplified combined inversion-and-thinning algorithm
    (SCIATA) of Liu, Kuhl, Liu and Wilson: a piecewise-constant majorizing rate
    on Q equal subintervals of [0, S] is built, an equilibrium renewal process
    with Weibull gaps of mean one and SCV C is mapped through the inverse of
    the majorizing mean-value function, and each resulting epoch t is kept with
    probability lambda(t) / majorizer(t). With C = 1 the renewal gaps are Exp(1)
    and the method IS Lewis-Shedler thinning of the NHPP with rate lambda(t).

    Two rate families (``kind``):
      'eptmp'    : lambda(t) = exp(sum_i alpha_i t^i
                                   + sum_k gamma_k sin(omega_k t + phi_k)),
                   an exponential-polynomial-trigonometric function with
                   multiple periodicities, on the horizon [0, S].
      'pwlinear' : linear interpolation of rates[j] at the knots times[j],
                   times[0] = 0, horizon S = times[-1].

    Cyclic (default): lambda(t) = lambda(t mod S) and the underlying renewal
    process continues across cycles. Non-cyclic: zero intensity past S.

    Like NHPP this is NOT a renewal process, so getSCV, getSkewness, evalCDF and
    evalLST return NaN; getMean is the Palm mean interval S / mu(S).

    Solver support: SolverLDES only. Every other solver refuses it through the
    standard unsupported-feature check, and LDES refuses it as a service process.

    Build it with the factories :meth:`eptmp` and :meth:`piecewise_linear`.
    """

    KIND_EPTMP = 1
    KIND_PWLINEAR = 2
    _GOLDEN_DELTA = 1e-4
    _BLOCK = 4096

    def __init__(self, kind, params: dict, horizon=None, dispersion: float = 1.0,
                 cyclic: bool = True, Q: int = 200):
        super().__init__()
        import math
        import warnings
        self._name = 'NNPP'
        if isinstance(kind, str):
            k = kind.lower()
            if k == 'eptmp':
                kind = NNPP.KIND_EPTMP
            elif k in ('pwlinear', 'piecewiselinear', 'piecewise_linear'):
                kind = NNPP.KIND_PWLINEAR
            else:
                raise ValueError("NNPP: unknown rate kind '%s' (eptmp or pwlinear)" % kind)
        kind = int(kind)
        if kind not in (NNPP.KIND_EPTMP, NNPP.KIND_PWLINEAR):
            raise ValueError("NNPP: unknown rate kind code %d (1 eptmp, 2 pwlinear)" % kind)
        self._kind = kind
        if isinstance(Q, (bool, np.bool_)) or int(Q) != Q or int(Q) < 1:
            raise ValueError("NNPP: Q must be a positive integer")
        self._Q = int(Q)
        dispersion = float(dispersion)
        if not math.isfinite(dispersion) or dispersion <= 0.0:
            raise ValueError("NNPP: the dispersion ratio must be finite and positive")
        if dispersion > 2.0:
            warnings.warn("NNPP: SCIATA is designed for dispersion ratios in (0, 2]; "
                          "C = %g may converge slowly to the target dispersion" % dispersion)
        self._dispersion = dispersion
        self._cyclic = bool(cyclic)

        if kind == NNPP.KIND_EPTMP:
            alpha = [float(x) for x in np.asarray(params.get('alpha'), dtype=float).ravel()]
            gamma = [float(x) for x in np.asarray(params.get('gamma', []), dtype=float).ravel()]
            omega = [float(x) for x in np.asarray(params.get('omega', []), dtype=float).ravel()]
            phi = [float(x) for x in np.asarray(params.get('phi', []), dtype=float).ravel()]
            if len(alpha) < 1:
                raise ValueError("NNPP: alpha must have at least one coefficient")
            if not (len(gamma) == len(omega) == len(phi)):
                raise ValueError("NNPP: gamma, omega and phi must have the same length")
            if not all(math.isfinite(x) for x in alpha + gamma + omega + phi):
                raise ValueError("NNPP: EPTMP coefficients must be finite")
            if horizon is None:
                raise ValueError("NNPP: an EPTMP rate function needs a horizon")
            S = float(horizon)
            if not math.isfinite(S) or S <= 0.0:
                raise ValueError("NNPP: the horizon must be finite and positive")
            self._alpha, self._gamma, self._omega, self._phi = alpha, gamma, omega, phi
            self._times = None
            self._rates = None
        else:
            times = [float(x) for x in np.asarray(params.get('times'), dtype=float).ravel()]
            rates = [float(x) for x in np.asarray(params.get('rates'), dtype=float).ravel()]
            if len(times) < 2 or len(rates) != len(times):
                raise ValueError("NNPP: times and rates must have the same length, at least 2")
            if times[0] != 0.0:
                raise ValueError("NNPP: the first knot must be at time 0")
            if any(times[j + 1] <= times[j] for j in range(len(times) - 1)):
                raise ValueError("NNPP: knot times must be strictly increasing")
            if not all(math.isfinite(x) for x in times):
                raise ValueError("NNPP: knot times must be finite")
            if any((not math.isfinite(r)) or r < 0.0 for r in rates):
                raise ValueError("NNPP: rates must be finite and non-negative")
            S = times[-1]
            if horizon is not None:
                h = float(horizon)
                if abs(h - S) > 1e-12 * max(1.0, abs(S)):
                    raise ValueError("NNPP: horizon %r is inconsistent with the last knot %r"
                                     % (h, S))
            self._times, self._rates = times, rates
            self._alpha = self._gamma = self._omega = self._phi = None
        self._S = S

        self._build_majorizer()
        self._mu_S = self._mean_value_within(S)
        self._solve_weibull()
        self.reset_sample_path()

    # ------------------------------------------------------------------ factories

    @staticmethod
    def eptmp(alpha, gamma, omega, phi, horizon, dispersion: float = 1.0,
              cyclic: bool = True, Q: int = 200) -> 'NNPP':
        """NNPP with an EPTMP rate function on [0, horizon]."""
        return NNPP(NNPP.KIND_EPTMP, {'alpha': alpha, 'gamma': gamma, 'omega': omega,
                                      'phi': phi}, horizon, dispersion, cyclic, Q)

    @staticmethod
    def piecewise_linear(times, rates, dispersion: float = 1.0, cyclic: bool = True,
                         Q: int = 200) -> 'NNPP':
        """NNPP with a piecewise-linear rate function through (times[j], rates[j])."""
        return NNPP(NNPP.KIND_PWLINEAR, {'times': times, 'rates': rates}, None,
                    dispersion, cyclic, Q)

    piecewiseLinear = piecewise_linear

    # ------------------------------------------------------------- rate function

    def _lambda(self, t: float) -> float:
        """lambda(t) for t in [0, S] (no cyclic reduction)."""
        import math
        if self._kind == NNPP.KIND_EPTMP:
            a = self._alpha
            v = a[-1]
            for i in range(len(a) - 2, -1, -1):
                v = v * t + a[i]
            for k in range(len(self._gamma)):
                v += self._gamma[k] * math.sin(self._omega[k] * t + self._phi[k])
            return math.exp(v)
        times, rates = self._times, self._rates
        n = len(times)
        from bisect import bisect_right
        j = bisect_right(times, t) - 1
        if j < 0:
            j = 0
        elif j > n - 2:
            j = n - 2
        return rates[j] + (rates[j + 1] - rates[j]) * (t - times[j]) / (times[j + 1] - times[j])

    def _lambda_vec(self, t: np.ndarray) -> np.ndarray:
        t = np.asarray(t, dtype=float)
        if self._kind == NNPP.KIND_EPTMP:
            a = self._alpha
            v = np.full(t.shape, a[-1])
            for i in range(len(a) - 2, -1, -1):
                v = v * t + a[i]
            for k in range(len(self._gamma)):
                v = v + self._gamma[k] * np.sin(self._omega[k] * t + self._phi[k])
            return np.exp(v)
        times = np.asarray(self._times)
        rates = np.asarray(self._rates)
        j = np.clip(np.searchsorted(times, t, side='right') - 1, 0, times.size - 2)
        return rates[j] + (rates[j + 1] - rates[j]) * (t - times[j]) / (times[j + 1] - times[j])

    def _reduce(self, t: float):
        """(k, tc) with t = k*S + tc; None when t is past a non-cyclic horizon."""
        import math
        S = self._S
        if self._cyclic:
            k = math.floor(t / S)
            tc = t - k * S
            if tc < 0.0:
                tc = 0.0
            elif tc >= S:
                tc = 0.0
                k += 1
            return k, tc
        if t > S:
            return None
        return 0, t

    def get_rate_at(self, t: float) -> float:
        """lambda(t); zero before time 0 and past a non-cyclic horizon."""
        t = float(t)
        if t < 0.0:
            return 0.0
        red = self._reduce(t)
        if red is None:
            return 0.0
        return self._lambda(red[1])

    getRateAt = get_rate_at

    # ------------------------------------------------------------------ majorizer

    def _build_majorizer(self) -> None:
        import math
        S, Q = self._S, self._Q
        z = [i * S / Q for i in range(Q + 1)]
        lam_t = [0.0] * Q
        if self._kind == NNPP.KIND_EPTMP:
            f = self._lambda
            phi = (1.0 + math.sqrt(5.0)) / 2.0
            delta = NNPP._GOLDEN_DELTA
            for i in range(1, Q + 1):
                a = z[i - 1]
                b = z[i]
                best = max(f(a), f(b))
                x1 = a + (2.0 - phi) * (b - a)
                x2 = a + (phi - 1.0) * (b - a)
                f1 = f(x1)
                f2 = f(x2)
                best = max(best, f1, f2)
                while (b - a) >= delta:
                    if f1 < f2:
                        a = x1
                        x1 = x2
                        f1 = f2
                        x2 = a + (phi - 1.0) * (b - a)
                        f2 = f(x2)
                        best = max(best, f2)
                    else:
                        b = x2
                        x2 = x1
                        f2 = f1
                        x1 = a + (2.0 - phi) * (b - a)
                        f1 = f(x1)
                        best = max(best, f1)
                lam_t[i - 1] = best
        else:
            times, rates = self._times, self._rates
            for i in range(1, Q + 1):
                lo, hi = z[i - 1], z[i]
                best = max(self._lambda(lo), self._lambda(hi))
                for j in range(len(times)):
                    if lo < times[j] < hi:
                        best = max(best, rates[j])
                lam_t[i - 1] = best
        M = [0.0] * (Q + 1)
        for i in range(1, Q + 1):
            M[i] = M[i - 1] + lam_t[i - 1] * (z[i] - z[i - 1])
        self._z = z
        self._maj_rates = lam_t
        self._M = M
        self._z_arr = np.asarray(z, dtype=float)
        self._maj_arr = np.asarray(lam_t, dtype=float)
        self._M_arr = np.asarray(M, dtype=float)
        # next_pos[i] (0-based subinterval) = first subinterval >= i with a
        # positive majorizer, Q when none: the inverse skips zero-rate runs.
        nxt = [Q] * (Q + 1)
        for i in range(Q - 1, -1, -1):
            nxt[i] = i if lam_t[i] > 0.0 else nxt[i + 1]
        self._next_pos = np.asarray(nxt, dtype=int)

    def _maj_at(self, tc: float) -> float:
        import math
        h = self._S / self._Q
        i = min(int(math.floor(tc / h)), self._Q - 1)
        return self._maj_rates[i]

    def _mu_tilde_within(self, t: float) -> float:
        import math
        h = self._S / self._Q
        i = min(int(math.floor(t / h)), self._Q - 1)
        return self._M[i] + self._maj_rates[i] * (t - self._z[i])

    def get_mean_value_majorizer(self, t: Optional[float] = None) -> float:
        """Majorizing mean-value function muTilde(t); muTilde(S) when t is omitted."""
        if t is None:
            return self._M[-1]
        t = float(t)
        if t <= 0.0:
            return 0.0
        red = self._reduce(t)
        if red is None:
            return self._M[-1]
        return red[0] * self._M[-1] + self._mu_tilde_within(red[1])

    getMeanValueMajorizer = get_mean_value_majorizer

    def get_majorizer(self) -> dict:
        """{'breakpoints': Q+1 subinterval ends, 'rates': Q majorizing rates}."""
        return {'breakpoints': self._z_arr.copy(), 'rates': self._maj_arr.copy()}

    getMajorizer = get_majorizer

    def _mu_tilde_inv_within(self, u: float) -> float:
        from bisect import bisect_left
        M, Q = self._M, self._Q
        i = bisect_left(M, u, 1, Q + 1)
        if i > Q:
            i = Q
        i0 = int(self._next_pos[i - 1])
        if i0 >= Q:
            return float('inf')
        i = i0 + 1
        return self._z[i - 1] + (u - M[i - 1]) / self._maj_rates[i - 1]

    def mu_tilde_inv(self, u: float) -> float:
        """Inverse of the majorizing mean-value function (absolute time)."""
        import math
        MQ = self._M[-1]
        if MQ <= 0.0:
            return float('inf')
        u = float(u)
        if self._cyclic:
            k = math.floor(u / MQ)
            ur = u - k * MQ
            if ur < 0.0:
                ur = 0.0
            elif ur > MQ:
                ur = MQ
            return self._mu_tilde_inv_within(ur) + k * self._S
        if u > MQ:
            return float('inf')
        return self._mu_tilde_inv_within(u)

    muTildeInv = mu_tilde_inv

    def _mu_tilde_inv_vec(self, u: np.ndarray) -> np.ndarray:
        MQ = self._M[-1]
        Q = self._Q
        if self._cyclic:
            k = np.floor(u / MQ)
            ur = np.clip(u - k * MQ, 0.0, MQ)
        else:
            k = np.zeros_like(u)
            ur = u
        i = np.searchsorted(self._M_arr[1:], ur, side='left') + 1
        i = np.minimum(i, Q)
        i0 = self._next_pos[i - 1]
        bad = i0 >= Q
        i0 = np.minimum(i0, Q - 1)
        t = self._z_arr[i0] + (ur - self._M_arr[i0]) / np.where(bad, 1.0, self._maj_arr[i0])
        t = t + k * self._S
        t[bad] = np.inf
        return t

    # ---------------------------------------------------------- mean value mu(t)

    def _mean_value_within(self, t: float) -> float:
        import math
        if t <= 0.0:
            return 0.0
        if self._kind == NNPP.KIND_PWLINEAR:
            times, rates = self._times, self._rates
            total = 0.0
            for j in range(len(times) - 1):
                if t >= times[j + 1]:
                    total += 0.5 * (rates[j] + rates[j + 1]) * (times[j + 1] - times[j])
                else:
                    total += 0.5 * (rates[j] + self._lambda(t)) * (t - times[j])
                    break
            return total
        S, Q = self._S, self._Q
        if t == S:
            N = 64 * Q
        else:
            N = max(2, 2 * int(math.ceil(32 * Q * t / S)))
        f = self._lambda
        s = f(0.0) + f(t)
        for k in range(1, N):
            s += (4.0 if (k % 2) == 1 else 2.0) * f(k * t / N)
        return s * (t / N) / 3.0

    def get_mean_value(self, t: float) -> float:
        """Target mean-value function mu(t) = int_0^t lambda(s) ds."""
        t = float(t)
        if t <= 0.0:
            return 0.0
        red = self._reduce(t)
        if red is None:
            return self._mu_S
        k, tc = red
        return k * self._mu_S + (self._mean_value_within(tc) if tc > 0.0 else 0.0)

    getMeanValue = get_mean_value

    def get_time_average_rate(self) -> float:
        """mu(S) / S."""
        return self._mu_S / self._S

    getTimeAverageRate = get_time_average_rate

    def get_acceptance_rate(self) -> float:
        """Long-run fraction of majorizing epochs kept: mu(S) / muTilde(S)."""
        MQ = self._M[-1]
        return self._mu_S / MQ if MQ > 0.0 else float('nan')

    getAcceptanceRate = get_acceptance_rate

    # -------------------------------------------------------------- Weibull gaps

    def _solve_weibull(self) -> None:
        import math
        C = self._dispersion
        if C == 1.0:
            self._shape = 1.0
            self._scale = 1.0
            return

        def g(x):
            a = math.exp(x)
            return math.exp(math.lgamma(1.0 + 2.0 / a) - 2.0 * math.lgamma(1.0 + 1.0 / a)) - 1.0 - C

        lo = math.log(0.02)
        hi = math.log(200.0)
        if not (g(lo) > 0.0 and g(hi) <= 0.0):
            raise ValueError("NNPP: no Weibull shape in [0.02, 200] gives SCV %g" % C)
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if g(mid) > 0.0:
                lo = mid
            else:
                hi = mid
        a = math.exp(0.5 * (lo + hi))
        self._shape = a
        self._scale = math.exp(-math.lgamma(1.0 + 1.0 / a))

    def get_weibull_shape(self) -> float:
        return self._shape

    getWeibullShape = get_weibull_shape

    def get_weibull_scale(self) -> float:
        return self._scale

    getWeibullScale = get_weibull_scale

    def get_method(self) -> str:
        """'thinning' (Lewis-Shedler) when C == 1, otherwise 'sciata'."""
        return 'thinning' if self._dispersion == 1.0 else 'sciata'

    getMethod = get_method

    # --------------------------------------------------------------- accessors

    def get_kind(self) -> str:
        return 'eptmp' if self._kind == NNPP.KIND_EPTMP else 'pwlinear'

    getKind = get_kind

    def get_kind_code(self) -> int:
        return self._kind

    getKindCode = get_kind_code

    def get_dispersion(self) -> float:
        return self._dispersion

    getDispersion = get_dispersion

    def is_cyclic(self) -> bool:
        return self._cyclic

    isCyclic = is_cyclic

    @property
    def cyclic(self) -> bool:
        return self._cyclic

    def get_horizon(self) -> float:
        return self._S

    getHorizon = get_horizon

    def get_Q(self) -> int:
        return self._Q

    getQ = get_Q

    def get_rate_params(self) -> dict:
        """Rate-function parameters: alpha/gamma/omega/phi or times/rates."""
        if self._kind == NNPP.KIND_EPTMP:
            return {'alpha': list(self._alpha), 'gamma': list(self._gamma),
                    'omega': list(self._omega), 'phi': list(self._phi)}
        return {'times': list(self._times), 'rates': list(self._rates)}

    getRateParams = get_rate_params

    def get_params_row(self) -> np.ndarray:
        """The flat params row of the sn.proc cell."""
        if self._kind == NNPP.KIND_EPTMP:
            row = [float(len(self._alpha)), float(len(self._gamma))]
            row += self._alpha + self._gamma + self._omega + self._phi
        else:
            row = [float(len(self._times))] + self._times + self._rates
        return np.asarray(row, dtype=float)

    getParamsRow = get_params_row

    def get_process(self):
        """The sn.proc cell {majBreakpoints, majRates, cyclic, dispersion, kind,
        params, horizon}."""
        return [np.atleast_2d(self._z_arr.copy()), np.atleast_2d(self._maj_arr.copy()),
                self._cyclic, self._dispersion, self._kind,
                np.atleast_2d(self.get_params_row()), self._S]

    getProcess = get_process

    @staticmethod
    def from_process(cell) -> 'NNPP':
        """Rebuild an NNPP from its sn.proc cell (Q from the breakpoints)."""
        bp = np.asarray(cell[0], dtype=float).ravel()
        cyclic = bool(cell[2])
        C = float(cell[3])
        kind = int(cell[4])
        p = [float(x) for x in np.asarray(cell[5], dtype=float).ravel()]
        S = float(cell[6])
        Q = bp.size - 1
        if kind == NNPP.KIND_EPTMP:
            m1, np_ = int(p[0]), int(p[1])
            o = 2
            alpha = p[o:o + m1]; o += m1
            gamma = p[o:o + np_]; o += np_
            omega = p[o:o + np_]; o += np_
            phi = p[o:o + np_]
            return NNPP.eptmp(alpha, gamma, omega, phi, S, C, cyclic, Q)
        n = int(p[0])
        return NNPP.piecewise_linear(p[1:1 + n], p[1 + n:1 + 2 * n], C, cyclic, Q)

    fromProcess = from_process

    # ------------------------------------------------- scalar summaries (Palm)

    def get_mean(self) -> float:
        """Palm mean interval S / mu(S); Inf when mu(S) = 0."""
        return self._S / self._mu_S if self._mu_S > 0.0 else float('inf')

    getMean = get_mean

    def get_rate(self) -> float:
        return self.get_time_average_rate()

    getRate = get_rate

    def get_var(self) -> float:
        """NaN; see get_scv."""
        return float('nan')

    getVar = get_var

    def get_scv(self) -> float:
        """NaN: an NNPP is not a renewal process, so there is no i.i.d. interval
        distribution for an SCV to summarise (as for NHPP)."""
        return float('nan')

    getSCV = get_scv

    def get_skewness(self) -> float:
        return float('nan')

    getSkewness = get_skewness
    getSkew = get_skewness
    get_skew = get_skewness

    def eval_cdf(self, x: float) -> float:
        return float('nan')

    evalCDF = eval_cdf

    def eval_lst(self, s: float) -> float:
        return float('nan')

    evalLST = eval_lst

    def __repr__(self) -> str:
        return "line_solver.NNPP(%s, %s, C=%g, Q=%d, avgRate=%f)" % (
            self.get_kind(), "cyclic" if self._cyclic else "non-cyclic",
            self._dispersion, self._Q, self.get_time_average_rate())

    # ------------------------------------------------------------------ sampling

    def reset_sample_path(self) -> None:
        """Restart the sample path at time 0 (u = 0, first gap from equilibrium)."""
        self._u = 0.0
        self._first = True
        self._t_last = 0.0
        self._exhausted = False
        self._pending = None

    resetSamplePath = reset_sample_path
    resetSampleClock = reset_sample_path

    def _gaps(self, rng, k: int) -> np.ndarray:
        a, b = self._shape, self._scale
        U = 1.0 - rng.random(k)  # in (0, 1]: no log(0)
        X = b * np.power(-np.log(U), 1.0 / a)
        if self._first and k > 0:
            X[0] = b * float(rng.gamma(1.0 / a, 1.0)) ** (1.0 / a)
            self._first = False
        return X

    def _accepted_epochs(self, rng, n: Optional[int] = None,
                         t_end: Optional[float] = None) -> np.ndarray:
        """Advance the path and return accepted absolute epochs: the next n of
        them, or all of them up to t_end.

        Candidates are generated in blocks (renewal gaps, inversion through
        muTilde, thinning), which is the scalar algorithm applied to a batch:
        the state (u, first, tLast) advances only over the candidates actually
        consumed, and the unconsumed tail of a block is discarded, its draws
        being independent of everything returned.
        """
        out = []
        count = 0
        if self._pending is not None:
            if t_end is not None and self._pending > t_end:
                return np.zeros(0)
            out.append(np.array([self._pending]))
            count = 1
            self._t_last = self._pending
            self._pending = None
        if self._M[-1] <= 0.0:
            self._exhausted = True
        S, Q = self._S, self._Q
        h = S / Q
        while not self._exhausted and (n is None or count < n):
            X = self._gaps(rng, NNPP._BLOCK)
            u = self._u + np.cumsum(X)
            if not self._cyclic:
                over = np.nonzero(u > self._M[-1])[0]
                if over.size:
                    u = u[:over[0]]
                    self._exhausted = True
            if u.size == 0:
                break
            t = self._mu_tilde_inv_vec(u)
            if self._cyclic:
                tc = t - np.floor(t / S) * S
                tc = np.where((tc < 0.0) | (tc >= S), 0.0, tc)
            else:
                tc = t
            lam = self._lambda_vec(tc)
            idx = np.minimum(np.floor(tc / h).astype(int), Q - 1)
            maj = self._maj_arr[idx]
            safe = np.where(maj > 0.0, maj, 1.0)
            p = np.clip(np.where(maj > 0.0, lam / safe, 0.0), 0.0, 1.0)
            acc = np.nonzero(rng.random(u.size) <= p)[0]
            last = u.size - 1
            stop = False
            if n is not None and count + acc.size >= n:
                acc = acc[:n - count]
                last = int(acc[-1])
                stop = True
            if t_end is not None:
                beyond = np.nonzero(t[acc] > t_end)[0]
                if beyond.size:
                    j = int(acc[beyond[0]])
                    self._pending = float(t[j])
                    acc = acc[:beyond[0]]
                    last = j
                    stop = True
            self._u = float(u[last])
            ep = t[acc]
            if ep.size:
                out.append(ep)
                count += ep.size
                self._t_last = float(ep[-1])
            if stop:
                break
        return np.concatenate(out) if out else np.zeros(0)

    def sample_arrival_times(self, n: int = 1, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        """Next n absolute arrival epochs along the current path (+Inf once a
        non-cyclic horizon is exhausted)."""
        if rng is None:
            rng = np.random.default_rng()
        ep = self._accepted_epochs(rng, n=int(n))
        if ep.size < n:
            ep = np.concatenate([ep, np.full(int(n) - ep.size, np.inf)])
        return ep

    sampleArrivalTimes = sample_arrival_times

    def sample_arrivals_until(self, t_end: float, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        """All accepted absolute arrival epochs in (current position, t_end]."""
        if rng is None:
            rng = np.random.default_rng()
        return self._accepted_epochs(rng, t_end=float(t_end))

    sampleArrivalsUntil = sample_arrivals_until

    def sample(self, n: int = 1, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        """Draw n successive INTERARRIVAL times along ONE sample path from time 0.

        The path state (renewal epoch in majorizer time, first-gap flag, last
        arrival) carries over between calls, as NHPP's sample clock does; use
        reset_sample_path() to restart. Once a non-cyclic horizon is exhausted
        the remaining intervals are +Inf (no further arrival).
        """
        t_prev = self._t_last
        ep = self.sample_arrival_times(n, rng)
        with np.errstate(invalid='ignore'):
            gaps = np.diff(np.concatenate([[t_prev], ep]))
        gaps[np.isinf(ep)] = np.inf   # Inf - Inf would give NaN
        return gaps


def _schedule_support(M: np.ndarray, ignore_diagonal: bool) -> np.ndarray:
    """Boolean support pattern of M, optionally excluding the diagonal."""
    pattern = M != 0.0
    if ignore_diagonal:
        pattern = pattern.copy()
        np.fill_diagonal(pattern, False)
    return pattern


def _check_common_support(mats: List[np.ndarray], ignore_diagonal: bool,
                          cls: str, label: str) -> None:
    """Reject a schedule whose matrices do not share one sparsity pattern.

    The fluid solver expresses a time-varying process as a per-entry multiplier
    on a nominal (time-averaged) matrix, and that multiplier is undefined where
    the nominal entry is zero. Requiring one support pattern across segments is
    what makes the nominal nonzero wherever any segment is. A process whose
    phase-transition topology changes in time is therefore refused outright
    rather than silently losing the transitions absent from the nominal.
    """
    ref = _schedule_support(mats[0], ignore_diagonal)
    for k in range(1, len(mats)):
        if not np.array_equal(_schedule_support(mats[k], ignore_diagonal), ref):
            raise ValueError(
                "%s: the %s sparsity pattern must be identical across segments; "
                "segment %d differs from segment 1. A schedule that switches a "
                "transition on or off cannot be expressed as a per-entry "
                "multiplier on the time-averaged process. Keep the entry present "
                "with a small positive rate instead." % (cls, label, k + 1))


class MAPt(ContinuousDistribution):
    """
    Time-inhomogeneous Markovian arrival process (MAP_t).

    Following Ko and Pender (Oper. Res. Lett. 45, 2017), a MAP_t is an ordinary
    MAP whose two matrices are functions of the wall clock, D0(t) and D1(t),
    required only to be locally integrable. This class realises that definition
    with a piecewise-constant schedule, which is dense in L1_loc and is the form
    that serialises: segment k covers [breakpoints[k], breakpoints[k+1]) and
    carries the pair (D0[k], D1[k]), so breakpoints has one more entry than the
    matrix lists. D0 holds transition rates without an arrival, D1 the rates
    that generate one, and D0+D1 is a generator in every segment.

    Two horizon conventions, as for NHPP:
      cyclic     : the schedule repeats with period
                   T = breakpoints[-1] - breakpoints[0].
      non-cyclic : outside [breakpoints[0], breakpoints[-1]) the process is
                   frozen in its last phase and emits nothing, so a non-cyclic
                   MAP_t is a transient construct.

    Setting h = 1 with D0 = [[-lambda_k]], D1 = [[lambda_k]] recovers exactly
    the NHPP with the same breakpoints and rates.

    This is neither a renewal process nor a time-homogeneous one, so the scalar
    summaries that presuppose an i.i.d. interval distribution -- getSCV, getVar,
    getSkew, evalCDF, evalLST -- are undefined and return NaN rather than a
    representative value that would misreport the process as stationary. The
    schedule is the parameterisation: read it with getRateSchedule.

    The class deliberately does NOT extend Markovian. Code gated on
    isMarkovian() reads getProcess() as a single stationary (D0, D1) pair and
    would silently drop the schedule; NHPP avoids the base class for the same
    reason.

    Nominal process. getTimeAverageProcess returns the width-weighted average
    pair (D0bar, D1bar), which is what the fluid solver substitutes as the
    stationary carrier of the phase structure and what sn.rates summarises via
    its MAP arrival rate. For h = 1 that rate coincides with the NHPP
    time-average rate.

    Args:
        breakpoints: strictly increasing segment boundaries, length n+1.
        D0: list of n square matrices of no-arrival transition rates.
        D1: list of n square matrices of arrival-generating rates.
        cyclic: whether the schedule repeats with the horizon as period.
    """

    def __init__(self, breakpoints, D0, D1, cyclic: bool = True):
        super().__init__()
        self._name = 'MAPt'
        breakpoints = np.asarray(breakpoints, dtype=float).ravel()
        if isinstance(D0, np.ndarray) and D0.ndim == 2:
            D0 = [D0]
        if isinstance(D1, np.ndarray) and D1.ndim == 2:
            D1 = [D1]
        D0 = [np.atleast_2d(np.asarray(M, dtype=float)) for M in D0]
        D1 = [np.atleast_2d(np.asarray(M, dtype=float)) for M in D1]
        n = len(D0)
        if n == 0 or len(D1) != n:
            raise ValueError("MAPt: D0 and D1 must be non-empty lists of equal length")
        if breakpoints.size != n + 1:
            raise ValueError(
                "MAPt: breakpoints must have one more entry than the number of segments")
        if np.any(np.diff(breakpoints) <= 0):
            raise ValueError("MAPt: breakpoints must be strictly increasing")
        h = D0[0].shape[0]
        for k in range(n):
            if D0[k].shape != (h, h) or D1[k].shape != (h, h):
                raise ValueError(
                    "MAPt: every D0 and D1 must be square of the same order; "
                    "segment %d has shapes %s and %s against order %d"
                    % (k + 1, D0[k].shape, D1[k].shape, h))
            if np.any(D1[k] < 0.0):
                raise ValueError("MAPt: D1 must be non-negative in segment %d" % (k + 1))
            off = D0[k] - np.diag(np.diag(D0[k]))
            if np.any(off < 0.0):
                raise ValueError(
                    "MAPt: off-diagonal D0 entries must be non-negative in segment %d"
                    % (k + 1))
            if not np.allclose((D0[k] + D1[k]).sum(axis=1), 0.0, atol=1e-10):
                raise ValueError(
                    "MAPt: D0+D1 must have zero row sums (generator) in segment %d"
                    % (k + 1))
        _check_common_support(D0, True, 'MAPt', 'off-diagonal D0')
        _check_common_support(D1, False, 'MAPt', 'D1')
        if all(float(np.sum(D1[k])) <= 0.0 for k in range(n)):
            raise ValueError(
                "MAPt: every segment has zero arrival intensity, so no event can ever occur")
        self._breakpoints = breakpoints
        self._D0 = D0
        self._D1 = D1
        self._cyclic = bool(cyclic)
        # Wall-clock position and phase of the next sample; see sample().
        self._sample_clock = float(breakpoints[0])
        self._sample_phase = 0

    @property
    def breakpoints(self) -> np.ndarray:
        """Segment boundaries, length n+1."""
        return self._breakpoints

    @property
    def D0(self) -> List[np.ndarray]:
        """Per-segment no-arrival rate matrices."""
        return [M.copy() for M in self._D0]

    @property
    def D1(self) -> List[np.ndarray]:
        """Per-segment arrival-generating rate matrices."""
        return [M.copy() for M in self._D1]

    @property
    def cyclic(self) -> bool:
        """Whether the schedule repeats."""
        return self._cyclic

    def getBreakpoints(self) -> np.ndarray:
        """Segment boundaries, length n+1 (MATLAB/JAR accessor name)."""
        return self._breakpoints

    def getD0Segments(self) -> List[np.ndarray]:
        """Per-segment D0 matrices (MATLAB/JAR accessor name)."""
        return [M.copy() for M in self._D0]

    def getD1Segments(self) -> List[np.ndarray]:
        """Per-segment D1 matrices (MATLAB/JAR accessor name)."""
        return [M.copy() for M in self._D1]

    def isCyclic(self) -> bool:
        """Whether the schedule repeats (MATLAB/JAR accessor name)."""
        return self._cyclic

    def getNumSegments(self) -> int:
        return len(self._D0)

    def getNumberOfPhases(self) -> int:
        return int(self._D0[0].shape[0])

    def getPeriod(self) -> float:
        """Horizon length, which is the period when cyclic."""
        return float(self._breakpoints[-1] - self._breakpoints[0])

    def getSegmentIndexAt(self, t: float) -> int:
        """Index of the segment in force at t, or -1 past a non-cyclic horizon."""
        period = self.getPeriod()
        offset = float(t) - self._breakpoints[0]
        if self._cyclic:
            offset = offset % period
        elif offset < 0.0 or offset >= period:
            return -1
        pos = self._breakpoints[0] + offset
        idx = int(np.searchsorted(self._breakpoints[1:], pos, side='right'))
        return min(idx, len(self._D0) - 1)

    def getD0At(self, t: float) -> np.ndarray:
        """D0 in force at t; the zero matrix past a non-cyclic horizon."""
        idx = self.getSegmentIndexAt(t)
        if idx < 0:
            return np.zeros_like(self._D0[0])
        return self._D0[idx].copy()

    def getD1At(self, t: float) -> np.ndarray:
        """D1 in force at t; the zero matrix past a non-cyclic horizon."""
        idx = self.getSegmentIndexAt(t)
        if idx < 0:
            return np.zeros_like(self._D1[0])
        return self._D1[idx].copy()

    def getTimeAverageProcess(self) -> Tuple[np.ndarray, np.ndarray]:
        """Width-weighted average (D0bar, D1bar) over the horizon.

        This is the nominal stationary MAP that carries the phase structure
        where a solver needs a time-homogeneous carrier. It is a valid MAP: a
        convex combination of generators is a generator, and non-negativity is
        preserved entrywise.
        """
        widths = np.diff(self._breakpoints)
        total = float(np.sum(widths))
        D0bar = sum(w * M for w, M in zip(widths, self._D0)) / total
        D1bar = sum(w * M for w, M in zip(widths, self._D1)) / total
        return D0bar, D1bar

    def getTimeAverageRate(self) -> float:
        """Arrival rate of the time-averaged MAP, i.e. pi*D1bar*e.

        For h = 1 this is exactly the NHPP width-weighted average intensity.
        """
        from ..api.mam import map_lambda
        D0bar, D1bar = self.getTimeAverageProcess()
        return float(map_lambda(D0bar, D1bar))

    def getRateAt(self, t: float) -> float:
        """Arrival rate of the MAP in force at t; zero past a non-cyclic horizon.

        This is the stationary rate of that segment's MAP, not the instantaneous
        conditional intensity, which depends on the current phase.
        """
        from ..api.mam import map_lambda
        idx = self.getSegmentIndexAt(t)
        if idx < 0:
            return 0.0
        return float(map_lambda(self._D0[idx], self._D1[idx]))

    def getRateSchedule(self) -> dict:
        """The parameterisation of the process; the scalar summaries are not.

        Model compilation recognises a schedule-bearing process by this method
        rather than by class name.
        """
        return {'breakpoints': self._breakpoints,
                'D0': [M.copy() for M in self._D0],
                'D1': [M.copy() for M in self._D1],
                'cyclic': self._cyclic}

    def getMean(self) -> float:
        """Arrival-stationary (Palm) mean interval of the time-averaged MAP."""
        return 1.0 / self.getTimeAverageRate()

    def getRate(self) -> float:
        return self.getTimeAverageRate()

    def getVar(self) -> float:
        """NaN; see getSCV."""
        return float('nan')

    def getSCV(self) -> float:
        """NaN: a MAP_t is neither renewal nor time-homogeneous, so there is no
        i.i.d. interval distribution for an SCV to summarise. Returning the SCV
        of the time-averaged MAP would report a time-varying process as a
        stationary one to every consumer of sn.scv."""
        return float('nan')

    def getSkew(self) -> float:
        """NaN; see getSCV."""
        return float('nan')

    def getSkewness(self) -> float:
        """NaN; see getSCV (MATLAB/JAR accessor name)."""
        return float('nan')

    def evalCDF(self, x: float) -> float:
        """NaN; see getSCV."""
        return float('nan')

    def evalLST(self, s: float) -> float:
        """NaN: no i.i.d. interval distribution, so no Laplace-Stieltjes
        transform. Overrides the base numerical quadrature, which would
        integrate against an undefined CDF."""
        return float('nan')

    def __repr__(self) -> str:
        return "line_solver.MAPt(%d segments, %d phases, %s, avgRate=%f)" % (
            self.getNumSegments(), self.getNumberOfPhases(),
            "cyclic" if self._cyclic else "non-cyclic",
            self.getTimeAverageRate())

    def getProcess(self):
        return [self._breakpoints, [M.copy() for M in self._D0],
                [M.copy() for M in self._D1], self._cyclic]

    def resetSampleClock(self) -> None:
        """Restart the sample path at the schedule start, in phase 1."""
        self._sample_clock = float(self._breakpoints[0])
        self._sample_phase = 0

    def sample(self, n: int = 1, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        """Draw n successive interarrival times along ONE sample path.

        Both the intensity and the phase depend on absolute time, so this
        advances an internal clock and phase across calls: consecutive samples
        form a realisation of the process starting at breakpoints[0] in phase 1,
        not independent draws from a marginal. Use resetSampleClock() to
        restart. A non-cyclic schedule that runs out returns 0 for every
        remaining sample.
        """
        if rng is None:
            rng = np.random.default_rng()
        out = np.zeros(n, dtype=float)
        for i in range(n):
            interval, phase = self.nextArrival(self._sample_clock, self._sample_phase, rng)
            out[i] = interval
            if interval <= 0.0:
                break  # horizon exhausted: no further event can occur
            self._sample_clock += interval
            self._sample_phase = phase
        return out

    def nextArrival(self, frm: float, phase: int,
                    rng: Optional[np.random.Generator] = None) -> Tuple[float, int]:
        """Time to the next arrival from wall clock frm in the given phase.

        Returns (interval, phase after the arrival). Exact: within a segment the
        phase process is a homogeneous CTMC, and by the memoryless property the
        residual holding time may be redrawn at a breakpoint without biasing the
        path, so the boundary is crossed by advancing the clock and resampling
        under the new matrices. Returns (0, phase) when a non-cyclic horizon is
        exhausted, which callers read as "no further arrival".
        """
        if rng is None:
            rng = np.random.default_rng()
        elapsed = 0.0
        pos = float(frm)
        while True:
            idx = self.getSegmentIndexAt(pos)
            if idx < 0:
                return 0.0, phase
            # Time left in the active segment, unrolling a cyclic schedule.
            period = self.getPeriod()
            offset = pos - self._breakpoints[0]
            if self._cyclic:
                offset = offset % period
            seg_end_offset = self._breakpoints[idx + 1] - self._breakpoints[0]
            to_boundary = seg_end_offset - offset
            D0 = self._D0[idx]
            D1 = self._D1[idx]
            total = -float(D0[phase, phase])
            if total <= 0.0:
                # Absorbing phase in this segment: only a boundary can free it.
                if not self._cyclic and idx == len(self._D0) - 1:
                    return 0.0, phase
                elapsed += to_boundary
                pos += to_boundary
                continue
            holding = float(rng.exponential(1.0 / total))
            if holding >= to_boundary:
                if not self._cyclic and idx == len(self._D0) - 1:
                    return 0.0, phase
                elapsed += to_boundary
                pos += to_boundary
                continue
            elapsed += holding
            pos += holding
            # Competing transitions out of the current phase, arrivals first.
            h = D0.shape[0]
            weights = np.concatenate([D1[phase, :], D0[phase, :].copy()])
            weights[h + phase] = 0.0
            u = float(rng.random()) * total
            cum = 0.0
            for j, wgt in enumerate(weights):
                cum += wgt
                if u < cum:
                    if j < h:
                        return elapsed, j
                    phase = j - h
                    break
            else:
                # Rounding shortfall: attribute the draw to the last positive entry.
                j = int(np.max(np.nonzero(weights)[0]))
                if j < h:
                    return elapsed, j
                phase = j - h


class PHt(ContinuousDistribution):
    """
    Time-inhomogeneous phase-type distribution (Ph_t).

    Following Ko and Pender (Oper. Res. Lett. 45, 2017), a Ph_t is an ordinary
    phase-type distribution whose initial vector and sub-generator are functions
    of the wall clock, alpha(t) and S(t), required only to be locally
    integrable. This class realises that definition with a piecewise-constant
    schedule: segment k covers [breakpoints[k], breakpoints[k+1]) and carries
    the pair (alpha[k], S[k]), so breakpoints has one more entry than the lists.
    The exit vector is s(t) = -S(t)e.

    Because both the phase and the elapsed service depend on absolute time, a
    Ph_t service time is a function of the epoch at which service starts:
    sampleFrom(t0) is the operative sampler, and sample() walks one path.

    Setting h = 1 with S = [[-mu_k]] recovers a time-varying exponential, whose
    completion stream at a saturated server is the NHPP with rates mu_k.

    Like MAPt this does NOT extend Markovian, so that isMarkovian()-gated code
    cannot read it as a single stationary (alpha, S) pair; and the scalar
    summaries getSCV, getVar, getSkew, evalCDF, evalLST return NaN, the
    distribution of a service time being different at every start epoch.

    Args:
        breakpoints: strictly increasing segment boundaries, length n+1.
        alpha: list of n initial probability row vectors, each summing to 1.
        S: list of n sub-generator matrices with non-positive row sums.
        cyclic: whether the schedule repeats with the horizon as period.
    """

    def __init__(self, breakpoints, alpha, S, cyclic: bool = True):
        super().__init__()
        self._name = 'PHt'
        breakpoints = np.asarray(breakpoints, dtype=float).ravel()
        if isinstance(S, np.ndarray) and S.ndim == 2:
            S = [S]
        if isinstance(alpha, np.ndarray) and alpha.ndim == 1:
            alpha = [alpha]
        alpha = [np.asarray(a, dtype=float).ravel() for a in alpha]
        S = [np.atleast_2d(np.asarray(M, dtype=float)) for M in S]
        n = len(S)
        if n == 0 or len(alpha) != n:
            raise ValueError("PHt: alpha and S must be non-empty lists of equal length")
        if breakpoints.size != n + 1:
            raise ValueError(
                "PHt: breakpoints must have one more entry than the number of segments")
        if np.any(np.diff(breakpoints) <= 0):
            raise ValueError("PHt: breakpoints must be strictly increasing")
        h = S[0].shape[0]
        for k in range(n):
            if S[k].shape != (h, h) or alpha[k].size != h:
                raise ValueError(
                    "PHt: every S must be square of order %d with a matching alpha; "
                    "segment %d has shapes %s and %s" % (h, k + 1, S[k].shape, alpha[k].shape))
            if np.any(alpha[k] < 0.0) or not np.isclose(float(np.sum(alpha[k])), 1.0, atol=1e-10):
                raise ValueError(
                    "PHt: alpha must be a probability vector in segment %d" % (k + 1))
            off = S[k] - np.diag(np.diag(S[k]))
            if np.any(off < 0.0):
                raise ValueError(
                    "PHt: off-diagonal S entries must be non-negative in segment %d" % (k + 1))
            exit_rates = -S[k].sum(axis=1)
            if np.any(exit_rates < -1e-10):
                raise ValueError(
                    "PHt: S must have non-positive row sums in segment %d" % (k + 1))
        _check_common_support(S, True, 'PHt', 'off-diagonal S')
        _check_common_support([(-M.sum(axis=1)).reshape(-1, 1) for M in S], False,
                              'PHt', 'exit vector')
        _check_common_support([a.reshape(1, -1) for a in alpha], False, 'PHt', 'alpha')
        if all(float(np.sum(-S[k].sum(axis=1))) <= 0.0 for k in range(n)):
            raise ValueError(
                "PHt: every segment has zero exit rate, so service can never complete")
        self._breakpoints = breakpoints
        self._alpha = alpha
        self._S = S
        self._cyclic = bool(cyclic)
        self._sample_clock = float(breakpoints[0])

    @property
    def breakpoints(self) -> np.ndarray:
        """Segment boundaries, length n+1."""
        return self._breakpoints

    @property
    def alpha(self) -> List[np.ndarray]:
        """Per-segment initial probability vectors."""
        return [a.copy() for a in self._alpha]

    @property
    def S(self) -> List[np.ndarray]:
        """Per-segment sub-generators."""
        return [M.copy() for M in self._S]

    @property
    def cyclic(self) -> bool:
        """Whether the schedule repeats."""
        return self._cyclic

    def getBreakpoints(self) -> np.ndarray:
        """Segment boundaries, length n+1 (MATLAB/JAR accessor name)."""
        return self._breakpoints

    def getAlphaSegments(self) -> List[np.ndarray]:
        """Per-segment initial vectors (MATLAB/JAR accessor name)."""
        return [a.copy() for a in self._alpha]

    def getSSegments(self) -> List[np.ndarray]:
        """Per-segment sub-generators (MATLAB/JAR accessor name)."""
        return [M.copy() for M in self._S]

    def isCyclic(self) -> bool:
        """Whether the schedule repeats (MATLAB/JAR accessor name)."""
        return self._cyclic

    def getNumSegments(self) -> int:
        return len(self._S)

    def getNumberOfPhases(self) -> int:
        return int(self._S[0].shape[0])

    def getPeriod(self) -> float:
        """Horizon length, which is the period when cyclic."""
        return float(self._breakpoints[-1] - self._breakpoints[0])

    def getSegmentIndexAt(self, t: float) -> int:
        """Index of the segment in force at t, or -1 past a non-cyclic horizon."""
        period = self.getPeriod()
        offset = float(t) - self._breakpoints[0]
        if self._cyclic:
            offset = offset % period
        elif offset < 0.0 or offset >= period:
            return -1
        pos = self._breakpoints[0] + offset
        idx = int(np.searchsorted(self._breakpoints[1:], pos, side='right'))
        return min(idx, len(self._S) - 1)

    def getAlphaAt(self, t: float) -> np.ndarray:
        """alpha in force at t; the last segment's vector past a non-cyclic
        horizon, where getSAt is zero so no service can complete anyway."""
        idx = self.getSegmentIndexAt(t)
        if idx < 0:
            return self._alpha[-1].copy()
        return self._alpha[idx].copy()

    def getSAt(self, t: float) -> np.ndarray:
        """S in force at t; the zero matrix past a non-cyclic horizon."""
        idx = self.getSegmentIndexAt(t)
        if idx < 0:
            return np.zeros_like(self._S[0])
        return self._S[idx].copy()

    def getTimeAverageProcess(self) -> Tuple[np.ndarray, np.ndarray]:
        """Width-weighted average (alphabar, Sbar) over the horizon.

        A convex combination of sub-generators is a sub-generator and of
        probability vectors a probability vector, so the nominal is a valid
        phase-type representation.
        """
        widths = np.diff(self._breakpoints)
        total = float(np.sum(widths))
        abar = sum(w * a for w, a in zip(widths, self._alpha)) / total
        Sbar = sum(w * M for w, M in zip(widths, self._S)) / total
        return abar, Sbar

    def getTimeAverageProcessMAP(self) -> Tuple[np.ndarray, np.ndarray]:
        """The nominal as a (D0, D1) pair, D1 = s*alpha, for the fluid carrier."""
        abar, Sbar = self.getTimeAverageProcess()
        sbar = -Sbar.sum(axis=1).reshape(-1, 1)
        return Sbar, sbar @ abar.reshape(1, -1)

    def getTimeAverageRate(self) -> float:
        """Completion rate of the time-averaged phase-type, 1/(-alphabar*Sbar^-1*e)."""
        abar, Sbar = self.getTimeAverageProcess()
        return 1.0 / float(-abar @ np.linalg.solve(Sbar, np.ones(Sbar.shape[0])))

    def getRateAt(self, t: float) -> float:
        """Completion rate of the phase-type in force at t; zero past a
        non-cyclic horizon."""
        idx = self.getSegmentIndexAt(t)
        if idx < 0:
            return 0.0
        S = self._S[idx]
        return 1.0 / float(-self._alpha[idx] @ np.linalg.solve(S, np.ones(S.shape[0])))

    def getRateSchedule(self) -> dict:
        """The parameterisation of the process; the scalar summaries are not.

        Model compilation recognises a schedule-bearing process by this method
        rather than by class name.
        """
        return {'breakpoints': self._breakpoints,
                'alpha': [a.copy() for a in self._alpha],
                'S': [M.copy() for M in self._S],
                'cyclic': self._cyclic}

    def getMean(self) -> float:
        """Mean of the time-averaged phase-type."""
        return 1.0 / self.getTimeAverageRate()

    def getRate(self) -> float:
        return self.getTimeAverageRate()

    def getVar(self) -> float:
        """NaN; see getSCV."""
        return float('nan')

    def getSCV(self) -> float:
        """NaN: the service-time distribution differs at every start epoch, so
        there is no single i.i.d. law for an SCV to summarise. Returning the SCV
        of the time-averaged representation would report a time-varying process
        as a stationary one to every consumer of sn.scv."""
        return float('nan')

    def getSkew(self) -> float:
        """NaN; see getSCV."""
        return float('nan')

    def getSkewness(self) -> float:
        """NaN; see getSCV (MATLAB/JAR accessor name)."""
        return float('nan')

    def evalCDF(self, x: float) -> float:
        """NaN; see getSCV."""
        return float('nan')

    def evalLST(self, s: float) -> float:
        """NaN: no single interval distribution, so no Laplace-Stieltjes
        transform. Overrides the base numerical quadrature, which would
        integrate against an undefined CDF."""
        return float('nan')

    def __repr__(self) -> str:
        return "line_solver.PHt(%d segments, %d phases, %s, avgRate=%f)" % (
            self.getNumSegments(), self.getNumberOfPhases(),
            "cyclic" if self._cyclic else "non-cyclic",
            self.getTimeAverageRate())

    def getProcess(self):
        return [self._breakpoints, [a.copy() for a in self._alpha],
                [M.copy() for M in self._S], self._cyclic]

    def resetSampleClock(self) -> None:
        """Restart the sample path at the schedule start."""
        self._sample_clock = float(self._breakpoints[0])

    def sample(self, n: int = 1, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        """Draw n successive service times along ONE sample path.

        The law depends on absolute time, so this advances an internal clock
        across calls: sample i starts where sample i-1 completed, not at a fixed
        epoch. Use resetSampleClock() to restart, or sampleFrom() to draw a
        service time starting at a chosen epoch. A non-cyclic schedule that runs
        out returns 0 for every remaining sample.
        """
        if rng is None:
            rng = np.random.default_rng()
        out = np.zeros(n, dtype=float)
        for i in range(n):
            interval = self.sampleFrom(self._sample_clock, rng)
            out[i] = interval
            if interval <= 0.0:
                break  # horizon exhausted: service can never complete
            self._sample_clock += interval
        return out

    def sampleFrom(self, t0: float, rng: Optional[np.random.Generator] = None) -> float:
        """Service time for a job whose service starts at wall clock t0.

        Exact: within a segment the phase process is a homogeneous absorbing
        CTMC, and by the memoryless property the residual holding time may be
        redrawn at a breakpoint, so the boundary is crossed by advancing the
        clock and resampling under the new sub-generator. The initial phase is
        drawn from alpha in force at t0. Returns 0 when a non-cyclic horizon is
        exhausted before absorption.
        """
        if rng is None:
            rng = np.random.default_rng()
        idx = self.getSegmentIndexAt(t0)
        if idx < 0:
            return 0.0
        alpha = self._alpha[idx]
        phase = int(np.searchsorted(np.cumsum(alpha), float(rng.random()) * float(np.sum(alpha))))
        phase = min(phase, alpha.size - 1)
        elapsed = 0.0
        pos = float(t0)
        while True:
            idx = self.getSegmentIndexAt(pos)
            if idx < 0:
                return 0.0
            period = self.getPeriod()
            offset = pos - self._breakpoints[0]
            if self._cyclic:
                offset = offset % period
            to_boundary = (self._breakpoints[idx + 1] - self._breakpoints[0]) - offset
            S = self._S[idx]
            total = -float(S[phase, phase])
            if total <= 0.0:
                if not self._cyclic and idx == len(self._S) - 1:
                    return 0.0
                elapsed += to_boundary
                pos += to_boundary
                continue
            holding = float(rng.exponential(1.0 / total))
            if holding >= to_boundary:
                if not self._cyclic and idx == len(self._S) - 1:
                    return 0.0
                elapsed += to_boundary
                pos += to_boundary
                continue
            elapsed += holding
            pos += holding
            # Competing transitions: absorption first, then phase changes.
            exit_rate = float(-S[phase, :].sum())
            weights = np.concatenate([[exit_rate], S[phase, :].copy()])
            weights[1 + phase] = 0.0
            u = float(rng.random()) * total
            cum = 0.0
            for j, wgt in enumerate(weights):
                cum += wgt
                if u < cum:
                    if j == 0:
                        return elapsed
                    phase = j - 1
                    break
            else:
                j = int(np.max(np.nonzero(weights)[0]))
                if j == 0:
                    return elapsed
                phase = j - 1


class MMAPt(ContinuousDistribution):
    """
    Time-inhomogeneous MARKED Markovian arrival process (MMAP_t).

    The two axes of :class:`MAPt` and ``MarkedMAP`` crossed: arrivals are
    labelled with one of K marks, AND the matrices that generate them are
    functions of the wall clock. Segment j covers
    ``[breakpoints[j], breakpoints[j+1])`` and carries ``D0[j]`` together with
    the K blocks ``D1k[0][j], ..., D1k[K-1][j]``; D0 holds transition rates
    without an arrival, ``D1k[c]`` the rates that generate an arrival of mark
    c+1, and

        D0[j] + sum_c D1k[c][j]

    is a generator in every segment. The aggregate ``sum_c D1k[c][j]`` is the D1
    of the underlying MAPt, so hiding the marks recovers exactly that process.

    REDUCTIONS. With K = 1 this is exactly the MAPt with the same matrices, and
    it is held to the same constructor rules so the reduction is exact rather
    than merely close. With one segment, or with every segment identical, it is
    exactly the stationary MMAP.

    Like MAPt this is neither renewal nor time-homogeneous, so ``getSCV``,
    ``getVar``, ``getSkew``, ``evalCDF`` and ``evalLST`` return NaN rather than
    a value that would misreport the process as stationary. It deliberately does
    NOT extend Markovian: code gated on ``isMarkovian()`` reads ``getProcess()``
    as a single stationary pair and would silently drop the schedule.

    CONSTANT SUPPORT. The constructor requires one sparsity pattern across
    segments, per mark block and for the off-diagonal of D0, reusing the same
    check MAPt applies. The rule keeps the K = 1 reduction to MAPt exact and
    leaves the fluid path open.

    At a Source the mark selects the class of the arriving job
    (``Source.set_marked_arrival``, ``sn.markidx``). As a SERVICE process it is
    sampled for its duration and the mark is discarded, exactly as an MMAP is.

    ``getProcess`` returns ``[breakpoints, D0, D1_aggregate, cyclic, D1k]``. The
    first four entries are exactly a MAPt slot, so every time-blind consumer
    reads the aggregate schedule unchanged; the marks are an APPENDED fifth
    entry rather than a different shape.

    References: Q.-M. He, "The versatility of MMAP[K] and the MMAP[K]/G[K]/1
    queue", Queueing Systems 38(4), 2001, for the marked structure;
    Y. M. Ko and J. Pender, "Diffusion limits for the (MAP_t/Ph_t/inf)^N
    queueing network", Oper. Res. Lett. 45(3), 2017, for the time-inhomogeneous
    one.

    Args:
        breakpoints: strictly increasing segment boundaries, length n+1.
        D0: list of n square matrices of no-arrival transition rates.
        D1k: MARK-MAJOR list of K lists of n square matrices.
        cyclic: whether the schedule repeats with the horizon as period.
    """

    def __init__(self, breakpoints, D0, D1k, cyclic: bool = True):
        super().__init__()
        self._name = 'MMAPt'
        breakpoints = np.asarray(breakpoints, dtype=float).ravel()
        if isinstance(D0, np.ndarray) and D0.ndim == 2:
            D0 = [D0]
        D0 = [np.atleast_2d(np.asarray(M, dtype=float)) for M in D0]
        if D1k is None or len(D1k) == 0:
            raise ValueError("MMAPt: D1k must be a non-empty list of per-mark segment lists")
        # A single mark may be handed in unwrapped, as one list of segments.
        if isinstance(D1k[0], np.ndarray) and np.asarray(D1k[0]).ndim == 2:
            D1k = [D1k]
        D1k = [[np.atleast_2d(np.asarray(M, dtype=float)) for M in blk] for blk in D1k]
        n = len(D0)
        K = len(D1k)
        if n == 0:
            raise ValueError("MMAPt: D0 must be a non-empty list of segment matrices")
        for c, blk in enumerate(D1k):
            if len(blk) != n:
                raise ValueError(
                    "MMAPt: mark block %d has %d segments against %d in D0; every mark must "
                    "be defined on the whole schedule" % (c + 1, len(blk), n))
        if breakpoints.size != n + 1:
            raise ValueError(
                "MMAPt: breakpoints must have one more entry than the number of segments")
        if np.any(np.diff(breakpoints) <= 0):
            raise ValueError("MMAPt: breakpoints must be strictly increasing")
        h = D0[0].shape[0]
        D1 = []
        for j in range(n):
            if D0[j].shape != (h, h):
                raise ValueError(
                    "MMAPt: every D0 must be square of order %d; segment %d differs" % (h, j + 1))
            agg = np.zeros((h, h))
            for c in range(K):
                B = D1k[c][j]
                if B.shape != (h, h):
                    raise ValueError(
                        "MMAPt: every mark block must be square of order %d; mark %d of "
                        "segment %d differs" % (h, c + 1, j + 1))
                if np.any(B < 0):
                    raise ValueError(
                        "MMAPt: mark block %d must be non-negative in segment %d" % (c + 1, j + 1))
                agg = agg + B
            off = D0[j] - np.diag(np.diag(D0[j]))
            if np.any(off < 0):
                raise ValueError(
                    "MMAPt: off-diagonal D0 entries must be non-negative in segment %d" % (j + 1))
            if np.any(np.abs(np.sum(D0[j] + agg, axis=1)) > 1e-10):
                raise ValueError(
                    "MMAPt: D0 plus the mark blocks must have zero row sums (generator) in "
                    "segment %d" % (j + 1))
            D1.append(agg)
        _check_common_support(D0, True, 'MMAPt', 'off-diagonal D0')
        for c in range(K):
            _check_common_support(D1k[c], False, 'MMAPt', 'D1 of mark %d' % (c + 1))
        if all(float(np.sum(M)) <= 0.0 for M in D1):
            raise ValueError(
                "MMAPt: every segment has zero arrival intensity, so no event can ever occur")

        self._breakpoints = breakpoints
        self._D0 = D0
        self._D1 = D1
        self._D1k = D1k
        self._cyclic = bool(cyclic)
        self._sample_clock = float(breakpoints[0])
        self._sample_phase = 0
        self._last_mark = 0

    @property
    def breakpoints(self) -> np.ndarray:
        return self._breakpoints

    @property
    def D0(self) -> List[np.ndarray]:
        return self._D0

    @property
    def D1(self) -> List[np.ndarray]:
        """Per-segment aggregate sum_c D1k[c]."""
        return self._D1

    @property
    def D1k(self) -> List[List[np.ndarray]]:
        return self._D1k

    @property
    def cyclic(self) -> bool:
        return self._cyclic

    def getBreakpoints(self) -> np.ndarray:
        return self._breakpoints

    def getD0Segments(self) -> List[np.ndarray]:
        return self._D0

    def getD1Segments(self, k: Optional[int] = None) -> List[np.ndarray]:
        """Aggregate per-segment D1, or the blocks of 1-based mark k."""
        if k is None:
            return self._D1
        if k < 1 or k > len(self._D1k):
            raise ValueError("MMAPt: mark index out of range: %d" % k)
        return self._D1k[k - 1]

    def getMarkSegments(self) -> List[List[np.ndarray]]:
        """All mark blocks, mark-major."""
        return self._D1k

    def getNumberOfTypes(self) -> int:
        return len(self._D1k)

    def isCyclic(self) -> bool:
        return self._cyclic

    def getNumSegments(self) -> int:
        return len(self._D0)

    def getNumberOfPhases(self) -> int:
        return int(self._D0[0].shape[0])

    def getPeriod(self) -> float:
        """Horizon length, which is the period when cyclic."""
        return float(self._breakpoints[-1] - self._breakpoints[0])

    def getSegmentIndexAt(self, t: float) -> int:
        """Index of the segment in force at t, or -1 past a non-cyclic horizon."""
        period = self.getPeriod()
        offset = float(t) - self._breakpoints[0]
        if self._cyclic:
            offset = offset % period
        elif offset < 0.0 or offset >= period:
            return -1
        pos = self._breakpoints[0] + offset
        for k in range(len(self._D0)):
            if pos < self._breakpoints[k + 1]:
                return k
        return len(self._D0) - 1

    def toMAPt(self) -> 'MAPt':
        """The UNMARKED schedule, i.e. the MAPt whose D1 is the per-segment aggregate.

        Hiding the marks is exact: an arrival of the MMAPt is an arrival of this
        process regardless of its label.
        """
        return MAPt(self._breakpoints, self._D0, self._D1, self._cyclic)

    def toMAPts(self, k: int) -> 'MAPt':
        """The MARGINAL schedule of 1-based mark k.

        Arrivals fire only on that mark's blocks, while the other marks'
        transitions become hidden phase changes. Segment by segment this is
        ``MAPt(D0 + D1 - D1k, D1k)``, the time-varying analogue of
        ``MarkedMAP.toMAPs``.
        """
        if k < 1 or k > len(self._D1k):
            raise ValueError("MMAPt: mark index out of range: %d" % k)
        hidden = [self._D0[j] + self._D1[j] - self._D1k[k - 1][j]
                  for j in range(len(self._D0))]
        return MAPt(self._breakpoints, hidden, self._D1k[k - 1], self._cyclic)

    def getTimeAverageProcess(self) -> Tuple[np.ndarray, np.ndarray]:
        """Width-weighted average (D0bar, D1bar) over the horizon."""
        widths = np.diff(self._breakpoints)
        total = float(np.sum(widths))
        D0bar = sum(w * M for w, M in zip(widths, self._D0)) / total
        D1bar = sum(w * M for w, M in zip(widths, self._D1)) / total
        return D0bar, D1bar

    def getTimeAverageMark(self, k: int) -> np.ndarray:
        """Width-weighted average of 1-based mark k's blocks."""
        if k < 1 or k > len(self._D1k):
            raise ValueError("MMAPt: mark index out of range: %d" % k)
        widths = np.diff(self._breakpoints)
        total = float(np.sum(widths))
        return sum(w * M for w, M in zip(widths, self._D1k[k - 1])) / total

    def getTimeAverageRate(self) -> float:
        """Arrival rate of the time-averaged aggregate MAP."""
        from ..api.mam import map_lambda
        D0bar, D1bar = self.getTimeAverageProcess()
        return float(map_lambda(D0bar, D1bar))

    def getTimeAverageMarkRates(self) -> np.ndarray:
        """Per-mark arrival rates of the time-averaged process.

        These sum to :meth:`getTimeAverageRate`, which is the identity a marked
        stream has to satisfy: labelling the arrivals cannot change how many
        there are. Computed through the canonical ``mmap_lambda`` rather than a
        second implementation of theta*D1k*e, because the weighting is by the
        STATIONARY phase distribution and not by the embedded departure law.
        """
        from ..api.mam import mmap_lambda
        D0bar, D1bar = self.getTimeAverageProcess()
        cell = [D0bar, D1bar] + [self.getTimeAverageMark(c + 1) for c in range(len(self._D1k))]
        return np.asarray(mmap_lambda(cell), dtype=float).ravel()

    def getMean(self) -> float:
        return 1.0 / self.getTimeAverageRate()

    def getRate(self) -> float:
        return self.getTimeAverageRate()

    def getVar(self) -> float:
        """NaN; see :meth:`getSCV`."""
        return float('nan')

    def getSCV(self) -> float:
        """NaN: an MMAP_t is neither renewal nor time-homogeneous, so there is no
        i.i.d. interval distribution for an SCV to summarise. Returning the SCV
        of the time-averaged process would report a time-varying one as
        stationary to every consumer of sn.scv.
        """
        return float('nan')

    def getSkew(self) -> float:
        """NaN; see :meth:`getSCV`."""
        return float('nan')

    def getSkewness(self) -> float:
        """NaN; see :meth:`getSCV`."""
        return float('nan')

    def evalCDF(self, x: float) -> float:
        """NaN; see :meth:`getSCV`."""
        return float('nan')

    def evalLST(self, s: float) -> float:
        """NaN; see :meth:`getSCV`."""
        return float('nan')

    def __repr__(self) -> str:
        return "line_solver.MMAPt(%d segments, %d phases, %d marks, %s, avgRate=%f)" % (
            self.getNumSegments(), self.getNumberOfPhases(), self.getNumberOfTypes(),
            "cyclic" if self._cyclic else "non-cyclic", self.getTimeAverageRate())

    def getProcess(self):
        return [self._breakpoints, [M.copy() for M in self._D0],
                [M.copy() for M in self._D1], self._cyclic,
                [[M.copy() for M in blk] for blk in self._D1k]]

    def resetSampleClock(self) -> None:
        """Restart the sample path at the schedule start, in phase 1."""
        self._sample_clock = float(self._breakpoints[0])
        self._sample_phase = 0
        self._last_mark = 0

    def getLastMark(self) -> int:
        """The 1-based mark of the interval last returned by :meth:`sample`."""
        return self._last_mark

    def sample(self, n: int = 1, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        """Draw n successive interarrival times along ONE sample path.

        Both the intensity and the phase depend on absolute time, so this
        advances an internal clock and phase across calls. Use
        :meth:`resetSampleClock` to restart. A non-cyclic schedule that runs out
        returns 0 for every remaining sample.
        """
        if rng is None:
            rng = np.random.default_rng()
        out = np.zeros(n, dtype=float)
        for i in range(n):
            interval, phase, mark = self.nextArrival(
                self._sample_clock, self._sample_phase, rng)
            out[i] = interval
            if interval <= 0.0:
                break  # horizon exhausted: no further event can occur
            self._sample_clock += interval
            self._sample_phase = phase
            self._last_mark = mark
        return out

    def nextArrival(self, frm: float, phase: int,
                    rng: Optional[np.random.Generator] = None) -> Tuple[float, int, int]:
        """Time to the next arrival, the phase after it and the mark it carries.

        Exact: within a segment the phase process is a homogeneous CTMC, and by
        the memoryless property the residual holding time may be redrawn at a
        breakpoint, so the boundary is crossed by advancing the clock and
        resampling under the new matrices.

        The mark costs NO EXTRA DRAW: the competing transitions are accumulated
        destination-major and mark-minor, so the running total after all marks of
        a destination equals the aggregate total after that destination. The
        winning destination is therefore the one the unmarked walk would choose
        for the same uniform, which is what makes a K = 1 MMAPt reproduce MAPt
        sample path for sample path.

        Returns ``(interval, phase, mark)``; the interval is 0 once a non-cyclic
        horizon is exhausted.
        """
        if rng is None:
            rng = np.random.default_rng()
        elapsed = 0.0
        pos = float(frm)
        h = self.getNumberOfPhases()
        K = len(self._D1k)
        guard = 0
        while guard < 1000000:
            guard += 1
            idx = self.getSegmentIndexAt(pos)
            if idx < 0:
                return 0.0, phase, 0
            period = self.getPeriod()
            offset = pos - self._breakpoints[0]
            if self._cyclic:
                offset = offset % period
            to_boundary = (self._breakpoints[idx + 1] - self._breakpoints[0]) - offset
            Dz = self._D0[idx]
            total = -Dz[phase, phase]
            if total <= 0.0:
                # An absorbing phase in this segment: only a boundary frees it.
                if not self._cyclic and idx == len(self._D0) - 1:
                    return 0.0, phase, 0
                elapsed += to_boundary
                pos += to_boundary
                continue
            # rng.exponential, NOT -log(1-u)/total: MAPt draws its holding time that
            # way, and the two consume the Generator differently. Matching it is what
            # makes a K = 1 MMAPt reproduce the MAPt sample path on one seed here as
            # well as in the JAR and the C++ port.
            holding = float(rng.exponential(1.0 / total))
            if holding >= to_boundary:
                if not self._cyclic and idx == len(self._D0) - 1:
                    return 0.0, phase, 0
                elapsed += to_boundary
                pos += to_boundary
                continue
            elapsed += holding
            pos += holding
            u = rng.random() * total
            cum = 0.0
            for j in range(h):
                for c in range(K):
                    cum += self._D1k[c][idx][phase, j]
                    if u < cum:
                        return elapsed, j, c + 1
            moved = False
            for j in range(h):
                if j == phase:
                    continue
                cum += Dz[phase, j]
                if u < cum:
                    phase = j
                    moved = True
                    break
            if not moved:
                # Rounding left u at or past the total: fall back to the last mark
                # with any mass out of this phase, as MAPt does.
                for j in range(h - 1, -1, -1):
                    for c in range(K - 1, -1, -1):
                        if self._D1k[c][idx][phase, j] > 0.0:
                            return elapsed, j, c + 1
        return 0.0, phase, 0


class MPHt(ContinuousDistribution):
    """
    Time-inhomogeneous MARKED phase-type distribution (MPH_t).

    An MPH whose three ingredients are functions of the wall clock: segment j
    covers ``[breakpoints[j], breakpoints[j+1])`` and carries an entry law
    ``alpha[j]``, a sub-generator ``S[j]`` and K exit vectors
    ``exits[0][j], ..., exits[K-1][j]`` satisfying the partition identity

        sum_c exits[c][j] = -S[j] e

    in every segment. This is to :class:`PHt` what MPH is to PH.

    IT IS STORED LOWERED TO MMAPt FORM, segment by segment, by

        D0[j] = S[j],   D1k[c][j] = exits[c][j] alpha[j]

    exactly as the C++ port stores a PHt as its equivalent MAPt pair. One marked
    schedule shape therefore reaches ``sn.proc`` for both families, and
    ``ProcessType.isMarkedSchedule`` covers both. The original alpha, S and exit
    vectors are kept on the object for the getters and for serialization, so a
    round trip returns an MPHt and not the MMAPt it lowers to.

    The lowering makes each segment's arrivals RENEWAL within that segment:
    ``D1k[c][j]`` factorises through ``alpha[j]``, so the phase after a
    completion does not depend on the phase before it. Across a breakpoint the
    process is still time-varying, which is what separates an MPH_t from an MPH.

    Args:
        breakpoints: strictly increasing segment boundaries, length n+1.
        alpha: list of n entry laws, each a row of length h summing to one.
        S: list of n square sub-generators of order h.
        exits: MARK-MAJOR list of K lists of n exit vectors of length h.
        cyclic: whether the schedule repeats with the horizon as period.
    """

    def __init__(self, breakpoints, alpha, S, exits, cyclic: bool = True):
        super().__init__()
        self._name = 'MPHt'
        tol = 1e-10
        breakpoints = np.asarray(breakpoints, dtype=float).ravel()
        if isinstance(S, np.ndarray) and S.ndim == 2:
            S = [S]
        alpha = [np.asarray(a, dtype=float).ravel() for a in alpha]
        S = [np.atleast_2d(np.asarray(M, dtype=float)) for M in S]
        if exits is None or len(exits) == 0:
            raise ValueError("MPHt: exits must be a non-empty list of per-mark segment lists")
        if np.asarray(exits[0]).ndim == 1:
            exits = [exits]
        exits = [[np.asarray(v, dtype=float).ravel() for v in blk] for blk in exits]
        n = len(alpha)
        K = len(exits)
        if n == 0 or len(S) != n:
            raise ValueError("MPHt: alpha and S must be non-empty lists of equal length")
        for c, blk in enumerate(exits):
            if len(blk) != n:
                raise ValueError(
                    "MPHt: mark exit %d has %d segments against %d in alpha; every mark must "
                    "be defined on the whole schedule" % (c + 1, len(blk), n))
        h = alpha[0].size
        D0 = []
        D1k = [[] for _ in range(K)]
        for j in range(n):
            a = alpha[j]
            Sm = S[j]
            if a.size != h:
                raise ValueError(
                    "MPHt: every alpha must have %d entries; segment %d differs" % (h, j + 1))
            if Sm.shape != (h, h):
                raise ValueError(
                    "MPHt: every S must be square of order %d; segment %d differs" % (h, j + 1))
            if np.any(a < 0):
                raise ValueError("MPHt: alpha must be non-negative in segment %d" % (j + 1))
            if abs(float(np.sum(a)) - 1.0) > tol:
                raise ValueError(
                    "MPHt: alpha must sum to one in every segment; segment %d sums to %g"
                    % (j + 1, float(np.sum(a))))
            if np.any(np.diag(Sm) >= 0):
                raise ValueError(
                    "MPHt: the diagonal of S must be negative in segment %d" % (j + 1))
            off = Sm - np.diag(np.diag(Sm))
            if np.any(off < 0):
                raise ValueError(
                    "MPHt: off-diagonal entries of S must be non-negative in segment %d" % (j + 1))
            marked = np.zeros(h)
            for c in range(K):
                sk = exits[c][j]
                if sk.size != h:
                    raise ValueError(
                        "MPHt: exit vector of mark %d in segment %d must have %d entries"
                        % (c + 1, j + 1, h))
                if np.any(sk < 0):
                    raise ValueError(
                        "MPHt: exit vectors must be non-negative; mark %d of segment %d is not"
                        % (c + 1, j + 1))
                marked = marked + sk
                D1k[c].append(np.outer(sk, a))
            if np.any(np.abs(marked + np.sum(Sm, axis=1)) > tol):
                raise ValueError(
                    "MPHt: the exit vectors must partition the absorption rate of S; segment "
                    "%d does not" % (j + 1))
            D0.append(Sm)

        # The lowering. Its constructor re-checks the generator property and the
        # common support, so a schedule that passes here is a valid MMAPt.
        self._lowered = MMAPt(breakpoints, D0, D1k, cyclic)
        self._breakpoints = breakpoints
        self._alpha = alpha
        self._S = S
        self._exits = exits
        self._cyclic = bool(cyclic)

    @property
    def breakpoints(self) -> np.ndarray:
        return self._breakpoints

    @property
    def cyclic(self) -> bool:
        return self._cyclic

    def getBreakpoints(self) -> np.ndarray:
        return self._breakpoints

    def getAlphaSegments(self) -> List[np.ndarray]:
        return self._alpha

    def getSSegments(self) -> List[np.ndarray]:
        return self._S

    def getExitSegments(self, k: Optional[int] = None):
        """All exit vectors mark-major, or the segments of 1-based mark k."""
        if k is None:
            return self._exits
        if k < 1 or k > len(self._exits):
            raise ValueError("MPHt: mark index out of range: %d" % k)
        return self._exits[k - 1]

    def getNumberOfTypes(self) -> int:
        return len(self._exits)

    def isCyclic(self) -> bool:
        return self._cyclic

    def getNumSegments(self) -> int:
        return len(self._alpha)

    def getNumberOfPhases(self) -> int:
        return int(self._alpha[0].size)

    def getPeriod(self) -> float:
        return float(self._breakpoints[-1] - self._breakpoints[0])

    def getSegmentIndexAt(self, t: float) -> int:
        return self._lowered.getSegmentIndexAt(t)

    def toMMAPt(self) -> MMAPt:
        """The equivalent MMAPt, which is the form this process is stored and sampled in."""
        return self._lowered

    def toPHt(self) -> 'PHt':
        """The UNMARKED schedule of the duration, PHt(alpha, S)."""
        return PHt(self._breakpoints, self._alpha, self._S, self._cyclic)

    def toMAPts(self, k: int) -> 'MAPt':
        """The marginal schedule of 1-based mark k; see :meth:`MMAPt.toMAPts`."""
        return self._lowered.toMAPts(k)

    def getTimeAverageProcess(self) -> Tuple[np.ndarray, np.ndarray]:
        return self._lowered.getTimeAverageProcess()

    def getTimeAverageRate(self) -> float:
        return self._lowered.getTimeAverageRate()

    def getTimeAverageMarkRates(self) -> np.ndarray:
        """Per-mark arrival rates of the time-averaged process; see :class:`MMAPt`."""
        return self._lowered.getTimeAverageMarkRates()

    def getMean(self) -> float:
        return self._lowered.getMean()

    def getRate(self) -> float:
        return self._lowered.getRate()

    def getVar(self) -> float:
        """NaN; see :meth:`getSCV`."""
        return float('nan')

    def getSCV(self) -> float:
        """NaN: an MPH_t is time-varying, so no i.i.d. interval law summarises it."""
        return float('nan')

    def getSkew(self) -> float:
        """NaN; see :meth:`getSCV`."""
        return float('nan')

    def getSkewness(self) -> float:
        """NaN; see :meth:`getSCV`."""
        return float('nan')

    def evalCDF(self, x: float) -> float:
        """NaN; see :meth:`getSCV`."""
        return float('nan')

    def evalLST(self, s: float) -> float:
        """NaN; see :meth:`getSCV`."""
        return float('nan')

    def __repr__(self) -> str:
        return "line_solver.MPHt(%d segments, %d phases, %d marks, %s, avgRate=%f)" % (
            self.getNumSegments(), self.getNumberOfPhases(), self.getNumberOfTypes(),
            "cyclic" if self._cyclic else "non-cyclic", self.getTimeAverageRate())

    def getProcess(self):
        """The MMAPt-shaped cell of the lowering, which is what reaches sn.proc.

        The procid stays MPHT, so the featset gate and the wire type still tell
        the two families apart; only the representation is shared.
        """
        return self._lowered.getProcess()

    def resetSampleClock(self) -> None:
        self._lowered.resetSampleClock()

    def getLastMark(self) -> int:
        return self._lowered.getLastMark()

    def sample(self, n: int = 1, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        return self._lowered.sample(n, rng)

    def nextArrival(self, frm: float, phase: int,
                    rng: Optional[np.random.Generator] = None) -> Tuple[float, int, int]:
        return self._lowered.nextArrival(frm, phase, rng)


class BMMAPt(ContinuousDistribution):
    """
    Batch marked time-inhomogeneous Markovian arrival process (BMMAP_t).

    The three axes LINE models for an arrival stream, crossed: arrivals are
    labelled with one of K marks, they occur in BATCHES of up to B jobs, AND
    the matrices that generate them are functions of the wall clock. Segment j
    covers ``[breakpoints[j], breakpoints[j+1])`` and carries ``D0[j]``
    together with the K*B blocks ``D1kb[c][b][j]``, where ``D1kb[c][b][j]``
    holds the rates that release a batch of b+1 jobs all of mark c+1, and

        D0[j] + sum_c sum_b D1kb[c][b][j]

    is a generator in every segment. A BATCH IS HOMOGENEOUS IN ITS MARK: one
    epoch releases b jobs that all carry mark c. This is the BMMAP[K] of the
    queueing literature and it is what the simulation engines can release,
    since a batch is dispatched under a single class.

    Two derived levels are stored beside the blocks and they are what keeps
    every existing consumer working:

        D1k[c][j] = sum_b D1kb[c][b][j]   the per-mark schedule, batches hidden
        D1[j]     = sum_c D1k[c][j]       the aggregate schedule, a MAPt

    So a consumer that ignores batches reads exactly the MMAPt of D1k, and one
    that ignores marks as well reads exactly the MAPt of D1.

    REDUCTIONS, exact rather than merely close because the constructor holds
    this class to the same rules as the families it reduces to. With every
    batch size 1 (B = 1) this is the MMAPt with the same blocks; with K = 1 it
    is the unmarked batch schedule; with both it is the MAPt with the same
    matrices; with every segment identical it is the stationary BMAP.

    Like MAPt and MMAPt this is neither renewal nor time-homogeneous, so
    ``getSCV``, ``getVar``, ``getSkew``, ``evalCDF`` and ``evalLST`` return NaN
    rather than a value that would misreport the process as stationary. It
    deliberately does NOT extend Markovian, and it deliberately does NOT
    subclass :class:`MMAPt`: a consumer that tested ``isinstance(dist, MMAPt)``
    would then accept it and silently DROP the batches, which is a wrong answer
    rather than a refusal.

    RATES. :meth:`getTimeAverageRate` is the EVENT (batch epoch) rate and
    :meth:`getMean` its reciprocal, the Palm mean inter-batch interval,
    matching BMAP. The JOB rate, which is what a station's throughput must
    balance against, is :meth:`getTimeAverageJobRate` and equals
    ``sum_c sum_b b*rate(c,b)``.

    CONSTANT SUPPORT. The constructor requires one sparsity pattern across
    segments for the off-diagonal of D0, for each BATCH-AGGREGATED mark block
    ``D1k[c]``, and for the aggregate D1. Those three are precisely what
    :meth:`toMAPt` and :meth:`toMMAPt` pass to constructors that enforce the
    rule themselves, so the reductions stay constructible. THE INDIVIDUAL
    (mark, batch) BLOCKS ARE DELIBERATELY EXEMPT: requiring one pattern there
    too would forbid the composition changing with the segment (pairs in the
    morning, singles at night), which is the one thing this family exists to
    express and which neither reduction needs. The batch axis is DENSE in
    ``b = 1..B``, as BMAP's ``{D0, D1, ..., Dk}`` is, so an unused batch size is
    declared as a zero block rather than omitted.

    ``getProcess`` returns
    ``[breakpoints, D0, D1_aggregate, cyclic, D1k, D1kb]``. The first five
    entries are exactly an MMAPt slot and the first four exactly a MAPt slot,
    so every time-blind or batch-blind consumer reads the schedule it always
    did; the batch blocks are an APPENDED sixth entry rather than a different
    shape.

    References: Q.-M. He, "The versatility of MMAP[K] and the MMAP[K]/G[K]/1
    queue", Queueing Systems 38(4), 2001, for the marked structure;
    D. M. Lucantoni, "New results on the single server queue with a batch
    Markovian arrival process", Stochastic Models 7(1), 1991, for the batch
    structure; Y. M. Ko and J. Pender, "Diffusion limits for the
    (MAP_t/Ph_t/inf)^N queueing network", Oper. Res. Lett. 45(3), 2017, for the
    time-inhomogeneous one.

    Args:
        breakpoints: strictly increasing segment boundaries, length n+1.
        D0: list of n square matrices of no-epoch transition rates.
        D1kb: MARK-MAJOR list of K lists of B lists of n square matrices.
        cyclic: whether the schedule repeats with the horizon as period.
    """

    def __init__(self, breakpoints, D0, D1kb, cyclic: bool = True):
        super().__init__()
        self._name = 'BMMAPt'
        breakpoints = np.asarray(breakpoints, dtype=float).ravel()
        if isinstance(D0, np.ndarray) and D0.ndim == 2:
            D0 = [D0]
        D0 = [np.atleast_2d(np.asarray(M, dtype=float)) for M in D0]
        if D1kb is None or len(D1kb) == 0:
            raise ValueError(
                "BMMAPt: D1kb must be a non-empty list of per-mark batch lists")
        # A single mark may be given as its list of batch lists, and a single
        # batch size as its list of segment matrices.
        if isinstance(D1kb[0], np.ndarray) and np.asarray(D1kb[0]).ndim == 2:
            D1kb = [[D1kb]]
        elif len(D1kb[0]) > 0 and isinstance(D1kb[0][0], np.ndarray) \
                and np.asarray(D1kb[0][0]).ndim == 2:
            D1kb = [D1kb]
        D1kb = [[[np.atleast_2d(np.asarray(M, dtype=float)) for M in segs]
                 for segs in blk] for blk in D1kb]
        n = len(D0)
        K = len(D1kb)
        if n == 0:
            raise ValueError("BMMAPt: D0 must be a non-empty list of segment matrices")
        B = len(D1kb[0])
        if B == 0:
            raise ValueError("BMMAPt: mark 1 declares no batch size")
        for c in range(K):
            if len(D1kb[c]) != B:
                raise ValueError(
                    "BMMAPt: mark %d declares %d batch sizes against %d in mark 1; the "
                    "batch axis is dense and every mark must span it (use a zero block "
                    "for an unused batch size)" % (c + 1, len(D1kb[c]), B))
            for b in range(B):
                if len(D1kb[c][b]) != n:
                    raise ValueError(
                        "BMMAPt: block (mark %d, batch %d) has %d segments against %d in "
                        "D0; every block must be defined on the whole schedule"
                        % (c + 1, b + 1, len(D1kb[c][b]), n))
        if breakpoints.size != n + 1:
            raise ValueError(
                "BMMAPt: breakpoints must have one more entry than the number of segments")
        if np.any(np.diff(breakpoints) <= 0):
            raise ValueError("BMMAPt: breakpoints must be strictly increasing")
        h = D0[0].shape[0]
        D1 = []
        D1k = [[np.zeros((h, h)) for _ in range(n)] for _ in range(K)]
        for j in range(n):
            if D0[j].shape != (h, h):
                raise ValueError(
                    "BMMAPt: every D0 must be square of order %d; segment %d differs"
                    % (h, j + 1))
            agg = np.zeros((h, h))
            for c in range(K):
                per_mark = np.zeros((h, h))
                for b in range(B):
                    M = D1kb[c][b][j]
                    if M.shape != (h, h):
                        raise ValueError(
                            "BMMAPt: every block must be square of order %d; block "
                            "(mark %d, batch %d) of segment %d differs"
                            % (h, c + 1, b + 1, j + 1))
                    if np.any(M < 0):
                        raise ValueError(
                            "BMMAPt: block (mark %d, batch %d) must be non-negative in "
                            "segment %d" % (c + 1, b + 1, j + 1))
                    per_mark = per_mark + M
                D1k[c][j] = per_mark
                agg = agg + per_mark
            off = D0[j] - np.diag(np.diag(D0[j]))
            if np.any(off < 0):
                raise ValueError(
                    "BMMAPt: off-diagonal D0 entries must be non-negative in segment %d"
                    % (j + 1))
            if np.any(np.abs(np.sum(D0[j] + agg, axis=1)) > 1e-10):
                raise ValueError(
                    "BMMAPt: D0 plus every batch block must have zero row sums "
                    "(generator) in segment %d" % (j + 1))
            D1.append(agg)
        _check_common_support(D0, True, 'BMMAPt', 'off-diagonal D0')
        # The support rule binds the PER-MARK AGGREGATES and the total, not the
        # individual (mark, batch) blocks; see the class docstring for why.
        for c in range(K):
            _check_common_support(D1k[c], False, 'BMMAPt',
                                  'batch-aggregated D1 of mark %d' % (c + 1))
        _check_common_support(D1, False, 'BMMAPt', 'aggregate D1')
        if all(float(np.sum(M)) <= 0.0 for M in D1):
            raise ValueError(
                "BMMAPt: every segment has zero arrival intensity, so no event can ever occur")

        self._breakpoints = breakpoints
        self._D0 = D0
        self._D1 = D1
        self._D1k = D1k
        self._D1kb = D1kb
        self._cyclic = bool(cyclic)
        self._sample_clock = float(breakpoints[0])
        self._sample_phase = 0
        self._last_mark = 0
        self._last_batch = 0

    @property
    def breakpoints(self) -> np.ndarray:
        return self._breakpoints

    @property
    def D0(self) -> List[np.ndarray]:
        return self._D0

    @property
    def D1(self) -> List[np.ndarray]:
        """Per-segment aggregate sum_c sum_b D1kb[c][b]."""
        return self._D1

    @property
    def D1k(self) -> List[List[np.ndarray]]:
        """Per-segment batch-aggregated mark blocks, mark-major."""
        return self._D1k

    @property
    def D1kb(self) -> List[List[List[np.ndarray]]]:
        """All blocks, mark-major then batch then segment."""
        return self._D1kb

    @property
    def cyclic(self) -> bool:
        return self._cyclic

    def getBreakpoints(self) -> np.ndarray:
        return self._breakpoints

    def getD0Segments(self) -> List[np.ndarray]:
        return self._D0

    def getD1Segments(self, k: Optional[int] = None) -> List[np.ndarray]:
        """Aggregate per-segment D1, or the batch-aggregated blocks of 1-based mark k."""
        if k is None:
            return self._D1
        self._assert_mark(k)
        return self._D1k[k - 1]

    def getBatchSegments(self, k: int, b: int) -> List[np.ndarray]:
        """Per-segment blocks of 1-based mark k and batch size b."""
        self._assert_mark(k)
        self._assert_batch(b)
        return self._D1kb[k - 1][b - 1]

    def getMarkSegments(self) -> List[List[np.ndarray]]:
        """The batch-aggregated mark blocks, mark-major."""
        return self._D1k

    def getBatchBlocks(self) -> List[List[List[np.ndarray]]]:
        """All blocks, mark-major then batch then segment."""
        return self._D1kb

    def getNumberOfTypes(self) -> int:
        return len(self._D1kb)

    def getMaxBatchSize(self) -> int:
        """Largest batch size the schedule declares."""
        return len(self._D1kb[0])

    def isCyclic(self) -> bool:
        return self._cyclic

    def getNumSegments(self) -> int:
        return len(self._D0)

    def getNumberOfPhases(self) -> int:
        return int(self._D0[0].shape[0])

    def getPeriod(self) -> float:
        """Horizon length, which is the period when cyclic."""
        return float(self._breakpoints[-1] - self._breakpoints[0])

    def getSegmentIndexAt(self, t: float) -> int:
        """Index of the segment in force at t, or -1 past a non-cyclic horizon."""
        period = self.getPeriod()
        offset = float(t) - self._breakpoints[0]
        if self._cyclic:
            offset = offset % period
        elif offset < 0.0 or offset >= period:
            return -1
        pos = self._breakpoints[0] + offset
        for k in range(len(self._D0)):
            if pos < self._breakpoints[k + 1]:
                return k
        return len(self._D0) - 1

    def toMAPt(self) -> 'MAPt':
        """The UNMARKED, UNBATCHED schedule, i.e. the MAPt whose D1 is the aggregate.

        Hiding both labels is exact: an epoch of the BMMAPt is an epoch of this
        process whatever it released.
        """
        return MAPt(self._breakpoints, self._D0, self._D1, self._cyclic)

    def toMMAPt(self) -> 'MMAPt':
        """The BATCH-BLIND marked schedule, whose mark blocks are the per-mark
        aggregates over batch size. Every epoch keeps its mark and releases one job.
        """
        return MMAPt(self._breakpoints, self._D0, self._D1k, self._cyclic)

    def toMAPts(self, k: int) -> 'MAPt':
        """The MARGINAL schedule of 1-based mark k; see :meth:`MMAPt.toMAPts`."""
        self._assert_mark(k)
        hidden = [self._D0[j] + self._D1[j] - self._D1k[k - 1][j]
                  for j in range(len(self._D0))]
        return MAPt(self._breakpoints, hidden, self._D1k[k - 1], self._cyclic)

    def toBMAP(self):
        """The width-weighted time average as a stationary BMAP.

        The batch structure with the schedule averaged out and the marks
        hidden. BMAP takes ``[D0, D_1, ..., D_B]`` with ``D_b`` releasing b jobs.
        """
        from .markovian import BMAP
        D0bar, _ = self.getTimeAverageProcess()
        blocks = [D0bar]
        for b in range(1, self.getMaxBatchSize() + 1):
            acc = np.zeros_like(D0bar)
            for c in range(1, self.getNumberOfTypes() + 1):
                acc = acc + self.getTimeAverageBatch(c, b)
            blocks.append(acc)
        return BMAP(blocks)

    def getTimeAverageProcess(self) -> Tuple[np.ndarray, np.ndarray]:
        """Width-weighted average (D0bar, D1bar) over the horizon."""
        widths = np.diff(self._breakpoints)
        total = float(np.sum(widths))
        D0bar = sum(w * M for w, M in zip(widths, self._D0)) / total
        D1bar = sum(w * M for w, M in zip(widths, self._D1)) / total
        return D0bar, D1bar

    def getTimeAverageMark(self, k: int) -> np.ndarray:
        """Width-weighted average of 1-based mark k's batch-aggregated blocks."""
        self._assert_mark(k)
        return self._width_average(self._D1k[k - 1])

    def getTimeAverageBatch(self, k: int, b: int) -> np.ndarray:
        """Width-weighted average of the (mark k, batch size b) block."""
        self._assert_mark(k)
        self._assert_batch(b)
        return self._width_average(self._D1kb[k - 1][b - 1])

    def getTimeAverageRate(self) -> float:
        """EVENT rate of the time-averaged aggregate MAP, i.e. batch epochs per
        unit time. This is NOT the job rate when any batch exceeds one; see
        :meth:`getTimeAverageJobRate`.
        """
        from ..api.mam import map_lambda
        D0bar, D1bar = self.getTimeAverageProcess()
        return float(map_lambda(D0bar, D1bar))

    def getTimeAverageJobRate(self) -> float:
        """JOBS per unit time, ``sum_c sum_b b*rate(c,b)``.

        This is the quantity a station's throughput balances against, and it
        exceeds :meth:`getTimeAverageRate` whenever a batch larger than one has
        mass.
        """
        rates = self.getTimeAverageBatchRates()
        return float(np.sum(rates * np.arange(1, rates.size + 1)))

    def getTimeAverageMarkRates(self) -> np.ndarray:
        """Per-mark EVENT rates of the time-averaged process.

        These sum to :meth:`getTimeAverageRate`, which is the identity a marked
        stream has to satisfy: labelling the epochs cannot change how many there
        are. Through the canonical ``mmap_lambda`` rather than a second
        implementation of theta*D*e, because the weighting is by the STATIONARY
        phase distribution and not by the embedded departure law.
        """
        blocks = [self.getTimeAverageMark(c + 1) for c in range(self.getNumberOfTypes())]
        return self._marked_rates(blocks)

    def getTimeAverageMarkJobRates(self) -> np.ndarray:
        """Per-mark JOB rates, ``sum_b b*rate(c,b)``; these sum to
        :meth:`getTimeAverageJobRate`."""
        K = self.getNumberOfTypes()
        B = self.getMaxBatchSize()
        blocks = []
        for c in range(1, K + 1):
            for b in range(1, B + 1):
                blocks.append(self.getTimeAverageBatch(c, b))
        flat = self._marked_rates(blocks)
        out = np.zeros(K)
        for c in range(K):
            for b in range(B):
                out[c] += (b + 1) * flat[c * B + b]
        return out

    def getTimeAverageBatchRates(self) -> np.ndarray:
        """``rates[b-1]`` is the EVENT rate of batches of size b, marks hidden.
        These sum to :meth:`getTimeAverageRate`."""
        B = self.getMaxBatchSize()
        K = self.getNumberOfTypes()
        h = self.getNumberOfPhases()
        blocks = []
        for b in range(1, B + 1):
            acc = np.zeros((h, h))
            for c in range(1, K + 1):
                acc = acc + self.getTimeAverageBatch(c, b)
            blocks.append(acc)
        return self._marked_rates(blocks)

    def getMeanBatchSize(self) -> float:
        """Mean jobs per epoch of the time average."""
        rates = self.getTimeAverageBatchRates()
        total = float(np.sum(rates))
        if total <= 0.0:
            return 0.0
        return float(np.sum(rates * np.arange(1, rates.size + 1)) / total)

    def getMean(self) -> float:
        """Palm mean interval BETWEEN EPOCHS of the time-averaged aggregate MAP,
        matching BMAP, whose inter-batch process is the aggregate."""
        return 1.0 / self.getTimeAverageRate()

    def getRate(self) -> float:
        return self.getTimeAverageRate()

    def getVar(self) -> float:
        """NaN; see :meth:`getSCV`."""
        return float('nan')

    def getSCV(self) -> float:
        """NaN: a BMMAP_t is neither renewal nor time-homogeneous, so there is no
        i.i.d. interval distribution for an SCV to summarise."""
        return float('nan')

    def getSkew(self) -> float:
        """NaN; see :meth:`getSCV`."""
        return float('nan')

    def getSkewness(self) -> float:
        """NaN; see :meth:`getSCV`."""
        return float('nan')

    def evalCDF(self, x: float) -> float:
        """NaN; see :meth:`getSCV`."""
        return float('nan')

    def evalLST(self, s: float) -> float:
        """NaN; see :meth:`getSCV`."""
        return float('nan')

    def __repr__(self) -> str:
        return ("line_solver.BMMAPt(%d segments, %d phases, %d marks, max batch %d, "
                "%s, avgRate=%f)" % (
                    self.getNumSegments(), self.getNumberOfPhases(),
                    self.getNumberOfTypes(), self.getMaxBatchSize(),
                    "cyclic" if self._cyclic else "non-cyclic", self.getTimeAverageRate()))

    def getProcess(self):
        return [self._breakpoints, [M.copy() for M in self._D0],
                [M.copy() for M in self._D1], self._cyclic,
                [[M.copy() for M in blk] for blk in self._D1k],
                [[[M.copy() for M in segs] for segs in blk] for blk in self._D1kb]]

    def resetSampleClock(self) -> None:
        """Restart the sample path at the schedule start, in phase 1."""
        self._sample_clock = float(self._breakpoints[0])
        self._sample_phase = 0
        self._last_mark = 0
        self._last_batch = 0

    def getLastMark(self) -> int:
        """The 1-based mark of the interval last returned by :meth:`sample`."""
        return self._last_mark

    def getLastBatch(self) -> int:
        """The batch size of the interval last returned by :meth:`sample`."""
        return self._last_batch

    def sample(self, n: int = 1, rng: Optional[np.random.Generator] = None) -> np.ndarray:
        """Draw n successive inter-epoch times along ONE sample path.

        Both the intensity and the phase depend on absolute time, so this
        advances an internal clock and phase across calls. Use
        :meth:`resetSampleClock` to restart. A non-cyclic schedule that runs out
        returns 0 for every remaining sample.
        """
        if rng is None:
            rng = np.random.default_rng()
        out = np.zeros(n, dtype=float)
        for i in range(n):
            interval, phase, mark, batch = self.nextArrival(
                self._sample_clock, self._sample_phase, rng)
            out[i] = interval
            if interval <= 0.0:
                break  # horizon exhausted: no further epoch can occur
            self._sample_clock += interval
            self._sample_phase = phase
            self._last_mark = mark
            self._last_batch = batch
        return out

    def nextArrival(self, frm: float, phase: int,
                    rng: Optional[np.random.Generator] = None) -> Tuple[float, int, int, int]:
        """Time to the next epoch, the phase after it, the mark it carries and how
        many jobs it releases.

        Exact: within a segment the phase process is a homogeneous CTMC, and by
        the memoryless property the residual holding time may be redrawn at a
        breakpoint, so the boundary is crossed by advancing the clock and
        resampling under the new matrices.

        NEITHER LABEL COSTS AN EXTRA DRAW: the competing transitions are
        accumulated destination-major, then mark-minor, then batch-minor, so the
        running total after all (mark, batch) pairs of a destination equals the
        aggregate total after that destination. The winning destination is
        therefore the one the unlabelled walk would choose for the same uniform.
        Putting batch INSIDE mark is what makes a B = 1 BMMAPt reproduce the
        MMAPt sample path for sample path, exactly as mark-inside-destination
        makes a K = 1 MMAPt reproduce the MAPt.

        Returns ``(interval, phase, mark, batch)``; the interval is 0 once a
        non-cyclic horizon is exhausted.
        """
        if rng is None:
            rng = np.random.default_rng()
        elapsed = 0.0
        pos = float(frm)
        h = self.getNumberOfPhases()
        K = self.getNumberOfTypes()
        B = self.getMaxBatchSize()
        guard = 0
        while guard < 1000000:
            guard += 1
            idx = self.getSegmentIndexAt(pos)
            if idx < 0:
                return 0.0, phase, 0, 0
            period = self.getPeriod()
            offset = pos - self._breakpoints[0]
            if self._cyclic:
                offset = offset % period
            to_boundary = (self._breakpoints[idx + 1] - self._breakpoints[0]) - offset
            Dz = self._D0[idx]
            total = -Dz[phase, phase]
            if total <= 0.0:
                # An absorbing phase in this segment: only a boundary frees it.
                if not self._cyclic and idx == len(self._D0) - 1:
                    return 0.0, phase, 0, 0
                elapsed += to_boundary
                pos += to_boundary
                continue
            # rng.exponential, NOT -log(1-u)/total: MAPt and MMAPt draw their holding
            # time that way, and the two consume the Generator differently. Matching
            # it is what makes the B = 1 and K = 1 reductions hold on one seed.
            holding = float(rng.exponential(1.0 / total))
            if holding >= to_boundary:
                if not self._cyclic and idx == len(self._D0) - 1:
                    return 0.0, phase, 0, 0
                elapsed += to_boundary
                pos += to_boundary
                continue
            elapsed += holding
            pos += holding
            u = rng.random() * total
            cum = 0.0
            for j in range(h):
                for c in range(K):
                    for b in range(B):
                        cum += self._D1kb[c][b][idx][phase, j]
                        if u < cum:
                            return elapsed, j, c + 1, b + 1
            moved = False
            for j in range(h):
                if j == phase:
                    continue
                cum += Dz[phase, j]
                if u < cum:
                    phase = j
                    moved = True
                    break
            if not moved:
                # Rounding left u at or past the total: fall back to the last block
                # with any mass out of this phase, as MMAPt does.
                for j in range(h - 1, -1, -1):
                    for c in range(K - 1, -1, -1):
                        for b in range(B - 1, -1, -1):
                            if self._D1kb[c][b][idx][phase, j] > 0.0:
                                return elapsed, j, c + 1, b + 1
        return 0.0, phase, 0, 0

    def _assert_mark(self, k: int) -> None:
        if k < 1 or k > len(self._D1kb):
            raise ValueError("BMMAPt: mark index out of range: %d" % k)

    def _assert_batch(self, b: int) -> None:
        if b < 1 or b > self.getMaxBatchSize():
            raise ValueError("BMMAPt: batch size out of range: %d" % b)

    def _width_average(self, segs: List[np.ndarray]) -> np.ndarray:
        widths = np.diff(self._breakpoints)
        total = float(np.sum(widths))
        return sum(w * M for w, M in zip(widths, segs)) / total

    def _marked_rates(self, blocks: List[np.ndarray]) -> np.ndarray:
        """Per-block rates of the time-averaged process, through the canonical
        ``mmap_lambda`` so that the stationary phase weighting is the one M3A
        uses rather than a second implementation of it. The blocks must partition
        the aggregate D1bar.
        """
        from ..api.mam import mmap_lambda
        D0bar, D1bar = self.getTimeAverageProcess()
        cell = [D0bar, D1bar] + list(blocks)
        return np.asarray(mmap_lambda(cell), dtype=float).ravel()

    @staticmethod
    def fromMMAPtWithBatchPMF(mmapt: 'MMAPt', batch_sizes, pmf) -> 'BMMAPt':
        """Split every mark block of an MMAPt across a batch-size law.

        The time-varying analogue of ``BMAP.from_map_with_batch_pmf``. The batch
        size is independent of the mark, of the phase and of the segment; build
        the blocks directly when it is not.
        """
        if not isinstance(mmapt, MMAPt):
            raise ValueError(
                "BMMAPt.fromMMAPtWithBatchPMF: the first argument must be an MMAPt")
        batch_sizes = np.asarray(batch_sizes, dtype=int).ravel()
        pmf = np.asarray(pmf, dtype=float).ravel()
        if batch_sizes.size != pmf.size:
            raise ValueError(
                "BMMAPt.fromMMAPtWithBatchPMF: batch sizes and PMF must have the same length")
        if np.any(pmf < 0) or float(np.sum(pmf)) <= 0.0:
            raise ValueError(
                "BMMAPt.fromMMAPtWithBatchPMF: the PMF must be non-negative with positive mass")
        if np.any(batch_sizes < 1):
            raise ValueError(
                "BMMAPt.fromMMAPtWithBatchPMF: batch sizes must be positive integers")
        pmf = pmf / float(np.sum(pmf))
        B = int(np.max(batch_sizes))
        K = mmapt.getNumberOfTypes()
        n = mmapt.getNumSegments()
        h = mmapt.getNumberOfPhases()
        blocks = []
        for c in range(1, K + 1):
            segs = mmapt.getD1Segments(c)
            per_mark = [[np.zeros((h, h)) for _ in range(n)] for _ in range(B)]
            for i in range(batch_sizes.size):
                b = int(batch_sizes[i])
                for j in range(n):
                    per_mark[b - 1][j] = per_mark[b - 1][j] + pmf[i] * segs[j]
            blocks.append(per_mark)
        return BMMAPt(mmapt.getBreakpoints(), mmapt.getD0Segments(), blocks,
                      mmapt.isCyclic())
