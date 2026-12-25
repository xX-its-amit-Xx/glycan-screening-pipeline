"""Stage 6/8 teaching tool and unit-test oracle: free-energy estimators (Zwanzig exponential averaging, Bennett acceptance ratio) on a system with a
KNOWN answer: transforming a 1-D harmonic oscillator of spring constant k0 to k1 changes the free energy by (kT/2) ln(k1/k0)."""
import numpy as np
from scipy.optimize import brentq


def exact_dF(k0, k1, kT=1.0):
    return 0.5 * kT * np.log(k1 / k0)


def sample(k, n, kT=1.0, rng=None):
    rng = rng or np.random.default_rng(0)
    return rng.normal(0.0, np.sqrt(kT / k), n)


def zwanzig(du, kT=1.0):
    """dF = -kT ln < exp(-du/kT) >_0, du = U1 - U0 evaluated on state-0 samples"""
    return -kT * np.log(np.mean(np.exp(-du / kT)))


def bar(du_fwd, du_rev, kT=1.0):
    """Bennett acceptance ratio; du_fwd = U1-U0 on state-0 samples, du_rev = U0-U1 on state-1 samples (equal sample sizes)."""
    n0, n1 = len(du_fwd), len(du_rev)
    m = kT * np.log(n1 / n0)

    def g(c):
        return (1.0 / (1.0 + np.exp((du_fwd - c + m) / kT))).sum() - (1.0 / (1.0 + np.exp((du_rev + c - m) / kT))).sum()
    return brentq(g, -50, 50)


def estimate(k0, k1, n=2000, kT=1.0, seed=0):
    rng = np.random.default_rng(seed)
    x0, x1 = sample(k0, n, kT, rng), sample(k1, n, kT, rng)
    u = lambda x, k: 0.5 * k * x ** 2
    du_f, du_r = u(x0, k1) - u(x0, k0), u(x1, k0) - u(x1, k1)
    return dict(exact=exact_dF(k0, k1, kT), zwanzig=zwanzig(du_f, kT), bar=bar(du_f, du_r, kT))
