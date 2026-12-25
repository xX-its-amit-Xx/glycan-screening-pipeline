"""Stage 5 teaching tool: 1-D (well-tempered) metadynamics on a double well in pure numpy, so the effect of hill height, hill width,
bias factor and deposition stride can be seen without a cluster. The collective variable (CV) stands in for 'ligand RMSD from the docked pose'.
Bias V(s,t) is a sum of Gaussian hills G = h exp(-(s-c)^2 / 2w^2); in well-tempered metadynamics (Barducci, Bussi, Parrinello 2008)
the height of a new hill shrinks as exp(-V/(kB*dT)), dT = (bias_factor-1)*T, so the bias converges instead of growing forever."""
import numpy as np


def potential(x):
    """Two wells: 'docked pose' at x=-1 (U=-1.5) and 'alternative pose' at x=+1 (U=+1.5, 3 kT higher), barrier ~ 8 kT."""
    return 8.0 * (x ** 2 - 1.0) ** 2 + 1.5 * x


def force(x):
    return -(32.0 * x * (x ** 2 - 1.0) + 1.5)


def run(n_steps=60000, dt=0.002, kT=1.0, gamma=2.0, height=0.3, width=0.15, stride=250, bias_factor=None, seed=0, x0=-1.0):
    rng = np.random.default_rng(seed)
    x, hc, hh, traj = x0, [], [], np.empty(n_steps)
    dT = None if bias_factor is None else (bias_factor - 1.0) * kT
    for i in range(n_steps):
        if hc:
            c, h = np.array(hc), np.array(hh)
            g = h * np.exp(-0.5 * ((x - c) / width) ** 2)
            v, fb = g.sum(), (g * (x - c) / width ** 2).sum()    # bias value and bias force = -dV/dx
        else:
            v, fb = 0.0, 0.0
        x += dt * (force(x) + fb) / gamma + np.sqrt(2 * kT * dt / gamma) * rng.normal()
        if i % stride == 0:
            hc.append(x)
            hh.append(height if dT is None else height * np.exp(-v / dT))
        traj[i] = x
    return traj, np.array(hc), np.array(hh)


def bias_on_grid(hc, hh, width, grid):
    return (hh[None, :] * np.exp(-0.5 * ((grid[:, None] - hc[None, :]) / width) ** 2)).sum(1)


def crossings(traj, edge=0.5):
    """transitions between the wells (x < -edge and x > +edge)"""
    s = np.sign(np.where(np.abs(traj) > edge, traj, 0))
    s = s[s != 0]
    return int((np.diff(s) != 0).sum())


def fes_estimate(hc, hh, width, grid, bias_factor):
    """well-tempered: F(s) = -(gamma/(gamma-1)) V(s,t -> inf) up to a constant"""
    v = bias_on_grid(hc, hh, width, grid)
    f = -(bias_factor / (bias_factor - 1.0)) * v
    return f - f.min()
