r"""Self-consistent equations for the generic model, solved numerically.

Not closed form, but a genuine derivation: a small set of transcendental
equations that predict how many species are eliminated in both environments and
what share of those switching brings back -- with no community simulation at all.

The idea.  Each species feels a competitive load h_i = sum_j a_ij n_j, a sum of
S-1 independent contributions, so across species it is Gaussian.  Because a_ij
and a_ji are drawn independently the competition matrix is fully asymmetric, and
the feedback correction that usually complicates this calculation vanishes.  What
is left is a single species facing a random load:

    n^A = max(0, 1 + eg*xi - h^A)      dies in A  <=>  n^A = 0
    n^B = max(0, 1 - eg*xi - h^B)      dies in B  <=>  n^B = 0
    n_bar = max(0, 1 - h_bar)          survives switching <=> n_bar > 0

with xi ~ N(0,1) the species' environmental character, and (h^A, h^B, h_bar)
jointly Gaussian and independent of xi (species i's own xi does not enter the
loads it feels).  The loads close on the abundances:

    mean:        <h^X>     = C <n^X>,                   C = a(S-1)
    covariance:  cov(h^X, h^Y) = (a^2/3)(S-1) <n^X n^Y>

That is the whole system.  We solve it by iteration on the means and the 3x3
covariance, using one fixed set of random draws so the iteration is deterministic.

Usage:  python theory_cavity.py
"""

import numpy as np
from scipy.stats import norm
from scipy.optimize import brentq
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"

EG = 0.4          # environmental contrast in the growth rates


# ------------------------------------------------ one environment, for checking
def _moments(m, s):
    """Survival probability and the first two moments of max(0, m + s Z).

    The textbook expressions are

        n1 = m Phi(D) + s phi(D),        n2 = (m^2 + s^2) Phi(D) + m s phi(D)

    with D = m/s.  They are unusable when D is very negative -- a species buried
    far below the extinction line, which happens constantly while the root-finder
    probes.  There the two terms are equal and opposite to many digits, and their
    difference is what we want, so it is lost to rounding: already 5% wrong at
    D = -10, and near D = -38 Phi underflows to exactly zero while phi is still a
    nonzero subnormal, leaving n2 = m s phi < 0 and a NaN in the square root.

    So for D < -12 we use the asymptotic (Mills-ratio) series instead.  Writing
    u = |D| and expanding Phi(D)/phi(D) = 1/u - 1/u^3 + 3/u^5 - 15/u^7 + ...,

        n1 = s phi (1/u^2 - 3/u^4 + 15/u^6)
        n2 = s^2 phi (2/u^3 - 12/u^5 + 90/u^7)

    Every term is now positive-definite, so no cancellation is left.
    """
    D = m / s
    Phi, phi = norm.cdf(D), norm.pdf(D)
    if D < -12.0:
        u = -D
        n1 = s * phi * (1.0 / u**2 - 3.0 / u**4 + 15.0 / u**6)
        n2 = s * s * phi * (2.0 / u**3 - 12.0 / u**5 + 90.0 / u**7)
    else:
        n1 = m * Phi + s * phi
        n2 = (m * m + s * s) * Phi + m * s * phi
    return Phi, max(n1, 0.0), max(n2, 0.0)


def one_environment(S, a, eps=EG):
    """Surviving fraction, mean abundance and mean squared abundance in a single
    fixed environment.  Solved as one scalar root-find, which is robust."""
    C = a * (S - 1)
    v0 = (a * a / 3.0) * (S - 1)

    def s_of_m(m):
        # the width can collapse toward zero when eps = 0 (the averaged
        # environment), so it has to be clamped inside the loop, not after it
        s = max(eps, 0.1)
        for _ in range(400):
            s_new = max(np.sqrt(eps * eps + v0 * _moments(m, s)[2]), 1e-12)
            if abs(s_new - s) <= 1e-13 * s:
                return s_new
            s = s_new
        return s

    def resid(m):
        s = s_of_m(m)
        return m - (1.0 - C * _moments(m, s)[1])

    if resid(-30.0) * resid(1.0) > 0:
        return np.nan, np.nan, np.nan
    m = brentq(resid, -30.0, 1.0, xtol=1e-12)
    s = s_of_m(m)
    Phi, n1, n2 = _moments(m, s)
    return Phi, n1, n2


# --------------------------------------------- the three-environment problem
def solve(S, a, eps=EG, nfit=60_000, nfinal=2_000_000, iters=4000, damp=0.05,
          seed=0):
    """Returns (E, R, survivor fraction under switching, convergence residual).

    E = share of species eliminated in both fixed environments
    R = of those, the share that survive fast switching

    Started from the single-environment solutions, which are found by a robust
    scalar root-find, then iterated with heavy damping.  Starting from a rough
    guess instead makes the iteration wander between fixed points -- the residual
    reported here is what shows whether it settled.
    """
    C = a * (S - 1)
    v0 = (a * a / 3.0) * (S - 1)

    # --- starting point from the two problems we can solve robustly -----------
    _, n1s, n2s = one_environment(S, a, eps)          # a fixed environment
    _, n1f, n2f = one_environment(S, a, 0.0)          # the averaged environment
    if not np.isfinite(n1s) or not np.isfinite(n1f):
        return np.nan, np.nan, np.nan, np.nan
    mu = C * np.array([n1s, n1s, n1f])
    sd = np.sqrt(v0 * np.array([n2s, n2s, n2f]))
    Sig = 0.9 * np.outer(sd, sd) + 0.1 * np.diag(sd ** 2)

    def step(mu, Sig, xi, z):
        L = np.linalg.cholesky(Sig + 1e-14 * np.eye(3))
        dh = L @ z
        n = np.maximum(0.0, np.vstack([
            1.0 + eps * xi - mu[0] - dh[0],
            1.0 - eps * xi - mu[1] - dh[1],
            1.0 - mu[2] - dh[2]]))
        return C * n.mean(axis=1), v0 * (n @ n.T) / n.shape[1], n

    rng = np.random.default_rng(seed)
    xi = rng.standard_normal(nfit)
    z = rng.standard_normal((3, nfit))
    resid = np.inf
    for _ in range(iters):
        mu_new, Sig_new, _ = step(mu, Sig, xi, z)
        resid = max(np.max(np.abs(mu_new - mu)), np.max(np.abs(Sig_new - Sig)))
        mu = (1 - damp) * mu + damp * mu_new
        Sig = (1 - damp) * Sig + damp * Sig_new

    # --- one accurate pass at the converged fixed point ----------------------
    rng2 = np.random.default_rng(seed + 1)
    xi2 = rng2.standard_normal(nfinal)
    z2 = rng2.standard_normal((3, nfinal))
    _, _, n = step(mu, Sig, xi2, z2)
    dead_both = (n[0] <= 0) & (n[1] <= 0)
    E = dead_both.mean()
    R = (n[2][dead_both] > 0).mean() if dead_both.sum() > 50 else np.nan
    return E, R, (n[2] > 0).mean(), resid


# ----------------------------------------------------------------- comparison
def main():
    d = np.genfromtxt(OUT / "generic_competitive.tsv", delimiter="\t", names=True)
    d = d[d['n_fail'] / np.maximum(d['n_fail'] + d['n_species'], 1) < 0.05]
    d = d[d['n_loserboth'] >= 20]

    print("Self-consistent equations vs. simulated communities\n")
    print(f"{'S':>5}{'a':>8}"
          f"{'E theory':>11}{'E sim':>9}"
          f"{'R theory':>11}{'R sim':>9}{'residual':>11}")
    eE, eR = [], []
    for S in (16, 32, 64, 128):
        m = d['S'] == S
        if not m.any():
            continue
        r = d[m][np.argsort(d['a'][m])]
        pick = np.unique(np.linspace(0, len(r) - 1, 4).astype(int))
        for j in pick:
            a = r['a'][j]
            Esim = r['n_loserboth'][j] / r['n_species'][j]
            Rsim = r['n_rescued'][j] / r['n_loserboth'][j]
            Eth, Rth, _, res = solve(S, a)
            if np.isfinite(Rth):
                eE.append(abs(Eth - Esim)); eR.append(abs(Rth - Rsim))
            print(f"{S:>5}{a:>8.4f}{Eth:>11.3f}{Esim:>9.3f}{Rth:>11.3f}{Rsim:>9.3f}"
                  f"{res:>11.1e}")
    print(f"\nmean absolute error:  E {np.mean(eE):.3f}   R {np.mean(eR):.3f}")


def write_curve(path=None, sizes=(16, 32, 64, 128, 256), na=14):
    """Tabulate the theory over a grid of (S, a) so the plot script can read it."""
    path = path or (OUT / "theory_curve.tsv")
    with open(path, "w") as f:
        f.write("S\ta\tC\tE\tR\tsurv_switch\tresidual\n")
        for S in sizes:
            for a in np.geomspace(0.02, 0.35, na):
                E, R, sf, res = solve(S, a)
                f.write(f"{S}\t{a:.6f}\t{a*(S-1):.4f}\t{E:.6f}\t{R:.6f}"
                        f"\t{sf:.6f}\t{res:.3e}\n")
                f.flush()
            print(f"  S={S} done", flush=True)
    print(f"wrote {path}", flush=True)


if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1 and sys.argv[1] == "curve":
        write_curve()
    else:
        main()
