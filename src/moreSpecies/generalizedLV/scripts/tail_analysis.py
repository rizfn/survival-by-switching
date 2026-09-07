r"""Where does the stretched exponential come from?

The measured failure share obeys 1-R = exp[-c(E) S^0.83] over S = 16..256.  An
exponent of 0.83 is a strange thing to find: it is not 1/2, not 1, and no obvious
mechanism produces it.  This script settles what it is.

The trick is that the self-consistent equations of theory_cavity.py have no upper
limit on S.  The community size enters only through C = a(S-1) and
v0 = C^2/[3(S-1)], so we can evaluate them at S = 10^5 -- far past anything that
can be simulated -- and simply look at the law instead of fitting one over the
factor of 16 the simulations cover.

Two things had to change to make that possible.

1.  The fixed-point iteration is done by EXACT QUADRATURE, not Monte Carlo.  Every
    quantity the iteration needs is a truncated-Gaussian moment.  The one-variable
    moments E[X+] and E[(X+)^2] are closed form; the cross moments E[X+ Y+] reduce
    to a single one-dimensional integral whose inner part is closed form.  The old
    sampled version carried ~0.4% noise in the mean load, which is harmless for R
    itself but destroys the tail, because the tail depends on
    q = (mean abundance)/(its spread), and dividing by a small spread amplifies
    any error in the mean.

2.  The tail probability is computed in LOG SPACE.  Writing the threshold as q
    standard deviations out and substituting z = -(q+t),

        P(X_F <= 0, ...) = exp(-q^2/2)/sqrt(2pi) * Int_0^inf e^{-qt-t^2/2} B(t) dt

    with B(t) an O(1) conditional probability.  The tiny number is carried by the
    explicit exp(-q^2/2), so 1-R stays accurate down to ~1e-300 instead of
    bottoming out at the 1e-6 a sampled calculation could reach.

Usage:  python tail_analysis.py           # the S sweep at matched harshness
        python tail_analysis.py check     # agreement with the sampled solver
"""

import numpy as np
from scipy.special import ndtr
from scipy.optimize import brentq
from pathlib import Path

from theory_cavity import one_environment, EG

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"

# Gauss-Legendre nodes on [0,1], used for every quadrature below
_GLX, _GLW = np.polynomial.legendre.leggauss(240)
_GLX = 0.5 * (_GLX + 1.0)
_GLW = 0.5 * _GLW
_ISQ2PI = 1.0 / np.sqrt(2.0 * np.pi)


def _pdf(x):
    return _ISQ2PI * np.exp(-0.5 * np.asarray(x) ** 2)


# ----------------------------------------------------- truncated normal moments
def _m1m2(m, s):
    """E[X+] and E[(X+)^2] for X ~ N(m, s^2), stable deep in the tail.

    Same asymptotic switch as theory_cavity._moments: below D = -12 the textbook
    formulas lose the answer to cancellation, so the Mills series is used.
    Vectorised over m; s may be scalar.
    """
    m = np.asarray(m, float)
    D = m / s
    Phi, phi = ndtr(D), _pdf(D)
    u = np.where(D < -12.0, -D, 1.0)          # dummy 1.0 keeps the unused branch finite
    n1 = np.where(D < -12.0,
                  s * phi * (1.0 / u**2 - 3.0 / u**4 + 15.0 / u**6),
                  m * Phi + s * phi)
    n2 = np.where(D < -12.0,
                  s * s * phi * (2.0 / u**3 - 12.0 / u**5 + 90.0 / u**7),
                  (m * m + s * s) * Phi + m * s * phi)
    return np.maximum(n1, 0.0), np.maximum(n2, 0.0)


def _cross(mX, sX, mY, sY, rho):
    """E[X+ Y+] for a bivariate normal, by one 1-D quadrature.

    Condition on X: given Z1 = z, Y is normal with mean mY + sY*rho*z and
    standard deviation sY*sqrt(1-rho^2), so the inner expectation E[Y+ | z] is the
    closed-form truncated mean.  What is left is

        E[X+ Y+] = Int_{-mX/sX}^{inf} phi(z) (mX + sX z) E[Y+ | z] dz

    integrated over the region where X itself is positive.
    """
    lo = -mX / sX
    hi = lo + 14.0
    z = lo + (hi - lo) * _GLX
    w = (hi - lo) * _GLW
    sc = sY * np.sqrt(max(1.0 - rho * rho, 1e-300))
    x = mX + sX * z
    inner = _m1m2(mY + sY * rho * z, sc)[0]
    return float(np.sum(w * _pdf(z) * np.maximum(x, 0.0) * inner))


# --------------------------------------------------------- the fixed point
def converge(S, a, eps=EG, iters=3000, damp=None, tol=1e-13, start=None):
    """Solve the self-consistent equations exactly.  Returns (mu, Sig, residual).

    mu  = mean of the three competitive loads (in A, in B, in the average)
    Sig = their 3x3 covariance

    With damp unset the iteration is retried at successively heavier damping
    until it actually settles.  This matters: at damp = 0.25 the map oscillates
    instead of converging and returns a point that is not a fixed point at all,
    with a plausible-looking E but a badly wrong tail.  Every result here is
    checked against the returned residual.
    """
    if damp is None:
        for d in (0.1, 0.04, 0.015, 0.005):
            mu, Sig, r = converge(S, a, eps, iters, d, tol, start)
            if np.isfinite(r) and r < tol:
                return mu, Sig, r
        return mu, Sig, r
    C = a * (S - 1.0)
    v0 = (a * a / 3.0) * (S - 1.0)

    if start is not None:
        mu, Sig = start[0].copy(), start[1].copy()
    else:
        # A deliberately crude starting point: if every species had the same
        # abundance n, then n = 1 - C n, so n = 1/(1+C).  Using one_environment
        # here instead is tempting but overflows once v0 gets large, and the
        # damped iteration finds the fixed point from this guess just as well.
        n1 = 1.0 / (1.0 + C)
        mu = C * np.array([n1, n1, n1])
        sd = np.sqrt(v0) * n1 * np.ones(3)
        Sig = 0.9 * np.outer(sd, sd) + 0.1 * np.diag(sd**2)

    resid = np.inf
    for _ in range(iters):
        mX, V = _abundance_moments(mu, Sig, eps)
        sd = np.sqrt(np.maximum(np.diag(V), 1e-300))

        m1 = np.empty(3)
        Snew = np.empty((3, 3))
        for i in range(3):
            n1, n2 = _m1m2(mX[i], sd[i])
            m1[i] = float(n1)
            Snew[i, i] = v0 * float(n2)
        for i, j in ((0, 1), (0, 2), (1, 2)):
            r = V[i, j] / (sd[i] * sd[j])
            r = min(max(r, -0.999999), 0.999999)
            val = v0 * _cross(mX[i], sd[i], mX[j], sd[j], r)
            Snew[i, j] = Snew[j, i] = val

        mu_new = C * m1
        resid = max(np.max(np.abs(mu_new - mu)), np.max(np.abs(Snew - Sig)))
        mu = (1 - damp) * mu + damp * mu_new
        Sig = (1 - damp) * Sig + damp * Snew
        if resid < tol:
            break
    return mu, Sig, resid


def _abundance_moments(mu, Sig, eps):
    """Mean vector and covariance of the three abundances BEFORE truncation.

    X_A = 1 + eps*xi - h_A,   X_B = 1 - eps*xi - h_B,   X_F = 1 - h_bar

    The species' own environmental character xi is independent of the loads it
    feels, so it adds eps^2 to each fixed-environment variance and subtracts eps^2
    from their covariance (it pushes A up exactly when it pushes B down).
    """
    mX = np.array([1.0 - mu[0], 1.0 - mu[1], 1.0 - mu[2]])
    V = np.array([
        [Sig[0, 0] + eps * eps, Sig[0, 1] - eps * eps, Sig[0, 2]],
        [Sig[0, 1] - eps * eps, Sig[1, 1] + eps * eps, Sig[1, 2]],
        [Sig[0, 2],             Sig[1, 2],             Sig[2, 2]]])
    return mX, V


# ------------------------------------------------------------ tail probabilities
def _bvn_cdf(h, k, rho):
    """P(Z1 <= h, Z2 <= k) for standard bivariate normals, vectorised over h,k."""
    h = np.atleast_1d(np.asarray(h, float))
    k = np.atleast_1d(np.asarray(k, float))
    lo = np.minimum(-10.0, h - 8.0)
    y = lo[:, None] + (h - lo)[:, None] * _GLX[None, :]
    w = (h - lo)[:, None] * _GLW[None, :]
    sc = np.sqrt(max(1.0 - rho * rho, 1e-300))
    return np.sum(w * _pdf(y) * ndtr((k[:, None] - rho * y) / sc), axis=1)


def exact_E_and_logfail(mu, Sig, eps=EG):
    """Returns (E, log(1-R), q).

    E     = P(dead in A and dead in B)
    1-R   = P(also dead in the averaged environment | dead in both)
    q     = how many standard deviations the averaged-environment abundance sits
            above zero.  This is the number that controls the whole tail.
    """
    mX, V = _abundance_moments(mu, Sig, eps)
    sd = np.sqrt(np.diag(V))

    # --- E: a plain bivariate normal probability -----------------------------
    hA, hB = -mX[0] / sd[0], -mX[1] / sd[1]
    rAB = V[0, 1] / (sd[0] * sd[1])
    E = float(_bvn_cdf(hA, hB, rAB)[0])

    # --- the conditional law of (X_A, X_B) given X_F -------------------------
    # the conditional covariance does not depend on the value conditioned on, so
    # the correlation below is computed once
    c = np.array([V[0, 2], V[1, 2]])
    Vc = V[:2, :2] - np.outer(c, c) / V[2, 2]
    sdc = np.sqrt(np.maximum(np.diag(Vc), 1e-300))
    rc = Vc[0, 1] / (sdc[0] * sdc[1])
    rc = min(max(rc, -0.999999), 0.999999)

    q = mX[2] / sd[2]                      # threshold in standard deviations

    # --- the tail integral, with the small factor pulled out -----------------
    # z = -(q + t) runs over the region where the averaged environment also kills
    span = 14.0 if q < 1.0 else min(14.0, 60.0 / q)
    t = span * _GLX
    wt = span * _GLW
    zf = -(q + t)
    condm = mX[:2][None, :] + np.outer(zf, c) / sd[2]
    hh = (0.0 - condm[:, 0]) / sdc[0]
    kk = (0.0 - condm[:, 1]) / sdc[1]
    B = _bvn_cdf(hh, kk, rc)
    I = float(np.sum(wt * np.exp(-q * t - 0.5 * t * t) * B))

    if I <= 0.0 or E <= 0.0:
        return E, -np.inf, q
    logfail = -0.5 * q * q - 0.5 * np.log(2 * np.pi) + np.log(I) - np.log(E)
    return E, logfail, q


# --------------------------------------------------- matched-harshness sweep
def a_for_E(S, Etarget, eps=EG, Clo=1.0, Chi=25.0):
    """Find the competition strength that makes a community of S species
    eliminate exactly Etarget of them in both environments.

    The search is over the TOTAL competition C = a(S-1) rather than over a
    itself.  At matched harshness C stays in a narrow range while a falls like
    1/S, so a fixed bracket in a would either miss the root or run the solver at
    absurd interaction strengths.
    """
    cache = {}

    def f(C):
        a = C / (S - 1.0)
        mu, Sig, r = converge(S, a, eps)
        if mu is None or not np.isfinite(r) or r > 1e-11:
            return np.nan
        E, lf, q = exact_E_and_logfail(mu, Sig, eps)
        cache[C] = (E, lf, q, mu, Sig, a)
        return E - Etarget

    C = brentq(f, Clo, Chi, xtol=1e-12, rtol=1e-14)
    E, lf, q, mu, Sig, a = cache[C]
    return a, (E, lf, q, mu, Sig)


def sweep(Etarget=0.10, sizes=None, eps=EG):
    if sizes is None:
        sizes = np.unique(np.round(np.geomspace(16, 200_000, 26)).astype(int))
    rows = []
    for S in sizes:
        a, (E, lf, q, mu, Sig) = a_for_E(S, Etarget, eps)
        rows.append((S, a, a * (S - 1), E, lf, q))
        print(f"  S={S:>7d}  a={a:.6f}  C={a*(S-1):7.3f}  E={E:.4f}  "
              f"q={q:8.4f}  -ln(1-R)={-lf:12.5f}", flush=True)
    return np.array(rows)


def report(rows, Etarget):
    S = rows[:, 0]
    y = -rows[:, 4]                     # -ln(1-R)
    q = rows[:, 5]

    print(f"\n=== local exponent, harshness E = {Etarget} ===")
    print("  p_eff = d ln[-ln(1-R)] / d ln S, measured between neighbouring sizes")
    print(f"\n{'S range':>20}{'p_eff':>10}{'q/sqrt(S)':>12}{'-ln(1-R)':>14}")
    for i in range(len(S) - 1):
        p = (np.log(y[i + 1]) - np.log(y[i])) / (np.log(S[i + 1]) - np.log(S[i]))
        print(f"{int(S[i]):>9d}-{int(S[i+1]):<10d}{p:>10.3f}"
              f"{q[i]/np.sqrt(S[i]):>12.5f}{y[i]:>14.4f}")

    # the two candidate laws, fitted on the range the SIMULATIONS cover
    m = S <= 256
    print("\n=== fitted on S <= 256 (the simulated range), extrapolated up ===")
    p_sim = np.polyfit(np.log(S[m]), np.log(y[m]), 1)[0]
    print(f"  stretched exponential   1-R = exp(-c S^p)     -> p = {p_sim:.3f}")
    b2 = np.polyfit(S[m], y[m], 1)[0]
    print(f"  Gaussian tail           -ln(1-R) ~ b^2 S/2    -> slope = {b2:.5f}")
    print(f"\n{'S':>9}{'measured':>14}{'stretched':>14}{'Gaussian':>14}")
    cs = np.exp(np.polyfit(np.log(S[m]), np.log(y[m]), 1)[1])
    ga = np.polyfit(S[m], y[m], 1)
    for i in range(len(S)):
        if S[i] < 256:
            continue
        print(f"{int(S[i]):>9d}{y[i]:>14.3f}{cs*S[i]**p_sim:>14.3f}"
              f"{ga[0]*S[i]+ga[1]:>14.3f}")


def check():
    """Does the exact solver agree with the sampled one it replaces?"""
    from theory_cavity import solve
    print(f"{'S':>5}{'a':>10}{'E exact':>10}{'E sampled':>11}"
          f"{'1-R exact':>12}{'1-R sampled':>13}")
    for S, a in ((32, 0.116406), (64, 0.0975), (128, 0.0677), (16, 0.2430)):
        mu, Sig, res = converge(S, a)
        E, lf, q = exact_E_and_logfail(mu, Sig)
        Es, Rs, _, _ = solve(S, a)
        print(f"{S:>5}{a:>10.5f}{E:>10.4f}{Es:>11.4f}"
              f"{np.exp(lf):>12.4f}{1-Rs:>13.4f}")


if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1 and sys.argv[1] == "check":
        check()
    else:
        Etarget = float(sys.argv[1]) if len(sys.argv) > 1 else 0.10
        rows = sweep(Etarget)
        np.savetxt(OUT / f"tail_sweep_E{Etarget:g}.tsv", rows, delimiter="\t",
                   header="S\ta\tC\tE\tlog1mR\tq", comments="")
        report(rows, Etarget)
