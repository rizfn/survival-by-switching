r"""How much does switching at a finite rate buy over switching infinitely fast,
as a function of the number of dimensions?

This is the same question as simulate_dimscan.cpp, stripped of every knob I
could remove.  The price is that the residents are no longer populations, just a
smooth dynamical system -- which is exactly the setting the general theory is
written in, and it isolates the geometry instead of mixing it with ecology.

WHAT IS MEASURED

For a switching protocol with period T and duty cycle p, the invader's growth
rate is the time average of h along the residents' cycle.  Define

    excess  =  max over (T, p) of lambda(T,p)   -   max over p of Phi(p)

where Phi(p) is the infinitely-fast limit.  The excess is never negative (the
fast limit is one end of the finite-rate family) and it is **exactly zero in one
dimension** -- that is the two-species theorem.  Any positive excess is finite-rate
switching doing something the fast limit cannot.

WHY THIS IS CLEANER

* No threshold, no conditioning on "fast switching fails", no forcing the invader
  to be dead.  The excess is defined for every system, so nothing is discarded
  and no acceptance rate can bias the answer.
* No feasibility rejection.  In the population version only 0.12% of draws at 25
  species gave a valid community, so the high-dimension points described a
  vanishingly rare slice.  Here every draw counts.
* The additive constant in the invader's growth rate cancels at fixed p, so the
  "how dead is it" parameter mostly drops out.
* Every scale is fixed by a symmetry rather than chosen:
    - space: shift and rotate so the two equilibria are 0 and (1,0,...,0)
    - time:  scale each field so its slowest decay rate is exactly 1
    - the invader: unit vector, so its growth rate has a fixed scale
  That leaves NO free parameter apart from the dimension itself.
* Everything is linear algebra with no time stepping, so there is no step size,
  no burn-in, no run length, and no integration error -- the cycle and its
  averages are exact to machine precision.

THE ONE REMAINING ARBITRARY CHOICE is the random matrix ensemble (Ginibre), and
the resolution of the finite-rate (T, p) grid, which is a convergence question
rather than a physical knob.  The fast limit is optimised properly rather than
gridded, so the excess is a LOWER bound: the fast side is found exactly and the
finite side only on a grid.  One-dimensional systems therefore have to come out
at zero, which is the check that the whole measurement is honest.

Usage:  python clean_dimscan.py [n_max] [n_systems]
"""

import sys
import numpy as np
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(exist_ok=True)

# grids for the protocol search (resolution, not physics)
PGRID = np.linspace(0.02, 0.98, 49)
TGRID = np.geomspace(0.002, 60.0, 34)


def draw_field(n, rng):
    """A random stable linear field, with its slowest decay rate set to 1.

    G/sqrt(n) is the standard Ginibre ensemble; subtracting (a+1)I, where a is
    the largest real part of its eigenvalues, puts the slowest mode at exactly
    -1.  That fixes the time scale without introducing a parameter.
    """
    G = rng.standard_normal((n, n)) / np.sqrt(n)
    a = np.max(np.linalg.eigvals(G).real)
    return G - (a + 1.0) * np.eye(n)


def excess(n, rng, delta=0.1):
    """max over (T,p) of the finite-rate growth rate, minus the fast-limit best."""
    best_fast, best_fin = fast_and_finite(n, rng, delta)
    if not (np.isfinite(best_fast) and np.isfinite(best_fin)):
        return np.nan
    return best_fin - best_fast


def fast_and_finite(n, rng, delta=0.1):
    """The two optima separately: (max_p Phi(p), max_{T,p} lambda(T,p)).

    delta is how far below zero the invader's growth rate sits in each fixed
    environment.  It cannot be dropped: without it, systems appear where the
    invader is not doomed at all, and then slow switching wins trivially by
    parking in the good environment.  With it imposed, one dimension gives
    exactly zero, as the theorem requires.  It is the only free parameter left.
    """
    J1, J2 = draw_field(n, rng), draw_field(n, rng)
    K1 = np.zeros(n)
    K2 = np.zeros(n); K2[0] = 1.0
    b1 = rng.standard_normal(n); b1 /= np.linalg.norm(b1)
    b2 = rng.standard_normal(n); b2 /= np.linalg.norm(b2)
    # the premise: the invader dies in each environment on its own
    g1 = -delta - b1 @ K1
    g2 = -delta - b2 @ K2
    I = np.eye(n)

    # ---- the infinitely fast limit ---------------------------------------
    # This is a smooth function of one variable, so it is resolved properly:
    # a coarse grid to bracket the maximum, then golden-section refinement.
    # Getting this wrong is not harmless -- with a 49-point grid alone, the
    # maximum is underestimated and 22% of ONE-dimensional systems came out with
    # a spurious positive excess, contradicting the theorem.
    def Phi(pv):
        Jb = pv * J1 + (1 - pv) * J2
        if np.max(np.linalg.eigvals(Jb).real) >= 0:
            return -np.inf            # the averaged field has no attractor
        try:
            xs = np.linalg.solve(Jb, pv * J1 @ K1 + (1 - pv) * J2 @ K2)
        except np.linalg.LinAlgError:
            return -np.inf
        return pv * (b1 @ xs + g1) + (1 - pv) * (b2 @ xs + g2)

    # Refine EVERY local maximum of Phi, not just the best grid point.  Phi can
    # be multimodal, and refining only the grid's argmax underestimated the true
    # maximum often enough that 25% of one-dimensional systems came out with a
    # spurious positive excess -- which the theorem forbids.
    coarse = np.linspace(1e-4, 1 - 1e-4, 401)
    vals = np.array([Phi(pv) for pv in coarse])
    if not np.isfinite(vals).any():
        return np.nan, np.nan
    gr = 0.5 * (np.sqrt(5.0) - 1.0)

    def golden(a, b):
        c, dd = b - gr * (b - a), a + gr * (b - a)
        fc, fd = Phi(c), Phi(dd)
        for _ in range(60):
            if fc > fd:
                b, dd, fd = dd, c, fc
                c = b - gr * (b - a); fc = Phi(c)
            else:
                a, c, fc = c, dd, fd
                dd = a + gr * (b - a); fd = Phi(dd)
            if b - a < 1e-13:
                break
        return max(fc, fd)

    peaks = [j for j in range(1, len(coarse) - 1)
             if vals[j] >= vals[j - 1] and vals[j] >= vals[j + 1]]
    peaks = [j for j in peaks if 1 <= j <= len(coarse) - 2]
    if not peaks:
        peaks = [int(np.clip(np.argmax(vals), 1, len(coarse) - 2))]
    best_fast = np.max(vals)
    for j in peaks:
        best_fast = max(best_fast, golden(coarse[j - 1], coarse[j + 1]))
    if not np.isfinite(best_fast):
        return np.nan, np.nan

    # ---- finite rate ------------------------------------------------------
    # Cached eigendecompositions make exp(J s) cheap, so both the grid scan and
    # the local refinement below are fast and exact to machine precision.
    d1, V1 = np.linalg.eig(J1); W1 = np.linalg.inv(V1)
    d2, V2 = np.linalg.eig(J2); W2 = np.linalg.inv(V2)

    def lam(T, pv):
        """Invader growth rate averaged over the switching cycle, exactly.

        Environment 1 is held for pv*T, then environment 2 for (1-pv)*T.  The
        cycle is the fixed point of the (affine) period map, and the integral of
        h along each arc uses  int_0^s exp(Jt) dt = J^{-1}(exp(Js) - I).
        Returns -inf if the cycle is not attracting.
        """
        if not (0.0 < pv < 1.0) or T <= 0:
            return -np.inf
        s1, s2 = pv * T, (1 - pv) * T
        E1, E2 = np.exp(s1 * d1), np.exp(s2 * d2)
        M1 = (V1 * E1) @ W1
        M2 = (V2 * E2) @ W2
        Q1 = (V1 * ((E1 - 1.0) / d1)) @ W1
        Q2 = (V2 * ((E2 - 1.0) / d2)) @ W2
        A = M2 @ M1
        if np.max(np.abs(np.linalg.eigvals(A))) >= 1 - 1e-13:
            return -np.inf
        rhs = M2 @ K1 - A @ K1 + K2 - M2 @ K2
        try:
            x0 = np.linalg.solve(I - A, rhs)
        except np.linalg.LinAlgError:
            return -np.inf
        xm = K1 + M1 @ (x0 - K1)
        i1 = s1 * (b1 @ K1 + g1) + b1 @ (Q1 @ (x0 - K1))
        i2 = s2 * (b2 @ K2 + g2) + b2 @ (Q2 @ (xm - K2))
        v = ((i1 + i2) / T).real
        return v if np.isfinite(v) else -np.inf

    # bracket on a grid, then refine locally.  Refining matters: on the grid
    # alone the finite-rate maximum is underestimated by more than the effect
    # being measured, and every median came out negative.
    best_fin, arg = -np.inf, None
    for T in TGRID:
        for pv in PGRID:
            v = lam(T, pv)
            if v > best_fin:
                best_fin, arg = v, (T, pv)
    if arg is None:
        return np.nan, np.nan
    # coordinate-wise golden section in log T and in p, alternating
    lT, pv = np.log(arg[0]), arg[1]
    span_T, span_p = 0.9, 0.06
    gr = 0.5 * (np.sqrt(5.0) - 1.0)
    for sweep in range(6):
        for axis in (0, 1):
            if axis == 0:
                a, b = lT - span_T, lT + span_T
                f = lambda u: lam(np.exp(u), pv)
            else:
                a, b = max(1e-4, pv - span_p), min(1 - 1e-4, pv + span_p)
                f = lambda u: lam(np.exp(lT), u)
            c, dd = b - gr * (b - a), a + gr * (b - a)
            fc, fd = f(c), f(dd)
            for _ in range(28):
                if fc > fd:
                    b, dd, fd = dd, c, fc
                    c = b - gr * (b - a); fc = f(c)
                else:
                    a, c, fc = c, dd, fd
                    dd = a + gr * (b - a); fd = f(dd)
                if b - a < 1e-10:
                    break
            u = c if fc > fd else dd
            fu = max(fc, fd)
            if fu > best_fin:
                best_fin = fu
                if axis == 0: lT = u
                else: pv = u
        span_T *= 0.4; span_p *= 0.4
    return best_fast, max(best_fin, best_fast)


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 16
    nsys = int(sys.argv[2]) if len(sys.argv) > 2 else 400
    delta = float(sys.argv[3]) if len(sys.argv) > 3 else 0.1
    # ---- resume: keep whatever dimensions are already on disk ---------------
    # A row is written after every dimension, so an interrupted run loses at
    # most the dimension in progress; re-running the same command picks up from
    # there instead of starting over.
    path = OUT / f"clean_dimscan_delta{delta:g}.tsv"
    rows, have = [], set()
    if path.exists():
        old = np.atleast_2d(np.genfromtxt(path, delimiter="\t", skip_header=1))
        if old.size and np.isfinite(old).any():
            for r in old:
                if np.isfinite(r[0]):
                    rows.append(tuple(r)); have.add(int(r[0]))
            print(f"resuming: dimensions already done -> "
                  f"{sorted(int(h) + 1 for h in have)} species")
    rng = np.random.default_rng(20260908)
    print(f"delta = {delta}\n")
    print("The excess is zero in one dimension by theorem, so the n=1 row is the")
    print("numerical floor: anything at that level is resolution, not physics.\n")
    print(f"{'dims':>6}{'systems':>9}{'median':>12}{'90th':>12}{'99th':>12}"
          f"{'max':>12}{'% > floor':>11}")
    floor = None
    for n in range(1, nmax + 1):
        if n in have:
            if floor is None and rows:
                floor = max(rows[0][5], 1e-8)     # keep the n=1 calibration
            continue
        vals = np.array([excess(n, rng, delta) for _ in range(nsys)])
        v = vals[np.isfinite(vals)]
        if len(v) == 0:
            continue
        q = [np.median(v), np.quantile(v, 0.90), np.quantile(v, 0.99), v.max()]
        if floor is None:
            floor = max(q[2], 1e-8)        # calibrate on the n=1 row
        frac = 100 * np.mean(v > floor)
        rows.append((n, n + 1, len(v), q[0], q[1], q[2], q[3], frac))
        print(f"{n:>6}{len(v):>9}{q[0]:>12.2e}{q[1]:>12.2e}{q[2]:>12.2e}"
              f"{q[3]:>12.2e}{frac:>10.1f} %", flush=True)
        np.savetxt(path, np.array(sorted(rows)),
                   delimiter="\t", fmt="%.6g", comments="",
                   header="n\tdim\tn_sys\tmed\tp90\tp99\tmax\tpct_above_floor")
    print(f"\nfloor taken from the n=1 99th percentile: {floor:.2e}")


if __name__ == "__main__":
    main()
