r"""Which partner environments work, and how the period should be split.

Environment 1 is held at the paper's (r, K, gamma) = (1, 1, 1.1) and r_2 = 4.
Every point of the plane is a candidate environment 2: its prey capacity K_2
across, and delta_2 = gamma_2 - K_2, its distance above the bifurcation line
gamma = K, up.  For each one we find

(a) the smallest switching rate that rescues the predator, over all duty cycles;
(b) the duty cycle that achieves it.

Blank means no switching rate and no duty cycle works.  The region is bounded by
K_2 = K_1, where the two capacities coincide and the prey stops oscillating, and
by K_2/r_2 = K_1/r_1, where the prey's fall earns exactly what its rise costs.
The dot marks the paper's pair.

Usage:  python plot_env_distance.py
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from scipy.optimize import brentq, minimize_scalar

from switching_pair import (E1_STD, leverage, max_swing, max_boost, lam,
                            lam_fast, alpha_c, best_duty, ceiling, style, save,
                            CK, CMAP_SEQ, CMAP_DIV)

E1 = E1_STD
R2 = 4.0

# the map
NK, ND = 240, 180
K2_LO, K2_HI = 1.004, 4.15
D2_LO, D2_HI = 0.0008, 0.36
NP, NBISECT = 121, 46
A_LO, A_HI = 1e-3, 1e3

# the separation cut used for the numbers printed at the end
K0, DELTA = 1.5, 0.1


def pair(D, delta=DELTA):
    """Two environments a distance delta above their bifurcations, K = K0 -+ D."""
    return ((E1[0], K0 - D, K0 - D + delta),
            (R2, K0 + D, K0 + D + delta))


def sep_max():
    """Separation at which the leverage C vanishes:  K_0 (r_2-r_1)/(r_2+r_1)."""
    return K0 * (R2 - E1[0]) / (R2 + E1[0])


def boost(D, p=None):
    """The deepest shortfall a pair at separation D can cover (fast switching)."""
    e1, e2 = pair(D, 0.0)                     # shortfalls zeroed: pure geometry
    if p is not None:
        return lam_fast(p, e1, e2)
    return ceiling(e1, e2)[0]


def build_map():
    """alpha_c and the duty cycle attaining it, over the (K_2, delta_2) plane.

    For each duty cycle, alpha_c is found per pixel by bisection in log alpha
    (lambda increases monotonically with alpha, so the root is unique); the
    bisection is vectorised over the whole plane, so the map costs seconds.  The
    minimum over duty cycles is then refined by fitting a parabola through the
    three grid points around it, which keeps p* smooth where alpha_c(p) is flat.
    """
    K2 = np.linspace(K2_LO, K2_HI, NK)
    D2 = np.linspace(D2_LO, D2_HI, ND)
    KK, DD = np.meshgrid(K2, D2, indexing='ij')
    e2 = (R2, KK, DD + KK)
    ps = np.linspace(2e-3, 1 - 2e-3, NP)
    AC = np.empty((NP,) + KK.shape)
    for i, q in enumerate(ps):
        works = lam(A_HI, q, E1, e2) > 0.0
        lo = np.full(KK.shape, np.log(A_LO))
        hi = np.full(KK.shape, np.log(A_HI))
        for _ in range(NBISECT):
            mid = 0.5 * (lo + hi)
            pos = lam(np.exp(mid), q, E1, e2) > 0.0
            hi = np.where(pos, mid, hi)
            lo = np.where(pos, lo, mid)
        AC[i] = np.where(works, np.exp(0.5 * (lo + hi)), np.inf)

    j = AC.argmin(axis=0)
    jj = j[None, ...]
    y1 = np.take_along_axis(AC, jj, 0)[0]
    y0 = np.take_along_axis(AC, np.clip(jj - 1, 0, NP - 1), 0)[0]
    y2 = np.take_along_axis(AC, np.clip(jj + 1, 0, NP - 1), 0)[0]
    dp = ps[1] - ps[0]
    with np.errstate(invalid='ignore'):        # inf - inf outside the region
        den = y0 - 2 * y1 + y2
        good = np.isfinite(den) & (den > 0)
        shift = np.where(good, 0.5 * dp * (y0 - y2) / np.where(good, den, 1.0),
                         0.0)
    pstar = np.clip(ps[j] + np.clip(shift, -dp, dp), 0.0, 1.0)

    ac = np.where(np.isfinite(y1), y1, np.nan)
    pstar = np.where(np.isfinite(y1), pstar, np.nan)
    return K2, D2, ac, pstar


def main():
    style()
    fig, (axA, axB) = plt.subplots(1, 2, figsize=(16.6, 6.4))

    K2, D2, ac, pstar = build_map()
    K2_wall = E1[1] / E1[0] * R2               # where the leverage C vanishes

    # the interior of the region spans roughly 0.01 to 5; clipping the levels to
    # that band (rather than to the divergence at the edge) is what gives the
    # left panel its contrast
    lv_a = np.geomspace(2e-2, 5.0, 25)
    lv_b = np.linspace(0.0, 1.0, 26)
    ticks_a = [0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0]
    ticks_b = [0.0, 0.25, 0.5, 0.75, 1.0]
    for ax, Z, lv, cmap, norm, lab, ext, tk in (
            (axA, ac, lv_a, CMAP_SEQ, LogNorm(lv_a[0], lv_a[-1]),
             r"critical switching rate  $\alpha_c$", 'both', ticks_a),
            (axB, pstar, lv_b, CMAP_DIV, None,
             r"optimum duty cycle  $p^\ast$", 'neither', ticks_b)):
        cf = ax.contourf(K2, D2, Z.T, levels=lv, cmap=cmap, norm=norm,
                         extend=ext)
        cf.set_edgecolor('face')               # no seams in the vector output
        ax.plot(2.0, 0.1, 'o', color='white', ms=13, mec=CK, mew=1.6, zorder=6)
        ax.set_xlim(1.0, 4.05)
        ax.set_ylim(0, D2_HI)
        ax.set_xlabel(r"$K_2$")
        ax.set_ylabel(r"$\gamma_2-K_2$")
        cb = fig.colorbar(cf, ax=ax, pad=0.02, ticks=tk)
        cb.set_label(lab, fontsize=24)
        cb.ax.tick_params(labelsize=19)
        cb.ax.set_yticklabels([f"{t:g}" for t in tk])

    fig.tight_layout(w_pad=3.0)
    save(fig, "env_distance", f"env_distance_r1_{E1[0]:g}_K1_{E1[1]:g}"
                              f"_g1_{E1[2]:g}_r2_{R2:g}")
    plt.close(fig)

    # ── the numbers quoted in math/asymmetric_switching_and_distance.md ──────
    Dmax = sep_max()
    D_lo = brentq(lambda D: boost(D) - DELTA, 0.05, 0.4)
    D_lo_sym = brentq(lambda D: boost(D, 0.5) - DELTA, 0.05, 0.4)
    D_hi = brentq(lambda D: boost(D) - DELTA, 0.6, Dmax - 1e-6)
    r = minimize_scalar(lambda D: best_duty(*pair(D))[1], bounds=(0.3, 0.8),
                        method='bounded', options=dict(xatol=1e-9))
    Dd = np.linspace(1e-4, Dmax, 4001)
    B = np.array([max_boost(*pair(D)) for D in Dd])
    print("=" * 78)
    print(f"useful region:  K_1 = {E1[1]:g} < K_2 < K_1 r_2/r_1 = {K2_wall:g}")
    print(f"separation cut K = {K0} -+ Delta, both shortfalls {DELTA}:")
    print(f"  usable separations: Delta in ({D_lo:.5f}, {D_hi:.5f})"
          f"   [at p=1/2 the lower edge is {D_lo_sym:.5f}];"
          f"  C = 0 at Delta = {Dmax:.4f}")
    print(f"  cheapest separation Delta* = {r.x:.5f}, alpha_c = {r.fun:.5f}"
          f"   (paper uses 0.5, alpha_c = {best_duty(*pair(0.5))[1]:.5f},"
          f" {100*(best_duty(*pair(0.5))[1]/r.fun - 1):.2f}% off the best)")
    print(f"  C ln(K2/K1) peaks at Delta = {Dd[np.argmax(B)]:.4f}"
          f" (value {B.max():.4f})")
    print(f"\n{'Delta':>6} {'K1':>5} {'K2':>5} {'C':>7} {'ln K2/K1':>9}"
          f" {'C lnK2/K1':>10} {'ac(1/2)':>9} {'ac(p*)':>8} {'p*':>6}"
          f" {'deepest':>8}")
    for D in (0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8):
        e1, e2 = pair(D)
        pb, ab = best_duty(e1, e2)
        print(f"{D:6.2f} {e1[1]:5.2f} {e2[1]:5.2f} {leverage(e1,e2):7.4f}"
              f" {max_swing(e1,e2):9.4f} {max_boost(e1,e2):10.4f}"
              f" {alpha_c(0.5,e1,e2):9.4f} {ab:8.4f} {pb:6.3f} {boost(D):8.4f}")


if __name__ == "__main__":
    main()
