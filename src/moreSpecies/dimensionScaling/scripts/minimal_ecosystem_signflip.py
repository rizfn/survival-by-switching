r"""The same minimal ecosystem, but the invader gains in BOTH environments --
in opposite halves of the resource axis.  One parameter fewer.

    xdot = x (r_E - x - y - z)              resource
    ydot = y (x - m)                        resident consumer, dies at rate m
    zdot = z (sigma_E (x - m) - delta)      invader, sigma_1 = +1, sigma_2 = -1

    r_E = 1 +- eps

Written out, the invader is

    env 1:  zdot = z ( x - (m + delta) )     eats the resource
    env 2:  zdot = z ( (m - delta) - x )     the resource suppresses it

so its break-even resource levels straddle the resident's own R* = m:

    R*_1 = m + delta        needs the resource ABOVE m
    R*_2 = m - delta        needs the resource BELOW m

The residents are untouched, so everything proved for the one-sided model still
holds: x* = m in both environments and at every duty cycle, <x> = m exactly on
any cycle, and hence

    Phi(p) = -delta  for every p,        lambda = Cov(sigma, x) - delta.

The coupling contrast is now maximal (c_1 - c_2 = 2 instead of 2 kappa), so
kappa disappears and the threshold doubles:

    rescued  <=>  delta < max Cov = 8 eps / pi^2 = 0.8106 eps    (eps <~ m)

with the extra requirement delta < m, or environment 2's window x < m - delta
would ask for a negative resource.  Three parameters: eps, m, delta.

Because lambda differs from the one-sided model only by the constant factor on
Cov, the optimal protocol (T*, p*) is IDENTICAL -- it is a property of the
resident pair alone.

Usage:  python minimal_ecosystem_signflip.py
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.colors import TwoSlopeNorm
from pathlib import Path

from minimal_ecosystem import (cycle, lam_grid, trajectory, G_closed,
                               T_resonance, _arc, _golden, style, save,
                               alpha_of, T_of, C1, C2, CZ, CZ_MID, CZ_LT,
                               CREF, CK)

HERE = Path(__file__).resolve().parent
PLOTS = HERE.parent / "plots" / "minimalEcosystem"
PLOTS.mkdir(parents=True, exist_ok=True)

EPS = 0.2          # environmental swing in the resource's growth rate
M = 0.25           # resident consumer's death rate  = the resource's R*
DELTA = 0.1        # how badly the invader loses in either environment


def lam_direct(T, p, x0, y0, npts=200000):
    """lambda by integrating d ln(z)/dt = sigma_E (x - m) - delta on the cycle."""
    acc = 0.0
    x, y = x0, y0
    for E, dwell in ((0, p * T), (1, (1 - p) * T)):
        if dwell <= 0:
            continue
        r = 1 + EPS if E == 0 else 1 - EPS
        s = 1.0 if E == 0 else -1.0
        n = max(2, int(npts * dwell / T))
        x, y, Ix = _arc(x, y, r, M, dwell, n)
        acc += s * (Ix - M * dwell) - DELTA * dwell
    return acc / T


def verify():
    print("=" * 74)
    print(f"eps={EPS}  m={M}  delta={DELTA}   (sign-flipping invader)")
    print(f"invader: env 1  zdot = z (x - {M+DELTA:.4g}),"
          f"   env 2  zdot = z ({M-DELTA:.4g} - x)")
    print(f"break-even levels: R*_1 = {M+DELTA:.4f} > m = {M}"
          f" > R*_2 = {M-DELTA:.4f}   (needs delta < m)")
    print(f"resonance prediction: max Cov = 8 eps/pi^2 = {8*EPS/np.pi**2:.5f}"
          f"  =>  rescued if delta < {8*EPS/np.pi**2:.5f}")

    print("\n(1) lambda = Cov(sigma,x) - delta, against direct integration:")
    for T in (2.0, 8.0, 16.0, 60.0):
        for p in (0.4, 0.5):
            cov, err, x0, y0 = cycle(T, p, M, EPS)
            lam = cov - DELTA
            print(f"   T={T:6.1f} p={p:.2f} | <x>-m={err:+.1e} | Cov={cov:+.6f}"
                  f" | lambda={lam:+.6f} | direct={lam_direct(T,p,x0,y0):+.6f}")

    print("\n(2) the fast limit, at every duty cycle:")
    for p in (0.0, 0.25, 0.5, 0.75, 1.0):
        # x* = m for every p, so h_E(x*) = -delta in both environments
        print(f"   p={p:.2f}  xbar* = {M:.6f}   Phi = "
              f"{p*(1*(M-M)-DELTA) + (1-p)*(-1*(M-M)-DELTA):+.10f}")


def main():
    verify()
    style()

    alphas = np.geomspace(5e-3, 2.0, 140)
    Ts = T_of(alphas)
    ps = np.linspace(0.02, 0.98, 97)
    L = lam_grid(Ts, ps, M, EPS, 1.0, DELTA)          # kappa = 1
    i, j = np.unravel_index(np.nanargmax(L), L.shape)
    Tstar, pstar = Ts[i], ps[j]
    for _ in range(6):
        Tstar = _golden(lambda t: cycle(t, pstar, M, EPS)[0] - DELTA,
                        Tstar / 1.6, Tstar * 1.6, log=True)
        pstar = _golden(lambda q: cycle(Tstar, q, M, EPS)[0] - DELTA,
                        max(0.01, pstar - 0.12), min(0.99, pstar + 0.12))
    cov, err, x0, y0 = cycle(Tstar, pstar, M, EPS)
    lam = cov - DELTA
    print("\n" + "=" * 74)
    print(f"best cycle: alpha* = {alpha_of(Tstar):.5f} (T* = {Tstar:.4f}),"
          f" p* = {pstar:.4f}"
          f"   (alpha*/alpha_0 = {alpha_of(Tstar)/alpha_of(T_resonance(M)):.3f},"
          f" alpha_0 = {alpha_of(T_resonance(M)):.5f})")
    print(f"   Cov(sigma,x) = {cov:.6f}   lambda = {lam:+.6f}"
          f"   (fast limit {-DELTA:+.3f} at every p)")
    print(f"   rescued exactly when delta < {cov:.5f}"
          f"   [8 eps/pi^2 = {8*EPS/np.pi**2:.5f}]")

    t, xs, ys, es = trajectory(Tstar, pstar, M, EPS, x0, y0, ncyc=3)
    print(f"   populations on the cycle: x in [{xs.min():.4f}, {xs.max():.4f}],"
          f"  y in [{ys.min():.4f}, {ys.max():.4f}]")
    R1, R2 = M + DELTA, M - DELTA
    ss = np.where(es == 0, 1.0, -1.0)
    h = ss * (xs - M) - DELTA
    lnz = np.concatenate(([0.0], np.cumsum(
        0.5 * (h[1:] + h[:-1]) * np.diff(t))))
    print(f"   drift of ln z: {lnz[-1]/t[-1]:+.6f}  (lambda = {lam:+.6f})")
    print(f"   fraction of the cycle the invader is growing: "
          f"{np.mean(h > 0):.3f}")

    fig, ax = plt.subplots(2, 2, figsize=(17.0, 13.5))
    (axA, axB), (axC, axD) = ax

    # ---- (a) phase plane, two opposite gain regions ---------------------
    xhi = xs.max() * 1.12
    axA.axvspan(R1, xhi, color=C1, alpha=0.12, lw=0)
    axA.axvspan(0, R2, color=C2, alpha=0.12, lw=0)
    axA.axvline(R1, color=C1, lw=2.0)
    axA.axvline(R2, color=C2, lw=2.0)
    seg = np.linspace(1 - EPS - M, 1 + EPS - M, 50)
    axA.plot(np.full_like(seg, M), seg, '--', color=CK, lw=3.2, zorder=4)
    for E, col in ((0, C1), (1, C2)):
        k = es == E
        axA.plot(np.where(k, xs, np.nan), np.where(k, ys, np.nan),
                 '-', color=col, lw=2.8, zorder=5)
    axA.plot(M, 1 + EPS - M, 'o', color=C1, ms=13, mec=CK, mew=1.5, zorder=6)
    axA.plot(M, 1 - EPS - M, 'o', color=C2, ms=13, mec=CK, mew=1.5, zorder=6)
    axA.annotate(r"$m-\delta$", (R2, 1.0), xycoords=('data', 'axes fraction'),
                 xytext=(-60, -34), textcoords='offset points',
                 fontsize=20, color=C2)
    axA.annotate(r"$m+\delta$", (R1, 1.0), xycoords=('data', 'axes fraction'),
                 xytext=(8, -34), textcoords='offset points',
                 fontsize=20, color=C1)
    axA.annotate(r"$x=m$", (M, 1.0), xycoords=('data', 'axes fraction'),
                 xytext=(-32, -80), textcoords='offset points', fontsize=20)
    k1 = np.where(es == 0)[0]; k2 = np.where(es == 1)[0]
    a1 = k1[np.argmax(xs[k1])]; a2 = k2[np.argmin(xs[k2])]
    axA.annotate("E1", (xs[a1], ys[a1]), xytext=(-52, 6),
                 textcoords='offset points', fontsize=22, color=C1)
    axA.annotate("E2", (xs[a2], ys[a2]), xytext=(10, 4),
                 textcoords='offset points', fontsize=22, color=C2)
    axA.set_xlim(0, xhi)
    axA.set_ylim(0, max(ys.max() * 1.12, 1 + EPS - M + 0.15))
    axA.set_xlabel(r"population of  $x$")
    axA.set_ylabel(r"population of  $y$")
    axA.text(-0.15, 1.02, "(a)", transform=axA.transAxes, fontsize=26)
    axA.legend(handles=[
        Line2D([], [], color=CK, ls='--', lw=3.2,
               label=r"every fast-switching state"),
        Patch(facecolor=C1, alpha=0.12, edgecolor=C1,
              label=r"gains in E1 ($x>m+\delta$)"),
        Patch(facecolor=C2, alpha=0.12, edgecolor=C2,
              label=r"gains in E2 ($x<m-\delta$)"),
    ], frameon=False, loc='lower right', fontsize=15, labelspacing=0.25,
        handlelength=1.5, borderpad=0.2)

    # ---- (b) x in time, against both thresholds -------------------------
    ytop = xs.max() * 1.20
    sw = np.where(np.diff(es) != 0)[0]
    edges = np.concatenate(([0], sw + 1, [len(t) - 1]))
    for a, b in zip(edges[:-1], edges[1:]):
        axB.axvspan(t[a], t[b], ymin=0.93, ymax=1.0,
                    color=C1 if es[a] == 0 else C2, lw=0, zorder=7)
    for a, b, lab in ((edges[0], edges[1], "E1"), (edges[1], edges[2], "E2")):
        axB.text(0.5 * (t[a] + t[b]), 0.965, lab, ha='center', va='center',
                 fontsize=18, color='white', zorder=8,
                 transform=axB.get_xaxis_transform())
    axB.plot(t, xs, '-', color=CK, lw=3.0, zorder=5)
    axB.axhline(R1, color=C1, lw=2.2)
    axB.axhline(R2, color=C2, lw=2.2)
    # ribbon along the bottom marking where the invader is actually growing
    top = 0.035 * ytop
    axB.fill_between(t, 0, top, where=h > 0, color=CZ, alpha=0.85, lw=0,
                     zorder=6)
    axB.annotate("invader growing", (t[0], top), xytext=(6, 6),
                 textcoords='offset points', fontsize=18, color=CZ)
    axB.annotate(r"$m+\delta$", (t[0], R1), xytext=(6, 4),
                 textcoords='offset points', fontsize=21, color=C1)
    axB.annotate(r"$m-\delta$", (t[0], R2), xytext=(6, 4),
                 textcoords='offset points', fontsize=21, color=C2)
    axB.set_xlim(t[0], t[-1])
    axB.set_ylim(0, ytop)
    axB.set_xlabel(r"time  $t$")
    axB.set_ylabel(r"population of  $x$")
    axB.text(-0.15, 1.02, "(b)", transform=axB.transAxes, fontsize=26)
    axB2 = axB.twinx()
    axB2.plot(t, lnz, '-', color=CZ, lw=2.8, zorder=6)
    axB2.set_ylabel(r"invader  $\ln z$", color=CZ)
    axB2.tick_params(axis='y', colors=CZ, labelsize=21, direction='in')
    axB2.set_ylim(min(lnz.min() * 1.1, -0.05), max(lnz.max() * 2.4, 0.1))
    axB2.spines['right'].set_color(CZ)

    # ---- (c) lambda against the switching rate --------------------------
    for q, ls, col, lw in ((0.1, ':', CZ_LT, 2.6),
                           (0.4, '-', CZ, 3.0),
                           (0.8, '--', CZ_MID, 2.6)):
        g = np.array([cycle(T, q, M, EPS)[0] - DELTA for T in Ts])
        axC.plot(alphas, g, ls, color=col, lw=lw, label=rf"$p={q:g}$")
    axC.plot(alphas, G_closed(Ts, M, EPS) - DELTA, '-', color=CREF, lw=1.8,
             label=r"linear theory, $p=1/2$")
    axC.axhline(0.0, color=CK, lw=1.0, zorder=0)
    axC.axhline(-DELTA, color=CREF, lw=1.2, ls='--', zorder=0)
    axC.plot(alpha_of(Tstar), lam, '*', color=CZ, ms=24, zorder=6)
    axC.axvline(alpha_of(T_resonance(M)), color=CREF, lw=1.0, ls=':', zorder=0)
    axC.set_xscale('log')
    axC.set_xlim(alphas[0], alphas[-1])
    axC.set_ylim(-1.35 * DELTA, 0.85 * DELTA)
    axC.set_xlabel(r"Switching rate  $\alpha$")
    axC.set_ylabel(r"$\lambda$")
    axC.text(-0.15, 1.02, "(c)", transform=axC.transAxes, fontsize=26)
    axC.annotate(r"$-\delta$: the slow limit, and the fast limit at any $p$",
                 (alphas[0], -DELTA), xytext=(8, -26),
                 textcoords='offset points', color=CREF, fontsize=15)
    axC.text(alpha_of(T_resonance(M)), -1.33 * DELTA, r' $\alpha_0$',
             color=CREF, va='bottom', ha='left', fontsize=15)
    axC.legend(frameon=False, loc='upper left')

    # ---- (d) the (alpha, p) plane ---------------------------------------
    norm = TwoSlopeNorm(vmin=np.nanmin(L), vcenter=0.0,
                        vmax=max(np.nanmax(L), 1e-6))
    pm = axD.pcolormesh(alphas, ps, L.T, cmap='RdBu_r', norm=norm,
                        shading='nearest', rasterized=True)
    axD.contour(alphas, ps, L.T, levels=[0.0], colors=CK, linewidths=2.2)
    axD.plot(alpha_of(Tstar), pstar, '*', color=CK, ms=22, zorder=6)
    axD.annotate(r"$\lambda>0$", (alpha_of(Tstar), pstar), xytext=(56, 36),
                 textcoords='offset points', fontsize=21,
                 arrowprops=dict(arrowstyle='-', lw=1.4, color=CK))
    axD.set_xscale('log')
    axD.set_xlim(alphas[0], alphas[-1])
    axD.set_xlabel(r"Switching rate  $\alpha$")
    axD.set_ylabel(r"duty cycle  $p$")
    axD.text(-0.15, 1.02, "(d)", transform=axD.transAxes, fontsize=26)
    cb = fig.colorbar(pm, ax=axD, pad=0.02)
    cb.set_label(r"$\lambda$", fontsize=26)
    cb.ax.tick_params(labelsize=19)

    fig.tight_layout()
    save(fig, f"signflip_eps{EPS}_m{M}_delta{DELTA}")
    plt.close(fig)


if __name__ == "__main__":
    main()
