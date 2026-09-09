r"""The minimal 3-species example: everything is 0 or 1 except one margin.

Two resident variables and one invader.  Writing the residents as a single
complex number z = x1 + i x2, the whole model is

    zdot = (-1 + i)(z - K_E),      K_1 = 0,  K_2 = 1
    invader growth:   h_1 = +x2 - delta      (environment 1)
                      h_2 = -x2 - delta      (environment 2)

In matrix form the residents are

    x1dot = -(x1 - K) - x2
    x2dot =  (x1 - K) - x2          K = 0 in env 1, K = 1 in env 2

so decay rate 1, rotation rate 1, equilibria at 0 and 1, invader coupling +-1.
**delta is the only number that is not 0 or 1.**

The invader needs x2 above +delta while environment 1 is acting, and below
-delta while environment 2 is acting.  Those are opposite demands.

WHY FAST SWITCHING CANNOT DO IT, EXACTLY

Both environments share the same field, so the averaged field at duty cycle p is
just the same field with its equilibrium at p*K_1 + (1-p)*K_2.  Every position
fast switching can hold is therefore

    x*(p) = (1 - p, 0)

-- the straight segment from K_1 to K_2 along the x1 axis, where x2 = 0 exactly.
So the invader gets no displacement benefit at all and collects only the margin:

    Phi(p) = -delta   for EVERY duty cycle p.

Not a near miss: fast switching is worthless here at any p, for any delta > 0.
Slow switching is no better -- the residents just sit at K_1, then at K_2, and
again x2 = 0 on average, so lambda -> -delta.

WHY A CYCLE CAN

At duty cycle 1/2 with half-dwell s = T/2, put mu = exp(alpha s), alpha = -1 + i.
The cycle is the fixed point of the (affine) period map, z0 = 1/(1 + mu), and the
average of z over the environment-1 arc is

    m_1 = tanh(alpha s / 2) / (alpha s)

One finds Im(m_2 - K_2) = -Im(m_1) exactly, so the two halves contribute
identically and

    lambda(T) = G(T) - delta,     G(T) = Im[ tanh(u) / (2u) ],  u = (-1 + i) T / 4

G is a bump: zero as T -> 0 (no time to move), decaying like 1/T as T -> infinity
(most time spent parked at the equilibria), with a single maximum in between.

    max G = 0.20861  at  T = 4.508

So the invader is rescued **exactly when delta < 0.2086**, and only ever at an
intermediate period.  Verified against the general numerical machinery to 1e-16.

Usage:  python minimal_3species.py
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from pathlib import Path

HERE = Path(__file__).resolve().parent
PLOTS = HERE.parent / "plots" / "minimalModel"
PLOTS.mkdir(parents=True, exist_ok=True)

ALPHA = -1 + 1j          # decay 1, rotation 1
K1, K2 = 0.0 + 0j, 1.0 + 0j
DELTA = 0.1


def style():
    plt.rcParams.update({
        'font.size': 22, 'axes.labelsize': 25,
        'xtick.labelsize': 20, 'ytick.labelsize': 20,
        'axes.linewidth': 1.2, 'xtick.direction': 'in', 'ytick.direction': 'in',
        'xtick.major.size': 6, 'ytick.major.size': 6, 'legend.fontsize': 16,
        'axes.grid': True, 'grid.linestyle': ':', 'grid.linewidth': 0.9,
        'grid.color': '0.6', 'grid.alpha': 0.7, 'axes.axisbelow': True,
        'svg.fonttype': 'path',
    })


def G(T):
    """The whole finite-rate benefit, in closed form."""
    u = ALPHA * T / 4.0
    return np.imag(np.tanh(u) / (2 * u))


def cycle(T, N=800):
    """The switching cycle at duty 1/2: the two arcs, in order."""
    s = T / 2
    mu = np.exp(ALPHA * s)
    z0 = 1.0 / (1.0 + mu)                     # start of the environment-1 arc
    t = np.linspace(0, s, N)
    arc1 = K1 + np.exp(ALPHA * t) * (z0 - K1)
    zm = arc1[-1]
    arc2 = K2 + np.exp(ALPHA * t) * (zm - K2)
    return t, arc1, arc2


def main():
    style()
    Ts = np.geomspace(0.05, 300, 40001)
    g = G(Ts)
    j = int(np.argmax(g))
    Tstar, Gmax = Ts[j], g[j]
    lam = Gmax - DELTA
    print(f"max G = {Gmax:.6f} at T = {Tstar:.4f}")
    print(f"fast limit at every duty cycle = {-DELTA:+.4f}")
    print(f"best cycle, delta = {DELTA}:      {lam:+.4f}")
    print(f"the invader is rescued exactly when delta < {Gmax:.4f}")

    t, a1, a2 = cycle(Tstar)
    print(f"mean x2 during env 1 = {a1.imag.mean():+.4f}, "
          f"during env 2 = {a2.imag.mean():+.4f}   (opposite, as needed)")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16.5, 6.8))

    # --- (a) the resident plane -------------------------------------------
    xlo, xhi = -0.55, 1.55
    ylo, yhi = -0.75, 0.75
    ax1.axhspan(DELTA, yhi, color='#1f77b4', alpha=0.18, lw=0)
    ax1.axhspan(ylo, -DELTA, color='#d62728', alpha=0.18, lw=0)
    ax1.axhline(DELTA, color='#1f77b4', lw=2.0)
    ax1.axhline(-DELTA, color='#d62728', lw=2.0)
    ax1.plot([0, 1], [0, 0], '--', color='k', lw=3.2, zorder=4)
    ax1.plot(a1.real, a1.imag, '-', color='#1f77b4', lw=3.4, zorder=5)
    ax1.plot(a2.real, a2.imag, '-', color='#d62728', lw=3.4, zorder=5)
    ax1.plot(0, 0, 'o', color='#1f77b4', ms=15, mec='k', mew=1.5, zorder=6)
    ax1.plot(1, 0, 'o', color='#d62728', ms=15, mec='k', mew=1.5, zorder=6)
    ax1.annotate(r"$K_1=0$", (0, 0), xytext=(-14, -30),
                 textcoords='offset points', fontsize=21)
    ax1.annotate(r"$K_2=1$", (1, 0), xytext=(-14, -30),
                 textcoords='offset points', fontsize=21)
    ax1.set_xlim(xlo, xhi); ax1.set_ylim(ylo, yhi)
    ax1.set_xlabel(r"$x_1$")
    ax1.set_ylabel(r"$x_2$")
    ax1.text(-0.13, 1.03, "(a)", transform=ax1.transAxes, fontsize=26)
    ax1.legend(handles=[
        Patch(facecolor='#1f77b4', alpha=0.18, edgecolor='#1f77b4',
              label=r"invader gains in env 1  ($x_2>\delta$)"),
        Patch(facecolor='#d62728', alpha=0.18, edgecolor='#d62728',
              label=r"invader gains in env 2  ($x_2<-\delta$)"),
        Line2D([], [], color='k', ls='--', lw=3.2,
               label=r"all fast-switching positions ($x_2=0$)"),
        Line2D([], [], color='#1f77b4', lw=3.4, label="cycle, env 1"),
        Line2D([], [], color='#d62728', lw=3.4, label="cycle, env 2"),
    ], frameon=False, loc='upper center', fontsize=14, ncol=1)

    # --- (b) growth rate against period -----------------------------------
    ax2.axhspan(0, 0.16, color='0.88', zorder=0)
    ax2.plot(Ts, g - DELTA, color='#2ca02c', lw=3.4)
    ax2.axhline(0, color='0.3', lw=1.6)
    ax2.axhline(-DELTA, color='k', lw=2.6, ls='--')
    ax2.plot(Tstar, lam, '*', color='#2ca02c', ms=26, zorder=5)
    ax2.set_xscale('log')
    ax2.set_xlabel("switching period  $T$")
    ax2.set_ylabel("invader growth rate  $\\lambda$")
    ax2.set_ylim(-0.13, 0.16)
    ax2.set_xlim(Ts[0], Ts[-1])
    ax2.grid(True, which='minor', ls=':', lw=0.5, color='0.8', alpha=0.7)
    ax2.text(-0.15, 1.03, "(b)", transform=ax2.transAxes, fontsize=26)
    ax2.text(0.045, -DELTA + 0.012, "fast limit, any duty cycle", fontsize=16)
    ax2.annotate(rf"best: $T={Tstar:.2f}$", (Tstar, lam),
                 xytext=(10, -34), textcoords='offset points', fontsize=17)
    ax2.text(0.97, 0.06, rf"$\delta={DELTA}$", transform=ax2.transAxes,
             fontsize=20, ha='right')

    fig.tight_layout()
    name = "minimal_3species.svg"
    fig.savefig(PLOTS / name, bbox_inches='tight')
    plt.close(fig)
    print(f"\nwrote plots/minimalModel/{name}")


if __name__ == "__main__":
    main()
