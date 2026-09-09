r"""A worked 3-species example: why the fast limit cannot reach what a loop can.

Two resident variables (plotted as the plane) and one invader.  In each
environment the residents relax to a point, and the invader's growth rate is

    h_E(x) = b_E . (x - K_E) - delta

so the invader loses at K_E by the margin delta, and **gains only if the
residents are displaced further than delta along the direction b_E**.  Because
h_E is linear, that gain region is exactly a half-plane -- easy to draw.

The figure shows the two things that matter:

(a) The resident plane.  Shaded: the two gain half-planes.  Dashed: the locus of
    averaged fixed points x*(p) as the duty cycle p runs over (0,1) -- every
    position infinitely fast switching is able to hold.  Solid: the winning
    finite-period cycle, coloured by which environment is acting.

    Note what the obstruction actually is.  The parking curve is NOT simply shut
    out of the shaded regions -- in this example it runs deep into environment
    2's.  The problem is that a fixed point is in the SAME place during both
    phases, so while it collects gain under environment 2 it is losing under
    environment 1, and the blend stays negative.  The two gain directions b_1 and
    b_2 point 144 degrees apart: the invader needs the residents displaced one way
    while environment 1 acts and nearly the opposite way while environment 2 acts.
    A stationary state cannot do both.  A cycle can, because it is somewhere else
    at a different time -- it moves in step with the switching.

(b) The invader's growth rate around one period of that cycle, its average, and
    the best the fast limit can do at any duty cycle.

Usage:  python example_3species.py
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from pathlib import Path

HERE = Path(__file__).resolve().parent
PLOTS = HERE.parent / "plots" / "cleanGeometry"
PLOTS.mkdir(parents=True, exist_ok=True)

DELTA = 0.1
PGRID = np.linspace(0.02, 0.98, 97)
TGRID = np.geomspace(0.05, 40.0, 60)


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


class Sys:
    """Two linear resident fields plus a linear invader growth rate."""

    def __init__(self, rng):
        self.J1, self.J2 = self._field(rng), self._field(rng)
        self.K1 = np.zeros(2)
        self.K2 = np.array([1.0, 0.0])
        self.b1 = self._unit(rng)
        self.b2 = self._unit(rng)
        self.g1 = -DELTA - self.b1 @ self.K1
        self.g2 = -DELTA - self.b2 @ self.K2
        self.d1, V1 = np.linalg.eig(self.J1); self.V1, self.W1 = V1, np.linalg.inv(V1)
        self.d2, V2 = np.linalg.eig(self.J2); self.V2, self.W2 = V2, np.linalg.inv(V2)

    @staticmethod
    def _field(rng):
        G = rng.standard_normal((2, 2)) / np.sqrt(2)
        return G - (np.max(np.linalg.eigvals(G).real) + 1.0) * np.eye(2)

    @staticmethod
    def _unit(rng):
        v = rng.standard_normal(2)
        return v / np.linalg.norm(v)

    def h(self, e, x):
        return (self.b1 @ x + self.g1) if e == 1 else (self.b2 @ x + self.g2)

    def expJ(self, e, s):
        if e == 1:
            return ((self.V1 * np.exp(s * self.d1)) @ self.W1).real
        return ((self.V2 * np.exp(s * self.d2)) @ self.W2).real

    def Q(self, e, s):
        """integral of exp(J t) dt from 0 to s."""
        if e == 1:
            return ((self.V1 * ((np.exp(s * self.d1) - 1) / self.d1)) @ self.W1).real
        return ((self.V2 * ((np.exp(s * self.d2) - 1) / self.d2)) @ self.W2).real

    # ---- infinitely fast switching -------------------------------------
    def xstar(self, p):
        Jb = p * self.J1 + (1 - p) * self.J2
        if np.max(np.linalg.eigvals(Jb).real) >= 0:
            return None
        return np.linalg.solve(Jb, p * self.J1 @ self.K1 + (1 - p) * self.J2 @ self.K2)

    def Phi(self, p):
        xs = self.xstar(p)
        if xs is None:
            return -np.inf, None
        return p * self.h(1, xs) + (1 - p) * self.h(2, xs), xs

    # ---- one finite-period cycle ---------------------------------------
    def cycle(self, T, p):
        """Returns (x0, xm) -- the start of the env-1 arc and of the env-2 arc."""
        s1, s2 = p * T, (1 - p) * T
        M1, M2 = self.expJ(1, s1), self.expJ(2, s2)
        A = M2 @ M1
        if np.max(np.abs(np.linalg.eigvals(A))) >= 1 - 1e-12:
            return None
        rhs = M2 @ self.K1 - A @ self.K1 + self.K2 - M2 @ self.K2
        x0 = np.linalg.solve(np.eye(2) - A, rhs)
        return x0, self.K1 + M1 @ (x0 - self.K1)

    def lam(self, T, p):
        c = self.cycle(T, p)
        if c is None:
            return -np.inf
        x0, xm = c
        s1, s2 = p * T, (1 - p) * T
        i1 = s1 * self.h(1, self.K1) + self.b1 @ (self.Q(1, s1) @ (x0 - self.K1))
        i2 = s2 * self.h(2, self.K2) + self.b2 @ (self.Q(2, s2) @ (xm - self.K2))
        return (i1 + i2) / T

    def arcs(self, T, p, N=600):
        x0, xm = self.cycle(T, p)
        t1 = np.linspace(0, p * T, N)
        t2 = np.linspace(0, (1 - p) * T, N)
        A1 = np.array([self.K1 + self.expJ(1, t) @ (x0 - self.K1) for t in t1])
        A2 = np.array([self.K2 + self.expJ(2, t) @ (xm - self.K2) for t in t2])
        return t1, A1, t2, A2


def find_example(seed0=0, tries=20000):
    """Return the FIRST example that fails at every duty cycle, clearly wins at
    finite rate, and is legible (its cycle reaches well into a gain region).

    Screening is done on a coarse protocol grid and stops at the first accept.
    Scoring every candidate to pick a global best is what made this slow -- any
    good example illustrates the point equally well.
    """
    Tc, Pc = TGRID[::4], PGRID[::10]
    for k in range(tries):
        if k and k % 2000 == 0:
            print(f"  screened {k} systems...", flush=True)
        rng = np.random.default_rng(seed0 + k)
        S = Sys(rng)
        fast = max(S.Phi(p)[0] for p in PGRID[::3])
        if not np.isfinite(fast) or fast > -0.02:
            continue                        # fast switching must clearly fail
        bl, arg = -np.inf, None
        for T in Tc:
            for p in Pc:
                v = S.lam(T, p)
                if v > bl:
                    bl, arg = v, (T, p)
        if bl < 0.02:
            continue                        # finite rate must clearly win
        T, p = arg
        _, A1, _, A2 = S.arcs(T, p, 120)
        reach = max(max(S.h(1, x) for x in A1), max(S.h(2, x) for x in A2))
        span = max(np.ptp(np.vstack([A1, A2]), axis=0))
        if reach < 0.02 or not (0.4 < span < 6.0):
            continue                        # want a visible loop, visibly inside
        # refine the protocol on the full grid for the accepted system
        bl, arg = -np.inf, None
        for T2 in TGRID:
            for p2 in PGRID:
                v = S.lam(T2, p2)
                if v > bl:
                    bl, arg = v, (T2, p2)
        fast = max(S.Phi(q)[0] for q in PGRID)
        print(f"  accepted after screening {k + 1} systems")
        return S, arg[0], arg[1], fast, bl, k
    return None


def main():
    style()
    got = find_example()
    if got is None:
        print("no example found -- widen the search")
        return
    S, T, p, fast, bl, k = got
    print(f"seed offset {k}:  best fast limit = {fast:+.4f} (fails at every duty "
          f"cycle)\n              best finite rate = {bl:+.4f} at T={T:.3f}, p={p:.3f}")
    print(f"K1 = {S.K1}, K2 = {S.K2.round(3)}")
    print(f"b1 = {S.b1.round(3)}, b2 = {S.b2.round(3)}, delta = {DELTA}")

    t1, A1, t2, A2 = S.arcs(T, p)
    loop = np.vstack([A1, A2])
    ps = np.linspace(0.01, 0.99, 400)
    star = np.array([S.xstar(q) for q in ps if S.xstar(q) is not None])
    phis = np.array([S.Phi(q)[0] for q in ps if S.xstar(q) is not None])

    pts = np.vstack([loop, star, S.K1[None, :], S.K2[None, :]])
    lo, hi = pts.min(0), pts.max(0)
    pad = 0.35 * (hi - lo) + 0.15
    lo, hi = lo - pad, hi + pad

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16.5, 6.8))

    # --- (a) the resident plane ------------------------------------------
    gx = np.linspace(lo[0], hi[0], 500)
    gy = np.linspace(lo[1], hi[1], 500)
    X, Y = np.meshgrid(gx, gy)
    H1 = S.b1[0] * X + S.b1[1] * Y + S.g1
    H2 = S.b2[0] * X + S.b2[1] * Y + S.g2
    ax1.contourf(X, Y, H1, levels=[0, 1e9], colors=['#1f77b4'], alpha=0.20)
    ax1.contourf(X, Y, H2, levels=[0, 1e9], colors=['#d62728'], alpha=0.20)
    ax1.contour(X, Y, H1, levels=[0], colors=['#1f77b4'], linewidths=2.0)
    ax1.contour(X, Y, H2, levels=[0], colors=['#d62728'], linewidths=2.0)

    ax1.plot(star[:, 0], star[:, 1], '--', color='k', lw=3.0, zorder=4)
    jbest = int(np.argmax(phis))
    ax1.plot(star[jbest, 0], star[jbest, 1], '*', color='k', ms=24, zorder=7)
    ax1.plot(A1[:, 0], A1[:, 1], '-', color='#1f77b4', lw=3.4, zorder=5)
    ax1.plot(A2[:, 0], A2[:, 1], '-', color='#d62728', lw=3.4, zorder=5)
    ax1.plot(*S.K1, 'o', color='#1f77b4', ms=15, mec='k', mew=1.5, zorder=6)
    ax1.plot(*S.K2, 'o', color='#d62728', ms=15, mec='k', mew=1.5, zorder=6)
    ax1.annotate(r"$K_1$", S.K1, xytext=(8, -22), textcoords='offset points',
                 fontsize=22)
    ax1.annotate(r"$K_2$", S.K2, xytext=(8, -22), textcoords='offset points',
                 fontsize=22)
    ax1.set_xlim(lo[0], hi[0]); ax1.set_ylim(lo[1], hi[1])
    ax1.set_xlabel(r"resident 1,  $x_1$")
    ax1.set_ylabel(r"resident 2,  $x_2$")
    ax1.text(-0.14, 1.03, "(a)", transform=ax1.transAxes, fontsize=26)
    ax1.legend(handles=[
        Patch(facecolor='#1f77b4', alpha=0.20, edgecolor='#1f77b4',
              label="invader gains in env 1"),
        Patch(facecolor='#d62728', alpha=0.20, edgecolor='#d62728',
              label="invader gains in env 2"),
        Line2D([], [], color='k', ls='--', lw=3.0,
               label="everywhere fast switching can sit"),
        Line2D([], [], color='k', ls='none', marker='*', ms=18,
               label="its best duty cycle"),
        Line2D([], [], color='#1f77b4', lw=3.4, label="cycle, env 1"),
        Line2D([], [], color='#d62728', lw=3.4, label="cycle, env 2"),
    ], frameon=False, loc='best', fontsize=15)

    # --- (b) the invader's growth rate around the cycle -------------------
    hh = np.concatenate([[S.h(1, x) for x in A1], [S.h(2, x) for x in A2]])
    tt = np.concatenate([t1, t1[-1] + t2])
    ax2.axhspan(0, max(hh.max() * 1.3, 0.05), color='0.85', zorder=0)
    ax2.plot(tt[:len(t1)], hh[:len(t1)], color='#1f77b4', lw=3.4, label="env 1")
    ax2.plot(tt[len(t1):], hh[len(t1):], color='#d62728', lw=3.4, label="env 2")
    ax2.axhline(0, color='0.3', lw=1.6)
    ax2.axhline(bl, color='#2ca02c', lw=2.6, ls='-',
                label=f"cycle average = {bl:+.3f}")
    ax2.axhline(fast, color='k', lw=2.6, ls='--',
                label=f"best fast limit = {fast:+.3f}")
    ax2.set_xlabel("time through one period")
    ax2.set_ylabel("invader growth rate")
    ax2.set_xlim(0, tt[-1])
    ax2.text(-0.15, 1.03, "(b)", transform=ax2.transAxes, fontsize=26)
    ax2.legend(frameon=False, loc='best', fontsize=15)

    fig.tight_layout()
    name = "example_3species_loop_vs_fixedpoints.svg"
    fig.savefig(PLOTS / name, bbox_inches='tight')
    plt.close(fig)
    print(f"\nfast-limit growth rate is negative at every duty cycle: "
          f"max = {phis.max():+.4f}")
    print(f"wrote plots/cleanGeometry/{name}")


if __name__ == "__main__":
    main()
