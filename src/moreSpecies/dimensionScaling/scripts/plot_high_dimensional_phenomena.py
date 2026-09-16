r"""Four panels: the ensemble statistics on top, one community of it below.

(a) fraction of doomed species that alternating saves, against N, one line per
    environmental contrast
(b) fraction saved only at a finite alternation rate, same lines
(c) the two residents of one such community in the plane, with the curve of
    states infinitely fast alternation can hold, and the cycle a finite rate
    produces
(d) the invader's growth rate over switching rate and duty cycle, for that same
    community

The community in (c) and (d) is drawn from exactly the ensemble measured in (a)
and (b): seed 2421092613 at N = 3, testing species 0.  It is one of the systems
counted by panel (b) -- no alternation rate is fast enough, but an intermediate
one works.

Usage:  python plot_high_dimensional_phenomena.py
"""

import sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import MaxNLocator
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rescue_rates as RR                                    # noqa: E402
from minimal_ecosystem import style, C1, C2, CZ, CK, CREF     # noqa: E402

PLOTS = HERE.parent / "plots" / "rescueRates"
EPS_LIST = [0.5, 0.75, 0.9]

# Axis labels for the top two panels.  Long and explicit; the compact
# alternates are listed in the module docstring.
YLAB = "% of species"
HEAD_A = "Saved by switching"
HEAD_B = "Saved only at finite rate"
SHADES = ['#8fbcda', '#2f5f96', '#12233f']

# one community from the same ensemble, counted by panel (b)
EX_N, EX_SEED, EX_I = 3, 2421092613, 0


# ── axes furniture ────────────────────────────────────────────────────────
def limits(ax, xlim, ylim, grid=False, integer_x=False):
    """Ordinary axes: matplotlib's own ticks, optionally a dotted grid."""
    ax.set_xlim(*xlim); ax.set_ylim(*ylim)
    if integer_x:
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    if grid:
        ax.grid(True, ls=':', lw=1.0, color='0.62', alpha=0.8)
        ax.set_axisbelow(True)
    else:
        ax.grid(False)


# ── the example community ─────────────────────────────────────────────────
def example(seed=None, i=None, N=None):
    seed = EX_SEED if seed is None else seed
    i = EX_I if i is None else i
    N = EX_N if N is None else N
    M1, M2, r1, r2 = RR.draw(N, seed, RR.EPS, RR.S_INT)
    n = N - 1
    Ms1 = np.empty((n, n)); Ms2 = np.empty((n, n))
    rs1 = np.empty(n); rs2 = np.empty(n)
    a1 = np.empty(n); a2 = np.empty(n)
    RR._reduce(M1, M2, r1, r2, N, i, Ms1, Ms2, rs1, rs2, a1, a2)
    return dict(Ms1=Ms1, Ms2=Ms2, rs1=rs1, rs2=rs2, a1=a1, a2=a2,
                g1=r1[i], g2=r2[i], n=n,
                e1=np.linalg.solve(Ms1, rs1), e2=np.linalg.solve(Ms2, rs2))


def locus(E, npts=400):
    """The states infinitely fast alternation can hold: xbar(p), p in (0,1)."""
    out = []
    for p in np.linspace(1e-3, 1 - 1e-3, npts):
        Mb = p * E['Ms1'] + (1 - p) * E['Ms2']
        rb = p * E['rs1'] + (1 - p) * E['rs2']
        xb = np.linalg.solve(Mb, rb)
        out.append(xb if (xb > 0).all() else [np.nan, np.nan])
    return np.array(out)


def _rk4(x, M, r, dt):
    def d(v):
        return v * (r - M @ v)
    k1 = d(x); k2 = d(x + .5 * dt * k1); k3 = d(x + .5 * dt * k2)
    k4 = d(x + dt * k3)
    return np.maximum(x + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4), 1e-300)


def cycle(E, T, p, nsub=900):
    """The switching cycle: burn in, then record one period.

    Each dwell is resolved at least as finely as the measurement itself
    (step <= DT), otherwise one recorded step can jump a sizeable fraction of
    the orbit and the drawn curve breaks up.
    """
    s1, s2 = p * T, (1 - p) * T
    n1 = max(nsub, int(np.ceil(s1 / RR.DT)))
    n2 = max(nsub, int(np.ceil(s2 / RR.DT)))
    d1, d2 = s1 / n1, s2 / n2
    x = 0.5 * (E['e1'] + E['e2'])
    for _ in range(4000):
        xp = x.copy()
        for _ in range(n1):
            x = _rk4(x, E['Ms1'], E['rs1'], d1)
        for _ in range(n2):
            x = _rk4(x, E['Ms2'], E['rs2'], d2)
        if np.linalg.norm(x - xp) <= 1e-12 * np.linalg.norm(x):
            break
    m1, m2 = 4 * n1, 4 * n2
    e1s, e2s = s1 / m1, s2 / m2
    path, env = [x.copy()], [0]
    for _ in range(m1):
        x = _rk4(x, E['Ms1'], E['rs1'], e1s); path.append(x.copy()); env.append(0)
    for _ in range(m2):
        x = _rk4(x, E['Ms2'], E['rs2'], e2s); path.append(x.copy()); env.append(1)
    return np.array(path), np.array(env)


def lam_map(E, alphas, ps):
    """Invader growth rate over switching rate and duty cycle."""
    n = E['n']
    w = np.zeros((5, n)); x = np.empty(n); xp = np.empty(n)
    x0 = 0.5 * (E['e1'] + E['e2'])
    L = np.empty((alphas.size, ps.size))
    for i, al in enumerate(alphas):
        for j, p in enumerate(ps):
            L[i, j] = RR._lam(E['Ms1'], E['Ms2'], E['rs1'], E['rs2'],
                              E['a1'], E['a2'], E['g1'], E['g2'], n,
                              2.0 / al, p, x0, w, x, xp, 1.0, RR.DT)
    return np.where(L < -1e17, np.nan, L)


# ── the figure ────────────────────────────────────────────────────────────
def make():
    style()
    plt.rcParams.update({
        'font.size': 30, 'axes.labelsize': 32, 'xtick.labelsize': 29,
        'ytick.labelsize': 29, 'axes.linewidth': 1.4,
        'xtick.major.size': 8, 'ytick.major.size': 8,
        'xtick.major.pad': 8, 'ytick.major.pad': 8,
    })
    E = example()
    alphas = np.geomspace(0.01, 20.0, 150)
    ps = np.linspace(0.02, 0.98, 61)
    L = lam_map(E, alphas, ps)
    k = np.unravel_index(np.nanargmax(L), L.shape)
    a_star, p_star, lam_star = alphas[k[0]], ps[k[1]], L[k]
    phi_max = RR._fast_scan(E['Ms1'], E['Ms2'], E['rs1'], E['rs2'],
                            E['a1'], E['a2'], E['g1'], E['g2'], E['n'])[0]
    print(f"example: alpha* = {a_star:.4f}, p* = {p_star:.3f}, "
          f"lambda* = {lam_star:+.5f},  best fast limit = {phi_max:+.5f}")

    path, env = cycle(E, 2.0 / a_star, p_star)
    lo = locus(E)

    # The colour bar is nested inside the bottom-right cell, so that the
    # heat map plus its bar occupy exactly the width of the panel above --
    # attaching it with fig.colorbar(ax=...) instead gives it a strip of its
    # own outside the grid, which leaves the top row looking short.
    fig = plt.figure(figsize=(17.5, 12.4), layout='constrained')
    gs = fig.add_gridspec(2, 2)
    axA = fig.add_subplot(gs[0, 0]); axB = fig.add_subplot(gs[0, 1])
    axC = fig.add_subplot(gs[1, 0])
    sub = gs[1, 1].subgridspec(1, 2, width_ratios=[1.0, 0.045], wspace=0.04)
    axD = fig.add_subplot(sub[0, 0]); cax = fig.add_subplot(sub[0, 1])

    # ---- (a), (b) the ensemble --------------------------------------------
    for col, ax, head, ymax in (
            (2, axA, HEAD_A, 40.0),
            (3, axB, HEAD_B, 1.0)):
        for k2, e in enumerate(EPS_LIST):
            d = RR._load(RR.ctag(e))
            if d is None:
                continue
            ax.errorbar(d[:, 0], d[:, col], yerr=d[:, 11 + (col == 3)],
                        color=SHADES[k2], lw=2.6, marker='o', ms=8,
                        markerfacecolor='white', markeredgewidth=1.8,
                        capsize=4, zorder=3 + k2)
        for k2, e in enumerate(EPS_LIST):
            d = RR._load(RR.ctag(e))
            if d is None:
                continue
            if col != 2:                 # one key is enough for both panels
                continue
            j = np.argmin(np.abs(d[:, 0] - 20))
            ax.annotate(rf"$\varepsilon={e:g}$", (18, d[j, col]),
                        xytext=(-6, 10), textcoords='offset points',
                        color=SHADES[k2], fontsize=26, ha='right',
                        va='bottom', zorder=8)
        ax.axhline(0.0, color=CK, lw=1.0, zorder=1)
        ax.set_xlabel(r"Number of species  $N$")
        ax.set_ylabel(YLAB)
        ax.text(0.5, 0.985, head, transform=ax.transAxes, ha='center',
                va='top', fontsize=30, zorder=8)
        limits(ax, (2, 20), (0, ymax), grid=True, integer_x=True)

    # ---- (c) the two residents in the plane --------------------------------
    xs, ys = path[:, 0], path[:, 1]
    xmax = max(xs.max(), E['e1'][0], E['e2'][0]) * 1.18
    ymax = max(ys.max(), E['e1'][1], E['e2'][1]) * 1.38
    # Where the invader can grow at all.  Interactions do not change with the
    # environment, so a_1 = a_2 exactly and the two break-even lines
    # a.x = g_E are parallel; the gain region of one environment therefore
    # contains the other's, and their union is simply a.x < max(g_1, g_2).
    # One region, one boundary.
    a = E['a1']
    gb = max(E['g1'], E['g2'])
    GX, GY = np.meshgrid(np.linspace(0, xmax, 400), np.linspace(0, ymax, 400))
    S = a[0] * GX + a[1] * GY
    axC.contourf(GX, GY, S, levels=[-1e9, gb], colors=[CZ], alpha=0.16,
                 zorder=0)
    axC.contour(GX, GY, S, levels=[gb], colors=[CZ], linewidths=2.2,
                linestyles=':', zorder=1)
    axC.plot(lo[:, 0], lo[:, 1], '--', color=CK, lw=3.0, zorder=4)
    k = int(np.argmax(np.diff(env)))      # last index still in environment 1
    axC.plot(xs[:k + 1], ys[:k + 1], '-', color=C1, lw=2.8, zorder=5)
    axC.plot(xs[k:], ys[k:], '-', color=C2, lw=2.8, zorder=5)
    axC.plot(*E['e1'], 'o', color=C1, ms=13, mec=CK, mew=1.5, zorder=6)
    axC.plot(*E['e2'], 'o', color=C2, ms=13, mec=CK, mew=1.5, zorder=6)
    axC.set_xlabel("Species 1")
    axC.set_ylabel("Species 2")
    limits(axC, (0, xmax), (0, ymax))
    axC.locator_params(axis='both', nbins=5)
    axC.tick_params(axis='x', pad=14)
    # name the region, written along its boundary
    rot = np.degrees(np.arctan2(a[0] / ymax, -a[1] / xmax))
    if rot > 90:
        rot -= 180
    axC.text(0.30 * xmax, 0.34 * ymax, "Invader gets a boost", fontsize=20,
             color=CZ, rotation=rot, rotation_mode='anchor', ha='center',
             va='center', zorder=7)


    # ---- (d) growth rate over switching rate and duty cycle ----------------
    vmin, vmax = np.nanmin(L), np.nanmax(L)
    norm = TwoSlopeNorm(vmin=vmin, vcenter=0.0, vmax=vmax)
    pm = axD.pcolormesh(alphas, ps, L.T, cmap='BrBG', norm=norm,
                        shading='gouraud', rasterized=True)
    axD.contour(alphas, ps, L.T, levels=[0.0], colors=CK, linewidths=2.2)
    axD.set_xscale('log')
    axD.set_xlabel(r"Switching rate  $\alpha$")
    axD.set_ylabel(r"Duty cycle  $p$")
    limits(axD, (alphas[0], alphas[-1]), (0, 1))
    axD.tick_params(axis='x', pad=14)
    cb = fig.colorbar(pm, cax=cax)
    cb.set_label(r"Invader growth rate  $\lambda$", fontsize=27, labelpad=8)
    ticks = np.concatenate([np.linspace(vmin, 0.0, 5)[:-1],
                            np.linspace(0.0, vmax, 3)])
    cb.set_ticks(ticks)
    cb.ax.set_yticklabels(["0" if abs(v) < 1e-12 else f"{v:.2f}"
                           for v in ticks])
    cb.ax.tick_params(labelsize=24)
    cb.outline.set_linewidth(1.2)

    for ext in ('svg', 'pdf'):
        fig.savefig(PLOTS / f"highDims.{ext}", bbox_inches='tight',
                    facecolor='none', transparent=True)
    plt.close(fig)
    print("wrote plots/rescueRates/highDims.svg / .pdf")


if __name__ == "__main__":
    make()
