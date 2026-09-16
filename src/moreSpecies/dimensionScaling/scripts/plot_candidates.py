r"""Every finite-rate-only community found, for picking a legible example.

Each community is one drawn from the ensemble measured by `rescue_rates.py`,
at N = 3 so that the two residents fit in a plane, in which the invader dies
under every infinitely fast alternation yet survives at some finite rate.

The ones whose fast-switching curve never enters the region where the invader
can grow are shown first, with their growth rate over switching rate and duty
cycle underneath.  The rest follow as phase portraits only.

  clearance > 0   the curve of infinitely fast states stays clear of the boost
                  region for every duty cycle
  curvature       how far that curve bows away from the straight chord between
                  the two fixed-environment equilibria

Usage:  python plot_candidates.py [hits.tsv ...]
"""

import sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rescue_rates as RR                                  # noqa: E402
import plot_high_dimensional_phenomena as PS               # noqa: E402
from minimal_ecosystem import style, C1, C2, CZ, CK        # noqa: E402

PLOTS = HERE.parent / "plots" / "minimalEcosystem"
NAME = "finite_rate_only_candidates"
DEFAULT = ("/tmp/claude-1000/-home-rizfn-github-survival-by-switching/"
           "fe6347c1-337f-4164-bff2-db14b9e8bda5/scratchpad/found.tsv")

TS = np.geomspace(0.05, 40.0, 25)
PSG = np.linspace(0.05, 0.95, 19)
NCOL = 4


def best_protocol(E):
    n = E['n']
    w = np.zeros((5, n)); x = np.empty(n); xp = np.empty(n)
    x0 = 0.5 * (E['e1'] + E['e2'])
    best, bT, bp = -1e18, TS[0], 0.5
    for T in TS:
        for p in PSG:
            v = RR._lam(E['Ms1'], E['Ms2'], E['rs1'], E['rs2'], E['a1'],
                        E['a2'], E['g1'], E['g2'], n, T, p, x0, w, x, xp,
                        1.0, RR.DT)
            if v > best:
                best, bT, bp = v, T, p
    return bT, bp, best


def phase(ax, E, T, p, lam, info):
    """The two residents in the plane: boost region, fast-switching curve,
    finite-rate cycle."""
    path, env = PS.cycle(E, T, p, nsub=400)
    lo = PS.locus(E, npts=300)
    xs, ys = path[:, 0], path[:, 1]
    xmax = max(xs.max(), E['e1'][0], E['e2'][0], np.nanmax(lo[:, 0])) * 1.15
    ymax = max(ys.max(), E['e1'][1], E['e2'][1], np.nanmax(lo[:, 1])) * 1.15

    a = E['a1']
    gb = max(E['g1'], E['g2'])
    GX, GY = np.meshgrid(np.linspace(0, xmax, 300), np.linspace(0, ymax, 300))
    S = a[0] * GX + a[1] * GY
    ax.contourf(GX, GY, S, levels=[-1e9, gb], colors=[CZ], alpha=0.16,
                zorder=0)
    ax.contour(GX, GY, S, levels=[gb], colors=[CZ], linewidths=1.8,
               linestyles=':', zorder=1)
    ax.plot(lo[:, 0], lo[:, 1], '--', color=CK, lw=2.4, zorder=4)
    k = int(np.argmax(np.diff(env)))      # arcs share the switch point
    ax.plot(xs[:k + 1], ys[:k + 1], '-', color=C1, lw=2.2, zorder=5)
    ax.plot(xs[k:], ys[k:], '-', color=C2, lw=2.2, zorder=5)
    ax.plot(*E['e1'], 'o', color=C1, ms=9, mec=CK, mew=1.2, zorder=6)
    ax.plot(*E['e2'], 'o', color=C2, ms=9, mec=CK, mew=1.2, zorder=6)

    ax.set_xlim(0, xmax); ax.set_ylim(0, ymax)
    ax.set_xticks([0, round(xmax, 2)]); ax.set_yticks([0, round(ymax, 2)])
    ax.grid(False)
    tick = "clear" if info['clearance'] > 0 else "touches"
    ax.set_title(f"{info['seed']}  sp{info['i']}\n"
                 f"clearance {info['clearance']:+.3f} ({tick}), "
                 f"curvature {info['curv']:.2f}", fontsize=13, pad=6)


def heat(ax, fig, E):
    """Invader growth rate over switching rate and duty cycle."""
    alphas = np.geomspace(0.01, 20.0, 90)
    ps = np.linspace(0.02, 0.98, 41)
    L = PS.lam_map(E, alphas, ps)
    vmin, vmax = np.nanmin(L), np.nanmax(L)
    norm = TwoSlopeNorm(vmin=vmin, vcenter=0.0, vmax=vmax)
    pm = ax.pcolormesh(alphas, ps, L.T, cmap='BrBG', norm=norm,
                       shading='gouraud', rasterized=True)
    ax.contour(alphas, ps, L.T, levels=[0.0], colors=CK, linewidths=1.8)
    k = np.unravel_index(np.nanargmax(L), L.shape)
    ax.plot(alphas[k[0]], ps[k[1]], '*', color=CK, ms=17, zorder=6)
    ax.set_xscale('log')
    ax.set_xlim(alphas[0], alphas[-1]); ax.set_ylim(0, 1)
    ax.set_xticks([alphas[0], alphas[-1]]); ax.set_yticks([0, 1])
    ax.set_xlabel(r"Switching rate,  $\alpha$", fontsize=14, labelpad=2)
    ax.set_ylabel(r"Duty cycle,  $p$", fontsize=14, labelpad=2)
    ax.grid(False)
    cb = fig.colorbar(pm, ax=ax, pad=0.02)
    cb.set_ticks([vmin, 0.0, vmax])
    cb.ax.set_yticklabels([f"{vmin:.2f}", "0", f"{vmax:+.3f}"])
    cb.ax.tick_params(labelsize=11)
    ax.set_title(rf"$\lambda_{{\max}}={np.nanmax(L):+.4f}$", fontsize=13,
                 pad=6)


def read(paths):
    """Tolerant of partial writes: strips NULs and skips malformed lines."""
    seen, rows = set(), []
    for src in paths:
        if not Path(src).exists():
            continue
        txt = Path(src).read_text(errors='replace').replace('\0', '')
        for line in txt.split('\n'):
            v = line.split()
            if len(v) != 6 or not v[0].lstrip('-').isdigit():
                continue
            try:
                r = dict(seed=int(v[0]), i=int(v[1]), phi=float(v[2]),
                         lam=float(v[3]), clearance=float(v[4]),
                         curv=float(v[5]))
            except ValueError:
                continue
            if (r['seed'], r['i']) in seen:
                continue
            seen.add((r['seed'], r['i'])); rows.append(r)
    return rows


def main(*paths):
    rows = read(paths or [DEFAULT])
    if not rows:
        print("no candidates found")
        return
    rows.sort(key=lambda r: (-(r['clearance'] > 0), -r['clearance']))
    clean = [r for r in rows if r['clearance'] > 0][:NCOL]
    rest = [r for r in rows if r not in clean]

    style()
    plt.rcParams.update({'xtick.labelsize': 12, 'ytick.labelsize': 12})
    nrow = 2 + int(np.ceil(len(rest) / NCOL))
    fig, axs = plt.subplots(nrow, NCOL, figsize=(4.9 * NCOL, 4.6 * nrow),
                            squeeze=False)

    for k, r in enumerate(clean):
        E = PS.example(seed=r['seed'], i=r['i'], N=3)
        T, p, lam = best_protocol(E)
        phase(axs[0][k], E, T, p, lam, r)
        heat(axs[1][k], fig, E)
        print(f"  clean  {r['seed']} sp{r['i']}  clearance {r['clearance']:+.4f}"
              f"  curv {r['curv']:.3f}  lam {lam:+.4f}", flush=True)
    for k in range(len(clean), NCOL):
        axs[0][k].axis('off'); axs[1][k].axis('off')

    for k, r in enumerate(rest):
        ax = axs[2 + k // NCOL][k % NCOL]
        E = PS.example(seed=r['seed'], i=r['i'], N=3)
        T, p, lam = best_protocol(E)
        phase(ax, E, T, p, lam, r)
        print(f"  other  {r['seed']} sp{r['i']}  clearance {r['clearance']:+.4f}"
              f"  curv {r['curv']:.3f}", flush=True)
    for k in range(len(rest), (nrow - 2) * NCOL):
        axs[2 + k // NCOL][k % NCOL].axis('off')

    fig.tight_layout(w_pad=2.2, h_pad=2.6)
    PLOTS.mkdir(parents=True, exist_ok=True)
    for ext in ('svg', 'pdf'):
        fig.savefig(PLOTS / f"{NAME}.{ext}", bbox_inches='tight',
                    facecolor='white')
    plt.close(fig)
    print(f"wrote plots/minimalEcosystem/{NAME}.svg / .pdf  "
          f"({len(clean)} clear + {len(rest)} others)")


if __name__ == "__main__":
    main(*sys.argv[1:])
