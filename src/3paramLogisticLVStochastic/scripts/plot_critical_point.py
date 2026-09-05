"""Is alpha_c a genuine critical point? Two panels:

(a) the family tau(Delta) for many alpha -- a SMOOTH crossover at finite barrier
    (finite-size rounding);
(b) the sharp signature: the invasion exponent lambda(alpha) crosses zero
    transversally at alpha_c, and the order parameter
        theta(alpha) = lim_{Delta->inf} (ln tau)/Delta = max(0, 2 lambda / V)
    is identically zero below alpha_c and turns on continuously above it.
"""
import glob
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize


SCRIPT_DIR = Path(__file__).resolve().parent
ROOT_DIR = SCRIPT_DIR.parent
OUT_BASE = ROOT_DIR / 'outputs' / 'extinctionScaling'
PLOT_DIR = ROOT_DIR / 'plots' / 'critical_point'


def read_scaling_dir(param_dir):
    alpha = None
    rows = []
    with open(Path(param_dir) / 'scaling.tsv') as handle:
        for line in handle:
            s = line.strip()
            if not s:
                continue
            if s.startswith('#'):
                if s.startswith('# alpha'):
                    alpha = float(s.split('\t')[1])
                continue
            if s.startswith('y_ext'):
                continue
            y_ext, Delta, n_died, n_total, tau = s.split('\t')
            rows.append((float(Delta), float(tau), float(n_died)))
    rows.sort()
    arr = np.array(rows)
    return alpha, arr[:, 0], arr[:, 1], arr[:, 2]


def main():
    dirs = sorted(p for p in glob.glob(str(OUT_BASE / 'alpha_*')) if Path(p).is_dir())
    runs = [read_scaling_dir(d) for d in dirs]
    runs.sort(key=lambda r: r[0])
    alphas_sim = np.array([r[0] for r in runs])

    lam = np.loadtxt(OUT_BASE / 'lambda_of_alpha.tsv', skiprows=1)
    a_grid, lam_grid, V_grid = lam[:, 0], lam[:, 1], lam[:, 2]
    # alpha_c by linear interpolation of the zero crossing
    i = np.where(np.diff(np.sign(lam_grid)) != 0)[0][0]
    alpha_c = a_grid[i] - lam_grid[i] * (a_grid[i + 1] - a_grid[i]) / (lam_grid[i + 1] - lam_grid[i])
    theta = np.maximum(0.0, 2.0 * lam_grid / V_grid)  # order parameter (Delta->inf)

    plt.rcParams.update({
        'font.size':        19,
        'axes.labelsize':   19,
        'xtick.labelsize':  15,
        'ytick.labelsize':  15,
        'axes.linewidth':   1.1,
        'xtick.direction':  'in',
        'ytick.direction':  'in',
        'xtick.major.size': 5,
        'ytick.major.size': 5,
        'pdf.fonttype':     42,
        'svg.fonttype':     'none',
    })

    fig = plt.figure(figsize=(13.0, 5.3))
    fig.patch.set_facecolor('none')
    gs = GridSpec(1, 2, left=0.07, right=0.97, top=0.95, bottom=0.15, wspace=0.28)

    # ── Panel (a): the family tau(Delta) — smooth crossover ────────────────────
    axA = fig.add_subplot(gs[0, 0])
    norm = Normalize(vmin=alphas_sim.min(), vmax=alphas_sim.max())
    cmap = plt.get_cmap('plasma')
    for alpha, D, T, nd in runs:
        ok = nd >= 50
        axA.plot(D[ok], T[ok], '-o', ms=4, lw=1.8, color=cmap(norm(alpha)), zorder=2)
    axA.set_yscale('log')
    axA.set_xlabel(r'Barrier height  $\Delta=\log(y_0/y_{\rm ext})\sim\log N$')
    axA.set_ylabel(r'Mean extinction time  $\tau$')
    axA.patch.set_facecolor('none')
    sm = ScalarMappable(norm=norm, cmap=cmap)
    cb = fig.colorbar(sm, ax=axA, pad=0.02)
    cb.set_label(r'$\alpha$', fontsize=18)
    cb.ax.axhline(alpha_c, color='k', lw=1.6)
    cb.ax.text(1.6, alpha_c, r'$\alpha_c$', va='center', ha='left',
               transform=cb.ax.get_yaxis_transform(), fontsize=15)
    axA.text(0.04, 0.95, '(a) finite $\\Delta$: smooth crossover',
             transform=axA.transAxes, va='top', fontsize=16)

    # ── Panel (b): the sharp signature — lambda(alpha) and the order parameter ──
    axB = fig.add_subplot(gs[0, 1])
    C_LAM = '#1a1a1a'
    C_THETA = '#7d1d96'

    axB.axhline(0.0, color='#999999', lw=1.0, zorder=1)
    axB.axvline(alpha_c, color='#c9882e', lw=1.4, ls='--', zorder=1)
    axB.plot(a_grid, lam_grid, '-', color=C_LAM, lw=2.2, zorder=3,
             label=r'$\lambda(\alpha)$  (growth rate)')
    axB.plot(alphas_sim, np.interp(alphas_sim, a_grid, lam_grid), 'o',
             color=C_LAM, ms=6, zorder=4)
    axB.set_xlabel(r'Switching rate  $\alpha$')
    axB.set_ylabel(r'Invasion exponent  $\lambda(\alpha)$', color=C_LAM)
    axB.patch.set_facecolor('none')
    axB.text(alpha_c, axB.get_ylim()[1] * 0.92, r'$\alpha_c$', color='#c9882e',
             ha='center', va='top', fontsize=16)
    axB.text(0.04, 0.95, '(b) $\\Delta\\to\\infty$: sharp transition',
             transform=axB.transAxes, va='top', fontsize=16)

    axT = axB.twinx()
    axT.plot(a_grid, theta, '-', color=C_THETA, lw=2.4, zorder=2)
    axT.fill_between(a_grid, 0, theta, color=C_THETA, alpha=0.12)
    axT.set_ylabel(r'order parameter  $\theta=\max(0,\,2\lambda/V)$', color=C_THETA)
    axT.tick_params(axis='y', colors=C_THETA)
    axT.set_ylim(bottom=-0.02)
    axT.spines['right'].set_color(C_THETA)

    PLOT_DIR.mkdir(parents=True, exist_ok=True)
    stem = 'critical_point_order_parameter'
    for ext in ('svg', 'pdf'):
        outpath = PLOT_DIR / f'{stem}.{ext}'
        plt.savefig(outpath, dpi=300, format=ext,
                    bbox_inches='tight', facecolor='none', transparent=True)
        print(f'Saved: {outpath}')
    plt.close(fig)
    print(f'alpha_c = {alpha_c:.4f}')


if __name__ == '__main__':
    main()
