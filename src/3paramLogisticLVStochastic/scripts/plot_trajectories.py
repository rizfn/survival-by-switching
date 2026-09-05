import glob
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec


SCRIPT_DIR = Path(__file__).resolve().parent
ROOT_DIR = SCRIPT_DIR.parent
OUT_BASE = ROOT_DIR / 'outputs' / 'trajectories'
PLOT_DIR = ROOT_DIR / 'plots' / 'trajectories'

ALPHA_C = 1.5565  # critical switching rate for the standard parameters


def read_traj_dir(param_dir):
    """Return (alpha, y0, y_ext, t_max, {traj_id: (t_array, logy_array)})."""
    meta = {}
    traj = {}
    path = Path(param_dir) / 'traj.tsv'
    with open(path) as handle:
        for line in handle:
            s = line.strip()
            if not s:
                continue
            if s.startswith('#'):
                key, val = s[1:].split('\t')
                meta[key.strip()] = float(val)
                continue
            if s.startswith('traj'):
                continue
            i, t, logy = s.split('\t')
            traj.setdefault(int(i), ([], []))
            traj[int(i)][0].append(float(t))
            traj[int(i)][1].append(float(logy))
    traj = {i: (np.array(t), np.array(y)) for i, (t, y) in traj.items()}
    return meta['alpha'], meta['y0'], meta['y_ext'], meta['t_max'], traj


def regime_label(alpha):
    if alpha < ALPHA_C - 1e-3:
        return 'sub-critical'
    if alpha > ALPHA_C + 1e-3:
        return 'super-critical'
    return 'critical'


def main():
    dirs = sorted(p for p in glob.glob(str(OUT_BASE / '*')) if Path(p).is_dir())
    if not dirs:
        raise SystemExit(f"No trajectory directories under {OUT_BASE}")
    runs = [read_traj_dir(d) for d in dirs]
    runs.sort(key=lambda r: r[0])  # by alpha: sub, crit, super

    plt.rcParams.update({
        'font.size':        20,
        'axes.labelsize':   20,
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

    C_SURV = '#7d1d96'   # survived to t_max
    C_DEAD = '#b8b8b8'   # hit the extinction barrier

    n = len(runs)
    fig = plt.figure(figsize=(5.2 * n, 4.6))
    fig.patch.set_facecolor('none')
    gs = GridSpec(1, n, left=0.08, right=0.98, top=0.90, bottom=0.15, wspace=0.08)

    log_y0 = np.log(runs[0][1])
    log_yext = np.log(runs[0][2])
    t_max = runs[0][3]

    axes = []
    for j, (alpha, y0, y_ext, tm, traj) in enumerate(runs):
        ax = fig.add_subplot(gs[0, j], sharey=axes[0] if axes else None)
        axes.append(ax)
        for i, (t, logy) in traj.items():
            died = logy[-1] <= np.log(y_ext) + 1e-9
            ax.plot(t, logy, color=(C_DEAD if died else C_SURV),
                    linewidth=1.0, alpha=0.85,
                    zorder=(1 if died else 3))
        ax.axhline(np.log(y_ext), ls='--', color='#1a1a1a', lw=1.3, zorder=4)
        ax.axhline(np.log(y0), ls=':', color='#1a1a1a', lw=1.1, zorder=4)
        ax.set_xlim(0, t_max)
        ax.set_xlabel(r'Time $t$', labelpad=4)
        ax.patch.set_facecolor('none')
        ax.text(0.95, 0.95, rf'$\alpha={alpha:.3f}$' + '\n' + regime_label(alpha),
                transform=ax.transAxes, ha='right', va='top', fontsize=17)
        if j == 0:
            ax.set_ylabel(r'$\log y$', labelpad=2)
            ax.text(t_max * 0.02, np.log(y_ext) + 0.3, r'extinction barrier',
                    fontsize=13, color='#1a1a1a', va='bottom')
        else:
            plt.setp(ax.get_yticklabels(), visible=False)

    PLOT_DIR.mkdir(parents=True, exist_ok=True)
    stem = 'logy_trajectories'
    for ext in ('svg', 'pdf'):
        outpath = PLOT_DIR / f'{stem}.{ext}'
        plt.savefig(outpath, dpi=300, format=ext,
                    bbox_inches='tight', facecolor='none', transparent=True)
        print(f'Saved: {outpath}')
    plt.close(fig)


if __name__ == '__main__':
    main()
