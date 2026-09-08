r"""The scale-free geometric test: how much does switching at a finite rate buy
over switching infinitely fast, against the number of species?

(a) the share of systems where finite-rate switching clearly wins.  The
    two-species row sets the numerical floor.
(b) how big the gain is when it happens.

Reads outputs/clean_dimscan_delta*.tsv (written by clean_dimscan.py, one row per
dimension, so a half-finished run still plots).

Usage:  python plot_clean.py
"""

import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
PLOTS = HERE.parent / "plots" / "cleanGeometry"
PLOTS.mkdir(parents=True, exist_ok=True)


def style():
    plt.rcParams.update({
        'font.size':        24,
        'axes.labelsize':   26,
        'xtick.labelsize':  21,
        'ytick.labelsize':  21,
        'axes.linewidth':   1.2,
        'xtick.direction':  'in',
        'ytick.direction':  'in',
        'xtick.major.size': 6,
        'ytick.major.size': 6,
        'legend.fontsize':  18,
        'axes.grid':        True,
        'grid.linestyle':   ':',
        'grid.linewidth':   0.9,
        'grid.color':       '0.6',
        'grid.alpha':       0.7,
        'axes.axisbelow':   True,
        # outline every glyph so plain text and maths cannot pick up different
        # fonts in whatever program opens the file
        'svg.fonttype':     'path',
    })


def main():
    style()
    files = sorted(OUT.glob("clean_dimscan_delta*.tsv"))
    if not files:
        print("no outputs/clean_dimscan_delta*.tsv -- run clean_dimscan.py first")
        return
    f = files[0]
    d = np.atleast_2d(np.genfromtxt(f, delimiter="\t", skip_header=1))
    d = d[np.isfinite(d[:, 0])]
    d = d[np.argsort(d[:, 1])]
    dim, nsys = d[:, 1], d[:, 2]
    p90, p99, mx, pct = d[:, 4], d[:, 5], d[:, 6], d[:, 7]
    floor = p99[0]                      # the two-species row IS the floor
    err = 100 * np.sqrt((pct / 100) * (1 - pct / 100) / nsys)

    print(f"\nread {f.name}\n")
    print(f"{'species':>8}{'systems':>9}{'% positive':>13}{'90th':>11}"
          f"{'99th':>11}{'max':>11}")
    for i in range(len(dim)):
        print(f"{int(dim[i]):>8}{int(nsys[i]):>9}{pct[i]:>9.1f} +-{err[i]:>3.1f}"
              f"{p90[i]:>11.2e}{p99[i]:>11.2e}{mx[i]:>11.2e}")
    m = dim >= 3
    print(f"\ntwo species: {pct[0]:.1f}%  (largest excess {mx[0]:.1e} = numerical floor)")
    print(f"three species and up: mean {pct[m].mean():.1f}%, "
          f"range {pct[m].min():.1f}-{pct[m].max():.1f}%")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6.4))

    # --- (a) how often finite rate wins ----------------------------------
    ax1.errorbar(dim, pct, yerr=err, fmt='-o', color='#1f77b4', ms=10, lw=2.6,
                 capsize=6, elinewidth=2)
    ax1.axhline(0, color='0.4', lw=1.4, ls='--')
    ax1.axhspan(pct[m].mean() - pct[m].std(), pct[m].mean() + pct[m].std(),
                color='#1f77b4', alpha=0.12, lw=0)
    ax1.set_xlabel("number of species")
    ax1.set_ylabel("% where finite rate wins")
    ax1.set_ylim(-1.5, max(pct) * 1.3)
    ax1.set_xticks(dim[::max(1, len(dim) // 8)].astype(int))
    ax1.text(-0.15, 1.03, "(a)", transform=ax1.transAxes, fontsize=26)

    # --- (b) how big the gain is -----------------------------------------
    ax2.plot(dim[m], p99[m], '-o', color='#d62728', ms=9, lw=2.6, label="99th pct")
    ax2.plot(dim[m], p90[m], '-s', color='#ff7f0e', ms=8, lw=2.4, label="90th pct")
    ax2.axhline(floor, color='0.35', lw=1.8, ls='--')
    ax2.text(dim[-1], floor * 1.4, "numerical floor", fontsize=17, color='0.35',
             ha='right')
    ax2.set_yscale('log')
    ax2.set_xlabel("number of species")
    ax2.set_ylabel("excess growth rate")
    ax2.set_xticks(dim[::max(1, len(dim) // 8)].astype(int))
    ax2.grid(True, which='minor', ls=':', lw=0.5, color='0.8', alpha=0.7)
    ax2.legend(frameon=False, loc='upper right')
    ax2.text(-0.17, 1.03, "(b)", transform=ax2.transAxes, fontsize=26)

    fig.tight_layout()
    name = "clean_excess_vs_species.svg"
    fig.savefig(PLOTS / name, bbox_inches='tight')
    plt.close(fig)
    print(f"\nwrote plots/cleanGeometry/{name}")


if __name__ == "__main__":
    main()
