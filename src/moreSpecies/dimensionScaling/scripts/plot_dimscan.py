r"""How often can finite-rate switching rescue a species that infinitely fast
switching cannot, as a function of the number of species?

(a) the share of cases rescued, among those where fast switching fails at every
    duty cycle, for both invader-coupling scalings.
(b) the switching period that does it, when one exists.

Reads the per-system checkpoint file and aggregates it, so a half-finished
dimension is still usable.

Usage:  python plot_dimscan.py
"""

import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
PLOTS = HERE.parent / "plots" / "lotkaVolterra"
PLOTS.mkdir(parents=True, exist_ok=True)

MIN_SYS = 15          # below this a dimension is too thin to plot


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
        # outline the glyphs so plain text and mathtext cannot pick up different
        # fonts in whatever program opens the file
        'svg.fonttype':     'path',
    })


def main():
    style()
    f = OUT / "dimscan_detail.tsv"
    if not f.exists():
        print("no outputs/dimscan_detail.tsv -- run scripts/simulate_dimscan first")
        return
    d = np.atleast_1d(np.genfromtxt(f, delimiter="\t", names=True))
    if d.size == 0:
        print("checkpoint file is still empty")
        return
    # the control run, where the invader's coupling is scaled with community size
    # exactly as the residents' is.  Overlaying the two shows how much of the
    # apparent dimensional trend was the mismatch rather than the geometry.
    fc = OUT / "dimscan_cmatched.tsv"
    dc = (np.atleast_1d(np.genfromtxt(fc, delimiter="\t", names=True))
          if fc.exists() else None)

    s_int, eps, eta = d['s_int'][0], d['eps'][0], d['eta'][0]
    ns = np.unique(d['n']).astype(int)

    dim, frac, sem, ntot, Tmed, Tlo, Thi, lam = [], [], [], [], [], [], [], []
    for n in ns:
        r = d[d['n'] == n]
        N = len(r)
        k = int(r['saved'].sum())
        p = k / N
        dim.append(n + 1); ntot.append(N)
        frac.append(100 * p)
        # binomial standard error; for k = 0 quote the 68% one-sided bound
        sem.append(100 * (np.sqrt(p * (1 - p) / N) if k else 1 - 0.32 ** (1 / N)))
        T = r['Tstar'][np.isfinite(r['Tstar'])]
        Tmed.append(np.median(T) if len(T) else np.nan)
        Tlo.append(np.quantile(T, 0.16) if len(T) > 2 else np.nan)
        Thi.append(np.quantile(T, 0.84) if len(T) > 2 else np.nan)
        L = r['lam_best'][np.isfinite(r['lam_best'])]
        lam.append(np.median(L) if len(L) else np.nan)
    dim = np.array(dim); frac = np.array(frac); sem = np.array(sem)
    ntot = np.array(ntot); Tmed = np.array(Tmed)
    Tlo = np.array(Tlo); Thi = np.array(Thi)

    print(f"\ninteraction strength {s_int}, environmental contrast {eps}, "
          f"interaction contrast {eta}\n")
    print(f"{'species':>8}{'residents':>11}{'systems':>9}{'rescued':>9}"
          f"{'% rescued':>14}{'T* median':>11}{'lam* median':>13}")
    for i, n in enumerate(ns):
        r = d[d['n'] == n]
        print(f"{dim[i]:>8}{n:>11}{ntot[i]:>9}{int(r['saved'].sum()):>9}"
              f"{frac[i]:>9.1f} +-{sem[i]:>4.1f}{Tmed[i]:>11.2f}{lam[i]:>13.4f}")
    print(f"\nlargest disagreement between the fastest protocol tested and the "
          f"fast-switching limit: {np.nanmax(d['fast_gap']):.1e}"
          f"   (internal consistency check)")
    thin = dim[ntot < MIN_SYS]
    if len(thin):
        print(f"dimensions with fewer than {MIN_SYS} systems (not plotted): "
              f"{list(thin)}")

    ok = ntot >= MIN_SYS
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6.4))

    # --- (a) how often finite-rate switching wins -------------------------
    ax1.errorbar(dim[ok], frac[ok], yerr=sem[ok], fmt='-o', color='#1f77b4',
                 ms=10, lw=2.6, capsize=6, elinewidth=2,
                 label="invader coupling unscaled")
    if dc is not None:
        nsc = np.unique(dc['n']).astype(int)
        dd, ff, ee = [], [], []
        for n in nsc:
            r = dc[dc['n'] == n]
            N = len(r); k = int(r['saved'].sum()); q = k / N
            dd.append(n + 1); ff.append(100 * q)
            ee.append(100 * np.sqrt(q * (1 - q) / N))
        ax1.errorbar(dd, ff, yerr=ee, fmt='-s', color='#2ca02c', ms=9, lw=2.4,
                     capsize=5, elinewidth=1.8,
                     label=r"scaled like residents ($1/\sqrt{n}$)")
        print("\n=== control: invader coupling scaled like the residents ===")
        for i in range(len(dd)):
            print(f"  {dd[i]:>3} species: {ff[i]:>5.1f} +- {ee[i]:.1f} %")
    ax1.legend(frameon=False, loc='upper left', fontsize=17)
    ax1.axhline(0, color='0.4', lw=1.4, ls='--')
    ax1.set_xlabel("number of species")
    ax1.set_ylabel("% rescued by finite rate only")
    ax1.set_xticks(dim[ok][::max(1, len(dim[ok]) // 8)])
    ax1.set_ylim(-1.0, max(2.0, np.nanmax((frac + sem)[ok]) * 1.2))
    ax1.text(-0.15, 1.03, "(a)", transform=ax1.transAxes, fontsize=26)

    # --- (b) the period that does it --------------------------------------
    m = ok & np.isfinite(Tmed)
    if m.any():
        ax2.plot(dim[m], Tmed[m], '-o', color='#d62728', ms=10, lw=2.6,
                 label="median")
        good = m & np.isfinite(Tlo) & np.isfinite(Thi)
        if good.any():
            ax2.fill_between(dim[good], Tlo[good], Thi[good], color='#d62728',
                             alpha=0.22, lw=0, label="16-84%")
        ax2.legend(frameon=False, loc='best')
    ax2.set_yscale('log')
    ax2.set_xlabel("number of species")
    ax2.set_ylabel(r"best switching period  $T^*$")
    ax2.set_xticks(dim[ok][::max(1, len(dim[ok]) // 8)])
    ax2.grid(True, which='minor', ls=':', lw=0.5, color='0.8', alpha=0.7)
    ax2.text(-0.16, 1.03, "(b)", transform=ax2.transAxes, fontsize=26)

    fig.tight_layout()
    name = f"dimscan_sint{s_int:g}_eps{eps:g}_eta{eta:g}.svg"
    fig.savefig(PLOTS / name, bbox_inches='tight')
    plt.close(fig)
    print(f"\nwrote plots/{name}")


if __name__ == "__main__":
    main()
