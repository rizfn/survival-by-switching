r"""How robust is switching rescue when the focal pair is embedded in a
larger random community?

Figure 1 (two panels):
  (a) probability that the consumer is still rescued by switching, given that it
      is a loser in both static environments, versus the total interaction
      strength sigma, for community sizes S = 1 ... 128.  The curves collapse:
      the number of extra species does not matter, only sigma.
  (b) why it decays.  The "switching bonus" lambda_fast - (lambda_A+lambda_B)/2
      stays pinned at its two-species value 1/6 whatever the community does,
      while the bonus *needed* for rescue, (|lambda_A|+|lambda_B|)/2, grows
      linearly in sigma.  Rescue fails when the hole gets deeper than the boost.

Usage:  python plot_embedding.py
"""

import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
PLOTS = HERE.parent / "plots"
PLOTS.mkdir(exist_ok=True)

# two-species reference values
BONUS_2SP = 1.0 / 6.0          # xbar_fast - (K_A+K_B)/2 = 5/3 - 3/2
NEED_2SP = 0.1                 # (|lam_A| + |lam_B|)/2 with lam_A = lam_B = -0.1
SIG_MAX = 0.7                  # beyond this the background community itself
                               # falls apart and the equilibria are unreliable


def load(path):
    rows = np.genfromtxt(path, delimiter="\t", names=True)
    return rows


def style():
    plt.rcParams.update({
        'font.size':        24,
        'axes.titlesize':   24,
        'axes.labelsize':   26,
        'xtick.labelsize':  21,
        'ytick.labelsize':  21,
        'axes.linewidth':   1.2,
        'xtick.direction':  'in',
        'ytick.direction':  'in',
        'xtick.major.size': 6,
        'ytick.major.size': 6,
        'legend.fontsize':  17,
        'pdf.fonttype':     42,
        # 'path' outlines every glyph, so plain text and mathtext look identical
        # everywhere.  With 'none' the SVG only names fonts and the viewer picks:
        # plain text carries a long fallback list and lands on a sans, but math
        # spans name DejaVu Sans alone and fall back to a serif wherever it is
        # missing, with letter spacing computed for the wrong font.
        'svg.fonttype':     'path',
    })


def main():
    style()
    d = load(OUT / "fast_scan_eps0.tsv")
    d = d[d['sigma'] <= SIG_MAX + 1e-9]

    Ss = np.unique(d['S']).astype(int)
    cmap = plt.get_cmap('viridis')

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6.4))

    # ---- panel (a): rescue probability collapses onto a function of sigma ----
    for i, S in enumerate(Ss):
        m = d['S'] == S
        sig = d['sigma'][m]
        p = d['n_rescued'][m] / np.maximum(d['n_loserboth'][m], 1)
        n = np.maximum(d['n_loserboth'][m], 1)
        err = np.sqrt(p * (1 - p) / n)
        c = cmap(i / max(len(Ss) - 1, 1))
        ax1.plot(sig, p, '-o', color=c, ms=5, lw=2, label=f"$S={S}$")
        ax1.fill_between(sig, p - err, p + err, color=c, alpha=0.25, lw=0)

    ax1.set_xlabel(r"interaction strength  $\sigma$")
    ax1.set_ylabel(r"$P(\mathrm{rescued}\ |\ \mathrm{loser\ in\ both})$")
    ax1.set_xlim(0, SIG_MAX)
    ax1.set_ylim(0, 1.02)
    ax1.legend(ncol=2, frameon=False, handlelength=1.2, columnspacing=1.0)
    ax1.text(-0.14, 1.02, "(a)", transform=ax1.transAxes, fontsize=26)

    # ---- panel (b): the boost is constant, the hole gets deeper ----
    m16 = d['S'] == 16
    sig = d['sigma'][m16]
    bon = d['mean_bonus'][m16]
    sd = d['sd_bonus'][m16]
    need = d['mean_need_lb'][m16]

    ax2.plot(sig, bon, '-', color='#1f6fb4', lw=3,
             label=r"boost from switching")
    ax2.fill_between(sig, bon - sd, bon + sd, color='#1f6fb4', alpha=0.25, lw=0)
    ax2.plot(sig, need, '-', color='#c2402a', lw=3,
             label=r"boost needed to survive")
    ax2.axhline(BONUS_2SP, ls=':', color='k', lw=1.6)
    ax2.text(0.02, BONUS_2SP + 0.012, r"$1/6$", fontsize=20)

    ax2.set_xlabel(r"interaction strength  $\sigma$")
    ax2.set_ylabel(r"growth-rate margin")
    ax2.set_xlim(0, SIG_MAX)
    ax2.set_ylim(0, 1.0)
    ax2.legend(frameon=False, loc='upper left')
    ax2.text(-0.14, 1.02, "(b)", transform=ax2.transAxes, fontsize=26)

    fig.tight_layout()
    for ext in ("svg",):
        fig.savefig(PLOTS / f"embedding_rescue_rA1_KA1_gA1.1_rB4_KB2_gB2.1"
                            f"_sigmax{SIG_MAX}.{ext}", bbox_inches='tight')
    plt.close(fig)

    # ------------------------------------------------------------------ report
    print("P(rescued | loser in both), by sigma and S")
    hdr = "sigma  " + "".join(f"S={S:<7d}" for S in Ss)
    print(hdr)
    for s in np.unique(d['sigma']):
        row = f"{s:5.2f}  "
        for S in Ss:
            m = (d['S'] == S) & (np.abs(d['sigma'] - s) < 1e-9)
            p = d['n_rescued'][m][0] / max(d['n_loserboth'][m][0], 1)
            row += f"{p:<9.3f}"
        print(row)

    print("\nswitching boost (S=16):")
    for s, b, e, nd in zip(sig, bon, sd, need):
        print(f"  sigma={s:4.2f}  boost={b:7.4f} +- {e:6.4f}   needed={nd:6.4f}")

    floquet_figure()


def floquet_figure():
    """Finite switching period: the Floquet exponent and the rescue fraction."""
    o = load(OUT / "ode_scan.tsv")
    o = o[o['S'] == 16]
    sigs = np.unique(o['sigma'])
    cols = ['#222222', '#1f6fb4', '#c2402a']

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6.4))
    for c, s in zip(cols, sigs):
        m = o['sigma'] == s
        T, lam = o['T'][m], o['mean_lam'][m]
        frac = o['n_rescued'][m] / np.maximum(o['n_loserboth'][m], 1)
        ax1.plot(T, lam, '-o', color=c, ms=5, lw=2.5, label=rf"$\sigma={s:.1f}$")
        ax2.plot(T, frac, '-o', color=c, ms=5, lw=2.5, label=rf"$\sigma={s:.1f}$")

    ax1.axhline(0, ls='--', color='0.5', lw=1.4)
    ax1.axhline(1 / 15, ls=':', color='0.5', lw=1.4)
    ax1.text(0.055, 1 / 15 + 0.004, r"$1/15$", fontsize=19)
    ax1.set_xscale('log')
    ax1.set_xlabel(r"switching period  $T$")
    ax1.set_ylabel(r"invasion (Floquet) exponent  $\lambda$")
    ax1.legend(frameon=False, loc='lower left')
    ax1.text(-0.14, 1.02, "(a)", transform=ax1.transAxes, fontsize=26)

    ax2.set_xscale('log')
    ax2.set_xlabel(r"switching period  $T$")
    ax2.set_ylabel(r"$P(\mathrm{rescued}\ |\ \mathrm{loser\ in\ both})$")
    ax2.set_ylim(0, 1.05)
    ax2.legend(frameon=False, loc='lower left')
    ax2.text(-0.14, 1.02, "(b)", transform=ax2.transAxes, fontsize=26)

    fig.tight_layout()
    for ext in ("svg",):
        fig.savefig(PLOTS / f"embedding_floquet_S16_rA1_KA1_gA1.1"
                            f"_rB4_KB2_gB2.1.{ext}", bbox_inches='tight')
    plt.close(fig)


if __name__ == "__main__":
    main()
