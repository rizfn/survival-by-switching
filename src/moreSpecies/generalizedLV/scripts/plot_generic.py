r"""Which species does a community throw out in both environments, and can
switching bring any of them back?

Figure 1 -- against the competition strength a, one line per community size S:
  (a) fraction of all species that are eliminated in both fixed environments
  (b) of those, the fraction that survive under fast switching

Figure 2 -- against the switching rate alpha: (a) deterministic switching, each
  environment held for exactly 1/alpha; (b) random switching, the environment
  flipping at rate alpha.  One curve per community size, all at the same
  competition strength.

Points where the equilibrium solver failed on more than MAX_FAIL of the draws are
dropped: there the community has more than one possible outcome, so a single
equilibrium is not well defined.

Usage:  python plot_generic.py
"""

import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
PLOTS = HERE.parent / "plots"
PLOTS.mkdir(exist_ok=True)

MAX_FAIL = 0.05
MIN_LB = 20        # need this many eliminated species before quoting a fraction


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
        'axes.grid':        True,
        'grid.linestyle':   ':',
        'grid.linewidth':   0.9,
        'grid.color':       '0.6',
        'grid.alpha':       0.7,
        'axes.axisbelow':   True,
        'pdf.fonttype':     42,
        # 'path' outlines every glyph, so plain text and mathtext look identical
        # everywhere.  With 'none' the SVG only names fonts and the viewer picks:
        # plain text carries a long fallback list and lands on a sans, but math
        # spans name DejaVu Sans alone and fall back to a serif wherever it is
        # missing, with letter spacing computed for the wrong font.
        'svg.fonttype':     'path',
    })


def logminor(*axes):
    """Faint minor gridlines too, which log axes badly need."""
    for ax in axes:
        ax.grid(True, which='minor', ls=':', lw=0.5, color='0.8', alpha=0.7)


def load(name):
    d = np.genfromtxt(OUT / name, delimiter="\t", names=True)
    keep = d['n_fail'] / np.maximum(d['n_fail'] + d['n_species'], 1) < MAX_FAIL
    d = d[keep]
    return d[np.argsort(d['a'])]


def series(d, S):
    """Fraction of species eliminated in both, and the fraction of those rescued."""
    r = d[d['S'] == S]
    frac_elim = r['n_loserboth'] / np.maximum(r['n_species'], 1)
    nlb = r['n_loserboth']
    ok = nlb >= MIN_LB
    frac_res = np.where(ok, r['n_rescued'] / np.maximum(nlb, 1), np.nan)
    err = np.where(ok, np.sqrt(frac_res * (1 - frac_res) / np.maximum(nlb, 1)), np.nan)
    return r, frac_elim, frac_res, err, ok


def fig_vs_a(d, Ss, cmap):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6.4))
    for i, S in enumerate(Ss):
        c = cmap(i / max(len(Ss) - 1, 1))
        r, fe, fr, err, ok = series(d, S)
        ax1.plot(r['a'], fe, '-o', color=c, ms=6, lw=2.5, label=f"$S={S}$")
        if ok.any():
            ax2.plot(r['a'][ok], fr[ok], '-o', color=c, ms=6, lw=2.5, label=f"$S={S}$")
            ax2.fill_between(r['a'][ok], (fr - err)[ok], (fr + err)[ok],
                             color=c, alpha=0.22, lw=0)

    ax1.set_xscale('log')
    ax1.set_xlabel(r"competition strength  $a$")
    ax1.set_ylabel("fraction eliminated in both")
    ax1.set_ylim(0, 0.6)
    ax1.legend(frameon=False, loc='upper left', ncol=2,
               handlelength=1.2, columnspacing=1.0)
    ax1.text(-0.14, 1.02, "(a)", transform=ax1.transAxes, fontsize=26)

    ax2.set_xscale('log')
    ax2.set_xlabel(r"competition strength  $a$")
    ax2.set_ylabel("of those, fraction rescued")
    ax2.set_ylim(0, 1.05)
    ax2.legend(frameon=False, loc='lower left', ncol=2,
               handlelength=1.2, columnspacing=1.0)
    ax2.text(-0.14, 1.02, "(b)", transform=ax2.transAxes, fontsize=26)
    logminor(ax1, ax2)

    fig.tight_layout()
    for ext in ("svg",):
        fig.savefig(PLOTS / f"generic_vs_a_eg0.4_eK0.{ext}", bbox_inches='tight')
    plt.close(fig)


def fig_vs_alpha():
    """Rescued fraction against the switching rate, one panel per protocol.

    Every curve uses the same competition strength, so only the community size
    changes between them.
    """
    f = OUT / "generic_alpha.tsv"
    if not f.exists():
        print("(no generic_alpha.tsv yet -- skipping the switching-rate figure)")
        return
    o = np.atleast_1d(np.genfromtxt(f, delimiter="\t", names=True))
    o = o[np.isfinite(o['S']) & np.isfinite(o['alpha'])]
    if o.size < 4:
        print("(generic_alpha.tsv still filling up -- skipping)")
        return

    Ss = np.unique(o['S']).astype(int)
    a_fixed = o['a'][0]
    cmap = plt.get_cmap('viridis')
    titles = {0: "deterministic switching", 1: "random switching"}

    fig, axes = plt.subplots(1, 2, figsize=(16, 6.4), sharey=True)
    for proto, ax in zip((0, 1), axes):
        for i, S in enumerate(Ss):
            c = cmap(i / max(len(Ss) - 1, 1))
            m = (o['S'] == S) & (o['protocol'] == proto)
            if not m.any():
                continue
            r = o[m][np.argsort(o['alpha'][m])]
            nlb = np.maximum(r['n_loserboth'], 1)
            p = r['n_rescued'] / nlb
            err = np.sqrt(p * (1 - p) / nlb)
            ax.plot(r['alpha'], p, '-o', color=c, ms=5, lw=2.4, label=f"$S={S}$")
            ax.fill_between(r['alpha'], p - err, p + err, color=c, alpha=0.2, lw=0)
        ax.set_xscale('log')
        ax.set_xlabel(r"switching rate  $\alpha$")
        ax.set_ylim(-0.02, 1.02)
        ax.text(0.04, 0.93, titles[proto], transform=ax.transAxes, fontsize=21)
    axes[0].set_ylabel("of those, fraction rescued")
    axes[0].legend(frameon=False, loc='center left', ncol=1)
    axes[0].text(-0.14, 1.02, "(a)", transform=axes[0].transAxes, fontsize=26)
    axes[1].text(-0.06, 1.02, "(b)", transform=axes[1].transAxes, fontsize=26)
    axes[1].text(0.97, 0.06, rf"$a={a_fixed:g}$ throughout", transform=axes[1].transAxes,
                 fontsize=19, color='0.35', ha='right')
    logminor(*axes)

    fig.tight_layout()
    for ext in ("svg",):
        fig.savefig(PLOTS / f"generic_vs_alpha_a{a_fixed:g}_eg0.4.{ext}",
                    bbox_inches='tight')
    plt.close(fig)

    print("\n=== switching rate (a = %g throughout) ===" % a_fixed)
    for S in Ss:
        for proto, lab in ((0, 'deterministic'), (1, 'random')):
            m = (o['S'] == S) & (o['protocol'] == proto)
            if not m.any():
                continue
            r = o[m][np.argsort(o['alpha'][m])]
            p = r['n_rescued'] / np.maximum(r['n_loserboth'], 1)
            plateau = p[-1]

            def cross(frac):
                t = frac * plateau
                k = np.where(p < t)[0]
                if len(k) and k[-1] + 1 < len(p):
                    j = k[-1]
                    return np.exp(np.interp(t, [p[j], p[j + 1]],
                                            [np.log(r['alpha'][j]),
                                             np.log(r['alpha'][j + 1])]))
                return np.nan
            elim = r['n_loserboth'][0] / (r['n_ok'][0] * S)
            print(f"  S={S:<4} {lab:<14} eliminated {elim:.3f}   plateau {plateau:.3f}"
                  f"   alpha_c {cross(0.5):.4f}   alpha(95%) {cross(0.95):.3f}")


def load_all():
    """The main scan, plus S=256 if it has been run."""
    d = load("generic_competitive.tsv")
    extra = OUT / "generic_competitive_S256.tsv"
    if extra.exists():
        e = np.genfromtxt(extra, delimiter="\t", names=True)
        e = e[e['n_fail'] / np.maximum(e['n_fail'] + e['n_species'], 1) < MAX_FAIL]
        if e.size:
            d = np.concatenate([d, np.atleast_1d(e)])
    return d[np.argsort(d['a'])]


def _curves(S, E, y, Ss):
    out = []
    for s in Ss:
        m = S == s
        if m.sum() < 3:
            continue
        o = np.argsort(E[m])
        out.append((s, E[m][o], y[m][o]))
    return out


def _scatter(S, E, y, Ss, npts=10):
    """Relative spread across community sizes at matched harshness. 0 = collapse."""
    cs = _curves(S, E, y, Ss)
    if len(cs) < 3:
        return np.nan
    lo = max(c[1].min() for c in cs)
    hi = min(c[1].max() for c in cs)
    if hi <= lo:
        return np.nan
    g = np.linspace(lo, hi, npts)
    v = np.array([np.interp(g, x, yy) for _, x, yy in cs])
    return float(np.mean(np.std(v, axis=0) / np.abs(np.mean(v, axis=0))))


def fig_diversity(d):
    """Is harshness enough to explain everything, or does size matter separately?

    (a) the share of eliminated species that switching saves, against harshness.
        The curves are ordered by community size, so harshness alone does NOT
        collapse them -- that separation IS the result.
    (b) the collapse that does work.  Dividing -ln(1-R) by S^p removes the size
        dependence entirely, with p fitted from the data.
    """
    d = d[d['n_loserboth'] >= MIN_LB]
    # the summary table uses every point; the collapse needs enough failures for
    # a meaningful logarithm
    dall = d
    nfail = d['n_loserboth'] - d['n_rescued']
    d = d[(nfail >= 8) & (nfail < d['n_loserboth'])]
    S = d['S']
    E = d['n_loserboth'] / d['n_species']
    R = d['n_rescued'] / d['n_loserboth']
    y = -np.log(1.0 - R)
    Ss = np.unique(S).astype(int)
    Ss = Ss[Ss >= 16]
    cmap = plt.get_cmap('viridis')

    # how well does harshness alone do?
    s_raw = _scatter(S, E, R, Ss)
    # best exponent p in  -ln(1-R) / S^p
    ps = np.linspace(0.0, 1.5, 151)
    sc = np.array([_scatter(S, E, y / S**pp, Ss) for pp in ps])
    good = np.isfinite(sc)
    p_best = ps[good][np.argmin(sc[good])]
    s_best = np.nanmin(sc[good])
    s_half = _scatter(S, E, y / np.sqrt(S), Ss)
    s_one = _scatter(S, E, y / S, Ss)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6.4))
    for i, s in enumerate(Ss):
        c = cmap(i / max(len(Ss) - 1, 1))
        m = S == s
        o = np.argsort(E[m])
        ax1.plot(E[m][o], R[m][o], '-o', color=c, ms=6, lw=2.2, label=f"$S={s}$")
        ax2.plot(E[m][o], (y[m] / s**p_best)[o], '-o', color=c, ms=6, lw=2.2,
                 label=f"$S={s}$")

    ax1.set_xlabel("harshness: fraction eliminated in both")
    ax1.set_ylabel("of those, fraction rescued")
    ax1.set_ylim(0, 1.05)
    ax1.legend(frameon=False, loc='lower left', ncol=2,
               handlelength=1.2, columnspacing=1.0)
    ax1.text(-0.14, 1.04, "(a)", transform=ax1.transAxes, fontsize=26)
    ax1.text(0.97, 0.93, f"no collapse\nspread {s_raw*100:.0f}%",
             transform=ax1.transAxes, fontsize=19, color='0.3', ha='right', va='top')

    ax2.set_xlabel("harshness: fraction eliminated in both")
    ax2.set_ylabel(rf"$-\ln(1-R)\,/\,S^{{{p_best:.2f}}}$")
    ax2.set_ylim(bottom=0)
    ax2.text(-0.16, 1.04, "(b)", transform=ax2.transAxes, fontsize=26)
    ax2.text(0.97, 0.93, f"collapses\nspread {s_best*100:.0f}%",
             transform=ax2.transAxes, fontsize=19, color='0.3', ha='right', va='top')
    # the exponent describes this range but is not the underlying law: see fig_tail
    ax2.text(0.97, 0.06, "(empirical fit over this range)", transform=ax2.transAxes,
             fontsize=16, color='0.45', ha='right')

    fig.tight_layout()
    for ext in ("svg",):
        fig.savefig(PLOTS / f"generic_collapse_eg0.4_eK0.{ext}", bbox_inches='tight')
    plt.close(fig)

    print("\n=== does harshness alone explain it? ===")
    print(f"  R against harshness alone            spread across S = {s_raw*100:5.1f}%")
    print(f"  -ln(1-R)/S^{p_best:.2f} against harshness     spread across S = {s_best*100:5.1f}%"
          f"   <- best exponent")
    print(f"  -ln(1-R)/sqrt(S)                     spread across S = {s_half*100:5.1f}%")
    print(f"  -ln(1-R)/S                           spread across S = {s_one*100:5.1f}%")
    print("  sizes used:", list(Ss), " points:", len(S))

    Sa = dall['S']
    Ea_all = dall['n_loserboth'] / dall['n_species']
    Ra_all = dall['n_rescued'] / dall['n_loserboth']
    Ssa = np.unique(Sa).astype(int); Ssa = Ssa[Ssa >= 16]
    print("\n=== at matched harshness ===")
    print(f"{'E':>6}" + "".join(f"{'S='+str(s):>22}" for s in Ssa))
    print(f"{'':6}" + "".join(f"{'R':>7}{'P':>7}{'k':>8}" for _ in Ssa))
    for e in (0.05, 0.10, 0.20, 0.30):
        row = f"{e:>6.2f}"
        for s in Ssa:
            m = Sa == s
            o = np.argsort(Ea_all[m]); Ea = Ea_all[m][o]
            if not (Ea.min() <= e <= Ea.max()):
                row += f"{'-':>7}{'-':>7}{'-':>8}"; continue
            r = np.interp(e, Ea, Ra_all[m][o])
            row += f"{r:>7.2f}{e*r:>7.3f}{e*r*s:>8.1f}"
        print(row)


def fig_theory(d):
    """The self-consistent equations against the simulated communities.

    Points are simulations; lines are the theory of scripts/theory_cavity.py,
    which solves a small set of transcendental equations and never builds a
    community at all.  Nothing is fitted.
    """
    f = OUT / "theory_curve.tsv"
    if not f.exists():
        print("(no theory_curve.tsv -- run: python scripts/theory_cavity.py curve)")
        return
    t = np.atleast_1d(np.genfromtxt(f, delimiter="\t", names=True))
    t = t[np.isfinite(t['S']) & np.isfinite(t['E'])]
    if t.size < 4:
        print("(theory_curve.tsv still filling up -- skipping)")
        return

    d = d[d['n_loserboth'] >= MIN_LB]
    Ss = [s for s in np.unique(d['S']).astype(int) if s >= 16
          and (t['S'] == s).any()]
    cmap = plt.get_cmap('viridis')

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6.4))
    for i, S in enumerate(Ss):
        c = cmap(i / max(len(Ss) - 1, 1))
        m = d['S'] == S
        o = np.argsort(d['a'][m])
        E = (d['n_loserboth'][m] / d['n_species'][m])[o]
        R = (d['n_rescued'][m] / d['n_loserboth'][m])[o]
        ax1.plot(d['a'][m][o], E, 'o', color=c, ms=7, label=f"$S={S}$")
        ax2.plot(d['a'][m][o], R, 'o', color=c, ms=7, label=f"$S={S}$")

        mt = t['S'] == S
        ot = np.argsort(t['a'][mt])
        ax1.plot(t['a'][mt][ot], t['E'][mt][ot], '-', color=c, lw=2.4)
        good = t['R'][mt][ot] > 0
        ax2.plot(t['a'][mt][ot][good], t['R'][mt][ot][good], '-', color=c, lw=2.4)

    for ax in (ax1, ax2):
        ax.set_xscale('log')
        ax.set_xlabel(r"competition strength  $a$")
    ax1.set_ylabel("fraction eliminated in both")
    ax1.set_ylim(0, 0.65)
    ax1.legend(frameon=False, loc='upper left', ncol=2,
               handlelength=1.2, columnspacing=1.0)
    ax1.text(-0.14, 1.02, "(a)", transform=ax1.transAxes, fontsize=26)
    ax2.set_ylabel("of those, fraction rescued")
    ax2.set_ylim(0, 1.05)
    ax2.text(-0.14, 1.02, "(b)", transform=ax2.transAxes, fontsize=26)
    ax2.text(0.03, 0.10, "points: simulated communities\nlines: self-consistent equations",
             transform=ax2.transAxes, fontsize=18, color='0.3')
    logminor(ax1, ax2)

    fig.tight_layout()
    for ext in ("svg",):
        fig.savefig(PLOTS / f"generic_theory_eg0.4_eK0.{ext}", bbox_inches='tight')
    plt.close(fig)

    # how close is it, at matched (S, a)?
    eE, eR = [], []
    for S in Ss:
        m = d['S'] == S; mt = t['S'] == S
        ot = np.argsort(t['a'][mt])
        ta, tE, tR = t['a'][mt][ot], t['E'][mt][ot], t['R'][mt][ot]
        for j in np.where(m)[0]:
            a = d['a'][j]
            if not (ta.min() <= a <= ta.max()):
                continue
            eE.append(abs(np.interp(a, ta, tE) - d['n_loserboth'][j] / d['n_species'][j]))
            eR.append(abs(np.interp(a, ta, tR) - d['n_rescued'][j] / d['n_loserboth'][j]))
    print(f"\n=== theory vs simulation ({len(eE)} matched points) ===")
    print(f"  fraction eliminated in both : mean error {np.mean(eE):.3f}")
    print(f"  of those, fraction rescued  : mean error {np.mean(eR):.3f}")


def fig_tail(d):
    """Is the stretched exponential real?

    (a) -ln(1-R) against community size at matched harshness.  The equations can
        be pushed to S = 2e5, far past what can be simulated, so the law can be
        read off rather than fitted.  A stretched exponential fitted on the
        simulated range and extrapolated falls badly behind; the Gaussian law
        b^2 S/2 tracks it.
    (b) the local slope d ln[-ln(1-R)] / d ln S.  If the stretched exponential
        were a real law this would sit flat at 0.83.  It climbs to 1.
    """
    files = sorted(OUT.glob("tail_sweep_E*.tsv"))
    if not files:
        print("(no tail_sweep_E*.tsv -- run: python scripts/tail_analysis.py 0.2)")
        return
    sweeps = {}
    for f in files:
        Et = float(f.stem.split("E")[-1])
        t = np.genfromtxt(f, delimiter="\t", names=True)
        sweeps[Et] = (t['S'], -t['log1mR'], t['q'])

    # the simulated points, at the harshness window every size reaches
    d = d[d['n_loserboth'] >= MIN_LB]
    nf = d['n_loserboth'] - d['n_rescued']
    d = d[(nf >= 8) & (nf < d['n_loserboth'])]
    S, E = d['S'], d['n_loserboth'] / d['n_species']
    R = d['n_rescued'] / d['n_loserboth']
    y = -np.log(1.0 - R)
    Ss = np.array([s for s in (16, 32, 64, 128, 256) if (S == s).any()])
    cur = {s: (np.sort(E[S == s]), y[S == s][np.argsort(E[S == s])]) for s in Ss}
    lo = max(c[0].min() for c in cur.values())
    hi = min(c[0].max() for c in cur.values())
    Eg = np.linspace(lo, hi, 9)
    sim = {s: np.interp(Eg, *cur[s]) for s in Ss}
    Emid = 0.5 * (lo + hi)
    Eref = min(sweeps, key=lambda e: abs(e - Emid))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 6.4))
    cmap = plt.get_cmap('viridis')

    # --- (a) the law itself ---------------------------------------------------
    Sv, yv, qv = sweeps[Eref]
    ax1.plot(Sv, yv, '-', color='0.15', lw=2.6,
             label=rf"equations, $E={Eref:g}$")
    ax1.plot(Ss, [np.mean(sim[s]) for s in Ss], 'o', color='#d62728', ms=11,
             zorder=5, label="simulation")
    m = Sv <= 256
    pf = np.polyfit(np.log(Sv[m]), np.log(yv[m]), 1)
    ax1.plot(Sv, np.exp(pf[1]) * Sv**pf[0], '--', color='#1f77b4', lw=2.4,
             label=rf"$S^{{{pf[0]:.2f}}}$ fit")
    b2 = (qv[-1] / np.sqrt(Sv[-1]))**2
    ax1.plot(Sv, b2 * Sv / 2, ':', color='#ff7f0e', lw=3.0,
             label=r"bell-curve law")
    ax1.set_xscale('log')
    ax1.set_yscale('log')
    ax1.set_xlabel("community size  $S$")
    ax1.set_ylabel(r"$-\ln(1-R)$")
    ax1.axvspan(Ss.min(), Ss.max(), color='0.85', zorder=0)
    ax1.text(0.30, 0.06, "simulated\nrange", transform=ax1.transAxes,
             fontsize=17, color='0.35', ha='center')
    ax1.legend(frameon=False, loc='upper left', handlelength=1.6)
    ax1.text(-0.15, 1.04, "(a)", transform=ax1.transAxes, fontsize=26)
    logminor(ax1)

    # --- (b) the local exponent ----------------------------------------------
    for i, Et in enumerate(sorted(sweeps)):
        Se, ye, _ = sweeps[Et]          # distinct names: Sv/yv/qv below are Eref's
        c = cmap(i / max(len(sweeps) - 1, 1))
        mid = np.sqrt(Se[:-1] * Se[1:])
        pe = np.diff(np.log(ye)) / np.diff(np.log(Se))
        ax2.plot(mid, pe, '-', color=c, lw=2.4, label=rf"$E={Et:g}$")
    ps, mids = [], []
    for i in range(len(Ss) - 1):
        s1, s2 = Ss[i], Ss[i + 1]
        ps.append(np.mean((np.log(sim[s2]) - np.log(sim[s1]))
                          / (np.log(s2) - np.log(s1))))
        mids.append(np.sqrt(s1 * s2))
    ax2.plot(mids, ps, 'o', color='#d62728', ms=11, zorder=5, label="simulation")
    ax2.axhline(1.0, color='0.3', lw=1.6, ls='--')
    ax2.text(2e4, 1.012, "true slope = 1", fontsize=18, color='0.3', ha='center')
    ax2.axhline(0.83, color='#1f77b4', lw=1.6, ls=':')
    ax2.text(2e4, 0.79, "the $S^{0.83}$ fit", fontsize=18, color='#1f77b4', ha='center')
    ax2.set_xscale('log')
    ax2.set_xlabel("community size  $S$")
    ax2.set_ylabel(r"local slope  $d\ln[-\ln(1-R)]\,/\,d\ln S$")
    ax2.set_ylim(0.55, 1.08)
    ax2.legend(frameon=False, loc='lower right', ncol=2, handlelength=1.4)
    ax2.text(-0.16, 1.04, "(b)", transform=ax2.transAxes, fontsize=26)
    logminor(ax2)

    fig.tight_layout()
    for ext in ("svg",):
        fig.savefig(PLOTS / f"generic_tail_eg0.4_eK0.{ext}", bbox_inches='tight')
    plt.close(fig)

    pref = np.diff(np.log(yv)) / np.diff(np.log(Sv))
    print(f"\n=== is the stretched exponential real? (theory at E={Eref:g}) ===")
    print(f"  local slope at S=16-32     {pref[0]:.3f}")
    print(f"  local slope at S=1e5       {pref[-1]:.3f}   (a real exponent would not move)")
    print(f"  q/sqrt(S) at S=1e5         {qv[-1]/np.sqrt(Sv[-1]):.5f}   (constant => q = b sqrt(S))")
    rem = yv[-1] - 0.5 * qv[-1]**2 - np.log(qv[-1])
    print(f"  -ln(1-R) - q^2/2 - ln q    {rem:+.4f}   (constant => Gaussian tail)")
    j = np.argmin(np.abs(Sv - 2e5))
    print(f"  at S={int(Sv[j])}: true {yv[j]:.0f}, "
          f"stretched-fit {np.exp(pf[1])*Sv[j]**pf[0]:.0f}, "
          f"Gaussian {b2*Sv[j]/2:.0f}")


def main():
    style()
    d = load("generic_competitive.tsv")
    dm = load("generic_mixed.tsv")
    Ss = np.unique(d['S']).astype(int)
    cmap = plt.get_cmap('viridis')

    fig_vs_a(d, Ss, cmap)
    fig_vs_alpha()
    fig_diversity(load_all())
    fig_theory(load_all())
    fig_tail(load_all())

    print("\n=== competitive ===")
    print(f"{'S':>4}{'a':>9}{'C':>7}{'frac elim':>11}{'rescued':>17}{'lost|winner':>13}")
    for S in Ss:
        r, fe, fr, err, ok = series(d, S)
        for j in range(len(r)):
            if not ok[j]:
                continue
            print(f"{S:>4}{r['a'][j]:>9.4f}{r['C'][j]:>7.2f}{fe[j]:>11.3f}"
                  f"{int(r['n_rescued'][j]):>8d}/{int(r['n_loserboth'][j]):<5d}"
                  f"{fr[j]:>4.2f}"
                  f"{r['n_killed'][j] / max(r['n_winnerboth'][j], 1):>13.4f}")

    print("\n=== zero-mean interactions (control) ===")
    for S in np.unique(dm['S']).astype(int):
        r, _, fr, _, ok = series(dm, S)
        if ok.any():
            print(f"  S={S:<4} rescued {np.nanmin(fr[ok]):.3f} - {np.nanmax(fr[ok]):.3f}"
                  f"   mean boost {r['mean_boost'][ok].mean():+.4f}")


if __name__ == "__main__":
    main()
