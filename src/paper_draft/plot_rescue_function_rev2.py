r"""Anatomy of the switching rescue function R(x)  --  four panels.

The referee asked for the rescue function to be *shown*, not only defined.  This
figure builds it from its two ingredients, one panel at a time, for the standard
Lotka-Volterra pair

    F_i(x, y) = r_i x (1 - x/K_i) - x y,        G_i(x, y) = x y - gamma_i y,

with environment 1 = (r, K, gamma) = (1, 1, 1.1) and environment 2 = (4, 2, 2.1).
Both frozen environments kill the predator:  gamma_i > K_i.

On the extinction boundary y = 0 the two ingredients are

    h_i(x) = d_y G_i(x, 0) = x - gamma_i        predator's per-capita growth
    f_i(x) =     F_i(x, 0) = r_i x (1 - x/K_i)  prey's speed along the boundary

(a) h_i(x)          -- where the rare predator grows and where it dies
(b) f_i(x)          -- how fast the prey moves, and which way
(c) h_i(x)/f_i(x)   -- predator log-growth accumulated per unit of x travelled
(d) R(x) = h_2/f_2 - h_1/f_1

Panel (d) is the whole theory in one curve.  Because dt = dx/f, the per-cycle
log-gain of a rare predator on a cycle that sweeps up from x_a to x_b in
environment 2 and back down in environment 1 is

    Delta ln y = ln y(T) - ln y(0) = int_{x_a}^{x_b} R(x) dx,

i.e. *the shaded area in panel (d)*.  The predator is rescued iff some interval
inside (K_1, K_2) has positive area, so iff R(x) > 0 somewhere.  The two
divergences of R at x -> K_1+ and x -> K_2- (where f_i -> 0 and the orbit
lingers at a frozen, lethal fixed point) are why slow switching always loses and
why the critical rate alpha_c is finite.

The same positive region is visible in panel (c) as the band where the
environment-2 weight curve lies *above* the environment-1 one.

Usage:  python plot_rescue_function.py
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from pathlib import Path

HERE = Path(__file__).resolve().parent
PLOTS = HERE / "plots" / "rescueFunction_rev2"

# ── the standard environment pair ─────────────────────────────────────────────
ENV1 = dict(r=1.0, K=1.0, gamma=1.1)
ENV2 = dict(r=4.0, K=2.0, gamma=2.1)

# ── the paper_draft palette ───────────────────────────────────────────────────
C1 = '#1f3b73'       # environment 1
C2 = '#c0392b'       # environment 2
CR = '#0f6e63'       # the predator, and anything about its fate  (R, areas)
CR_FILL = '#a8d5cf'  # light teal fill under R
CREF = '#9aa0a6'     # reference / asymptote guides
CK = '#1a1a1a'       # zero lines, fixed points
CWIN = '#f0f0f0'     # the switching window (K_1, K_2)


def style():
    """The paper_draft look."""
    plt.rcParams.update({
        'font.size': 24, 'axes.titlesize': 24, 'axes.labelsize': 26,
        'xtick.labelsize': 21, 'ytick.labelsize': 21,
        'axes.linewidth': 1.2, 'xtick.direction': 'in', 'ytick.direction': 'in',
        'xtick.major.size': 6, 'ytick.major.size': 6, 'legend.fontsize': 17,
        'pdf.fonttype': 42, 'svg.fonttype': 'none',
    })


# ── boundary fields ───────────────────────────────────────────────────────────
def h(x, env):
    """Predator per-capita growth on the boundary,  d_y G(x, 0) = x - gamma."""
    return x - env['gamma']


def f(x, env):
    """Prey speed on the boundary,  F(x, 0) = r x (1 - x/K)."""
    return env['r'] * x * (1.0 - x / env['K'])


def w(x, env):
    """Predator log-growth per unit of prey travel,  h/f  (the weight in dt=dx/f)."""
    return h(x, env) / f(x, env)


def R(x):
    """Switching rescue function,  h_2/f_2 - h_1/f_1."""
    return w(x, ENV2) - w(x, ENV1)


# ── where R is positive, and how much area it holds ───────────────────────────
def positive_window(n=200001):
    """The interval (x_a, x_b) inside (K_1, K_2) on which R > 0, by bisection."""
    K1, K2 = ENV1['K'], ENV2['K']
    xs = np.linspace(K1, K2, n)[1:-1]
    Rs = R(xs)
    sign_changes = np.where(np.diff(np.sign(Rs)) != 0)[0]
    roots = [brentq(R, xs[i], xs[i + 1], xtol=1e-14) for i in sign_changes]
    if len(roots) != 2:
        raise RuntimeError(f"expected two sign changes of R, found {roots}")
    return roots[0], roots[1]


def max_area(x_a, x_b, n=400001):
    """max_{[x_a,x_b]} int R dx  =  int over the whole positive window."""
    xs = np.linspace(x_a, x_b, n)
    return np.trapezoid(R(xs), xs)


def log_gain_in_time(x_a, x_b):
    r"""Delta ln y over one bang-bang cycle, integrated in *time* instead of x.

    An independent check of the change of variables dt = dx/f behind panel (d):
    run the boundary prey up from x_a to x_b in environment 2, then back down in
    environment 1, carrying L = ln y with L' = h_i(x) alongside.  The answer must
    equal the shaded area int R dx.
    """
    total = 0.0
    for env, x0, x1 in ((ENV2, x_a, x_b), (ENV1, x_b, x_a)):
        stop = lambda t, u, x1=x1: u[0] - x1
        stop.terminal, stop.direction = True, 0.0
        sol = solve_ivp(lambda t, u: [f(u[0], env), h(u[0], env)],
                        (0.0, 1e4), [x0, 0.0], events=stop,
                        rtol=1e-12, atol=1e-14, dense_output=True)
        total += sol.y[1, -1]
    return total


def report():
    K1, K2 = ENV1['K'], ENV2['K']
    x_a, x_b = positive_window()
    area = max_area(x_a, x_b)
    xs = np.linspace(x_a, x_b, 200001)
    x_peak = xs[np.argmax(R(xs))]
    print("=" * 74)
    print(f"env 1: r={ENV1['r']} K={ENV1['K']} gamma={ENV1['gamma']}"
          f"   -> h_1(K_1) = {h(K1, ENV1):+.3f} < 0  (predator dies)")
    print(f"env 2: r={ENV2['r']} K={ENV2['K']} gamma={ENV2['gamma']}"
          f"   -> h_2(K_2) = {h(K2, ENV2):+.3f} < 0  (predator dies)")
    print(f"\nswitching window (K_1, K_2) = ({K1}, {K2})")
    print(f"R > 0 on ({x_a:.6f}, {x_b:.6f}),  peak R = {R(x_peak):+.6f}"
          f" at x = {x_peak:.6f}")
    print(f"largest per-cycle log-gain:  max Delta ln y = {area:+.6f}"
          f"   (so y grows by a factor {np.exp(area):.4f} per cycle)")
    print(f"\nhand check at x = 1.5:  w_2 = {w(1.5, ENV2):+.4f},"
          f"  w_1 = {w(1.5, ENV1):+.4f},  R = {R(1.5):+.6f}")
    t_gain = log_gain_in_time(x_a, x_b)
    print(f"same cycle integrated in time:  Delta ln y = {t_gain:+.6f}"
          f"   (area - time = {area - t_gain:+.2e})")
    return x_a, x_b, area, x_peak


# ── the figure ────────────────────────────────────────────────────────────────
def make_figure(x_a, x_b, area, x_peak):
    K1, K2 = ENV1['K'], ENV2['K']
    g1, g2 = ENV1['gamma'], ENV2['gamma']

    x_lo, x_hi = 0.84, 2.20
    xs_full = np.linspace(x_lo, x_hi, 4000)
    # inside the window only, endpoints excised: h/f and R blow up at x = K_i
    eps = 1e-4
    xs_win = np.linspace(K1 + eps, K2 - eps, 6000)

    fig, axes = plt.subplots(2, 2, figsize=(17.0, 12.6), sharex=True)
    (axA, axB), (axC, axD) = axes

    def window(ax):
        """Shade the interval (K_1, K_2) the switching cycle has to live in."""
        ax.axvspan(K1, K2, color=CWIN, lw=0, zorder=0)
        for K, col in ((K1, C1), (K2, C2)):
            ax.axvline(K, color=col, lw=1.2, ls=':', zorder=1)
        ax.axhline(0.0, color=CK, lw=1.0, zorder=1)

    def tag(ax, s):
        ax.text(-0.14, 1.03, s, transform=ax.transAxes, fontsize=26)

    # ---- (a) the predator's per-capita growth,  h_i = d_y G_i(x, 0) ----------
    window(axA)
    axA.plot(xs_full, h(xs_full, ENV1), '-', color=C1, lw=3.0, zorder=4)
    axA.plot(xs_full, h(xs_full, ENV2), '-', color=C2, lw=3.0, zorder=4)
    # the extinction premise: at its own fixed point each environment is lethal
    for K, env, col in ((K1, ENV1, C1), (K2, ENV2, C2)):
        axA.plot(K, h(K, env), 'o', color='white', mec=col, mew=2.4, ms=13,
                 zorder=6)
    for gam, col, num in ((g1, C1, 1), (g2, C2, 2)):
        axA.plot(gam, 0.0, 'v', color=col, ms=12, zorder=6)
        axA.annotate(rf"$\gamma_{{{num}}}$", (gam, 0.0), xytext=(-2, -34),
                     textcoords='offset points', fontsize=19, color=col,
                     ha='center', va='center')
    axA.set_ylabel(r"$\partial_y G_i(x,0)$", labelpad=2)
    axA.set_ylim(-1.40, 1.15)
    tag(axA, "(a)")
    axA.legend(handles=[Line2D([], [], color=C1, lw=3.0, label='E1'),
                        Line2D([], [], color=C2, lw=3.0, label='E2'),
                        Line2D([], [], color=CK, lw=0, marker='o', ms=11,
                               mfc='white', mec=CK, mew=2.0,
                               label=r'$\partial_yG_i(K_i,0)<0$: dies in'
                                     '\nevery frozen environment')],
               frameon=False, loc='lower right', fontsize=17,
               labelspacing=0.4, handlelength=1.4, borderpad=0.2)

    # ---- (b) the prey's speed,  f_i = F_i(x, 0) -----------------------------
    window(axB)
    axB.plot(xs_full, f(xs_full, ENV1), '-', color=C1, lw=3.0, zorder=4)
    axB.plot(xs_full, f(xs_full, ENV2), '-', color=C2, lw=3.0, zorder=4)
    for K, col, lab, dx in ((K1, C1, r"$K_1$", -8), (K2, C2, r"$K_2$", 8)):
        axB.plot(K, 0.0, 'o', color=col, mec=CK, mew=1.5, ms=13, zorder=6)
        axB.annotate(lab, (K, 0.0), xytext=(dx, 14), textcoords='offset points',
                     fontsize=19, color=col, ha='right' if dx < 0 else 'left')
    axB.annotate('prey rises\n(up-sweep, E2)', (1.35, f(1.35, ENV2)),
                 xytext=(-4, 18), textcoords='offset points',
                 fontsize=18, color=C2, ha='center')
    axB.annotate('prey falls\n(down-sweep, E1)', (1.55, f(1.55, ENV1)),
                 xytext=(0, -12), textcoords='offset points',
                 fontsize=18, color=C1, ha='center', va='top')
    axB.set_ylabel(r"$F_i(x,0)$", labelpad=2)
    axB.set_ylim(-2.9, 2.5)
    tag(axB, "(b)")

    # ---- (c) the per-unit-x weight,  h_i/f_i -------------------------------
    window(axC)
    w1, w2 = w(xs_win, ENV1), w(xs_win, ENV2)
    axC.plot(xs_win, w1, '-', color=C1, lw=3.0, zorder=4)
    axC.plot(xs_win, w2, '-', color=C2, lw=3.0, zorder=4)
    axC.fill_between(xs_win, w1, w2, where=(w2 > w1), color=CR_FILL,
                     lw=0, zorder=2)
    axC.annotate(r"$R(x)$: the gap, E2 $-$ E1",
                 (x_peak, 0.5 * (w(x_peak, ENV1) + w(x_peak, ENV2))),
                 xytext=(x_peak + 0.06, -0.75), textcoords='data',
                 fontsize=19, color=CR, ha='center', va='center',
                 arrowprops=dict(arrowstyle='-', lw=1.4, color=CR))
    axC.text(1.245, -0.395, r"E2  (up, $F_2>0$)", fontsize=18, color=C2,
             ha='left', va='bottom')
    axC.text(1.245, -0.565, r"E1  (down, $F_1<0$)", fontsize=18, color=C1,
             ha='left', va='top')
    axC.set_ylabel(r"$\partial_y G_i(x,0)\,/\,F_i(x,0)$", labelpad=2)
    axC.set_xlabel(r"population of  $x$")
    axC.set_ylim(-0.85, 0.15)
    tag(axC, "(c)")

    # ---- (d) the rescue function itself ------------------------------------
    window(axD)
    Rs = R(xs_win)
    axD.plot(xs_win, Rs, '-', color=CR, lw=3.4, zorder=4)
    axD.fill_between(xs_win, 0.0, Rs, where=(Rs > 0), color=CR_FILL,
                     lw=0, zorder=2)
    for xr, lab, dx in ((x_a, r"$x_a$", -34), (x_b, r"$x_b$", 34)):
        axD.plot(xr, 0.0, 'o', color=CR, mec=CK, mew=1.5, ms=12, zorder=6)
        axD.annotate(lab, (xr, 0.0), xytext=(dx, 22),
                     textcoords='offset points', fontsize=21, color=CR,
                     ha='center', va='center')
    axD.annotate(r"area $=\ \ln y(T)-\ln y(0)$" "\n"
                 rf"$=\int_{{x_a}}^{{x_b}}\!R\,dx = {area:.3f}>0$",
                 (x_peak, 0.5 * R(x_peak)), xytext=(x_peak + 0.02, -0.30),
                 textcoords='data', fontsize=20, color=CR,
                 ha='center', va='center',
                 arrowprops=dict(arrowstyle='-', lw=1.4, color=CR))
    axD.set_ylabel(r"$R(x)$", labelpad=2)
    axD.set_xlabel(r"population of  $x$")
    axD.set_xlim(x_lo, x_hi)
    axD.set_ylim(-0.62, 0.30)
    tag(axD, "(d)")

    fig.tight_layout(w_pad=2.4, h_pad=1.6)
    return fig


def save(fig, name):
    """svg + pdf, transparent, as in paper_draft."""
    PLOTS.mkdir(parents=True, exist_ok=True)
    for ext, kw in (('svg', dict(facecolor='none', transparent=True)),
                    ('pdf', dict(facecolor='none', transparent=True))):
        fig.savefig(PLOTS / f"{name}.{ext}", bbox_inches='tight', dpi=200, **kw)
    print(f"\nwrote plots/rescueFunction_rev2/{name}.svg / .pdf")


def main():
    x_a, x_b, area, x_peak = report()
    style()
    fig = make_figure(x_a, x_b, area, x_peak)
    save(fig, "rescue_function"
              f"_r1_{ENV1['r']:g}_K1_{ENV1['K']:g}_g1_{ENV1['gamma']:g}"
              f"_r2_{ENV2['r']:g}_K2_{ENV2['K']:g}_g2_{ENV2['gamma']:g}")
    plt.close(fig)


if __name__ == "__main__":
    main()
