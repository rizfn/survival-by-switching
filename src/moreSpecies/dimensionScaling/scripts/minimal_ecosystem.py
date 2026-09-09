r"""The minimal three-species *ecosystem* where only finite-rate switching works.

    xdot = x (r_E - x - y - z)        resource, grows at r_E, self-limiting
    ydot = y (x - m)                  resident consumer, dies at rate m
    zdot = z (c_E x - d_E)            invader consumer, dies at rate d_E

    r_E = 1 +- eps        environment raises/lowers the resource's growth rate
    c_E = 1 +- kappa      environment raises/lowers the invader's attack rate
    d_E = c_E m + delta   invader loses by exactly delta in either environment

Every variable is a population and stays positive.  This replaces the old linear
`minimal_3species.py`, which is exactly this model's small-eps linearisation.

WHY THE RESOURCE IS PINNED

The resident consumer's own equation, d ln(y)/dt = x - m, integrates to zero over
any cycle, so on *any* periodic orbit

    <x> = m    exactly.

The resident sets the resource's long-run mean by its own death rate, and nothing
-- period, duty cycle, environment strength -- can move it.  (Also true with the
invader present, so it is not an artefact of the rare-invader limit.)

WHY FAST SWITCHING IS WORTHLESS AT EVERY DUTY CYCLE

Both environments have the *same* resource equilibrium x* = m; the environment
moves only the consumer, y* = r_E - m.  The averaged field at duty cycle p is the
same field with r -> rbar, so its equilibrium is

    (x*, y*) = (m, rbar - m),      rbar = 1 + eps(2p - 1),

a segment of the vertical line x = m.  The invader eats only the resource, so
every duty cycle hands it exactly x = m and

    Phi(p) = -delta   for EVERY p.

WHAT A CYCLE BUYS: A COVARIANCE

With h_E(x) = c_E(x - m) - delta, the invader's Floquet exponent on a cycle is

    lambda = <c(t)(x(t) - m)> - delta = Cov(c, x) - delta = kappa Cov(sigma, x) - delta

using <x> = m.  Fast switching gives Cov = 0; so does slow switching (the system
parks at x = m in both environments).  At intermediate T the resource overshoots
after each switch, and if it is high *while the invader forages well* the
covariance is positive.  Equivalently, since p<u>_1 + (1-p)<u>_2 = 0,

    Cov(sigma, x) = 2 p (<x>_1 - m)

-- twice the duty cycle times the resource surplus during environment 1.

RESONANCE, AND A CLOSED-FORM THRESHOLD

Linearising about the averaged state turns the residents into a damped oscillator
kicked at every switch,

    u'' + m u' + m ybar u = m eps sigma'(t),      u = x - m,

so the best period is the predator-prey resonance T* = 2 pi / sqrt(m(1-m)), and
there the damping cancels exactly out of the response.  The peak covariance is
then a pure number times eps,

    max_T Cov = 8 eps / pi^2 = 0.8106 eps        (valid while eps <~ m)

    ==>  the invader is rescued when   delta < 8 kappa eps / pi^2.

Usage:  python minimal_ecosystem.py
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.colors import TwoSlopeNorm
from numba import njit
from pathlib import Path

HERE = Path(__file__).resolve().parent
PLOTS = HERE.parent / "plots" / "minimalEcosystem"
PLOTS.mkdir(parents=True, exist_ok=True)

EPS = 0.2          # environmental swing in the resource's growth rate
M = 0.25           # resident consumer's death rate  = the resource's R*
KAPPA = 0.5        # environmental swing in the invader's attack rate
DELTA = 0.05       # how badly the invader loses in either environment


# ----------------------------------------------------------------- dynamics
@njit(cache=True)
def _arc(x, y, r, m, dwell, nsteps):
    """RK4 the residents for `dwell`; return endpoint and Simpson's int x dt."""
    h = dwell / nsteps
    Ix = 0.0
    for _ in range(nsteps):
        x0 = x
        xm = x
        for half in range(2):
            hh = h / 2
            k1x = x * (r - x - y);       k1y = y * (x - m)
            xa = x + 0.5 * hh * k1x;     ya = y + 0.5 * hh * k1y
            k2x = xa * (r - xa - ya);    k2y = ya * (xa - m)
            xb = x + 0.5 * hh * k2x;     yb = y + 0.5 * hh * k2y
            k3x = xb * (r - xb - yb);    k3y = yb * (xb - m)
            xc = x + hh * k3x;           yc = y + hh * k3y
            k4x = xc * (r - xc - yc);    k4y = yc * (xc - m)
            x = x + (hh / 6.0) * (k1x + 2 * k2x + 2 * k3x + k4x)
            y = y + (hh / 6.0) * (k1y + 2 * k2y + 2 * k3y + k4y)
            if half == 0:
                xm = x
        Ix += (h / 6.0) * (x0 + 4 * xm + x)
    return x, y, Ix


@njit(cache=True)
def _pmap(x, y, T, p, m, eps, nsteps):
    I1 = 0.0; I2 = 0.0
    if p > 0:
        x, y, I1 = _arc(x, y, 1 + eps, m, p * T, nsteps)
    if p < 1:
        x, y, I2 = _arc(x, y, 1 - eps, m, (1 - p) * T, nsteps)
    return x, y, I1, I2


@njit(cache=True)
def cycle(T, p, m, eps, nsteps=200, nburn=600):
    """Locate the switching cycle (burn-in, then Newton on the period map).

    Returns Cov(sigma, x), <x> - m, and the cycle's starting point.
    """
    x = m; y = 1.0 - m
    for _ in range(nburn):
        xn, yn, _, _ = _pmap(x, y, T, p, m, eps, nsteps)
        conv = abs(xn - x) + abs(yn - y) < 1e-13
        x, y = xn, yn
        if x < 1e-12 or y < 1e-12 or x > 1e6:
            return np.nan, np.nan, np.nan, np.nan
        if conv:
            break
    for _ in range(40):
        x1, y1, _, _ = _pmap(x, y, T, p, m, eps, nsteps)
        Fx = x1 - x; Fy = y1 - y
        if abs(Fx) + abs(Fy) < 1e-15:
            break
        ex = 1e-7 * max(1.0, abs(x)); ey = 1e-7 * max(1.0, abs(y))
        a1, b1, _, _ = _pmap(x + ex, y, T, p, m, eps, nsteps)
        a2, b2, _, _ = _pmap(x, y + ey, T, p, m, eps, nsteps)
        J00 = ((a1 - (x + ex)) - Fx) / ex; J01 = ((a2 - x) - Fx) / ey
        J10 = ((b1 - y) - Fy) / ex;        J11 = ((b2 - (y + ey)) - Fy) / ey
        det = J00 * J11 - J01 * J10
        if abs(det) < 1e-300:
            break
        x -= (J11 * Fx - J01 * Fy) / det
        y -= (-J10 * Fx + J00 * Fy) / det
        if x <= 0 or y <= 0:
            return np.nan, np.nan, np.nan, np.nan
    _, _, I1, I2 = _pmap(x, y, T, p, m, eps, 4 * nsteps)
    mean_x = (I1 + I2) / T
    cov = (I1 - I2) / T - (2 * p - 1) * mean_x
    return cov, mean_x - m, x, y


@njit(cache=True)
def lam_grid(Ts, ps, m, eps, kappa, delta):
    out = np.empty((Ts.size, ps.size))
    for i in range(Ts.size):
        for j in range(ps.size):
            cov, err, _, _ = cycle(Ts[i], ps[j], m, eps)
            out[i, j] = np.nan if np.isnan(cov) else kappa * cov - delta
    return out


def trajectory(T, p, m, eps, x0, y0, ncyc=3, npts=4000):
    """Dense (t, x, y, env) along the cycle, for plotting."""
    ts, xs, ys, es = [], [], [], []
    t = 0.0; x, y = x0, y0
    for _ in range(ncyc):
        for E, dwell in ((0, p * T), (1, (1 - p) * T)):
            if dwell <= 0:
                continue
            r = 1 + eps if E == 0 else 1 - eps
            n = max(2, int(npts * dwell / T))
            h = dwell / n
            for _ in range(n):
                ts.append(t); xs.append(x); ys.append(y); es.append(E)
                x, y, _ = _arc(x, y, r, m, h, 4)
                t += h
    ts.append(t); xs.append(x); ys.append(y); es.append(es[-1])
    return (np.array(ts), np.array(xs), np.array(ys), np.array(es))


# --------------------------------------------------------- linear (small eps)
def G_linear(T, p, m, eps):
    """Cov(sigma, x) from linearising about the averaged fixed point."""
    rbar = 1 + eps * (2 * p - 1)
    ybar = rbar - m
    J = np.array([[-m, -m], [ybar, 0.0]])
    s1, s2 = p * T, (1 - p) * T
    w1 = np.array([0.0, eps * 2 * (1 - p)])
    w2 = np.array([0.0, -eps * 2 * p])
    E1, E2 = _expm2(J, s1), _expm2(J, s2)
    Ji = np.linalg.inv(J)
    # affine period map  w -> A w + b, solve for the fixed point
    A = E2 @ E1
    b = E2 @ (w1 - E1 @ w1) + (w2 - E2 @ w2)
    w0 = np.linalg.solve(np.eye(2) - A, b)
    wmid = w1 + E1 @ (w0 - w1)
    M1 = Ji @ (E1 - np.eye(2)) / s1 if s1 > 0 else np.zeros((2, 2))
    M2 = Ji @ (E2 - np.eye(2)) / s2 if s2 > 0 else np.zeros((2, 2))
    u1 = (w1 + M1 @ (w0 - w1))[0]
    u2 = (w2 + M2 @ (wmid - w2))[0]
    return p * u1 - (1 - p) * u2          # = <sigma u>, since <u> = 0


def _expm2(J, s):
    if s == 0:
        return np.eye(2)
    ev, V = np.linalg.eig(J)
    return np.real(V @ np.diag(np.exp(ev * s)) @ np.linalg.inv(V))


def G_closed(T, m, eps):
    """Closed form at p = 1/2:  (2 eps m / omega) Im[tanh(u)/(2u)], u = alpha T/4."""
    omega = np.sqrt(m * (1 - m) - m * m / 4)
    alpha = -m / 2 + 1j * omega
    u = alpha * T / 4
    return (2 * eps * m / omega) * np.imag(np.tanh(u) / (2 * u))


def T_resonance(m):
    """Undamped natural period of the predator-prey pair at p = 1/2."""
    return 2 * np.pi / np.sqrt(m * (1 - m))


# ---------------------------------------------------------------- verification
def verify():
    print("=" * 74)
    print(f"eps={EPS}  m={M}  kappa={KAPPA}  delta={DELTA}")
    r1, r2 = 1 + EPS, 1 - EPS
    print(f"resource equilibrium x* = m = {M} in BOTH environments")
    print(f"consumer equilibrium y* = {r1-M:.3f} (env 1), {r2-M:.3f} (env 2)")
    d1, d2 = (1 + KAPPA) * M + DELTA, (1 - KAPPA) * M + DELTA
    print(f"invader: c = {1+KAPPA}, {1-KAPPA};  d = {d1}, {d2};"
          f"  R* = {d1/(1+KAPPA):.4f}, {d2/(1-KAPPA):.4f}  (resident's R* = {M})")
    omega = np.sqrt(M * (1 - M) - M * M / 4)
    print(f"predator-prey pair: natural omega_0 = {np.sqrt(M*(1-M)):.4f}"
          f" (period {T_resonance(M):.3f}), ringing omega = {omega:.4f},"
          f" damping m/2 = {M/2}")
    print(f"resonance prediction: max Cov = 8 eps/pi^2 = {8*EPS/np.pi**2:.5f}"
          f"  =>  rescued if delta < {8*KAPPA*EPS/np.pi**2:.5f}   (needs eps <~ m)")

    print("\n(1) <x> = m on the cycle, and lambda = kappa Cov - delta:")
    for T in (1.0, 5.0, 20.0, 100.0):
        for p in (0.3, 0.5):
            cov, err, x0, y0 = cycle(T, p, M, EPS)
            lam = KAPPA * cov - DELTA
            direct = _lam_direct(T, p, x0, y0)
            print(f"   T={T:6.1f} p={p:.2f} | <x>-m={err:+.1e} | Cov={cov:+.6f}"
                  f" | lambda={lam:+.6f} | direct int={direct:+.6f}"
                  f" | diff={lam-direct:+.1e}")

    print("\n(2) fast limit: Phi(p) = -delta at every duty cycle")
    for p in (0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0):
        rbar = 1 + EPS * (2 * p - 1)
        xstar = M
        cbar = 1 + KAPPA * (2 * p - 1)
        dbar = p * d1 + (1 - p) * d2
        print(f"   p={p:.2f}  xbar*={xstar:.6f}  ybar*={rbar-M:.4f}"
              f"  Phi={cbar*xstar-dbar:+.10f}")

    print("\n(3) small-eps linear theory vs the nonlinear cycle (Cov, p=1/2):")
    for e in (0.02, 0.1, 0.5):
        for T in (10.0, 20.0, 40.0):
            cov, _, _, _ = cycle(T, 0.5, M, e)
            print(f"   eps={e:4.2f} T={T:5.1f}  nonlinear={cov:+.6f}"
                  f"  linear={G_linear(T,0.5,M,e):+.6f}"
                  f"  closed form={G_closed(T,M,e):+.6f}")

    print("\n(4) asymptotics of the closed form (eps=%.2f):" % EPS)
    for T in (1.0, 2.0, 4.0, 200.0, 1000.0):
        print(f"   T={T:7.1f}  G={G_closed(T,M,EPS):.4e}"
              f"   eps m^2 T^2/48={EPS*M**2*T**2/48:.3e}"
              f"   4 eps/((1-m)T)={4*EPS/((1-M)*T):.3e}")


def _lam_direct(T, p, x0, y0, ncyc=1, npts=200000):
    """lambda by integrating d ln(z)/dt = c_E x - d_E along the cycle."""
    if not np.isfinite(x0):
        return np.nan
    acc = 0.0
    x, y = x0, y0
    for _ in range(ncyc):
        for E, dwell in ((0, p * T), (1, (1 - p) * T)):
            if dwell <= 0:
                continue
            r = 1 + EPS if E == 0 else 1 - EPS
            c = 1 + KAPPA if E == 0 else 1 - KAPPA
            d = c * M + DELTA
            n = max(2, int(npts * dwell / T))
            x, y, Ix = _arc(x, y, r, m=M, dwell=dwell, nsteps=n)
            acc += c * Ix - d * dwell
    return acc / (ncyc * T)


# --------------------------------------------------------------------- figure
def style():
    """The paper_draft look."""
    plt.rcParams.update({
        'font.size': 24, 'axes.titlesize': 24, 'axes.labelsize': 26,
        'xtick.labelsize': 21, 'ytick.labelsize': 21,
        'axes.linewidth': 1.2, 'xtick.direction': 'in', 'ytick.direction': 'in',
        'xtick.major.size': 6, 'ytick.major.size': 6, 'legend.fontsize': 17,
        'pdf.fonttype': 42, 'svg.fonttype': 'none',
    })


C1 = '#1f3b73'       # environment 1
C2 = '#c0392b'       # environment 2
CZ = '#0f6e63'       # the invader
CZ_MID = '#3f9a90'
CZ_LT = '#7fbdb5'
CREF = '#9aa0a6'     # asymptote / reference guides
CK = '#1a1a1a'       # fixed points, zero lines


def save(fig, name):
    """svg + pdf, transparent, as in paper_draft."""
    for ext in ('svg', 'pdf'):
        fig.savefig(PLOTS / f"{name}.{ext}", bbox_inches='tight',
                    facecolor='none', transparent=True)
    print(f"\nwrote plots/minimalEcosystem/{name}.svg / .pdf")


def alpha_of(T):
    """Switching rate: the dwell in each environment is 1/alpha at p = 1/2."""
    return 2.0 / T


def T_of(alpha):
    return 2.0 / alpha


def main():
    verify()
    style()

    # ---- optimum over (alpha, p) ---------------------------------------
    alphas = np.geomspace(5e-3, 2.0, 140)
    Ts = T_of(alphas)
    ps = np.linspace(0.02, 0.98, 97)
    L = lam_grid(Ts, ps, M, EPS, KAPPA, DELTA)
    i, j = np.unravel_index(np.nanargmax(L), L.shape)
    # golden-section refine in log T then p, a few sweeps
    Tstar, pstar = Ts[i], ps[j]
    for _ in range(6):
        Tstar = _golden(lambda t: KAPPA * cycle(t, pstar, M, EPS)[0] - DELTA,
                        Tstar / 1.6, Tstar * 1.6, log=True)
        pstar = _golden(lambda q: KAPPA * cycle(Tstar, q, M, EPS)[0] - DELTA,
                        max(0.01, pstar - 0.12), min(0.99, pstar + 0.12))
    cov, err, x0, y0 = cycle(Tstar, pstar, M, EPS)
    lam = KAPPA * cov - DELTA
    print("\n" + "=" * 74)
    print(f"best cycle: alpha* = {alpha_of(Tstar):.5f} (T* = {Tstar:.4f}),"
          f" p* = {pstar:.4f}")
    print(f"   Cov(sigma,x) = {cov:.6f},  <x>_1 - m = {cov/(2*pstar):.6f}")
    print(f"   lambda = {lam:+.6f}   (fast limit is {-DELTA:+.4f} at every p)")
    print(f"   alpha* / alpha_0 = {alpha_of(Tstar)/alpha_of(T_resonance(M)):.3f}"
          f"   [alpha_0 = omega_0/pi = {alpha_of(T_resonance(M)):.5f}]")
    Gmax = cov
    print(f"   the invader is rescued exactly when delta < kappa*{Gmax:.5f}"
          f" = {KAPPA*Gmax:.5f}")

    t, xs, ys, es = trajectory(Tstar, pstar, M, EPS, x0, y0, ncyc=3)
    R1, R2 = M + DELTA / (1 + KAPPA), M + DELTA / (1 - KAPPA)
    print(f"   populations on the cycle: x in [{xs.min():.4f}, {xs.max():.4f}],"
          f"  y in [{ys.min():.4f}, {ys.max():.4f}]")
    # running log-abundance of the (rare) invader along the cycle
    cs = np.where(es == 0, 1 + KAPPA, 1 - KAPPA)
    lnz = np.concatenate(([0.0], np.cumsum(
        0.5 * (cs[1:] * (xs[1:] - M) + cs[:-1] * (xs[:-1] - M) - 2 * DELTA)
        * np.diff(t))))
    print(f"   drift of ln z along the plotted trajectory: "
          f"{lnz[-1]/t[-1]:+.6f}  (should be lambda = {lam:+.6f})")

    fig, ax = plt.subplots(2, 2, figsize=(17.0, 13.5))
    (axA, axB), (axC, axD) = ax

    # ---- (a) phase plane -----------------------------------------------
    axA.axvspan(R1, xs.max() * 1.15, color=C1, alpha=0.12, lw=0)
    axA.axvline(R1, color=C1, lw=2.0)
    axA.axvline(R2, color=C2, lw=2.0)
    axA.annotate(r"$x_c^{(1)}$", (R1, 1.0), xycoords=('data', 'axes fraction'),
                 xytext=(-52, -34), textcoords='offset points',
                 fontsize=21, color=C1)
    axA.annotate(r"$x_c^{(2)}$", (R2, 1.0), xycoords=('data', 'axes fraction'),
                 xytext=(8, -34), textcoords='offset points',
                 fontsize=21, color=C2)
    seg = np.linspace(1 - EPS - M, 1 + EPS - M, 50)
    axA.plot(np.full_like(seg, M), seg, '--', color=CK, lw=3.2, zorder=4)
    for E, col in ((0, C1), (1, C2)):
        k = es == E
        axA.plot(np.where(k, xs, np.nan), np.where(k, ys, np.nan),
                 '-', color=col, lw=2.8, zorder=5)
    axA.plot(M, 1 + EPS - M, 'o', color=C1, ms=13, mec=CK, mew=1.5, zorder=6)
    axA.plot(M, 1 - EPS - M, 'o', color=C2, ms=13, mec=CK, mew=1.5, zorder=6)
    axA.set_xlim(0, xs.max() * 1.12)
    axA.set_ylim(0, max(ys.max() * 1.12, 1 + EPS - M + 0.15))
    axA.set_xlabel(r"population of  $x$")
    axA.set_ylabel(r"population of  $y$")
    axA.text(-0.15, 1.02, "(a)", transform=axA.transAxes, fontsize=26)
    axA.legend(handles=[
        Line2D([], [], color=CK, ls='--', lw=3.2,
               label=r"every fast-switching state"),
        Line2D([], [], color=C1, lw=2.8, label=r"cycle, E1"),
        Line2D([], [], color=C2, lw=2.8, label=r"cycle, E2"),
        Patch(facecolor=C1, alpha=0.12, edgecolor=C1,
              label=r"invader gains"),
    ], frameon=False, loc='lower right', fontsize=15, labelspacing=0.25,
        handlelength=1.5, borderpad=0.2)

    # ---- (b) x in time, against the two thresholds ---------------------
    ytop = xs.max() * 1.20
    sw = np.where(np.diff(es) != 0)[0]
    edges = np.concatenate(([0], sw + 1, [len(t) - 1]))
    for a, b in zip(edges[:-1], edges[1:]):
        axB.axvspan(t[a], t[b], ymin=0.93, ymax=1.0,
                    color=C1 if es[a] == 0 else C2, lw=0, zorder=7)
    for a, b, lab in ((edges[0], edges[1], "E1"), (edges[1], edges[2], "E2")):
        axB.text(0.5 * (t[a] + t[b]), 0.965, lab, ha='center', va='center',
                 fontsize=18, color='white', zorder=8,
                 transform=axB.get_xaxis_transform())
    axB.plot(t, xs, '-', color=CK, lw=3.0, zorder=5)
    axB.axhline(M, ls='--', color=CREF, lw=2.2)
    axB.axhline(R1, color=C1, lw=2.2)
    axB.axhline(R2, color=C2, lw=2.2)
    axB.annotate(r"$\langle x\rangle = m$", (t[0], M), xytext=(6, -32),
                 textcoords='offset points', fontsize=21, color=CREF)
    axB.annotate(r"$x_c^{(1)}$", (t[0], R1), xytext=(6, 4),
                 textcoords='offset points', fontsize=21, color=C1)
    axB.annotate(r"$x_c^{(2)}$", (t[0], R2), xytext=(6, 4),
                 textcoords='offset points', fontsize=21, color=C2)
    axB.set_xlim(t[0], t[-1])
    axB.set_ylim(0, ytop)
    axB.set_xlabel(r"time  $t$")
    axB.set_ylabel(r"population of  $x$")
    axB.text(-0.15, 1.02, "(b)", transform=axB.transAxes, fontsize=26)
    axB2 = axB.twinx()
    axB2.plot(t, lnz, '-', color=CZ, lw=2.8, zorder=6)
    axB2.set_ylabel(r"invader  $\ln z$", color=CZ)
    axB2.tick_params(axis='y', colors=CZ, labelsize=21, direction='in')
    axB2.set_ylim(min(lnz.min() * 1.1, -0.05), max(lnz.max() * 2.4, 0.1))
    axB2.spines['right'].set_color(CZ)

    # ---- (c) lambda against the switching rate -------------------------
    for q, ls, col, lw in ((0.1, ':', CZ_LT, 2.6),
                           (0.4, '-', CZ, 3.0),
                           (0.8, '--', CZ_MID, 2.6)):
        g = np.array([KAPPA * cycle(T, q, M, EPS)[0] - DELTA for T in Ts])
        axC.plot(alphas, g, ls, color=col, lw=lw, label=rf"$p={q:g}$")
    axC.axhline(0.0, color=CK, lw=1.0, zorder=0)
    axC.axhline(-DELTA, color=CREF, lw=1.2, ls='--', zorder=0)
    axC.plot(alpha_of(Tstar), lam, '*', color=CZ, ms=24, zorder=6)
    axC.axvline(alpha_of(T_resonance(M)), color=CREF, lw=1.0, ls=':', zorder=0)
    axC.set_xscale('log')
    axC.set_xlim(alphas[0], alphas[-1])
    axC.set_ylim(-1.35 * DELTA, 0.75 * DELTA)
    axC.set_xlabel(r"Switching rate  $\alpha$")
    axC.set_ylabel(r"$\lambda$")
    axC.text(-0.15, 1.02, "(c)", transform=axC.transAxes, fontsize=26)
    axC.annotate(r"$-\delta$: the slow limit, and the fast limit at any $p$",
                 (alphas[0], -DELTA), xytext=(8, -26),
                 textcoords='offset points', color=CREF, fontsize=15)
    axC.text(alpha_of(T_resonance(M)), -1.33 * DELTA, r' $\alpha_0$',
             color=CREF, va='bottom', ha='left', fontsize=15)
    axC.legend(frameon=False, loc='upper left')

    # ---- (d) the (alpha, p) plane --------------------------------------
    vmax = np.nanmax(L)
    norm = TwoSlopeNorm(vmin=np.nanmin(L), vcenter=0.0, vmax=max(vmax, 1e-6))
    pm = axD.pcolormesh(alphas, ps, L.T, cmap='RdBu_r', norm=norm,
                        shading='nearest', rasterized=True)
    axD.contour(alphas, ps, L.T, levels=[0.0], colors=CK, linewidths=2.2)
    axD.plot(alpha_of(Tstar), pstar, '*', color=CK, ms=22, zorder=6)
    axD.annotate(r"$\lambda>0$", (alpha_of(Tstar), pstar), xytext=(52, 34),
                 textcoords='offset points', fontsize=21,
                 arrowprops=dict(arrowstyle='-', lw=1.4, color=CK))
    axD.set_xscale('log')
    axD.set_xlim(alphas[0], alphas[-1])
    axD.set_xlabel(r"Switching rate  $\alpha$")
    axD.set_ylabel(r"duty cycle  $p$")
    axD.text(-0.15, 1.02, "(d)", transform=axD.transAxes, fontsize=26)
    cb = fig.colorbar(pm, ax=axD, pad=0.02)
    cb.set_label(r"$\lambda$", fontsize=26)
    cb.ax.tick_params(labelsize=19)

    fig.tight_layout()
    save(fig, f"minimal_ecosystem_eps{EPS}_m{M}_kappa{KAPPA}_delta{DELTA}")
    plt.close(fig)


def _golden(f, a, b, log=False, n=40):
    if log:
        a, b = np.log(a), np.log(b)
    g = (np.sqrt(5) - 1) / 2
    c, d = b - g * (b - a), a + g * (b - a)
    fc = f(np.exp(c) if log else c); fd = f(np.exp(d) if log else d)
    for _ in range(n):
        if not np.isfinite(fc):
            fc = -1e9
        if not np.isfinite(fd):
            fd = -1e9
        if fc > fd:
            b, d, fd = d, c, fc
            c = b - g * (b - a)
            fc = f(np.exp(c) if log else c)
        else:
            a, c, fc = c, d, fd
            d = a + g * (b - a)
            fd = f(np.exp(d) if log else d)
    m = (a + b) / 2
    return np.exp(m) if log else m


if __name__ == "__main__":
    main()
