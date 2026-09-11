r"""Exact machinery for a switching pair of environments, at any duty cycle.

Model (the paper's), one environment i = 1, 2 at a time:

    xdot = r_i x (1 - x/K_i) - x y          prey
    ydot = x y - gamma_i y                  predator

with gamma_i > K_i, so the predator dies in each frozen environment.  Label the
environments so that K_1 < K_2.  We use

    hole    delta_i = gamma_i - K_i > 0     how badly the predator loses in i
    leverage  C     = K_1/r_1 - K_2/r_2     the pair's exchange rate (see below)

THE ONE IDENTITY EVERYTHING RESTS ON

While the predator is rare the prey runs alone, xdot = r x(1 - x/K), and

    x = K - (K/r) d(ln x)/dt.

So over one arc in environment i, of length tau,

    integral of x dt = K_i tau - (K_i/r_i) * (change in ln x).

The predator's own growth is d(ln y)/dt = x - gamma_i, so summing arcs over any
protocol that returns the prey to where it started,

    lambda = -<delta> + C * (log-swing of the prey per unit time),          (*)

where <delta> is the time-averaged hole and the log-swing is the total rise of
ln x (equal to the total fall).  Both terms are exact and interpretable: the
predator pays the average hole and is paid C per unit of prey log-swing.  C > 0
-- i.e. K_1/r_1 > K_2/r_2, the low-capacity environment must also be the
sluggish one -- is necessary for switching to work at all.

EXACT PERIODIC ORBIT

In u = 1/x each logistic arc is affine, u -> 1/K + (u - 1/K) exp(-r tau), so the
period map is affine and its fixed point is closed form.  With period T, a
fraction p of it spent in environment 1 (alpha = 2/T switches per unit time):

    E_i = exp(-r_i tau_i),   tau_1 = p T,  tau_2 = (1-p) T
    1/x_a = [ (1-E_1)/K_1 + E_1 (1-E_2)/K_2 ] / (1 - E_1 E_2)
    1/x_b = [ (1-E_2)/K_2 + E_2 (1-E_1)/K_1 ] / (1 - E_1 E_2)
    lambda(alpha, p) = -[p delta_1 + (1-p) delta_2] + (C/T) ln(x_b/x_a).

No simulation needed anywhere; the simulators below only check it.

Usage:  python switching_pair.py        (runs the verification)
"""

from __future__ import annotations

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from scipy.optimize import brentq, minimize_scalar
from numba import njit
from pathlib import Path

HERE = Path(__file__).resolve().parent
PLOTS = HERE.parent / "plots"

# environments are plain tuples (r, K, gamma); env 1 must have the smaller K
E1_STD = (1.0, 1.0, 1.1)
E2_STD = (4.0, 2.0, 2.1)


# ── pair constants ────────────────────────────────────────────────────────────
def hole(env):
    """delta = gamma - K: how far the environment sits above its bifurcation."""
    return env[2] - env[1]


def leverage(e1, e2):
    """C = K_1/r_1 - K_2/r_2: prey-time earned per unit of prey log-swing."""
    return e1[1] / e1[0] - e2[1] / e2[0]


def max_swing(e1, e2):
    """The largest log-swing a cycle can ever open, ln(K_2/K_1)."""
    return np.log(e2[1] / e1[1])


def max_boost(e1, e2):
    """C ln(K_2/K_1): the most log-growth one cycle can ever hand the predator."""
    return leverage(e1, e2) * max_swing(e1, e2)


# ── exact periodic orbit and Floquet exponent ─────────────────────────────────
def orbit(alpha, p, e1, e2):
    """Turning points (x_a, x_b) of the exact boundary orbit."""
    r1, K1 = e1[0], e1[1]
    r2, K2 = e2[0], e2[1]
    T = 2.0 / alpha
    E1 = np.exp(-r1 * p * T)
    E2 = np.exp(-r2 * (1.0 - p) * T)
    D = 1.0 - E1 * E2
    ua = ((1 - E1) / K1 + E1 * (1 - E2) / K2) / D
    ub = ((1 - E2) / K2 + E2 * (1 - E1) / K1) / D
    return 1.0 / ua, 1.0 / ub


def lam(alpha, p, e1, e2):
    """Predator's invasion (Floquet) exponent under periodic switching."""
    xa, xb = orbit(alpha, p, e1, e2)
    cost = p * hole(e1) + (1 - p) * hole(e2)
    return -cost + leverage(e1, e2) * (alpha / 2.0) * np.log(xb / xa)


def lam_fast(p, e1, e2):
    """alpha -> infinity limit: the averaged prey level minus the averaged death rate."""
    r1, K1, g1 = e1
    r2, K2, g2 = e2
    rbar = p * r1 + (1 - p) * r2
    cbar = p * r1 / K1 + (1 - p) * r2 / K2
    return rbar / cbar - (p * g1 + (1 - p) * g2)


def lam_slow(p, e1, e2):
    """alpha -> 0 limit: just the averaged hole, always lethal."""
    return -(p * hole(e1) + (1 - p) * hole(e2))


# ── the fast-switching ceiling, and its closed-form optimum ───────────────────
def p_ceiling_closed(e1, e2):
    """Duty cycle maximising lam_fast, in closed form (unclipped; nan if none).

    d/dp of (rbar/cbar - gbar) vanishes where cbar(p)^2 = (r_1 c_2 - r_2 c_1)
    / (gamma_1 - gamma_2), and cbar is linear in p.
    """
    r1, K1, g1 = e1
    r2, K2, g2 = e2
    c1, c2 = r1 / K1, r2 / K2
    q = (r1 * c2 - r2 * c1) / (g1 - g2)
    if not np.isfinite(q) or q <= 0:
        return np.nan
    return (c2 - np.sqrt(q)) / (c2 - c1)


def ceiling(e1, e2):
    """(max over p of lam_fast, the p attaining it) -- rescue is possible iff > 0."""
    r = minimize_scalar(lambda q: -lam_fast(q, e1, e2), bounds=(1e-12, 1 - 1e-12),
                        method='bounded', options=dict(xatol=1e-13))
    return -r.fun, r.x


# ── critical switching rate ───────────────────────────────────────────────────
# lambda rises monotonically from lam_slow to lam_fast as alpha grows (checked
# numerically to 1e-10 over the whole (p, delta) range used here), so alpha_c is
# the unique root and is finite exactly when lam_fast(p) > 0.

def alpha_c(p, e1, e2, lo=1e-9, hi=1e6):
    """The switching rate at which the predator breaks even, or inf if never."""
    if lam_fast(p, e1, e2) <= 0.0:
        return np.inf
    if lam(lo, p, e1, e2) > 0.0:
        return lo
    return brentq(lambda a: lam(a, p, e1, e2), lo, hi, xtol=1e-14, rtol=1e-15)


def best_duty(e1, e2, n=401):
    """(p, alpha_c) at the cheapest duty cycle: coarse scan then golden section.

    alpha_c(p) is finite on an interval and rises towards both its ends, so a
    coarse scan brackets the minimum safely and the refinement does the rest.
    """
    ps = np.linspace(1e-5, 1 - 1e-5, n)
    ac = np.array([alpha_c(q, e1, e2) for q in ps])
    i = int(np.argmin(ac))
    if not np.isfinite(ac[i]):
        return np.nan, np.inf
    r = minimize_scalar(lambda q: alpha_c(q, e1, e2),
                        bounds=(ps[max(i - 1, 0)], ps[min(i + 1, n - 1)]),
                        method='bounded', options=dict(xatol=1e-13))
    return r.x, r.fun


def duty_window(e1, e2, n=4001):
    """The range of duty cycles that can ever work (where the ceiling is positive)."""
    ps = np.linspace(1e-6, 1 - 1e-6, n)
    ok = np.array([lam_fast(q, e1, e2) for q in ps]) > 0
    if not ok.any():
        return np.nan, np.nan
    return ps[ok][0], ps[ok][-1]


# ── the one-kick limit: one environment close to its own bifurcation ──────────
# Make the near-critical environment "home": the prey relaxes fully to K_home,
# and the protocol visits the other environment in brief kicks.  One kick of
# length tau opens a log-swing
#
#     L(tau) = |ln( rho + (1 - rho) exp(-r_kick tau) )|,     rho = K_home/K_kick
#
# and nets the predator  N(tau) = C L(tau) - delta_kick * tau.  Waiting at home
# bleeds delta_home per unit time, so the cycle breaks even when the wait eats
# the profit of one kick:  N* = (T - tau*) delta_home.

def kick_swing(tau, e_home, e_kick):
    rho = e_home[1] / e_kick[1]
    return abs(np.log(rho + (1.0 - rho) * np.exp(-e_kick[0] * tau)))


def kick_profit(tau, e1, e2, home):
    e_home, e_kick = (e1, e2) if home == 1 else (e2, e1)
    return leverage(e1, e2) * kick_swing(tau, e_home, e_kick) - hole(e_kick) * tau


def best_kick(e1, e2, home):
    """(tau*, N*) -- the most profitable single visit to the other environment.

    tau* is closed form:  with rho = K_home/K_kick and s = sign(rho - 1),
        exp(-r_kick tau*) = delta_kick rho / ( |rho - 1| (C r_kick + s delta_kick) ).
    """
    e_home, e_kick = (e1, e2) if home == 1 else (e2, e1)
    C = leverage(e1, e2)
    rho = e_home[1] / e_kick[1]
    s = np.sign(rho - 1.0)
    dk, rk = hole(e_kick), e_kick[0]
    z = dk * rho / (abs(rho - 1.0) * (C * rk + s * dk))
    if not (0.0 < z < 1.0):
        return np.nan, np.nan
    tau = -np.log(z) / rk
    return tau, kick_profit(tau, e1, e2, home)


def one_kick_prediction(e1, e2, home):
    """Asymptotic alpha_c and duty cycle as the home environment's hole -> 0.

    alpha_c -> 2 delta_home / N*,   p -> tau* delta_home / N*   (p = time in env 1)
    """
    tau, N = best_kick(e1, e2, home)
    d_home = hole(e1 if home == 1 else e2)
    a = 2.0 * d_home / N
    frac_kick = tau * d_home / N          # fraction of the period in the kick
    return a, (1.0 - frac_kick if home == 1 else frac_kick), tau, N


# ── simulators (only ever used to check the formulae) ─────────────────────────
@njit(cache=True, inline='always')
def _rk4(x, r, K, dt):
    k1 = r * x * (1.0 - x / K)
    xa = x + 0.5 * dt * k1; k2 = r * xa * (1.0 - xa / K)
    xb = x + 0.5 * dt * k2; k3 = r * xb * (1.0 - xb / K)
    xc = x + dt * k3;       k4 = r * xc * (1.0 - xc / K)
    return x + dt / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)


@njit(cache=True)
def _lam_periodic_sim(alpha, p, r1, K1, g1, r2, K2, g2, n_trans, n_meas, dt_max):
    """lambda by brute-force RK4 of the boundary orbit, then time-averaging."""
    T = 2.0 / alpha
    n1 = max(2, int(np.ceil(p * T / dt_max)))
    n2 = max(2, int(np.ceil((1.0 - p) * T / dt_max)))
    dt1, dt2 = p * T / n1, (1.0 - p) * T / n2
    x = 0.5 * (K1 + K2)
    for _ in range(n_trans):
        for _ in range(n1):
            x = _rk4(x, r1, K1, dt1)
        for _ in range(n2):
            x = _rk4(x, r2, K2, dt2)
    acc = 0.0
    for _ in range(n_meas):
        for _ in range(n1):
            acc += (x - g1) * dt1
            x = _rk4(x, r1, K1, dt1)
        for _ in range(n2):
            acc += (x - g2) * dt2
            x = _rk4(x, r2, K2, dt2)
    return acc / (n_meas * T)


@njit(cache=True)
def _lam_telegraph_sim(alpha, p, r1, K1, g1, r2, K2, g2,
                       t_trans, t_meas, dt, n_runs, seed):
    """Same, but the environment flips at random with the same mean dwells."""
    np.random.seed(seed)
    T = 2.0 / alpha
    q1 = dt / (p * T)                 # per-step chance of leaving env 1
    q2 = dt / ((1.0 - p) * T)
    nt, nm = int(t_trans / dt), int(t_meas / dt)
    total = 0.0
    for _ in range(n_runs):
        x = 0.5 * (K1 + K2)
        env = 1 if np.random.random() < p else 2
        for _ in range(nt):
            if env == 1:
                x = _rk4(x, r1, K1, dt)
                if np.random.random() < q1:
                    env = 2
            else:
                x = _rk4(x, r2, K2, dt)
                if np.random.random() < q2:
                    env = 1
        acc = 0.0
        for _ in range(nm):
            if env == 1:
                acc += (x - g1) * dt
                x = _rk4(x, r1, K1, dt)
                if np.random.random() < q1:
                    env = 2
            else:
                acc += (x - g2) * dt
                x = _rk4(x, r2, K2, dt)
                if np.random.random() < q2:
                    env = 1
        total += acc / (nm * dt)
    return total / n_runs


def lam_sim(alpha, p, e1, e2, n_trans=400, n_meas=200, dt_max=2e-4):
    return _lam_periodic_sim(alpha, p, *e1, *e2, n_trans, n_meas, dt_max)


def lam_sim_telegraph(alpha, p, e1, e2, t_trans=4e3, t_meas=4e4,
                      dt=2e-3, n_runs=8, seed=12345):
    return _lam_telegraph_sim(alpha, p, *e1, *e2, t_trans, t_meas, dt, n_runs, seed)


def alpha_c_sim(p, e1, e2, lo=1e-2, hi=50.0):
    """alpha_c from brute-force RK4 of the boundary orbit -- no closed form used."""
    f = lambda a: lam_sim(a, p, e1, e2)
    if f(hi) <= 0:
        return np.inf
    return brentq(f, lo, hi, xtol=1e-8, rtol=1e-10)


def alpha_c_telegraph(p, e1, e2, lo=1e-3, hi=1e3, **kw):
    """Critical rate for random (telegraph) switching, by bisection on the sim."""
    f = lambda a: lam_sim_telegraph(a, p, e1, e2, **kw)
    if f(hi) <= 0:
        return np.inf
    return brentq(f, lo, hi, xtol=1e-4, rtol=1e-6)


@njit(cache=True)
def _trajectory(alpha, p, r1, K1, g1, r2, K2, g2, n_cyc, n_pts, x0):
    """(t, x, ln y, env) along the full 2-species flow with the predator rare."""
    T = 2.0 / alpha
    t = np.empty(n_cyc * n_pts + 1)
    xs = np.empty(n_cyc * n_pts + 1)
    ly = np.empty(n_cyc * n_pts + 1)
    ev = np.empty(n_cyc * n_pts + 1, dtype=np.int64)
    x, L, tt, k = x0, 0.0, 0.0, 0
    t[0] = 0.0; xs[0] = x; ly[0] = 0.0; ev[0] = 1
    for _ in range(n_cyc):
        for phase in range(2):
            r, K, g = (r1, K1, g1) if phase == 0 else (r2, K2, g2)
            dwell = (p if phase == 0 else 1.0 - p) * T
            n = max(1, int(round(n_pts * (p if phase == 0 else 1.0 - p))))
            dt = dwell / n
            for _ in range(n):
                L += 0.5 * dt * (x - g)
                x = _rk4(x, r, K, dt)
                L += 0.5 * dt * (x - g)
                tt += dt
                k += 1
                t[k] = tt; xs[k] = x; ly[k] = L; ev[k] = 1 if phase == 0 else 2
    return t[:k + 1], xs[:k + 1], ly[:k + 1], ev[:k + 1]


def trajectory(alpha, p, e1, e2, n_cyc=3, n_pts=4000, x0=None):
    """Start on the periodic orbit itself: env 1 runs downhill from the top x_b."""
    if x0 is None:
        x0 = orbit(alpha, p, e1, e2)[1]
    return _trajectory(alpha, p, *e1, *e2, n_cyc, n_pts, x0)


# ── shared figure style (the paper_draft look) ────────────────────────────────
def style():
    plt.rcParams.update({
        'font.size': 24, 'axes.titlesize': 24, 'axes.labelsize': 26,
        'xtick.labelsize': 21, 'ytick.labelsize': 21,
        'axes.linewidth': 1.2, 'xtick.direction': 'in', 'ytick.direction': 'in',
        'xtick.major.size': 6, 'ytick.major.size': 6, 'legend.fontsize': 17,
        'pdf.fonttype': 42, 'svg.fonttype': 'none',
    })


# the paper_draft palette, unchanged
C1 = '#1f3b73'       # environment 1 / blue
C2 = '#c0392b'       # environment 2, and the predator's fate / red
C2_LT = '#eec3bd'    # pale red, for fills
C3 = '#0f6e63'       # third accent, where two things must be told apart
CREF = '#9aa0a6'     # guides, limits, asymptotes
CK = '#1a1a1a'       # zero lines, fixed points
CMAP_DIV = 'RdBu'    # diverging: red = env 2 end, blue = env 1 end
# sequential: 'magma' (near-black -> deep red -> orange), trimmed at both ends so
# the darkest and lightest shades stay distinguishable in print
CMAP_SEQ = LinearSegmentedColormap.from_list(
    'magma_cut', plt.get_cmap('magma')(np.linspace(0.13, 0.93, 256)))


def save(fig, subdir, name):
    out = PLOTS / subdir
    out.mkdir(parents=True, exist_ok=True)
    for ext in ('svg', 'pdf'):
        fig.savefig(out / f"{name}.{ext}", bbox_inches='tight',
                    facecolor='none', transparent=True)
    print(f"wrote plots/{subdir}/{name}.svg / .pdf")


# ── verification ──────────────────────────────────────────────────────────────
def verify():
    e1, e2 = E1_STD, E2_STD
    print("=" * 78)
    print(f"E1 (r,K,gamma) = {e1}   hole delta_1 = {hole(e1):.3f}")
    print(f"E2 (r,K,gamma) = {e2}   hole delta_2 = {hole(e2):.3f}")
    print(f"leverage C = K1/r1 - K2/r2 = {leverage(e1, e2):.4f}"
          f"   max boost per cycle C ln(K2/K1) = {max_boost(e1, e2):.4f}")

    print("\n(1) exact formula vs brute-force RK4 of the same orbit")
    print(f"    {'alpha':>7} {'p':>5} {'lambda exact':>14} {'lambda RK4':>13} {'diff':>10}")
    for a in (0.4, 0.7159870787, 2.0, 20.0):
        for q in (0.3, 0.5, 0.75):
            ex, si = lam(a, q, e1, e2), lam_sim(a, q, e1, e2)
            print(f"    {a:7.3f} {q:5.2f} {ex:14.9f} {si:13.9f} {ex - si:10.1e}")

    print("\n(2) limits")
    for q in (0.3, 0.5, 0.75):
        print(f"    p={q:.2f}  lambda(alpha=1e-6) = {lam(1e-6, q, e1, e2):+.6f}"
              f"  (slow limit {lam_slow(q, e1, e2):+.6f});"
              f"  lambda(alpha=1e6) = {lam(1e6, q, e1, e2):+.6f}"
              f"  (fast limit {lam_fast(q, e1, e2):+.6f})")

    print("\n(3) the standard pair")
    print(f"    alpha_c at p=1/2      : {alpha_c(0.5, e1, e2):.6f}   (paper: 0.716)")
    pb, ab = best_duty(e1, e2)
    print(f"    cheapest duty cycle   : p* = {pb:.4f}, alpha_c = {ab:.6f}"
          f"   ({100*(alpha_c(0.5,e1,e2)/ab - 1):.1f}% cheaper than symmetric)")
    phi, pphi = ceiling(e1, e2)
    print(f"    fast-switching ceiling: max_p lambda = {phi:.6f} at p = {pphi:.4f}"
          f"   (closed form p = {p_ceiling_closed(e1, e2):.4f})")
    lo, hi = duty_window(e1, e2)
    print(f"    duty cycles that can ever work: p in ({lo:.4f}, {hi:.4f})")
    print(f"    lower bound alpha_c >= 2<delta>/(C ln(K2/K1)) = "
          f"{2*0.1/max_boost(e1, e2):.4f}  <=  {alpha_c(0.5, e1, e2):.4f}")

    print("\n(4) one-kick asymptotics as environment 2 approaches its bifurcation")
    a_pred, p_pred, tau, N = one_kick_prediction(e1, (4.0, 2.0, 2.0), home=2)
    print(f"    best kick into E1: tau* = {tau:.6f} (ln 3 = {np.log(3):.6f}),"
          f" profit N* = {N:.6f}")
    print(f"    prediction: alpha_c -> {2/N:.4f} delta_2,  p* -> {tau/N:.4f} delta_2")
    print(f"    {'delta_2':>9} {'alpha_c(1/2)':>13} {'alpha_c(p*)':>12}"
          f" {'/delta_2':>9} {'p*':>9} {'/delta_2':>9} {'kick len':>9}"
          f" {'ac(p*) RK4':>11}")
    for d2 in (1e-4, 1e-3, 1e-2, 3e-2, 0.1):
        e2d = (4.0, 2.0, 2.0 + d2)
        pb, ab = best_duty(e1, e2d)
        sim = alpha_c_sim(pb, e1, e2d) if ab > 1e-2 else np.nan
        print(f"    {d2:9.4f} {alpha_c(0.5, e1, e2d):13.5f} {ab:12.6f}"
              f" {ab/d2:9.3f} {pb:9.5f} {pb/d2:9.3f} {2*pb/ab:9.4f}"
              f" {sim:11.5f}")

    print("\n(5) random (telegraph) switching, same mean dwells")
    print(f"    {'alpha':>7} {'p':>5} {'lam periodic':>13} {'lam telegraph':>14}")
    for a in (0.7, 2.0):
        for q in (0.3, 0.5, 0.7):
            print(f"    {a:7.2f} {q:5.2f} {lam(a, q, e1, e2):13.6f}"
                  f" {lam_sim_telegraph(a, q, e1, e2):14.6f}")

    print("\n(6) the predator really does grow: full 2-species flow, ln y per cycle")
    for q, a in ((0.5, 0.9), (0.5, 0.6), (0.679, 0.6)):
        t, xs, ly, ev = trajectory(a, q, e1, e2, n_cyc=6)
        print(f"    p={q:.3f} alpha={a:.2f}: mean d(ln y)/dt = {ly[-1]/t[-1]:+.6f}"
              f"   (formula {lam(a, q, e1, e2):+.6f})")


if __name__ == "__main__":
    verify()
