r"""Two probabilities, against the number of species N.

Take a species that is a loser: held in either environment forever, it dies out.
Then ask

  Q1  how often does alternating the two environments save it, at ANY rate?
  Q2  how often is it saved ONLY at a finite alternation rate -- it still dies
      when the environments are alternated infinitely fast, at every duty cycle,
      and yet survives at some intermediate rate?

Q2 is a subset of Q1, and Q1 - Q2 is the share that infinitely fast alternation
already saves.  N = 2 is the solved two-species case and must give Q2 = 0.

Also measured, for every tested species, is the high-dimensional RESCUE FUNCTION

    R(x) = h_1(x)/|F_1(x)| + h_2(x)/|F_2(x)|

on the tug-of-war set C (the points where the two resident fields F_1, F_2 are
antiparallel, so that alternating can hold the residents still).  For this model
C is exactly the curve of averaged equilibria xbar(p), and

    Phi(p) = |F_1||F_2|/(|F_1|+|F_2|) * R(xbar(p)),      p = |F_2|/(|F_1|+|F_2|)

so sign Phi = sign R pointwise: R decides the fast-switching question exactly.
Both are stored, so the identity is checked rather than assumed.

THREE EXACT IDENTITIES DO MOST OF THE WORK (derived in rescue_rates.md):

  1.  With B = M^{-1} and x* = B r, the equilibrium of the sub-community that
      omits species i is  e = x* - (x*_i/B_ii) B[:,i],  and species i's invasion
      growth rate into it is  h_i = x*_i / B_ii.  One inverse per environment
      therefore tests ALL N species, instead of one solve per species.  Every
      species of a community is used, so nothing singles out a "last" species.

  2.  Off-diagonal interactions are antisymmetric, so M + M^T = 2 diag(r/K) is
      positive definite.  V = sum_i (x_i - x*_i ln x_i) then has
      Vdot = -sum_i (r_i/K_i)(x_i-x*_i)^2 < 0: a positive interior equilibrium is
      GLOBALLY attracting, and if none exists no interior coexistence exists.
      Coexistence is therefore decided exactly by the sign of x*, with no
      integration and no arbitrary initial condition.

  3.  The same holds for the averaged system of the fast-switching limit, whose
      off-diagonal part is p-independent.  So Phi(p) is algebraic too, and can be
      optimised properly (grid + golden section) instead of read off 11 points.

Integration is left only where it is unavoidable: the finite-rate protocols.

Usage:
  python rescue_rates.py [n_sys] [Nmax_communities] [Nmax_fields]
  python rescue_rates.py audit [N ...]
  python rescue_rates.py epsscan [n_sys] [minutes] [Nmax] [eps ...]
"""

import os
import sys
import time
import numpy as np
from numba import njit, prange
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from clean_dimscan import fast_and_finite            # noqa: E402
from minimal_ecosystem import style, C1, C2, CK, CREF  # noqa: E402

OUT = HERE.parent / "outputs"
PLOTS = HERE.parent / "plots" / "rescueRates"
OUT.mkdir(exist_ok=True)
PLOTS.mkdir(parents=True, exist_ok=True)

# the community ensemble has exactly two knobs
S_INT = 1.0        # community-wide interaction strength (pair scale s/sqrt(N))
EPS = 0.75         # how hard the environment swings r and K (must be < 1)

DT = 0.005
MARGIN = 3e-3      # decision margin, matched to the accuracy of the averages
POS = 1e-9         # what counts as a positive abundance

# fast limit: a fine grid in the duty cycle, then golden section on every local
# maximum.  This is cheap because Phi(p) is algebraic (identity 3 above).
NP_FAST = 201
GOLD_IT = 60

# finite rate: the protocol grid
PS_FIN = np.linspace(0.1, 0.9, 9)
TS_FIN = np.geomspace(0.05, 40.0, 13)
REFINE_GAP = 0.1   # refine only within this much of the decision margin

# A protocol is burned in until the period map stops moving (CONV, relative),
# and then measured over a SINGLE period -- once the cycle has converged that is
# the exact cycle average.  BURN/MEAS/PERIODS are only the fallback caps for a
# protocol that has not converged by then.  TMULT scales all of them.
BURN = 150.0
MEAS = 80.0
PERIODS = 20.0
TMULT = 1.0
CONV = 1e-10


# ═══════════════════════════════════════════════════ N logistic populations
@njit(cache=True)
def draw(N, seed, eps, s_int):
    """One community of N species, every one of the same form:

        xdot_i = x_i [ r_i^E (1 - x_i / K_i^E) - sum_{j!=i} A_ij x_j ]

    Returned as M^E_ij = A_ij off the diagonal and M^E_ii = r_i^E / K_i^E, so
    that xdot_i = x_i (r_i^E - sum_j M^E_ij x_j).

    * The environment swings each species' growth rate and its carrying capacity
      by the SAME rule -- each is 1 +- eps times a uniform number on [-1,1]:

          r_i^{1,2} = 1 +- eps u_i,     K_i^{1,2} = 1 +- eps v_i

      For eps < 1 both stay positive automatically: no floor, no exponential.
      Since the diagonal is r/K, the interaction matrix already differs between
      the environments; if it did not, an exact Lotka-Volterra identity would
      force the finite-rate answer to equal the fast-switching one for every N.
    * Interactions: one b ~ Normal(0, s/sqrt(N)) per pair, entered as +b one way
      and -b the other, the SAME in both environments.  The 1/sqrt(N) holds the
      community's total interaction strength fixed as species are added.
    * Units: mean r = 1 (time), mean K = 1 (abundance), so s and eps are the
      only numbers in the model.

    No species is special.  Every one of the N is tested in turn, against the
    other N-1 as residents.
    """
    np.random.seed(seed)
    sig = s_int / np.sqrt(N)
    M1 = np.zeros((N, N)); M2 = np.zeros((N, N))
    for i in range(N):
        for j in range(i + 1, N):
            b = sig * np.random.normal()
            M1[i, j] = b;  M2[i, j] = b
            M1[j, i] = -b; M2[j, i] = -b
    r1 = np.empty(N); r2 = np.empty(N)
    for i in range(N):
        u = 2.0 * np.random.random() - 1.0
        v = 2.0 * np.random.random() - 1.0
        r1[i] = 1.0 + eps * u
        r2[i] = 1.0 - eps * u
        M1[i, i] = r1[i] / (1.0 + eps * v)
        M2[i, i] = r2[i] / (1.0 - eps * v)
    return M1, M2, r1, r2


# ═══════════════════════════════════ all N species at once, by the identity
@njit(cache=True)
def screen_community(M1, M2, r1, r2, N, st):
    """For every species i: is the community of the other N-1 feasible, and is
    i a loser in both environments?

        st[i] = 0  the other N-1 do not coexist
                1  they do, but i is not a loser in both
                2  they do and i is a loser in both  -- a test case

    Uses B = M^{-1} once per environment:  h_i = x*_i / B_ii  and the omitted
    community's equilibrium is  x* - (x*_i/B_ii) B[:,i].  Exact, and O(N^3) for
    all N species rather than O(N^4).
    """
    B1 = np.linalg.inv(M1)
    B2 = np.linalg.inv(M2)
    xs1 = B1 @ r1
    xs2 = B2 @ r2
    for i in range(N):
        st[i] = 0
        d1 = B1[i, i]; d2 = B2[i, i]
        if abs(d1) < 1e-12 or abs(d2) < 1e-12:
            continue
        c1 = xs1[i] / d1              # = h_i in environment 1
        c2 = xs2[i] / d2              # = h_i in environment 2
        good = True
        for j in range(N):
            if j == i:
                continue
            if xs1[j] - c1 * B1[j, i] <= POS:
                good = False; break
            if xs2[j] - c2 * B2[j, i] <= POS:
                good = False; break
        if not good:
            continue
        st[i] = 1
        if c1 < 0.0 and c2 < 0.0:
            st[i] = 2


@njit(cache=True)
def _reduce(M1, M2, r1, r2, N, i, Ms1, Ms2, rs1, rs2, a1, a2):
    """Drop species i: residents Ms,rs and the tested species' couplings a."""
    n = N - 1
    p = 0
    for j in range(N):
        if j == i:
            continue
        q = 0
        for k in range(N):
            if k == i:
                continue
            Ms1[p, q] = M1[j, k]; Ms2[p, q] = M2[j, k]
            q += 1
        rs1[p] = r1[j]; rs2[p] = r2[j]
        a1[p] = M1[i, j]; a2[p] = M2[i, j]
        p += 1
    return n


# ═════════════════════════ the fast limit and the rescue function, exactly
@njit(cache=True)
def _phiR(Ms1, Ms2, rs1, rs2, a1, a2, g1, g2, n, p, Mb, rb):
    """(Phi(p), R(xbar(p))) with no integration.

    The averaged system p*E1 + (1-p)*E2 has the same antisymmetric off-diagonal
    part and a positive diagonal, so if its interior equilibrium xbar is positive
    it is globally attracting and Phi(p) = p h_1(xbar) + (1-p) h_2(xbar) exactly.
    xbar traces the tug-of-war set: p F_1(xbar) + (1-p) F_2(xbar) = 0, so F_1 and
    F_2 are antiparallel there and R is defined.
    """
    for u in range(n):
        rb[u] = p * rs1[u] + (1.0 - p) * rs2[u]
        for v in range(n):
            Mb[u, v] = p * Ms1[u, v] + (1.0 - p) * Ms2[u, v]
    xb = np.linalg.solve(Mb, rb)
    for u in range(n):
        if xb[u] <= POS:
            return -1e18, -1e18
    h1 = g1; h2 = g2
    for u in range(n):
        h1 -= a1[u] * xb[u]
        h2 -= a2[u] * xb[u]
    phi = p * h1 + (1.0 - p) * h2
    f1 = 0.0; f2 = 0.0
    for u in range(n):
        s1 = rs1[u]; s2 = rs2[u]
        for v in range(n):
            s1 -= Ms1[u, v] * xb[v]
            s2 -= Ms2[u, v] * xb[v]
        s1 *= xb[u]; s2 *= xb[u]
        f1 += s1 * s1; f2 += s2 * s2
    f1 = np.sqrt(f1); f2 = np.sqrt(f2)
    if f1 > 1e-200 and f2 > 1e-200:
        return phi, h1 / f1 + h2 / f2
    return phi, phi


@njit(cache=True)
def _fast_scan(Ms1, Ms2, rs1, rs2, a1, a2, g1, g2, n):
    """max_p Phi(p) and max over the tug-of-war set of R, properly optimised.

    A fine grid brackets the maxima, then golden section refines EVERY local
    maximum -- refining only the best grid point underestimates the maximum, and
    underestimating Phi is exactly what manufactures spurious Q2.
    """
    Mb = np.empty((n, n)); rb = np.empty(n)
    vals = np.empty(NP_FAST); rs = np.empty(NP_FAST); ps = np.empty(NP_FAST)
    best = -1e18; bestR = -1e18; bp = -1.0
    for k in range(NP_FAST):
        p = 1e-4 + (1.0 - 2e-4) * k / (NP_FAST - 1.0)
        ps[k] = p
        ph, rv = _phiR(Ms1, Ms2, rs1, rs2, a1, a2, g1, g2, n, p, Mb, rb)
        vals[k] = ph; rs[k] = rv
        if ph > best:
            best = ph; bp = p
        if rv > bestR:
            bestR = rv
    gr = 0.5 * (np.sqrt(5.0) - 1.0)
    for k in range(1, NP_FAST - 1):
        if vals[k] < -1e17:
            continue
        if not (vals[k] >= vals[k - 1] and vals[k] >= vals[k + 1]):
            continue
        a = ps[k - 1]; b = ps[k + 1]
        c = b - gr * (b - a); d = a + gr * (b - a)
        fc, rc = _phiR(Ms1, Ms2, rs1, rs2, a1, a2, g1, g2, n, c, Mb, rb)
        fd, rd = _phiR(Ms1, Ms2, rs1, rs2, a1, a2, g1, g2, n, d, Mb, rb)
        for _ in range(GOLD_IT):
            if fc > fd:
                b = d; d = c; fd = fc; rd = rc
                c = b - gr * (b - a)
                fc, rc = _phiR(Ms1, Ms2, rs1, rs2, a1, a2, g1, g2, n, c, Mb, rb)
            else:
                a = c; c = d; fc = fd; rc = rd
                d = a + gr * (b - a)
                fd, rd = _phiR(Ms1, Ms2, rs1, rs2, a1, a2, g1, g2, n, d, Mb, rb)
            if b - a < 1e-13:
                break
        if fc > best:
            best = fc; bp = c
        if fd > best:
            best = fd; bp = d
        if rc > bestR:
            bestR = rc
        if rd > bestR:
            bestR = rd
    return best, bestR, bp


# ═══════════════════════════════════════════════ finite rate: integration
@njit(cache=True, inline='always')
def _step(x, M, r, n, dt, w):
    """One RK4 step of xdot_i = x_i (r_i - sum_j M_ij x_j), i < n."""
    for stage in range(4):
        if stage == 0:
            for i in range(n):
                w[4, i] = x[i]
        elif stage == 1:
            for i in range(n):
                w[4, i] = x[i] + 0.5 * dt * w[0, i]
        elif stage == 2:
            for i in range(n):
                w[4, i] = x[i] + 0.5 * dt * w[1, i]
        else:
            for i in range(n):
                w[4, i] = x[i] + dt * w[2, i]
        for i in range(n):
            acc = r[i]
            for j in range(n):
                acc -= M[i, j] * w[4, j]
            w[stage, i] = w[4, i] * acc
    for i in range(n):
        x[i] += dt / 6.0 * (w[0, i] + 2 * w[1, i] + 2 * w[2, i] + w[3, i])
        if x[i] < 1e-300:
            x[i] = 1e-300


@njit(cache=True)
def _lam(Ms1, Ms2, rs1, rs2, a1, a2, g1, g2, n, T, p, x0, w, x, xp,
         tmult, dtmax):
    """The invader's growth rate for one protocol (T, p), or -1e18 if rejected.

    Environment 1 is held for pT, then environment 2 for (1-p)T.  The residents
    are run until the period map stops moving, and then h is averaged over ONE
    period -- which is the exact cycle average once the cycle is reached.  If
    the cycle has not converged by the cap, the old fixed window is used instead.
    """
    s1 = p * T; s2 = (1.0 - p) * T
    n1 = max(1, int(s1 / min(dtmax, s1 / 32.0)))
    n2 = max(1, int(s2 / min(dtmax, s2 / 32.0)))
    dt1 = s1 / n1; dt2 = s2 / n2
    cap = max(BURN, PERIODS * T) * tmult
    for u in range(n):
        x[u] = x0[u]
    t = 0.0; conv = False
    while t < cap:
        for u in range(n):
            xp[u] = x[u]
        for _ in range(n1):
            _step(x, Ms1, rs1, n, dt1, w)
        for _ in range(n2):
            _step(x, Ms2, rs2, n, dt2, w)
        t += T
        num = 0.0; den = 0.0
        for u in range(n):
            d = x[u] - xp[u]
            num += d * d; den += x[u] * x[u]
        if np.isnan(den) or den <= 0.0:
            return -1e18
        if num <= CONV * CONV * den:
            conv = True
            break
    for u in range(n):
        if x[u] < 1e-12 or x[u] > 1e6 or np.isnan(x[u]):
            return -1e18
    nper = 1
    if not conv:
        nper = max(1, int(max(MEAS, PERIODS * T) * tmult / T))
    acc = 0.0; tot = 0.0
    for _ in range(nper):
        for _ in range(n1):
            h = g1
            for u in range(n):
                h -= a1[u] * x[u]
            acc += h * dt1; tot += dt1
            _step(x, Ms1, rs1, n, dt1, w)
        for _ in range(n2):
            h = g2
            for u in range(n):
                h -= a2[u] * x[u]
            acc += h * dt2; tot += dt2
            _step(x, Ms2, rs2, n, dt2, w)
    if tot <= 0.0:
        return -1e18
    v = acc / tot
    if np.isnan(v):
        return -1e18
    return v


@njit(cache=True)
def _finite_scan(Ms1, Ms2, rs1, rs2, a1, a2, g1, g2, n, x0, phi_max,
                 tmult, dtmax):
    """max over (T, p) of lambda: a grid to bracket, then coordinate-wise golden
    section in log T and in p, alternating and shrinking.

    The fast limit is optimised exactly because it is algebraic, so the finite
    side has to be optimised properly too.  If only one of the two is refined,
    the difference between them measures resolution rather than physics -- which
    is precisely how a spurious Q2 is manufactured.

    Refinement costs about ten times the grid, so it is run only where it can
    change a verdict.  Refinement can only RAISE lambda, so with
    m = max(grid best, Phi_max):

      m > MARGIN            the species already counts as saved -- exact skip,
                            since raising lambda further changes no verdict
      m < MARGIN - GAP      no plausible refinement reaches the threshold

    GAP is set an order of magnitude above the largest refinement gain measured
    (5.5e-3 at N = 6, 3.7e-4 at N = 2); `python rescue_rates.py gain` re-measures
    it.  Only the narrow band between the two is refined.
    """
    w = np.zeros((5, n)); x = np.empty(n); xp = np.empty(n)
    best = -1e18; bT = -1.0; bp = -1.0
    for ia in range(TS_FIN.size):
        for ik in range(PS_FIN.size):
            v = _lam(Ms1, Ms2, rs1, rs2, a1, a2, g1, g2, n,
                     TS_FIN[ia], PS_FIN[ik], x0, w, x, xp, tmult, dtmax)
            if v > best:
                best = v; bT = TS_FIN[ia]; bp = PS_FIN[ik]
    if bT < 0.0:
        return best
    m = best
    if phi_max > m:
        m = phi_max
    if m > MARGIN or m < MARGIN - REFINE_GAP:
        return best
    gr = 0.5 * (np.sqrt(5.0) - 1.0)
    lT = np.log(bT); pv = bp
    span_T = 0.9; span_p = 0.06
    for _sweep in range(5):
        for axis in range(2):
            if axis == 0:
                a = lT - span_T; b = lT + span_T
            else:
                a = max(0.01, pv - span_p); b = min(0.99, pv + span_p)
            c = b - gr * (b - a); d = a + gr * (b - a)
            if axis == 0:
                fc = _lam(Ms1, Ms2, rs1, rs2, a1, a2, g1, g2, n,
                          np.exp(c), pv, x0, w, x, xp, tmult, dtmax)
                fd = _lam(Ms1, Ms2, rs1, rs2, a1, a2, g1, g2, n,
                          np.exp(d), pv, x0, w, x, xp, tmult, dtmax)
            else:
                fc = _lam(Ms1, Ms2, rs1, rs2, a1, a2, g1, g2, n,
                          np.exp(lT), c, x0, w, x, xp, tmult, dtmax)
                fd = _lam(Ms1, Ms2, rs1, rs2, a1, a2, g1, g2, n,
                          np.exp(lT), d, x0, w, x, xp, tmult, dtmax)
            for _ in range(22):
                if fc > fd:
                    b = d; d = c; fd = fc
                    c = b - gr * (b - a)
                    if axis == 0:
                        fc = _lam(Ms1, Ms2, rs1, rs2, a1, a2, g1, g2, n,
                                  np.exp(c), pv, x0, w, x, xp, tmult, dtmax)
                    else:
                        fc = _lam(Ms1, Ms2, rs1, rs2, a1, a2, g1, g2, n,
                                  np.exp(lT), c, x0, w, x, xp, tmult, dtmax)
                else:
                    a = c; c = d; fc = fd
                    d = a + gr * (b - a)
                    if axis == 0:
                        fd = _lam(Ms1, Ms2, rs1, rs2, a1, a2, g1, g2, n,
                                  np.exp(d), pv, x0, w, x, xp, tmult, dtmax)
                    else:
                        fd = _lam(Ms1, Ms2, rs1, rs2, a1, a2, g1, g2, n,
                                  np.exp(lT), d, x0, w, x, xp, tmult, dtmax)
                if b - a < 1e-6:
                    break
            if fc > fd:
                u = c; fu = fc
            else:
                u = d; fu = fd
            if fu > best:
                best = fu
                if axis == 0:
                    lT = u
                else:
                    pv = u
        span_T *= 0.4; span_p *= 0.4
    return best


# ═══════════════════════════════════════════════════ one tested species
@njit(cache=True)
def one_species(N, seed, i, eps, s_int, tmult, dtmax):
    """Returns (status, Phi_max, lambda_max, max R).

    status 0  the other N-1 species do not coexist
           1  they do, but species i is not a loser in both environments
           3  accepted
    """
    M1, M2, r1, r2 = draw(N, seed, eps, s_int)
    n = N - 1
    Ms1 = np.empty((n, n)); Ms2 = np.empty((n, n))
    rs1 = np.empty(n); rs2 = np.empty(n)
    a1 = np.empty(n); a2 = np.empty(n)
    _reduce(M1, M2, r1, r2, N, i, Ms1, Ms2, rs1, rs2, a1, a2)
    g1 = r1[i]; g2 = r2[i]
    e1 = np.linalg.solve(Ms1, rs1)
    e2 = np.linalg.solve(Ms2, rs2)
    for u in range(n):
        if e1[u] <= POS or e2[u] <= POS:
            return 0, 0.0, 0.0, 0.0, 0.0
    h1 = g1; h2 = g2
    for u in range(n):
        h1 -= a1[u] * e1[u]
        h2 -= a2[u] * e2[u]
    if h1 >= 0.0 or h2 >= 0.0:
        return 1, 0.0, 0.0, 0.0, 0.0
    phi, rr, bp = _fast_scan(Ms1, Ms2, rs1, rs2, a1, a2, g1, g2, n)
    if phi > MARGIN:
        # Infinitely fast switching already saves it.  Since lambda >= Phi
        # always (the fast limit is one end of the finite-rate family), the
        # verdict is settled: counted in Q1, and not in Q2.  Integrating the
        # protocols could only refine a number no decision depends on, so it is
        # skipped -- exactly, not approximately.  lambda is left at Phi, which
        # is a lower bound, and the last returned value flags that the scan did
        # not run so that the "merely better" diagnostic can exclude it.
        return 3, phi, phi, rr, 0.0
    x0 = 0.5 * (e1 + e2)
    lam = _finite_scan(Ms1, Ms2, rs1, rs2, a1, a2, g1, g2, n, x0, phi,
                       tmult, dtmax)
    if lam < phi:
        lam = phi            # the fast limit is itself a protocol
    return 3, phi, lam, rr, 1.0


@njit(cache=True, parallel=True)
def screen(N, ndraw, seed0, eps, s_int):
    """Status of every species of every draw.  All iterations cost the same."""
    st = np.zeros((ndraw, N), dtype=np.int8)
    for k in prange(ndraw):
        M1, M2, r1, r2 = draw(N, seed0 + 7919 * k, eps, s_int)
        s = np.zeros(N, dtype=np.int8)
        screen_community(M1, M2, r1, r2, N, s)
        for i in range(N):
            st[k, i] = s[i]
    return st


@njit(cache=True, parallel=True)
def evaluate(N, seeds, idxs, eps, s_int, tmult, dtmax):
    m = seeds.size
    ok = np.zeros(m, dtype=np.int64)
    phi = np.zeros(m); lam = np.zeros(m); rr = np.zeros(m); sc = np.zeros(m)
    for k in prange(m):
        o, f, l, r, s = one_species(N, seeds[k], idxs[k], eps, s_int, tmult,
                                    dtmax)
        ok[k] = o; phi[k] = f; lam[k] = l; rr[k] = r; sc[k] = s
    return ok, phi, lam, rr, sc


# ═════════════════════════════════════════════════════ the probabilities
def rates(phi, lam, margin):
    """Q1, Q2, P(fast alternation works), P(finite rate merely better).

    The decision margin applies to lambda but NOT to Phi.  Phi is computed
    algebraically and is exact, so a margin on it protects against nothing;
    lambda comes from integration and needs one.  Applying the margin to both
    counted every case with 0 < Phi <= margin as "saved only at a finite rate"
    when infinitely fast switching already saved it -- 16% of all such events,
    and every one of the three seen at N = 2, where the theorem forbids any.
    """
    fast_ok = phi > 0.0
    saved = fast_ok | (lam > margin)
    return (100 * saved.mean(), 100 * (saved & ~fast_ok).mean(),
            100 * fast_ok.mean(), 100 * ((lam - phi) > margin).mean())


def boot(seed_col, phi, lam, margin, nboot=400, rng=None):
    """Errors on Q1, Q2, R-prediction, clustered by community.

    Several species of the same community are tested, so the tests are not
    independent; resampling communities rather than species is what makes the
    error bars honest.
    """
    rng = np.random.default_rng(12345) if rng is None else rng
    keys, inv = np.unique(seed_col, return_inverse=True)
    nc = keys.size
    fast = phi > 0.0                     # exact, so no margin (see `rates`)
    saved = fast | (lam > margin)
    # per-community tallies: resampling communities then means the bootstrap is
    # a ratio of sums of these, with no per-draw indexing at all
    cnt = np.bincount(inv, minlength=nc).astype(float)
    s1 = np.bincount(inv, weights=saved.astype(float), minlength=nc)
    s2 = np.bincount(inv, weights=(saved & ~fast).astype(float), minlength=nc)
    s3 = np.bincount(inv, weights=fast.astype(float), minlength=nc)
    pick = rng.integers(0, nc, size=(nboot, nc))
    den = cnt[pick].sum(axis=1)
    out = np.column_stack([100 * s1[pick].sum(axis=1) / den,
                           100 * s2[pick].sum(axis=1) / den,
                           100 * s3[pick].sum(axis=1) / den])
    return out.std(axis=0)


# ═══════════════════════════════════════════════════════════ checkpointing
def ctag(eps=None, s_int=None):
    e = EPS if eps is None else eps
    si = S_INT if s_int is None else s_int
    return f"allspecies_s{si:g}_eps{e:g}"


def raw_path(tag):
    return OUT / f"rescue_raw_{tag}.tsv"


def draws_path(tag):
    return OUT / f"rescue_draws_{tag}.tsv"


def load_raw(tag):
    """{N: (seed, idx, phi, lam, R, scanned)}.

    Rows written before the finite-rate scan could be skipped have six columns
    rather than seven; they are padded with scanned = 1, which is what they were.
    Mixed widths are why this parses by hand instead of using np.loadtxt.
    Fields files have three columns (N, phi, lam) and no seed/index/R.
    """
    f = raw_path(tag)
    out = {}
    if not f.exists():
        return out
    rows = []
    width = 0
    with open(f) as fh:
        for line in fh:
            s = line.split()
            if not s:
                continue
            v = [float(x) for x in s]
            width = max(width, len(v))
            rows.append(v)
    if not rows:
        return out
    if width >= 6:
        d = np.array([r + [1.0] * (7 - len(r)) for r in rows])
    else:
        d = np.array(rows)
    for N in np.unique(d[:, 0]).astype(int):
        b = d[d[:, 0].astype(int) == N]
        if width >= 6:
            out[N] = (b[:, 1], b[:, 2], b[:, 3], b[:, 4], b[:, 5], b[:, 6])
        else:                                   # fields: N, phi, lam
            k = np.arange(b.shape[0], dtype=float)
            out[N] = (k, np.zeros_like(k), b[:, 1], b[:, 2],
                      np.full(b.shape[0], np.nan), np.ones(b.shape[0]))
    return out


def append_raw(tag, N, seeds, idxs, phi, lam, rr, sc):
    with open(raw_path(tag), "a") as f:
        for s, i, a, b, c, d in zip(seeds, idxs, phi, lam, rr, sc):
            f.write(f"{N}\t{int(s)}\t{int(i)}\t{a:.10g}\t{b:.10g}"
                    f"\t{c:.10g}\t{int(d)}\n")
        f.flush()


def append_raw_fields(tag, N, phi, lam):
    with open(raw_path(tag), "a") as f:
        for a, b in zip(phi, lam):
            f.write(f"{N}\t{a:.10g}\t{b:.10g}\n")
        f.flush()


def load_draws(tag):
    """{N: (draws, species tested, feasible, losers)} totals."""
    f = draws_path(tag)
    out = {}
    if not f.exists():
        return out
    d = np.atleast_2d(np.loadtxt(f))
    if d.size == 0:
        return out
    for N in np.unique(d[:, 0]).astype(int):
        m = d[:, 0].astype(int) == N
        out[N] = tuple(int(v) for v in d[m, 1:5].sum(axis=0))
    return out


def append_draws(tag, N, ndraw, ntest=0, nfeas=0, nloser=0):
    with open(draws_path(tag), "a") as f:
        f.write(f"{N}\t{ndraw}\t{ntest}\t{nfeas}\t{nloser}\n")
        f.flush()


# ══════════════════════════════════════════════════════════════ the sweeps
def run_communities(target, nmax, deadline, eps=None, block=100000, want=600,
                    slice_max=150.0):
    """Round-robin over N so every dimension grows together."""
    eps = EPS if eps is None else eps
    tag = ctag(eps)
    have = load_raw(tag)
    print(f"\n{tag}: s={S_INT:g} eps={eps:g} tmult={TMULT:g}, target "
          f"{target} tested species per N")
    while time.time() < deadline:
        todo = [N for N in range(2, nmax + 1)
                if len(have.get(N, ([],))[0]) < target]
        if not todo:
            break
        for N in todo:
            if time.time() >= deadline:
                break
            base = int(load_draws(tag).get(N, (0,))[0])
            drawn = 0; nfeas = 0; nlos = 0
            cs = []; ci = []
            share = (deadline - time.time()) / max(1, len(todo))
            stop = min(deadline, time.time() + min(slice_max, max(10.0, share)))
            while len(cs) < want and time.time() < stop:
                seed0 = 1000003 * N + 7 * (base + drawn) + 11
                st = screen(N, block, seed0, eps, S_INT)
                drawn += block
                nfeas += int((st >= 1).sum())
                nlos += int((st == 2).sum())
                kk, ii = np.nonzero(st == 2)
                cs.extend(seed0 + 7919 * kk)
                ci.extend(ii)
            # One screening block now yields thousands of candidates, not
            # hundreds, because every species of every community is a potential
            # test case -- at eps = 0.25 a single 100k block gave 20 000 at
            # N = 4.  Evaluating all of them in one visit starves every other
            # dimension of its share of the budget, so the batch is capped at
            # what this N still needs.  The discarded candidates cost only their
            # (cheap) screening; the counts in the draws file are tallied over
            # every species screened, so the feasibility and loser rates are
            # unaffected, and the evaluated subset is unbiased.
            # ...and capped in absolute terms too, so that one visit cannot run
            # for a quarter of an hour while every other N waits.  The time
            # slice bounds only the screening loop, not the evaluation that
            # follows it.
            need = max(want, min(target - len(have.get(N, ([],))[0]), 5000))
            if len(cs) > need:
                cs = cs[:need]; ci = ci[:need]
            seeds = np.array(cs, dtype=np.int64)
            idxs = np.array(ci, dtype=np.int64)
            if seeds.size == 0:
                append_draws(tag, N, drawn, drawn * N, nfeas, nlos)
                continue
            ok, phi, lam, rr, sc = evaluate(N, seeds, idxs, eps, S_INT,
                                            TMULT, DT)
            m = ok == 3
            append_draws(tag, N, drawn, drawn * N, nfeas, nlos)
            if m.any():
                append_raw(tag, N, seeds[m], idxs[m], phi[m], lam[m], rr[m],
                           sc[m])
            old = have.get(N, tuple(np.empty(0) for _ in range(6)))
            have[N] = tuple(np.concatenate([old[j], v]) for j, v in enumerate(
                (seeds[m].astype(float), idxs[m].astype(float),
                 phi[m], lam[m], rr[m], sc[m])))
            print(f"   N={N}: {len(have[N][0])} tested species"
                  f"  ({drawn} communities drawn, {seeds.size} candidates)",
                  flush=True)


def _fields_chunk(arg):
    N, seed, count = arg
    rng = np.random.default_rng(seed)
    out = np.empty((count, 2))
    for k in range(count):
        f, l = fast_and_finite(N - 1, rng, 0.01 + 0.19 * rng.random())
        out[k, 0] = f; out[k, 1] = l
    return out


def run_fields(target, nmax, deadline, per_worker=25):
    from concurrent.futures import ProcessPoolExecutor
    tag = "fields"
    have = load_raw(tag)
    nproc = max(1, (os.cpu_count() or 4))
    print(f"\n{tag}: no knobs, target {target} systems per N, {nproc} workers")
    with ProcessPoolExecutor(max_workers=nproc) as pool:
        while time.time() < deadline:
            todo = [N for N in range(2, nmax + 1)
                    if len(have.get(N, ([],))[0]) < target]
            if not todo:
                break
            for N in todo:
                if time.time() >= deadline:
                    break
                n_have = len(have.get(N, ([],))[0])
                jobs = [(N, 90210 + 1000003 * N + n_have + 7919 * w,
                         per_worker) for w in range(nproc)]
                res = np.concatenate(list(pool.map(_fields_chunk, jobs)))
                ph, la = res[:, 0], res[:, 1]
                m = np.isfinite(ph) & np.isfinite(la)
                append_draws(tag, N, ph.size, ph.size, ph.size, int(m.sum()))
                append_raw_fields(tag, N, ph[m], la[m])
                old = have.get(N, tuple(np.empty(0) for _ in range(6)))
                k = np.arange(int(m.sum()), dtype=float)
                have[N] = (np.concatenate([old[0], k]),
                           np.concatenate([old[1], k]),
                           np.concatenate([old[2], ph[m]]),
                           np.concatenate([old[3], la[m]]),
                           np.concatenate([old[4], np.full(int(m.sum()),
                                                           np.nan)]),
                           np.concatenate([old[5], np.ones(int(m.sum()))]))
                print(f"   N={N}: {len(have[N][2])} systems", flush=True)


def aggregate(tags=None):
    """Raw checkpoints -> summary tables.

    Every species of a community is tested, so the number of doomed species per
    community and the number switching saves are counted directly rather than
    reconstructed from one tested species.
    """
    if tags is None:
        tags = ((ctag(), MARGIN), ("fields", 1e-9))
    for tag, margin in tags:
        have = load_raw(tag)
        drawn = load_draws(tag)
        if not have:
            continue
        comm = tag.startswith("allspecies")
        rows = []
        print(f"\n{tag}")
        print("  N   n_test      Q1(±)         Q2(±)       R pred(±)   better"
              "   feas%  loser%  doomed/comm  saved/comm")
        for N in sorted(have):
            sd, ix, phi, lam, rr, sc = have[N]
            if phi.size < 20:
                continue
            q1, q2, fo, bt = rates(phi, lam, margin)
            e1, e2, e3 = boot(sd, phi, lam, margin)
            # "merely better" is only defined where the finite-rate scan
            # actually ran; it is skipped when the fast limit already saves the
            # species, so it is reported conditional on the fast limit failing.
            run = sc > 0.5
            bt = (100 * ((lam[run] - phi[run]) > margin).mean()
                  if run.any() else np.nan)
            nd, ntest, nfeas, nlos = drawn.get(
                N, (phi.size, phi.size, phi.size, phi.size))
            if not comm:
                print(f"{N:3d} {phi.size:7d}  {q1:6.2f}±{e1:4.2f} "
                      f" {q2:5.2f}±{e2:4.2f}        --      {bt:6.2f}")
                rows.append((N, phi.size, q1, q2, fo, bt, np.nan, np.nan,
                             np.nan, np.nan, np.nan, e1, e2, e3))
                continue
            feas = 100 * nfeas / ntest if ntest else np.nan
            floser = nlos / nfeas if nfeas else np.nan
            per = N * floser
            saved = per * q1 / 100
            print(f"{N:3d} {phi.size:7d}  {q1:6.2f}±{e1:4.2f} "
                  f" {q2:5.2f}±{e2:4.2f}  {fo:6.2f}±{e3:4.2f}  {bt:6.2f}"
                  f"  {feas:6.2f}  {100*floser:6.2f}    {per:7.4f}"
                  f"     {saved:7.4f}")
            rows.append((N, phi.size, q1, q2, fo, bt, feas, 100 * floser,
                         per, saved, nfeas, e1, e2, e3))
        np.savetxt(OUT / f"rescue_rates_{tag}.tsv", np.array(rows),
                   fmt="%.6g", delimiter="\t",
                   header="N\tn_test\tQ1\tQ2\tR_pred\tbetter\tfeas_pct"
                          "\tloser_pct\tdoomed_per_comm\tsaved_per_comm"
                          "\tn_feas\terr_Q1\terr_Q2\terr_Rpred")


# ══════════════════════════════════════════════════════════════════ figures
def _load(tag):
    f = OUT / f"rescue_rates_{tag}.tsv"
    if not f.exists():
        return None
    d = np.atleast_2d(np.loadtxt(f))
    return d if d.size else None


def _finish(ax, xlabel=True):
    from matplotlib.ticker import MaxNLocator
    ax.grid(True, ls=':', lw=0.9, color='0.6', alpha=0.7)
    ax.set_axisbelow(True)
    ax.axhline(0.0, color=CK, lw=1.0, zorder=1)
    if xlabel:
        ax.set_xlabel(r"number of species  $N$")
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))


def _save(fig, name):
    import matplotlib.pyplot as plt
    fig.tight_layout()
    for ext in ('svg', 'pdf'):
        fig.savefig(PLOTS / f"{name}.{ext}", bbox_inches='tight',
                    facecolor='none', transparent=True)
    plt.close(fig)
    print(f"wrote plots/rescueRates/{name}.svg / .pdf")


def plot_communities():
    """Three panels: what is saved and what R predicts, the numbers per
    community, and the finite-rate-only gap."""
    import matplotlib.pyplot as plt
    style()
    d = _load(ctag())
    if d is None:
        return
    N = d[:, 0]
    q1, q2, rpred = d[:, 2], d[:, 3], d[:, 4]
    per, saved, nfeas = d[:, 8], d[:, 9], d[:, 10]
    e1, e2, e3 = d[:, 11], d[:, 12], d[:, 13]
    fig, axs = plt.subplots(1, 3, figsize=(21.0, 6.6))

    ax = axs[0]
    ax.fill_between(N, rpred, q1, color=C2, alpha=0.25, zorder=2,
                    label="gap: only at a finite rate")
    ax.errorbar(N, q1, yerr=e1, color=C1, lw=2.6, marker='o', ms=9,
                markerfacecolor='white', markeredgewidth=1.8, capsize=4,
                zorder=4, label="saved by alternating")
    ax.errorbar(N, rpred, yerr=e3, color=CREF, lw=2.4, ls='--', marker='s',
                ms=8, markerfacecolor='white', markeredgewidth=1.8, capsize=4,
                zorder=3, label=r"predicted by $R(\vec x)>0$")
    ax.set_title("what alternating saves", fontsize=23)
    ax.set_ylabel("% of losers in both")
    ax.legend(frameon=False, loc='lower right', fontsize=15)

    fl = per / N
    rel_f = np.sqrt(np.clip((1 - fl) / (fl * nfeas), 0, None))
    rel_q = np.where(q1 > 0, e1 / np.where(q1 > 0, q1, 1), 0.0)
    axs[1].errorbar(N, per, yerr=per * rel_f, color=CK, lw=2.6, marker='D',
                    ms=8, markerfacecolor='white', markeredgewidth=1.8,
                    capsize=4, label="doomed in both", zorder=3)
    axs[1].errorbar(N, saved, yerr=saved * np.hypot(rel_f, rel_q), color=C1,
                    lw=2.6, marker='o', ms=9, markerfacecolor='white',
                    markeredgewidth=1.8, capsize=4, zorder=3,
                    label="of those, saved by\nalternating")
    axs[1].set_title("number saved, per community", fontsize=23)
    axs[1].set_ylabel("species per community")
    axs[1].set_ylim(0, None)
    axs[1].legend(frameon=False, loc='upper left', fontsize=16)

    axs[2].errorbar(N, q2, yerr=e2, color=C2, lw=2.6, marker='o', ms=9,
                    markerfacecolor='white', markeredgewidth=1.8, capsize=4,
                    zorder=3)
    axs[2].set_title("saved only at a finite rate", fontsize=23)
    axs[2].set_ylabel("% of losers in both")
    for ax in axs:
        _finish(ax)
    _save(fig, "rescue_rates_communities")


def plot_fields():
    import matplotlib.pyplot as plt
    style()
    d = _load("fields")
    if d is None:
        return
    fig, axs = plt.subplots(1, 2, figsize=(15.4, 6.6))
    for col, ax, title in ((2, axs[0], "fraction saved by alternating"),
                           (3, axs[1], "fraction saved only at a finite rate")):
        q = d[:, col]
        err = 100 * np.sqrt((q / 100) * (1 - q / 100) / d[:, 1])
        ax.errorbar(d[:, 0], q, yerr=err, color=C2, lw=2.6, marker='s', ms=8,
                    markerfacecolor='white', markeredgewidth=1.8, capsize=4,
                    zorder=3)
        ax.set_title(title, fontsize=23)
        ax.set_ylabel("% of losers in both")
        _finish(ax)
    _save(fig, "rescue_rates_fields")


def plot_eps(eps_list):
    """Q1 and Q2 against N, one line per environmental contrast eps.

    Bars are the standard error of the fraction, bootstrapped over communities.
    """
    import matplotlib.pyplot as plt
    style()
    have = [(e, _load(ctag(e))) for e in eps_list]
    have = [(e, d) for e, d in have if d is not None]
    if not have:
        return
    shades = ['#9ecae1', '#4a90c0', '#1f3b73', '#0d1b33', '#000000']
    fig, axs = plt.subplots(1, 2, figsize=(15.4, 6.6))
    for col, ax, title in ((2, axs[0], "fraction saved by alternating"),
                           (3, axs[1], "fraction saved only at a finite rate")):
        for k, (e, d) in enumerate(have):
            ax.errorbar(d[:, 0], d[:, col], yerr=d[:, 11 + (col == 3)],
                        color=shades[k % len(shades)], lw=2.6, marker='o',
                        ms=8, markerfacecolor='white', markeredgewidth=1.8,
                        capsize=4, zorder=3, label=rf"$\epsilon={e:g}$")
        ax.set_title(title, fontsize=23)
        ax.set_ylabel("% of losers in both")
        _finish(ax)
    axs[0].legend(frameon=False, loc='lower right', fontsize=16)
    fig.suptitle(r"$N$ logistic populations, varying environmental contrast",
                 fontsize=25, y=1.02)
    _save(fig, "rescue_rates_eps")


def plot():
    plot_communities()
    plot_fields()


# ═══════════════════════════════════════════════════ convergence audit
@njit(cache=True)
def _settle(x, M, r, n, tmax, dt, w):
    for _ in range(int(tmax / dt)):
        _step(x, M, r, n, dt, w)
        for i in range(n):
            if x[i] > 1e6 or np.isnan(x[i]):
                return False
    return True


@njit(cache=True, parallel=True)
def check_lyapunov(N, seeds, eps, s_int, tmax):
    """Does the algebraic coexistence test agree with integration?

    For each community: the residents (species 0..N-2) are integrated in
    environment 1 from three very different starts.  Returns, per community,
    whether the interior equilibrium is positive, whether every species survived
    from every start, and the worst relative distance to that equilibrium.
    """
    out = np.zeros((seeds.size, 3))
    starts = np.array([0.01, 0.1, 3.0])
    for k in prange(seeds.size):
        M1, M2, r1, r2 = draw(N, seeds[k], eps, s_int)
        n = N - 1
        Ms = np.empty((n, n)); rs = np.empty(n)
        for u in range(n):
            rs[u] = r1[u]
            for v in range(n):
                Ms[u, v] = M1[u, v]
        e = np.linalg.solve(Ms, rs)
        pos = 1.0
        for u in range(n):
            if e[u] <= POS:
                pos = 0.0
        alive = 1.0; worst = 0.0
        w = np.zeros((5, n)); x = np.empty(n)
        for si in range(3):
            for u in range(n):
                x[u] = starts[si]
            _settle(x, Ms, rs, n, tmax, 0.005, w)
            num = 0.0; den = 0.0
            for u in range(n):
                if x[u] < 1e-6:
                    alive = 0.0
                d = x[u] - e[u]
                num += d * d; den += e[u] * e[u]
            if den > 0.0:
                rel = np.sqrt(num / den)
                if rel > worst:
                    worst = rel
        out[k, 0] = pos; out[k, 1] = alive; out[k, 2] = worst
    return out


@njit(cache=True, parallel=True)
def check_phi(N, seeds, idxs, eps, s_int, tmax):
    """Algebraic Phi(p) against integrating the averaged system, and the
    identity sign Phi = sign R, on accepted test cases."""
    out = np.zeros((seeds.size, 3))
    ps = np.array([0.15, 0.35, 0.5, 0.65, 0.85])
    for k in prange(seeds.size):
        M1, M2, r1, r2 = draw(N, seeds[k], eps, s_int)
        n = N - 1
        Ms1 = np.empty((n, n)); Ms2 = np.empty((n, n))
        rs1 = np.empty(n); rs2 = np.empty(n)
        a1 = np.empty(n); a2 = np.empty(n)
        _reduce(M1, M2, r1, r2, N, idxs[k], Ms1, Ms2, rs1, rs2, a1, a2)
        g1 = r1[idxs[k]]; g2 = r2[idxs[k]]
        e1 = np.linalg.solve(Ms1, rs1)
        e2 = np.linalg.solve(Ms2, rs2)
        Mb = np.empty((n, n)); rb = np.empty(n)
        w = np.zeros((5, n)); x = np.empty(n)
        worst = 0.0; badsign = 0.0
        for si in range(ps.size):
            p = ps[si]
            ph, rv = _phiR(Ms1, Ms2, rs1, rs2, a1, a2, g1, g2, n, p, Mb, rb)
            if ph < -1e17:
                continue
            if (ph > 0.0) != (rv > 0.0):
                badsign = 1.0
            for u in range(n):
                x[u] = 0.5 * (e1[u] + e2[u])
            for u in range(n):
                rb[u] = p * rs1[u] + (1.0 - p) * rs2[u]
                for v in range(n):
                    Mb[u, v] = p * Ms1[u, v] + (1.0 - p) * Ms2[u, v]
            _settle(x, Mb, rb, n, tmax, 0.005, w)
            hh1 = g1; hh2 = g2
            for u in range(n):
                hh1 -= a1[u] * x[u]
                hh2 -= a2[u] * x[u]
            d = abs(ph - (p * hh1 + (1.0 - p) * hh2))
            if d > worst:
                worst = d
        out[k, 0] = worst; out[k, 1] = badsign; out[k, 2] = 1.0
    return out


def _candidates(N, want, eps, block=100000, seed_base=777000):
    cs = []; ci = []; drawn = 0
    while len(cs) < want:
        seed0 = seed_base + 1000003 * N + 7 * drawn
        st = screen(N, block, seed0, eps, S_INT)
        drawn += block
        kk, ii = np.nonzero(st == 2)
        cs.extend(seed0 + 7919 * kk); ci.extend(ii)
    return (np.array(cs[:want], dtype=np.int64),
            np.array(ci[:want], dtype=np.int64), drawn)


def audit(Ns=(4, 10, 20), want=300, eps=None):
    """Four independent checks.

    1. Does the algebraic coexistence test (sign of the interior equilibrium)
       agree with integrating from three very different starts?  The Lyapunov
       argument says it must.
    2. Is Phi(p) really the algebraic value, and is sign Phi = sign R?
    3. Do the verdicts move when every integration window is scaled (tmult)?
    4. Do they move when the step size is halved?
    """
    eps = EPS if eps is None else eps
    print(f"\naudit: s={S_INT:g} eps={eps:g}, {want} communities per N")
    for N in Ns:
        seeds, idxs, drawn = _candidates(N, want, eps)
        print(f"\n  N={N}  ({seeds.size} test cases, {drawn} communities drawn)")

        rs = np.random.default_rng(N).integers(1, 2**31, want)
        L = check_lyapunov(N, rs.astype(np.int64), eps, S_INT, 400.0)
        pos = L[:, 0] > 0.5; alive = L[:, 1] > 0.5
        print(f"    coexistence test vs integration (3 starts each):"
              f"  positive eq & all survived {int((pos & alive).sum()):4d}"
              f" | positive & died {int((pos & ~alive).sum()):3d}"
              f" | not positive & survived {int((~pos & alive).sum()):3d}"
              f" | not positive & died {int((~pos & ~alive).sum()):4d}")
        if pos.any():
            print(f"    worst |x-x*|/|x*| over all starts, positive cases:"
                  f" {L[pos, 2].max():.2e}")

        P = check_phi(N, seeds, idxs, eps, S_INT, 400.0)
        print(f"    max |Phi_algebraic - Phi_integrated| = {P[:, 0].max():.2e}"
              f"   sign(Phi) != sign(R) in {int(P[:, 1].sum())} of {want}")

        base = None
        for tm in (1.0, 2.0, 4.0):
            ok, phi, lam, rr, sc = evaluate(N, seeds, idxs, eps, S_INT, tm, DT)
            m = ok == 3
            q1, q2, fo, bt = rates(phi[m], lam[m], MARGIN)
            line = f"    tmult={tm:g}  Q1={q1:6.2f}  Q2={q2:5.2f}"
            if base is None:
                base = (m, lam.copy(), phi.copy())
            else:
                b = m & base[0]
                f1 = np.mean((lam[b] > MARGIN) != (base[1][b] > MARGIN))
                f2 = np.mean(((lam[b] > MARGIN) & (phi[b] <= MARGIN))
                             != ((base[1][b] > MARGIN) & (base[2][b] <= MARGIN)))
                line += (f"   verdict flips vs tmult=1:"
                         f" Q1 {100*f1:.2f}%  Q2 {100*f2:.2f}%")
            print(line)
        for dd in (DT / 2,):
            ok, phi, lam, rr, sc = evaluate(N, seeds, idxs, eps, S_INT, 1.0, dd)
            m = ok == 3
            b = m & base[0]
            f1 = np.mean((lam[b] > MARGIN) != (base[1][b] > MARGIN))
            f2 = np.mean(((lam[b] > MARGIN) & (phi[b] <= MARGIN))
                         != ((base[1][b] > MARGIN) & (base[2][b] <= MARGIN)))
            q1, q2, fo, bt = rates(phi[m], lam[m], MARGIN)
            print(f"    dt={dd:g}     Q1={q1:6.2f}  Q2={q2:5.2f}"
                  f"   verdict flips vs dt={DT:g}:"
                  f" Q1 {100*f1:.2f}%  Q2 {100*f2:.2f}%")


def main():
    argv = sys.argv[1:]
    mode = argv.pop(0) if argv and not argv[0][0].isdigit() else "run"

    if mode == "audit":
        Ns = tuple(int(a) for a in argv) or (4, 10, 20)
        audit(Ns=Ns)
        return

    if mode == "plot":
        aggregate()
        plot()
        return

    if mode == "epsplot":
        # redraw the eps figures from what is on disk; no new sampling
        eps_list = [float(a) for a in argv] or [0.25, 0.5, 0.75, 0.9]
        aggregate([(ctag(e), MARGIN) for e in eps_list])
        plot_eps(eps_list)
        return

    if mode == "indexcheck":
        # Does it matter WHICH species of a community is tested?  Exchangeability
        # says no; this compares the species that the old code singled out (the
        # last one) against all the others, on the same communities.
        # The "others" of one community are not independent of each other, so
        # the difference is bootstrapped over COMMUNITIES, not over species; a
        # binomial error bar here is far too narrow at large N, where a few
        # hundred communities supply a few thousand tests.
        have = load_raw(ctag())
        rng = np.random.default_rng(99)
        print("\n  N   n(last)   Q1(last)   n(others)  Q1(others)   difference"
              "        (bootstrap over communities)")
        for N in sorted(have):
            sd, ix, phi, lam, rr, sc = have[N]
            a = ix == N - 1
            if a.sum() < 50 or (~a).sum() < 50:
                continue
            q1a = 100 * (lam[a] > MARGIN).mean()
            q1b = 100 * (lam[~a] > MARGIN).mean()
            keys, inv = np.unique(sd, return_inverse=True)
            nc = keys.size
            sv = (lam > MARGIN).astype(float)
            na = np.bincount(inv, weights=a.astype(float), minlength=nc)
            sa = np.bincount(inv, weights=sv * a, minlength=nc)
            nb = np.bincount(inv, weights=(~a).astype(float), minlength=nc)
            sb = np.bincount(inv, weights=sv * (~a), minlength=nc)
            pick = rng.integers(0, nc, size=(600, nc))
            da = na[pick].sum(axis=1); db = nb[pick].sum(axis=1)
            ok = (da > 0) & (db > 0)
            diff = (100 * sa[pick].sum(axis=1) / np.where(da > 0, da, 1)
                    - 100 * sb[pick].sum(axis=1) / np.where(db > 0, db, 1))
            se = diff[ok].std()
            # For TESTING "no difference", the variance must be evaluated under
            # the null (pooled rate), not at the observed rate -- otherwise a
            # cell with few successes looks far more significant than it is.
            ka = float((lam[a] > MARGIN).sum()); na = float(a.sum())
            kb = float((lam[~a] > MARGIN).sum()); nb = float((~a).sum())
            pp = (ka + kb) / (na + nb)
            sep = 100 * np.sqrt(pp * (1 - pp) * (1 / na + 1 / nb))
            print(f"{N:3d}  {int(na):7d}   {q1a:7.2f}   {int(nb):8d}"
                  f"   {q1b:8.2f}   {q1a-q1b:+7.2f} ± {se:.2f}"
                  f"     z = {(q1a-q1b)/sep:+5.2f}")
        return

    if mode == "epsscan":
        target = int(argv[0]) if argv else 1500
        minutes = float(argv[1]) if len(argv) > 1 else 20.0
        nmax = int(argv[2]) if len(argv) > 2 else 10
        eps_list = [float(a) for a in argv[3:]] or [0.25, 0.5, 0.75, 0.9]
        for e in eps_list:
            run_communities(target, nmax, time.time() + 60 * minutes, eps=e)
        aggregate([(ctag(e), MARGIN) for e in eps_list])
        plot_eps(eps_list)
        return

    target = int(argv[0]) if argv else 1200
    minutes = float(argv[1]) if len(argv) > 1 else 25.0
    nmax_c = int(argv[2]) if len(argv) > 2 else 9
    nmax_f = int(argv[3]) if len(argv) > 3 else 13

    print("N = number of species; every one of them is tested in turn")
    print("Q1 = saved by alternating at all;  Q2 = saved only at a finite "
          "rate;  R pred = predicted by the rescue function")
    print(f"budget {minutes:g} min per ensemble; re-run to add more")

    if nmax_f >= 2:
        run_fields(target, nmax_f, time.time() + 60 * minutes)
    run_communities(target, nmax_c, time.time() + 60 * minutes)
    aggregate()
    plot()


if __name__ == "__main__":
    main()
