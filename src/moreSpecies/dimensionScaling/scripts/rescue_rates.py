r"""Two probabilities, against the number of species N.

Take a species that is a loser: held in either environment forever, it dies out.
Then ask

  Q1  how often does alternating the two environments save it, at ANY rate?
  Q2  how often is it saved ONLY at a finite alternation rate -- it still dies
      when the environments are alternated infinitely fast, at every duty cycle,
      and yet survives at some intermediate rate?

Q2 is a subset of Q1, and Q1 - Q2 is the share that infinitely fast alternation
already saves, which is what the rescue function predicts.  N = 2 is the solved
two-species case and must give Q2 = 0.

Both are measured on the same systems, with the same definitions, in two
ensembles (see `draw` and `clean_dimscan.draw_field`):

  "communities"  N logistic populations, all of the same form
  "fields"       switched linear resident fields -- geometry with no ecology

Usage:  python rescue_rates.py [n_sys] [Nmax_communities] [Nmax_fields]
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
PS_FAST = np.linspace(0.05, 0.95, 11)
PS_FIN = np.linspace(0.1, 0.9, 9)
TS_FIN = np.geomspace(0.05, 40.0, 11)

# Integration windows.  SETTLE is for a fixed environment, BURN/MEAS for a
# switching protocol -- but a protocol also needs enough *periods*, so the
# windows are at least PERIODS times the period.  TMULT scales every one of
# them: following generalizedLV/scripts/simulate_generic_ode.cpp, going
# 1 -> 2 -> 4 must change the answer by less than the counting error.
SETTLE = 250.0
BURN = 150.0
MEAS = 80.0
PERIODS = 20.0
TMULT = 1.0


# ═══════════════════════════════════════════════════ N logistic populations
@njit(cache=True)
def draw(N, seed, eps, s_int):
    """One community of N species, every one of the same form:

        xdot_i = x_i [ r_i^E (1 - x_i / K_i^E) - sum_{j!=i} A_ij x_j ]

    i.e. logistic growth plus pairwise interactions -- the N-species version of
    the model solved in 3paramLogisticLV, which is this with N = 2.  Returned as
    M^E_ij = A_ij off the diagonal and M^E_ii = r_i^E / K_i^E, so that
    xdot_i = x_i (r_i^E - sum_j M^E_ij x_j).

    * The environment swings each species' growth rate and its carrying
      capacity by the SAME rule -- each is 1 +- eps times a uniform number on
      [-1,1], drawn independently:

          r_i^{1,2} = 1 +- eps u_i,     K_i^{1,2} = 1 +- eps v_i

      For eps < 1 both stay positive automatically, so there is no floor and no
      exponential anywhere: eps has one meaning, and the two environments differ
      by at most a factor (1+eps)/(1-eps) in each quantity.  Since the diagonal
      is r/K, this already makes the interaction matrix differ between the
      environments, exactly as it does in the two-species model (r/K = 1 there
      against 2), so no separate interaction-contrast knob is needed.  If the
      matrix were the same in both, an exact Lotka-Volterra identity would force
      the finite-rate answer to equal the fast-switching one for every N.
    * Interactions: one number b ~ Normal(0, s/sqrt(N)) per pair, entered as +b
      one way and -b the other, so pairs are predator-prey and the flow spirals.
      They are the SAME in both environments.  The 1/sqrt(N) holds the
      *community's* total interaction strength fixed as species are added, so
      that "more species" does not silently mean "harsher community".  (The
      sibling ensemble in generalizedLV deliberately does the opposite, because
      there community size and interaction strength are separate axes; here the
      N-dependence is the question, so the scaling stays.)
    * Units: the mean of r is 1 (time) and the mean of K is 1 (abundance), so
      the only numbers here are s and eps.

    No species is special: the "invader" is simply species N, and it is drawn
    from the same distribution as every resident.  In particular its couplings
    are scaled by 1/sqrt(N) like everybody's, which removes by construction the
    artifact that inflated the earlier scan.

    Note that r stays positive, so every species can grow on its own: a species
    that is doomed in both environments is always one that the others suppress,
    never one that starves for lack of prey.  Covering that second kind would
    need self-limitation written as its own coefficient so that r could be
    negative.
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


@njit(cache=True, inline='always')
def _h(x, M, r, n, N):
    """The invader's per-capita growth rate: species N-1, held rare."""
    acc = r[N - 1]
    for j in range(n):
        acc -= M[N - 1, j] * x[j]
    return acc


@njit(cache=True)
def _settle(x, M, r, n, tmax, w):
    for _ in range(int(tmax / DT)):
        _step(x, M, r, n, DT, w)
        for i in range(n):
            if x[i] > 1e6 or np.isnan(x[i]):
                return False
    for i in range(n):
        if x[i] < 1e-9:
            return False
    return True


@njit(cache=True)
def _interior(M, r, n):
    """The residents' interior equilibrium, algebraically: solve M x = r."""
    A = np.empty((n, n)); b = np.empty(n)
    for i in range(n):
        b[i] = r[i]
        for j in range(n):
            A[i, j] = M[i, j]
    return np.linalg.solve(A, b)


@njit(cache=True)
def one(N, seed, eps, s_int, tmult):
    """One community.  Returns (status, phi_max, lam_max).

    status 0  the residents have no positive interior equilibrium
           1  they do, but species N is not a loser in both environments
           2  it is a loser, but the residents do not actually settle there
           3  accepted -- phi_max and lam_max are meaningful

    A cheap algebraic screen comes first (two linear solves): for
    Lotka-Volterra a positive interior equilibrium is necessary for the
    residents to coexist, and the invader's growth rate at a point attractor is
    just its value there.  Only candidates that pass are integrated, so the
    acceptance criterion is unchanged -- run SETTLE time units from all
    abundances at 0.1 and require every resident to survive -- while the great
    majority of draws are discarded for two linear solves each instead of two
    full runs.

    Every integration window is multiplied by `tmult`, and the switching windows
    are also forced to be at least PERIODS periods long, so that the longest
    periods are not measured over two cycles.
    """
    n = N - 1
    M1, M2, r1, r2 = draw(N, seed, eps, s_int)
    if n > 0:
        e1 = _interior(M1, r1, n)
        e2 = _interior(M2, r2, n)
        for i in range(n):
            if not (e1[i] > 1e-9 and e2[i] > 1e-9):
                return 0, 0.0, 0.0
        if _h(e1, M1, r1, n, N) >= 0.0 or _h(e2, M2, r2, n, N) >= 0.0:
            return 1, 0.0, 0.0
    w = np.zeros((5, max(n, 1)))
    x1 = np.full(n, 0.1)
    if not _settle(x1, M1, r1, n, SETTLE * tmult, w):
        return 2, 0.0, 0.0
    x2 = np.full(n, 0.1)
    if not _settle(x2, M2, r2, n, SETTLE * tmult, w):
        return 2, 0.0, 0.0
    # the premise, by selection: a loser in each fixed environment
    if _h(x1, M1, r1, n, N) >= 0.0 or _h(x2, M2, r2, n, N) >= 0.0:
        return 2, 0.0, 0.0

    # ---- infinitely fast alternation, at every duty cycle ---------------
    phi_max = -1e18
    for k in range(PS_FAST.size):
        p = PS_FAST[k]
        Mb = p * M1 + (1 - p) * M2
        rb = p * r1 + (1 - p) * r2
        x = 0.5 * (x1 + x2)
        for _ in range(int(SETTLE * tmult / DT)):
            _step(x, Mb, rb, n, DT, w)
        acc = 0.0
        ns = int(MEAS * tmult / DT)
        for _ in range(ns):
            acc += _h(x, Mb, rb, n, N)
            _step(x, Mb, rb, n, DT, w)
        bad = False
        for i in range(n):
            if x[i] < 1e-9 or x[i] > 1e6 or np.isnan(x[i]):
                bad = True
        if not bad and acc / ns > phi_max:
            phi_max = acc / ns

    # ---- finite rate -----------------------------------------------------
    lam_max = -1e18
    for a in range(TS_FIN.size):
        T = TS_FIN[a]
        for k in range(PS_FIN.size):
            p = PS_FIN[k]
            s1 = p * T; s2 = (1 - p) * T
            n1 = max(1, int(s1 / min(DT, s1 / 32.0)))
            n2 = max(1, int(s2 / min(DT, s2 / 32.0)))
            dt1 = s1 / n1; dt2 = s2 / n2
            # a protocol needs enough periods as well as enough time
            burn = max(BURN, PERIODS * T) * tmult
            meas = max(MEAS, PERIODS * T) * tmult
            x = 0.5 * (x1 + x2)
            t = 0.0
            while t < burn:                       # burn-in
                for _ in range(n1):
                    _step(x, M1, r1, n, dt1, w)
                for _ in range(n2):
                    _step(x, M2, r2, n, dt2, w)
                t += T
            acc = 0.0; tot = 0.0; t = 0.0
            while t < meas:                       # measure
                for _ in range(n1):
                    acc += _h(x, M1, r1, n, N) * dt1; tot += dt1
                    _step(x, M1, r1, n, dt1, w)
                for _ in range(n2):
                    acc += _h(x, M2, r2, n, N) * dt2; tot += dt2
                    _step(x, M2, r2, n, dt2, w)
                t += T
            bad = False
            for i in range(n):
                if x[i] < 1e-12 or x[i] > 1e6 or np.isnan(x[i]):
                    bad = True
            if not bad and acc / tot > lam_max:
                lam_max = acc / tot
    if lam_max < phi_max:
        lam_max = phi_max          # the fast limit is itself a protocol
    return 3, phi_max, lam_max


@njit(cache=True)
def prescreen(N, seed, eps, s_int):
    """The cheap half of `one`: two linear solves.  0 / 1 / 2 as in `one`."""
    n = N - 1
    M1, M2, r1, r2 = draw(N, seed, eps, s_int)
    if n == 0:
        return 2
    e1 = _interior(M1, r1, n)
    e2 = _interior(M2, r2, n)
    for i in range(n):
        if not (e1[i] > 1e-9 and e2[i] > 1e-9):
            return 0
    if _h(e1, M1, r1, n, N) >= 0.0 or _h(e2, M2, r2, n, N) >= 0.0:
        return 1
    return 2


@njit(cache=True, parallel=True)
def screen(N, ndraw, seed0, eps, s_int):
    """Status of many draws.  Every iteration costs the same, so this scales."""
    st = np.zeros(ndraw, dtype=np.int64)
    for k in prange(ndraw):
        st[k] = prescreen(N, seed0 + 7919 * k, eps, s_int)
    return st


@njit(cache=True, parallel=True)
def evaluate(N, seeds, eps, s_int, tmult):
    """Full treatment of the candidates only -- all iterations equally heavy.

    Splitting the work this way is what keeps every core busy: mixing the
    microsecond rejections and the second-long protocol scans in one parallel
    loop leaves almost every thread idle, because only a handful of the draws in
    a batch are candidates.
    """
    m = seeds.size
    ok = np.zeros(m, dtype=np.int64)
    phi = np.zeros(m); lam = np.zeros(m)
    for k in prange(m):
        o, f, l = one(N, seeds[k], eps, s_int, tmult)
        ok[k] = o; phi[k] = f; lam[k] = l
    return ok, phi, lam


# ═════════════════════════════════════════════════════ the two probabilities
def rates(phi, lam, margin):
    """Q1, Q2, P(fast alternation works), P(finite rate is merely better).

    The last one is NOT a rescue rate: it counts systems where the best finite
    rate beats the best fast one at all, even if both leave the species dead.
    It is much the larger number, and confusing the two is easy.
    """
    saved = lam > margin
    fast_ok = phi > margin
    return (100 * saved.mean(), 100 * (saved & ~fast_ok).mean(),
            100 * fast_ok.mean(), 100 * ((lam - phi) > margin).mean())


# ═══════════════════════════════════════════════════════════ checkpointing
# One line per kept system is appended to a raw file and flushed, so an
# interrupted run loses at most the batch in flight, and running the script
# again simply adds more systems to whatever is already on disk.
def ctag(eps=None, s_int=None):
    """Checkpoint name for the community ensemble at given parameters.

    The parameters are in the filename so that data from different ensembles is
    never silently pooled -- and so the eps-scan gets one checkpoint per eps for
    free.
    """
    e = EPS if eps is None else eps
    si = S_INT if s_int is None else s_int
    return f"communities_s{si:g}_eps{e:g}"


def raw_path(tag):
    return OUT / f"rescue_raw_{tag}.tsv"


def draws_path(tag):
    return OUT / f"rescue_draws_{tag}.tsv"


def load_raw(tag):
    """{N: (phi array, lam array)} from disk."""
    f = raw_path(tag)
    out = {}
    if not f.exists():
        return out
    d = np.atleast_2d(np.loadtxt(f))
    if d.size == 0:
        return out
    for N in np.unique(d[:, 0]).astype(int):
        m = d[:, 0].astype(int) == N
        out[N] = (d[m, 1], d[m, 2])
    return out


def append_raw(tag, N, phi, lam):
    with open(raw_path(tag), "a") as f:
        for a, b in zip(phi, lam):
            f.write(f"{N}\t{a:.10g}\t{b:.10g}\n")
        f.flush()


def load_draws(tag):
    """{N: (drawn, positive-equilibrium, loser, kept)} totals."""
    f = draws_path(tag)
    out = {}
    if not f.exists():
        return out
    d = np.atleast_2d(np.loadtxt(f))
    if d.size == 0:
        return out
    if d.shape[1] < 5:                       # older two-column files
        d = np.column_stack([d, np.zeros((d.shape[0], 5 - d.shape[1]))])
    for N in np.unique(d[:, 0]).astype(int):
        m = d[:, 0].astype(int) == N
        out[N] = tuple(int(v) for v in d[m, 1:5].sum(axis=0))
    return out


def append_draws(tag, N, ndraw, npos=0, nloser=0, nkept=0):
    with open(draws_path(tag), "a") as f:
        f.write(f"{N}\t{ndraw}\t{npos}\t{nloser}\t{nkept}\n")
        f.flush()


# ══════════════════════════════════════════════════════════════ the sweeps
def run_communities(target, nmax, deadline, eps=None, block=200000, want=600,
                    slice_max=150.0):
    """Round-robin over N so every dimension grows together.

    Each visit screens draws in blocks until it has `want` candidates or its
    time slice expires, then evaluates them in one balanced parallel pass.  The
    slice is what lets large N work: coexistence gets rarer roughly
    geometrically as species are added, so the number of draws needed grows
    fast, and a fixed draw cap would starve the largest N.

    The slice is the time left divided by the number of dimensions still short
    of the target, capped at `slice_max`.  That way a short budget still visits
    every N once instead of exhausting the first few.
    """
    eps = EPS if eps is None else eps
    tag = ctag(eps)
    have = load_raw(tag)
    print(f"\n{tag}: s={S_INT:g} eps={eps:g} tmult={TMULT:g}, target "
          f"{target} systems per N")
    while time.time() < deadline:
        todo = [N for N in range(2, nmax + 1)
                if len(have.get(N, ([],))[0]) < target]
        if not todo:
            break
        for N in todo:
            if time.time() >= deadline:
                break
            base = int(load_draws(tag).get(N, (0,))[0])
            drawn = 0; npos = 0; nlos = 0
            cand = []
            share = (deadline - time.time()) / max(1, len(todo))
            stop = min(deadline, time.time() + min(slice_max, max(10.0, share)))
            while len(cand) < want and time.time() < stop:
                seed0 = 1000003 * N + 7 * (base + drawn) + 11
                st = screen(N, block, seed0, eps, S_INT)
                drawn += block
                npos += int((st >= 1).sum())
                nlos += int((st >= 2).sum())
                idx = np.nonzero(st == 2)[0]
                cand.extend(seed0 + 7919 * idx)
            seeds = np.array(cand, dtype=np.int64)
            if seeds.size == 0:
                append_draws(tag, N, drawn, npos, nlos, 0)
                continue
            ok, phi, lam = evaluate(N, seeds, eps, S_INT, TMULT)
            m = ok == 3
            append_draws(tag, N, drawn, npos, nlos, int(m.sum()))
            if m.any():
                append_raw(tag, N, phi[m], lam[m])
            a, b = have.get(N, (np.empty(0), np.empty(0)))
            have[N] = (np.concatenate([a, phi[m]]),
                       np.concatenate([b, lam[m]]))
            print(f"   N={N}: {len(have[N][0])} systems"
                  f"  ({drawn} drawn, {seeds.size} candidates)", flush=True)


def _fields_chunk(arg):
    """One worker's share.  Module level so it can be sent to a subprocess."""
    N, seed, count = arg
    rng = np.random.default_rng(seed)
    out = np.empty((count, 2))
    for k in range(count):
        f, l = fast_and_finite(N - 1, rng, 0.01 + 0.19 * rng.random())
        out[k, 0] = f; out[k, 1] = l
    return out


def run_fields(target, nmax, deadline, per_worker=25):
    """This ensemble is small dense linear algebra in plain numpy, so it does
    not thread; spread it over processes instead."""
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
                n_have = len(have.get(N, (np.empty(0),))[0])
                jobs = [(N, 90210 + 1000003 * N + n_have + 7919 * w,
                         per_worker) for w in range(nproc)]
                res = np.concatenate(list(pool.map(_fields_chunk, jobs)))
                ph, la = res[:, 0], res[:, 1]
                m = np.isfinite(ph) & np.isfinite(la)
                append_draws(tag, N, ph.size, ph.size, ph.size, int(m.sum()))
                append_raw(tag, N, ph[m], la[m])
                a, b = have.get(N, (np.empty(0), np.empty(0)))
                have[N] = (np.concatenate([a, ph[m]]),
                           np.concatenate([b, la[m]]))
                print(f"   N={N}: {len(have[N][0])} systems", flush=True)


def aggregate(tags=None):
    """Turn the raw checkpoints into the summary tables.

    Because every species in a community is drawn from the same distribution,
    testing one of them is enough to get the per-community counts: the expected
    number of species that are losers in both environments is N times the
    per-species probability, and likewise for the number that switching saves.
    Those are the "absolute" numbers -- they can rise with N even while the
    percentage Q1 falls.
    """
    if tags is None:
        tags = ((ctag(), MARGIN), ("fields", 1e-9))
    for tag, margin in tags:
        have = load_raw(tag)
        drawn = load_draws(tag)
        if not have:
            continue
        rows = []
        print(f"\n{tag}")
        print("  N   n_sys      Q1        Q2    fast works  better"
              "   coex%  loser%  losers/comm  saved/comm")
        for N in sorted(have):
            phi, lam = have[N]
            if phi.size < 20:
                continue
            q1, q2, fo, bt = rates(phi, lam, margin)
            nd, npos, nlos, nkept = drawn.get(N, (phi.size, 0, 0, phi.size))
            if not tag.startswith("communities"):
                coex = floser = per = saved = np.nan
                print(f"{N:3d}  {phi.size:6d}   {q1:6.2f}    {q2:6.2f}"
                      f"    {fo:6.2f}   {bt:6.2f}")
                rows.append((N, phi.size, q1, q2, fo, bt, np.nan, np.nan,
                             np.nan, np.nan, np.nan))
                continue
            coex = 100 * npos / nd if nd else np.nan
            # P(loser in both | the other residents coexist), and the numbers
            # of such species per community
            floser = nlos / npos if npos else np.nan
            per = N * floser
            saved = per * q1 / 100
            print(f"{N:3d}  {phi.size:6d}   {q1:6.2f}    {q2:6.2f}"
                  f"    {fo:6.2f}   {bt:6.2f}  {coex:6.2f}"
                  f"  {100*floser:6.2f}     {per:7.4f}     {saved:7.4f}")
            rows.append((N, phi.size, q1, q2, fo, bt, coex, 100 * floser,
                         per, saved, npos))
        np.savetxt(OUT / f"rescue_rates_{tag}.tsv", np.array(rows),
                   fmt="%.6g", delimiter="\t",
                   header="N\tn_sys\tQ1\tQ2\tfast_works\tbetter\tcoex_pct"
                          "\tloser_pct\tlosers_per_comm\tsaved_per_comm"
                          "\tn_pos")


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


def _frac(ax, d, col, mk, colour, title):
    N, nsys, q = d[:, 0], d[:, 1], d[:, col]
    err = 100 * np.sqrt((q / 100) * (1 - q / 100) / nsys)
    ax.errorbar(N, q, yerr=err, color=colour, lw=2.6, marker=mk, ms=9,
                markerfacecolor='white', markeredgewidth=1.8, capsize=4,
                zorder=3)
    ax.set_title(title, fontsize=23)
    ax.set_ylabel("% of losers in both")


def _save(fig, name):
    fig.tight_layout()
    for ext in ('svg', 'pdf'):
        fig.savefig(PLOTS / f"{name}.{ext}", bbox_inches='tight',
                    facecolor='none', transparent=True)
    plt_close(fig)
    print(f"wrote plots/rescueRates/{name}.svg / .pdf")


def plt_close(fig):
    import matplotlib.pyplot as plt
    plt.close(fig)


def plot_communities():
    """Three panels: the fraction saved, the number saved, the finite-only
    fraction."""
    import matplotlib.pyplot as plt
    style()
    d = _load(ctag())
    if d is None:
        return
    fig, axs = plt.subplots(1, 3, figsize=(21.0, 6.6))
    _frac(axs[0], d, 2, 'o', C1, "fraction saved by alternating")

    # Every species in a community is drawn from the same distribution, so the
    # expected number that are losers in both is N times the per-species
    # probability -- and likewise for the number switching saves.
    N, nsys, q1 = d[:, 0], d[:, 1], d[:, 2]
    per, saved, npos = d[:, 8], d[:, 9], d[:, 10]
    fl = per / N
    rel_f = np.sqrt(np.clip((1 - fl) / (fl * npos), 0, None))
    rel_q = np.sqrt(np.clip((1 - q1 / 100) / ((q1 / 100) * nsys), 0, None))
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

    _frac(axs[2], d, 3, 'o', C1, "fraction saved only at a finite rate")
    for ax in axs:
        _finish(ax)
    _save(fig, "rescue_rates_communities")


def plot_fields():
    """Two panels -- there is no per-community count in this ensemble: the
    premise is imposed on a single tested direction rather than measured, and
    the residents are not species interchangeable with the invader."""
    import matplotlib.pyplot as plt
    style()
    d = _load("fields")
    if d is None:
        return
    fig, axs = plt.subplots(1, 2, figsize=(15.4, 6.6))
    _frac(axs[0], d, 2, 's', C2, "fraction saved by alternating")
    _frac(axs[1], d, 3, 's', C2, "fraction saved only at a finite rate")
    for ax in axs:
        _finish(ax)
    _save(fig, "rescue_rates_fields")


def plot_eps(eps_list):
    """Q1 and Q2 against N, one line per environmental contrast eps."""
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator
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
            N, nsys, q = d[:, 0], d[:, 1], d[:, col]
            err = 100 * np.sqrt((q / 100) * (1 - q / 100) / nsys)
            ax.errorbar(N, q, yerr=err, color=shades[k % len(shades)], lw=2.6,
                        marker='o', ms=8, markerfacecolor='white',
                        markeredgewidth=1.8, capsize=4, zorder=3,
                        label=rf"$\epsilon={e:g}$")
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
def settle_err(N, seed, eps, s_int, tmult):
    """How far from the algebraic equilibrium are the residents after settling?

    Returns the relative distance and the smallest equilibrium abundance.  The
    two are expected to be related: the slowest relaxation rate of a
    Lotka-Volterra community at its equilibrium scales with the abundances
    themselves, so a community with one near-zero species relaxes slowly -- and
    selecting for coexistence pushes us towards exactly those.
    """
    n = N - 1
    M1, M2, r1, r2 = draw(N, seed, eps, s_int)
    e1 = _interior(M1, r1, n)
    w = np.zeros((5, max(n, 1)))
    x = np.full(n, 0.1)
    for _ in range(int(SETTLE * tmult / DT)):
        _step(x, M1, r1, n, DT, w)
    num = 0.0; den = 0.0; xmin = 1e18
    for i in range(n):
        num += (x[i] - e1[i]) ** 2
        den += e1[i] * e1[i]
        if e1[i] < xmin:
            xmin = e1[i]
    return np.sqrt(num / den), xmin


@njit(cache=True, parallel=True)
def settle_errs(N, seeds, eps, s_int, tmult):
    out = np.empty((seeds.size, 2))
    for k in prange(seeds.size):
        a, b = settle_err(N, seeds[k], eps, s_int, tmult)
        out[k, 0] = a; out[k, 1] = b
    return out


def audit(Ns=(4, 10, 20), tmults=(1.0, 2.0, 4.0), want=300, block=200000,
          eps=None, deadline=None):
    """Is 250 time units enough, and are the protocol windows long enough?

    Two independent checks on the same communities:

    1. after settling, how far the residents are from the equilibrium they are
       supposed to have reached, and how small the smallest abundance is;
    2. Q1 and Q2 with every integration window scaled by tmult = 1, 2, 4, plus
       the fraction of *individual* verdicts that change.  Following
       generalizedLV, 1 -> 2 -> 4 should change nothing beyond counting error.
    """
    eps = EPS if eps is None else eps
    if deadline is None:
        deadline = time.time() + 3600
    print(f"\nconvergence audit: s={S_INT:g} eps={eps:g}, "
          f"{want} communities per N")
    for N in Ns:
        cand = []
        drawn = 0
        while len(cand) < want and time.time() < deadline:
            seed0 = 777000 + 1000003 * N + 7 * drawn
            st = screen(N, block, seed0, eps, S_INT)
            drawn += block
            cand.extend(seed0 + 7919 * np.nonzero(st == 2)[0])
        seeds = np.array(cand[:want], dtype=np.int64)
        if seeds.size < 20:
            print(f"  N={N}: only {seeds.size} communities found, skipping")
            continue
        print(f"\n  N={N}  ({seeds.size} communities, {drawn} drawn)")
        for tm in tmults:
            e = settle_errs(N, seeds, eps, S_INT, tm)
            print(f"    tmult={tm:g}  |x-x*|/|x*|: median {np.median(e[:,0]):.2e}"
                  f"  90th {np.percentile(e[:,0],90):.2e}"
                  f"  max {e[:,0].max():.2e}"
                  f"   min x*: median {np.median(e[:,1]):.3f}"
                  f"  1st pct {np.percentile(e[:,1],1):.4f}")
        base = None
        for tm in tmults:
            ok, phi, lam = evaluate(N, seeds, eps, S_INT, tm)
            m = ok == 3
            if m.sum() < 20:
                print(f"    tmult={tm:g}: too few accepted")
                continue
            q1, q2, fo, bt = rates(phi[m], lam[m], MARGIN)
            line = (f"    tmult={tm:g}  accepted {int(m.sum()):4d}"
                    f"  Q1={q1:6.2f}  Q2={q2:5.2f}")
            if base is None:
                base = (m, lam, phi)
            else:
                both = m & base[0]
                flip1 = np.mean((lam[both] > MARGIN)
                                != (base[1][both] > MARGIN))
                flip2 = np.mean(((lam[both] > MARGIN) & (phi[both] <= MARGIN))
                                != ((base[1][both] > MARGIN)
                                    & (base[2][both] <= MARGIN)))
                line += (f"   verdict flips vs tmult=1:"
                         f" Q1 {100*flip1:.2f}%  Q2 {100*flip2:.2f}%")
            print(line)


def main():
    argv = sys.argv[1:]
    mode = argv.pop(0) if argv and not argv[0][0].isdigit() else "run"

    if mode == "audit":
        Ns = tuple(int(a) for a in argv) or (4, 10, 20)
        audit(Ns=Ns)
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

    print("N = number of species (residents + the one being tested)")
    print("Q1 = saved by alternating at all;  Q2 = saved only at a finite "
          "rate;  both % of losers-in-both")
    print(f"budget {minutes:g} min per ensemble; re-run to add more -- the raw"
          " per-system records are appended and reused")

    run_fields(target, nmax_f, time.time() + 60 * minutes)
    run_communities(target, nmax_c, time.time() + 60 * minutes)
    aggregate()
    plot()


if __name__ == "__main__":
    main()
