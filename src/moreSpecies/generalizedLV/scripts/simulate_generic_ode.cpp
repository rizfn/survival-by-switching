// How fast must the environment switch?  Finite switching rate alpha, by direct
// integration of the same community as simulate_generic.cpp:
//
//     dn_i/dt = n_i ( g_i^E - n_i - sum_{j!=i} a_ij n_j ),   a_ij ~ U(0, 2a)
//     g_i^A = 1 + eg*xi_i,   g_i^B = 1 - eg*xi_i,   competition the same in both
//
// Two switching protocols, matching the paper:
//   deterministic - each environment held for exactly 1/alpha
//   stochastic    - the environment flips at rate alpha, so dwell times are
//                   exponential with mean 1/alpha
//
// Ordinary Lotka-Volterra with a hard extinction threshold: once a species falls
// below n_ext it is gone and stays gone.  No immigration, no reseeding, no floor.
//
// Start every species at 0.1 and integrate.  Then
//     eliminated in both = dies in environment A held fixed, and in B held fixed
//     rescued at alpha   = eliminated in both, but still alive under switching
//
// Everything is run to a stationary state, and the run lengths are adjustable so
// that convergence can be checked:
//     tmult  scales every integration time (1 -> 2 -> 4 should change nothing)
//     n_ext  the extinction threshold (results should barely depend on it)
//     dtmax  the integration step (halving it should change nothing)
//     skip   when the community stops changing inside a long dwell, jump to the
//            end of that dwell instead of integrating a stationary state.  This
//            is what makes very slow switching affordable; setting skip=0 does
//            the brute-force integration so the two can be compared.
//
// Build: g++ -O3 -march=native -fopenmp -o simulate_generic_ode simulate_generic_ode.cpp

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <random>
#include <algorithm>
#include <omp.h>

static constexpr double N0     = 0.1;     // everyone starts here
static double N_EXT = 1e-8;               // extinction threshold, absorbing
static constexpr double BLOWUP = 1e8;
static constexpr double STAT_TOL = 1e-7;  // "nothing is changing any more"

static double DT_MAX  = 0.005;
static int    ALLOW_SKIP = 1;

struct Community {
    int N;
    std::vector<double> M;          // competition, identical in both environments
    std::vector<double> gA, gB;
};

static Community build(int S, double a, double eg, uint64_t seed) {
    Community C; C.N = S;
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> gauss(0.0, 1.0);
    std::uniform_real_distribution<double> uni(0.0, 2.0 * a);
    C.M.assign((size_t)S * S, 0.0); C.gA.assign(S, 0.0); C.gB.assign(S, 0.0);
    for (int i = 0; i < S; ++i) {
        double xi = gauss(rng);
        C.gA[i] = 1.0 + eg * xi;
        C.gB[i] = 1.0 - eg * xi;
        C.M[(size_t)i * S + i] = 1.0;
        for (int j = 0; j < S; ++j) if (j != i) C.M[(size_t)i * S + j] = uni(rng);
    }
    return C;
}

struct Work { std::vector<double> k1, k2, k3, k4, tmp; };

static bool rk4(const Community &C, const double *g, std::vector<double> &n,
                double dt, Work &w) {
    const int N = C.N;
    const double *M = C.M.data();
    auto deriv = [&](const std::vector<double> &v, std::vector<double> &k) {
        for (int i = 0; i < N; ++i) {
            if (v[i] <= 0.0) { k[i] = 0.0; continue; }
            double s = g[i];
            const double *Mi = M + (size_t)i * N;
            for (int j = 0; j < N; ++j) s -= Mi[j] * v[j];
            k[i] = v[i] * s;
        }
    };
    deriv(n, w.k1);
    for (int i = 0; i < N; ++i) w.tmp[i] = n[i] + 0.5 * dt * w.k1[i];
    deriv(w.tmp, w.k2);
    for (int i = 0; i < N; ++i) w.tmp[i] = n[i] + 0.5 * dt * w.k2[i];
    deriv(w.tmp, w.k3);
    for (int i = 0; i < N; ++i) w.tmp[i] = n[i] + dt * w.k3[i];
    deriv(w.tmp, w.k4);
    for (int i = 0; i < N; ++i) {
        if (n[i] <= 0.0) continue;
        n[i] += dt / 6.0 * (w.k1[i] + 2 * w.k2[i] + 2 * w.k3[i] + w.k4[i]);
        if (!(n[i] > N_EXT)) n[i] = 0.0;        // extinct, and it stays extinct
        if (n[i] > BLOWUP) return false;
    }
    return true;
}

// Every surviving species has a per-capita growth rate of essentially zero, so
// the state will not change again for the rest of this dwell.
static bool stationary(const Community &C, const double *g,
                       const std::vector<double> &n) {
    const int N = C.N;
    const double *M = C.M.data();
    for (int i = 0; i < N; ++i) {
        if (n[i] <= 0.0) continue;
        double s = g[i];
        const double *Mi = M + (size_t)i * N;
        for (int j = 0; j < N; ++j) s -= Mi[j] * n[j];
        if (std::fabs(s) > STAT_TOL) return false;
    }
    return true;
}

static void run_block(const Community &C, const double *g, std::vector<double> &n,
                      double dur, Work &w, bool &ok) {
    long nstep = (long)std::ceil(dur / DT_MAX);
    if (nstep < 8) nstep = 8;
    const double dt = dur / nstep;
    for (long i = 0; i < nstep && ok; ++i) {
        ok = rk4(C, g, n, dt, w);
        if (ALLOW_SKIP && (i % 256) == 255 && stationary(C, g, n)) break;
    }
}

// alpha <= 0 : environment held fixed (useA picks which)
// protocol 0 : dwell exactly 1/alpha, alternating
// protocol 1 : dwell exponential with mean 1/alpha
static bool run(const Community &C, double alpha, int protocol, bool useA,
                double t_total, uint64_t seed, std::vector<char> &alive) {
    const int N = C.N;
    std::vector<double> n(N, N0);
    Work w{std::vector<double>(N), std::vector<double>(N), std::vector<double>(N),
           std::vector<double>(N), std::vector<double>(N)};
    bool ok = true;

    if (alpha <= 0.0) {
        run_block(C, useA ? C.gA.data() : C.gB.data(), n, t_total, w, ok);
    } else {
        std::mt19937_64 rng(seed);
        std::exponential_distribution<double> expo(alpha);
        const double mean_dwell = 1.0 / alpha;
        double t = 0.0; int env = 0;
        while (t < t_total && ok) {
            double dwell = (protocol == 0) ? mean_dwell : expo(rng);
            if (dwell > t_total - t) dwell = t_total - t;
            if (dwell <= 0.0) break;
            run_block(C, env ? C.gB.data() : C.gA.data(), n, dwell, w, ok);
            t += dwell; env ^= 1;
        }
    }
    if (!ok) return false;
    alive.assign(N, 0);
    for (int i = 0; i < N; ++i) alive[i] = (n[i] > 0.0);
    return true;
}

// usage: simulate_generic_ode <nrep> <eg> <out.tsv> [tmult] [dtmax] [skip] [which]
//   which: 0 = both cases, 1 = S=16 only, 2 = S=64 only
int main(int argc, char **argv) {
    int    nrep  = (argc > 1) ? std::atoi(argv[1]) : 40;
    double eg    = (argc > 2) ? std::atof(argv[2]) : 0.4;
    const char *out = (argc > 3) ? argv[3] : "outputs/generic_alpha.tsv";
    double tmult = (argc > 4) ? std::atof(argv[4]) : 1.0;
    DT_MAX       = (argc > 5) ? std::atof(argv[5]) : 0.005;
    ALLOW_SKIP   = (argc > 6) ? std::atoi(argv[6]) : 1;
    int    which = (argc > 7) ? std::atoi(argv[7]) : 0;
    if (argc > 8) N_EXT = std::atof(argv[8]);

    // One competition strength for every curve, so only the community size varies.
    const double A_FIXED = 0.2;
    std::vector<int> sizes = {16, 32, 64, 128};
    std::vector<std::pair<int, double>> all;
    for (int S : sizes) all.push_back({S, A_FIXED});
    std::vector<std::pair<int, double>> cases;
    if (which == 1) cases = {all[0]};                 // S=16 only, for the checks
    else if (which == 2) cases = {all[2]};            // S=64 only
    else cases = all;

    std::vector<double> alphas;                 // 1e-4 up to 20
    for (int i = 0; i <= 26; ++i) alphas.push_back(1e-4 * std::pow(10.0, 5.3 * i / 26.0));

    FILE *f = fopen(out, "w");
    if (!f) { fprintf(stderr, "cannot open %s\n", out); return 1; }
    fprintf(f, "S\ta\tC\teg\ttmult\tdtmax\tskip\tnext\tprotocol\talpha\tnrep\tn_ok\t"
               "n_loserboth\tn_rescued\tn_winnerboth\tn_killed\tmean_alive\n");

    for (auto [S, a] : cases) {
        const double C = a * (double)(S - 1);
        const double t_static = 3000.0 * tmult;

        // the two fixed environments do not depend on alpha: do them once
        std::vector<char> okstat(nrep, 0);
        std::vector<std::vector<char>> lb(nrep), wb(nrep);
        #pragma omp parallel for schedule(dynamic, 2)
        for (int rep = 0; rep < nrep; ++rep) {
            uint64_t sd = 0x9E3779B97F4A7C15ULL * (uint64_t)(rep + 1)
                        ^ (uint64_t)(S * 7919 + (int)llround(C * 1e4) * 104729);
            Community com = build(S, a, eg, sd);
            std::vector<char> aA, aB;
            if (!run(com, -1, 0, true,  t_static, sd, aA)) continue;
            if (!run(com, -1, 0, false, t_static, sd, aB)) continue;
            lb[rep].assign(S, 0); wb[rep].assign(S, 0);
            for (int i = 0; i < S; ++i) {
                lb[rep][i] = (!aA[i] && !aB[i]);
                wb[rep][i] = ( aA[i] &&  aB[i]);
            }
            okstat[rep] = 1;
        }

        for (int protocol = 0; protocol < 2; ++protocol) {
            for (double alpha : alphas) {
                const double T = 2.0 / alpha;                 // one full cycle
                const double t_total = tmult * std::max(2000.0, 6.0 * T);
                long n_ok = 0, n_lb = 0, n_res = 0, n_wb = 0, n_kill = 0, n_alive = 0;
                #pragma omp parallel for schedule(dynamic, 1) \
                    reduction(+:n_ok,n_lb,n_res,n_wb,n_kill,n_alive)
                for (int rep = 0; rep < nrep; ++rep) {
                    if (!okstat[rep]) continue;
                    uint64_t sd = 0x9E3779B97F4A7C15ULL * (uint64_t)(rep + 1)
                                ^ (uint64_t)(S * 7919 + (int)llround(C * 1e4) * 104729);
                    Community com = build(S, a, eg, sd);
                    std::vector<char> aT;
                    if (!run(com, alpha, protocol, true, t_total,
                             sd ^ 0xDEADBEEFULL, aT)) continue;
                    ++n_ok;
                    for (int i = 0; i < S; ++i) {
                        n_alive += aT[i];
                        if (lb[rep][i]) { ++n_lb; if ( aT[i]) ++n_res; }
                        if (wb[rep][i]) { ++n_wb; if (!aT[i]) ++n_kill; }
                    }
                }
                double d = (n_ok > 0) ? (double)n_ok : 1.0;
                fprintf(f, "%d\t%.6f\t%.4f\t%.4f\t%.2f\t%.6f\t%d\t%.1e\t%d\t%.8f\t%d\t%ld\t"
                           "%ld\t%ld\t%ld\t%ld\t%.4f\n",
                        S, a, C, eg, tmult, DT_MAX, ALLOW_SKIP, N_EXT, protocol, alpha,
                        nrep, n_ok, n_lb, n_res, n_wb, n_kill, (double)n_alive / d);
                fflush(f);
            }
            fprintf(stderr, "S=%d C=%.1f protocol=%d done\n", S, C, protocol);
        }
    }
    fclose(f);
    return 0;
}
