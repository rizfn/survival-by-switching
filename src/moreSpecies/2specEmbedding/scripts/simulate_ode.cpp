// Finite switching rate: the honest Floquet calculation.
//
// Same embedded community as simulate_fast.cpp, but here we integrate the
// resident community (invader y absent) under a square-wave environment of
// period T (T/2 in A, then T/2 in B), let it settle onto its periodic
// attractor, and then measure the invader's Floquet exponent
//
//     lambda(T) = (1/T) * integral over one period of [ g_y^E(t) - sum_j M_yj n_j(t) ]
//
// averaged over many periods (so a quasi-periodic or chaotic resident attractor
// is handled too).  lambda(T) > 0  <=>  y invades and persists.
//
// Static A and B are the T -> infinity limits; the T -> 0 limit is the averaged
// system of simulate_fast.cpp.
//
// Build: g++ -O3 -march=native -fopenmp -o simulate_ode simulate_ode.cpp

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <string>
#include <random>
#include <algorithm>
#include <omp.h>

struct Env { double r, K, gamma; };
static constexpr Env ENV_A{1.0, 1.0, 1.1};
static constexpr Env ENV_B{4.0, 2.0, 2.1};

static constexpr double EXT   = 1e-9;    // extinction threshold
static constexpr double BLOWUP = 1e6;

struct Community {
    int N;
    std::vector<double> MA, MB, gA, gB;
};

static Community build(int S, double sigma, double eps_env, uint64_t seed) {
    Community C;
    const int N = C.N = S + 2;
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> gauss(0.0, 1.0);
    const double s = (S > 0) ? sigma / std::sqrt((double)S) : 0.0;

    C.MA.assign((size_t)N * N, 0.0); C.MB.assign((size_t)N * N, 0.0);
    C.gA.assign(N, 0.0);             C.gB.assign(N, 0.0);

    auto set_focal = [&](std::vector<double> &M, std::vector<double> &g, const Env &e) {
        M[0 * N + 0] = e.r / e.K;  M[0 * N + 1] = 1.0;
        M[1 * N + 0] = -1.0;       M[1 * N + 1] = 0.0;
        g[0] = e.r;                g[1] = -e.gamma;
    };
    set_focal(C.MA, C.gA, ENV_A);
    set_focal(C.MB, C.gB, ENV_B);

    for (int k = 2; k < N; ++k) {
        C.MA[(size_t)k * N + k] = C.MB[(size_t)k * N + k] = 1.0;
        double xi = gauss(rng);
        C.gA[k] = 1.0 + eps_env * xi;
        C.gB[k] = 1.0 - eps_env * xi;
        for (int j = 0; j < N; ++j) {
            if (j == k) continue;
            double a = s * gauss(rng);
            C.MA[(size_t)k * N + j] = C.MB[(size_t)k * N + j] = a;
        }
        for (int i = 0; i < 2; ++i) {
            double a = s * gauss(rng);
            C.MA[(size_t)i * N + k] = C.MB[(size_t)i * N + k] = a;
        }
    }
    return C;
}

// per-capita growth rates of the resident species (y held at 0)
static inline void percap(const Community &C, const double *M, const double *g,
                          const std::vector<double> &n, std::vector<double> &pc) {
    const int N = C.N;
    for (int i = 0; i < N; ++i) {
        if (i == 1) { pc[i] = 0.0; continue; }
        double s = g[i];
        for (int j = 0; j < N; ++j) if (j != 1) s -= M[(size_t)i * N + j] * n[j];
        pc[i] = s;
    }
}

// one RK4 step of the resident system in a fixed environment
static bool rk4(const Community &C, const double *M, const double *g,
                std::vector<double> &n, double dt,
                std::vector<double> &k1, std::vector<double> &k2,
                std::vector<double> &k3, std::vector<double> &k4,
                std::vector<double> &tmp) {
    const int N = C.N;
    auto deriv = [&](const std::vector<double> &v, std::vector<double> &k) {
        percap(C, M, g, v, k);
        for (int i = 0; i < N; ++i) k[i] *= v[i];
    };
    deriv(n, k1);
    for (int i = 0; i < N; ++i) tmp[i] = n[i] + 0.5 * dt * k1[i];
    deriv(tmp, k2);
    for (int i = 0; i < N; ++i) tmp[i] = n[i] + 0.5 * dt * k2[i];
    deriv(tmp, k3);
    for (int i = 0; i < N; ++i) tmp[i] = n[i] + dt * k3[i];
    deriv(tmp, k4);
    for (int i = 0; i < N; ++i) {
        n[i] += dt / 6.0 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
        if (!(n[i] > EXT)) n[i] = 0.0;
        if (n[i] > BLOWUP) return false;
    }
    n[1] = 0.0;
    return true;
}

// Invader Floquet exponent under a square wave of period T (T<=0 means static A,
// T<0 static B).  Returns false if the run blew up.
struct Run { double lam, xbar; bool ok; };

static Run floquet(const Community &C, double T, bool static_env, bool useA,
                   double t_settle, double t_meas) {
    const int N = C.N;
    std::vector<double> n(N, 0.1), k1(N), k2(N), k3(N), k4(N), tmp(N);
    n[1] = 0.0;

    Run R{0.0, 0.0, true};

    if (static_env) {
        const double *M = useA ? C.MA.data() : C.MB.data();
        const double *g = useA ? C.gA.data() : C.gB.data();
        const double dt = 0.005;
        long nset = (long)(t_settle / dt), nmea = (long)(t_meas / dt);
        for (long i = 0; i < nset; ++i)
            if (!rk4(C, M, g, n, dt, k1, k2, k3, k4, tmp)) { R.ok = false; return R; }
        double acc = 0.0, accx = 0.0;
        for (long i = 0; i < nmea; ++i) {
            double lg = g[1];
            for (int j = 0; j < N; ++j) if (j != 1) lg -= M[(size_t)1 * N + j] * n[j];
            acc += lg; accx += n[0];
            if (!rk4(C, M, g, n, dt, k1, k2, k3, k4, tmp)) { R.ok = false; return R; }
        }
        R.lam = acc / (double)nmea; R.xbar = accx / (double)nmea;
        return R;
    }

    // periodic switching: half period in A, half in B
    const double dwell = 0.5 * T;
    int nstep = (int)std::ceil(dwell / 0.005);
    if (nstep < 40) nstep = 40;
    const double dt = dwell / nstep;

    long nper_settle = (long)std::ceil(t_settle / T);
    long nper_meas   = (long)std::ceil(t_meas / T);
    if (nper_settle < 40) nper_settle = 40;
    if (nper_meas   < 40) nper_meas   = 40;

    for (long p = 0; p < nper_settle; ++p) {
        for (int half = 0; half < 2; ++half) {
            const double *M = half ? C.MB.data() : C.MA.data();
            const double *g = half ? C.gB.data() : C.gA.data();
            for (int i = 0; i < nstep; ++i)
                if (!rk4(C, M, g, n, dt, k1, k2, k3, k4, tmp)) { R.ok = false; return R; }
        }
    }
    double acc = 0.0, accx = 0.0; long cnt = 0;
    for (long p = 0; p < nper_meas; ++p) {
        for (int half = 0; half < 2; ++half) {
            const double *M = half ? C.MB.data() : C.MA.data();
            const double *g = half ? C.gB.data() : C.gA.data();
            for (int i = 0; i < nstep; ++i) {
                double lg = g[1];
                for (int j = 0; j < N; ++j) if (j != 1) lg -= M[(size_t)1 * N + j] * n[j];
                acc += lg; accx += n[0]; ++cnt;
                if (!rk4(C, M, g, n, dt, k1, k2, k3, k4, tmp)) { R.ok = false; return R; }
            }
        }
    }
    R.lam = acc / (double)cnt; R.xbar = accx / (double)cnt;
    return R;
}

int main(int argc, char **argv) {
    int    nrep    = (argc > 1) ? std::atoi(argv[1]) : 300;
    double eps_env = (argc > 2) ? std::atof(argv[2]) : 0.0;
    const char *out = (argc > 3) ? argv[3] : "outputs/ode_scan.tsv";

    std::vector<int>    Slist = {4, 16};
    std::vector<double> siglist = {0.0, 0.2, 0.4};
    std::vector<double> Tlist;
    for (int i = 0; i <= 14; ++i) Tlist.push_back(0.05 * std::pow(10.0, 2.0 * i / 14.0)); // 0.05..5

    FILE *f = fopen(out, "w");
    if (!f) { fprintf(stderr, "cannot open %s\n", out); return 1; }
    fprintf(f, "S\tsigma\teps_env\tT\tn_ok\tn_loserboth\tn_rescued\tmean_lam\tmean_x\n");

    for (int S : Slist) {
        for (double sigma : siglist) {
            // statics are T-independent: compute once per realisation
            std::vector<char> loser(nrep, 0), okstat(nrep, 0);
            std::vector<double> lamA(nrep), lamB(nrep);
            #pragma omp parallel for schedule(dynamic, 8)
            for (int rep = 0; rep < nrep; ++rep) {
                uint64_t seed = 0x9E3779B97F4A7C15ULL * (uint64_t)(rep + 1)
                              ^ (uint64_t)(S * 7919 + (int)llround(sigma * 1e6) * 104729);
                Community C = build(S, sigma, eps_env, seed);
                Run a = floquet(C, 0, true, true,  300.0, 60.0);
                Run b = floquet(C, 0, true, false, 300.0, 60.0);
                if (!a.ok || !b.ok || a.xbar <= EXT || b.xbar <= EXT) continue;
                okstat[rep] = 1; lamA[rep] = a.lam; lamB[rep] = b.lam;
                loser[rep] = (a.lam < 0.0 && b.lam < 0.0);
            }

            for (double T : Tlist) {
                long n_ok = 0, n_lb = 0, n_res = 0;
                double s_lam = 0, s_x = 0;
                #pragma omp parallel for schedule(dynamic, 8) \
                    reduction(+:n_ok,n_lb,n_res,s_lam,s_x)
                for (int rep = 0; rep < nrep; ++rep) {
                    if (!okstat[rep]) continue;
                    uint64_t seed = 0x9E3779B97F4A7C15ULL * (uint64_t)(rep + 1)
                                  ^ (uint64_t)(S * 7919 + (int)llround(sigma * 1e6) * 104729);
                    Community C = build(S, sigma, eps_env, seed);
                    Run w = floquet(C, T, false, false, 300.0, 100.0);
                    if (!w.ok || w.xbar <= EXT) continue;
                    ++n_ok; s_lam += w.lam; s_x += w.xbar;
                    if (loser[rep]) { ++n_lb; if (w.lam > 0.0) ++n_res; }
                }
                double d = (n_ok > 0) ? (double)n_ok : 1.0;
                fprintf(f, "%d\t%.4f\t%.4f\t%.6f\t%ld\t%ld\t%ld\t%.6f\t%.6f\n",
                        S, sigma, eps_env, T, n_ok, n_lb, n_res, s_lam / d, s_x / d);
                fflush(f);
            }
            fprintf(stderr, "S=%d sigma=%.2f done\n", S, sigma);
        }
    }
    fclose(f);
    return 0;
}
