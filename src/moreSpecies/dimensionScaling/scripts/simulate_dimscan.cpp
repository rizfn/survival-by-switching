// How often can finite-rate switching rescue a species that infinitely fast
// switching cannot?  Measured against the number of species.
//
// With one resident species (2 species in total) the answer is provably zero:
// the rescue function R(x) settles the question, and "some cycle works" is the
// same statement as "some duty cycle works in the fast limit".  With two or more
// residents a switching cycle encloses an area instead of retracing itself, so
// finite-rate protocols can win where every fast one fails.  This measures how
// often.
//
// Model.  n resident species and one invader y:
//
//   dx_i/dt = x_i ( r_i^E - sum_j A_ij^E x_j )
//   dy/dt   = y   ( g^E   - sum_j c_j^E x_j )     so h^E(x) = g^E - c^E . x
//
// y appears nowhere in the resident equations: the invader is rare, and its fate
// is decided by the sign of the time-averaged h along the residents' orbit.  That
// average is exact (it is the Floquet exponent across the y = 0 surface), so no
// approximation enters anywhere below.
//
// Everything is decided by integration, never by an eigenvalue routine: the
// single-environment equilibria, the fast-switching limit and the finite-rate
// protocols are all found by running the equations and time-averaging.  That
// keeps limit cycles and chaos handled on the same footing as fixed points.
//
// Build: g++ -O3 -march=native -fopenmp -o simulate_dimscan simulate_dimscan.cpp

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <random>
#include <algorithm>
#include <string>
#include <omp.h>
#include <ctime>
#include <cstring>

static const double X_EXT   = 1e-9;    // a resident this low counts as lost
static const double X_BLOW  = 1e6;     // runaway guard
static const double DT_MAX  = 0.005;
static const int    STEPS_PER_DWELL = 32;

// Decision margin on the invader's growth rate.  The time averages here are
// accurate to about 1e-3 (see the fast_gap column, which measures exactly this),
// so a threshold below that is meaningless: with 1e-7 a system whose true growth
// rate is a hair below zero can be recorded as rescued, and at 2 species -- where
// the answer must be exactly zero -- that showed up as 1 spurious rescue in 400.
// A system now counts as rescued only if the fast limit fails by more than the
// margin at EVERY duty cycle and some finite period beats it by more than the
// margin.  This makes the reported share a lower bound, which it already was.
static const double LAM_MARGIN = 3e-3;

struct Sys {
    int n;
    std::vector<double> A1, A2, r1, r2, c1, c2;   // A stored row-major n*n
    double g1, g2;
};

// ---- per-capita growth rates in environment e (0 or 1) ---------------------
static inline void growth(const Sys &S, int e, const double *x, double *out) {
    const std::vector<double> &A = e ? S.A2 : S.A1;
    const std::vector<double> &r = e ? S.r2 : S.r1;
    for (int i = 0; i < S.n; ++i) {
        double s = r[i];
        for (int j = 0; j < S.n; ++j) s -= A[i * S.n + j] * x[j];
        out[i] = s;
    }
}
// mixture of the two environments with weight w on environment 1
static inline void growth_mix(const Sys &S, double w, const double *x, double *out) {
    for (int i = 0; i < S.n; ++i) {
        double s = w * S.r1[i] + (1 - w) * S.r2[i];
        for (int j = 0; j < S.n; ++j)
            s -= (w * S.A1[i * S.n + j] + (1 - w) * S.A2[i * S.n + j]) * x[j];
        out[i] = s;
    }
}
static inline double hE(const Sys &S, int e, const double *x) {
    const std::vector<double> &c = e ? S.c2 : S.c1;
    double s = e ? S.g2 : S.g1;
    for (int i = 0; i < S.n; ++i) s -= c[i] * x[i];
    return s;
}
static inline double h_mix(const Sys &S, double w, const double *x) {
    return w * hE(S, 0, x) + (1 - w) * hE(S, 1, x);
}

// ---- one RK4 step of the residents.  mode: 0/1 = fixed env, 2 = mixture ----
static inline bool step_rk4(const Sys &S, int mode, double w, double *x, double dt,
                            std::vector<double> &wk) {
    const int n = S.n;
    double *k1 = &wk[0], *k2 = &wk[n], *k3 = &wk[2 * n], *k4 = &wk[3 * n],
           *tmp = &wk[4 * n], *pc = &wk[5 * n];
    auto rates = [&](const double *xx, double *kk) {
        if (mode == 2) growth_mix(S, w, xx, pc); else growth(S, mode, xx, pc);
        for (int i = 0; i < n; ++i) kk[i] = xx[i] * pc[i];
    };
    rates(x, k1);
    for (int i = 0; i < n; ++i) tmp[i] = x[i] + 0.5 * dt * k1[i];
    rates(tmp, k2);
    for (int i = 0; i < n; ++i) tmp[i] = x[i] + 0.5 * dt * k2[i];
    rates(tmp, k3);
    for (int i = 0; i < n; ++i) tmp[i] = x[i] + dt * k3[i];
    rates(tmp, k4);
    for (int i = 0; i < n; ++i) {
        x[i] += dt / 6.0 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
        if (!(x[i] > X_EXT)) return false;            // lost a resident, or NaN
        if (x[i] > X_BLOW) return false;
    }
    return true;
}

// ---- run a fixed environment (or the mixture) to its attractor -------------
// Returns false if a resident is lost.  Fills K with the final state and
// hbar with the time average of h over the last stretch.
static bool relax(const Sys &S, int mode, double w, double *K, double *hbar,
                  std::vector<double> &wk, double tmax = 250.0) {
    const int n = S.n;
    std::vector<double> x(n, 0.1);
    const double dt = DT_MAX;
    const long nst = (long)(tmax / dt);
    const long nmeas = nst / 3;                      // average over the last third
    double acc = 0.0;
    for (long s = 0; s < nst; ++s) {
        if (s >= nst - nmeas)
            acc += (mode == 2 ? h_mix(S, w, x.data())
                              : hE(S, mode, x.data())) * dt;
        if (!step_rk4(S, mode, w, x.data(), dt, wk)) return false;
    }
    for (int i = 0; i < n; ++i) K[i] = x[i];
    if (hbar) *hbar = acc / (nmeas * dt);
    return true;
}

// ---- the invader's growth rate under periodic switching -------------------
// Environment 1 is held for p*T, then environment 2 for (1-p)*T.
// Returns the time-averaged h after a burn-in, or NaN if a resident is lost.
//
// Burn-in and measurement are counted in TIME, not in periods.  Counting periods
// is wrong: at T = 0.05 a 50-period burn-in is only 2.5 time units, so the
// residents are nowhere near their attractor and the answer does not approach
// the fast-switching limit as it must.  Each dwell also gets its own step size,
// so a very lopsided duty cycle does not force tiny steps through the long dwell.
static double lambda_switched(const Sys &S, double T, double p,
                              std::vector<double> &wk,
                              double burn_time = 150.0, double meas_time = 80.0) {
    const int n = S.n;
    std::vector<double> x(n, 0.1);
    const double d1 = p * T, d2 = (1 - p) * T;
    double dt1 = std::min(DT_MAX, d1 / STEPS_PER_DWELL);
    double dt2 = std::min(DT_MAX, d2 / STEPS_PER_DWELL);
    long s1 = std::max(1L, (long)std::llround(d1 / dt1));
    long s2 = std::max(1L, (long)std::llround(d2 / dt2));
    dt1 = d1 / s1; dt2 = d2 / s2;
    long nburn = std::max(5L, (long)std::ceil(burn_time / T));
    long nmeas = std::max(5L, (long)std::ceil(meas_time / T));
    double acc = 0.0;
    for (long c = 0; c < nburn + nmeas; ++c) {
        bool measure = (c >= nburn);
        for (long s = 0; s < s1; ++s) {
            if (measure) acc += hE(S, 0, x.data()) * dt1;
            if (!step_rk4(S, 0, 0, x.data(), dt1, wk)) return NAN;
        }
        for (long s = 0; s < s2; ++s) {
            if (measure) acc += hE(S, 1, x.data()) * dt2;
            if (!step_rk4(S, 1, 0, x.data(), dt2, wk)) return NAN;
        }
    }
    return acc / (nmeas * T);
}

// ---- how many systems are already recorded for each n, from a previous run --
static void read_progress(const char *path, std::vector<long> &done, int nmax) {
    done.assign(nmax + 2, 0);
    FILE *g = fopen(path, "r");
    if (!g) return;
    char line[4096];
    if (!fgets(line, sizeof line, g)) { fclose(g); return; }   // header
    while (fgets(line, sizeof line, g)) {
        int nn = atoi(line);
        if (nn >= 0 && nn <= nmax) done[nn]++;
    }
    fclose(g);
}

int main(int argc, char **argv) {
    // usage: simulate_dimscan <n_min> <n_max> <n_target> <detail.tsv>
    //                         [seed] [s_int] [eps] [ens] [eta] [secs_per_n]
    int nmin = argc > 1 ? atoi(argv[1]) : 1;
    int nmax = argc > 2 ? atoi(argv[2]) : 6;
    int target = argc > 3 ? atoi(argv[3]) : 200;
    const char *out = argc > 4 ? argv[4] : "outputs/dimscan_detail.tsv";
    unsigned seed0 = argc > 5 ? (unsigned)atoi(argv[5]) : 12345u;
    double s_int = argc > 6 ? atof(argv[6]) : 0.9;
    double eps   = argc > 7 ? atof(argv[7]) : 0.30;
    int ens      = argc > 8 ? atoi(argv[8]) : 1;
    double eta   = argc > 9 ? atof(argv[9]) : 0.9;
    double secs_per_n = argc > 10 ? atof(argv[10]) : 1e9;
    // How the invader's attack rates scale with community size.
    //   0 (default, as run): c_i ~ U(0.5,1.5), NOT scaled with n, while the
    //     resident couplings are scaled by 1/sqrt(n).  The invader is then
    //     coupled sqrt(n) times more strongly than the residents are to each
    //     other, so the swing in its growth rate grows like sqrt(n) while the
    //     barrier it must clear stays fixed.  That alone would raise the rescue
    //     rate with n, independently of any loop geometry.
    //   1 (control): c_i also scaled by 1/sqrt(n), matching the residents.
    int cscale = argc > 11 ? atoi(argv[11]) : 0;

    // ONE duty-cycle grid, used for BOTH the fast-limit test and the finite-rate
    // search.  Using different grids is a trap: a system can then be recorded as
    // "fast switching fails" at duty cycles that were never tested in the fast
    // limit, and every finite-rate win is spurious.
    std::vector<double> plist;
    for (int i = 0; i < 15; ++i) plist.push_back(0.05 + 0.90 * i / 14.0);
    std::vector<double> Tlist;
    for (int i = 0; i < 13; ++i)
        Tlist.push_back(0.05 * std::pow(40.0 / 0.05, i / 12.0));

    // ---- checkpointing: one line per system, appended and flushed ------------
    // Interrupting the run therefore costs at most one system, and re-running the
    // same command resumes where it stopped.  plot_dimscan.py aggregates this
    // file, so a half-finished dimension is still usable.
    std::vector<long> already;
    read_progress(out, already, nmax);
    bool fresh = true;
    { FILE *t = fopen(out, "r"); if (t) { fresh = false; fclose(t); } }
    FILE *f = fopen(out, "a");
    if (!f) { fprintf(stderr, "cannot open %s\n", out); return 1; }
    if (fresh)
        fprintf(f, "n\tdim\tens\ts_int\teps\teta\tsaved\tTstar\tlam_best\tfast_gap\n");

    for (int n = nmin; n <= nmax; ++n) {
        long have = already[n];
        if (have >= target) {
            fprintf(stderr, "n=%d: already have %ld systems, skipping\n", n, have);
            continue;
        }
        double sigma = s_int / std::sqrt((double)n);   // fixed community strength
        long drawn = 0, setup_ok = 0, fastfail = have, saved = 0;
        double t0 = omp_get_wtime();

    #pragma omp parallel
        {
            std::mt19937 rng(seed0 + 7919u * n + 104729u * (unsigned)omp_get_thread_num()
                             + 1299721u * (unsigned)have);
            std::normal_distribution<double> gauss(0.0, 1.0);
            std::uniform_real_distribution<double> uni(0.0, 1.0);
            std::vector<double> wk(6 * n);
            Sys S; S.n = n;
            S.A1.resize(n * n); S.A2.resize(n * n);
            S.r1.resize(n); S.r2.resize(n);
            S.c1.resize(n); S.c2.resize(n);
            std::vector<double> K1(n), K2(n), Kb(n);
            std::vector<double> lam_fast(plist.size());

            while (true) {
                bool done = false;
            #pragma omp critical
                { done = (fastfail >= target) ||
                         (omp_get_wtime() - t0 > secs_per_n); }
                if (done) break;

                // ---- draw a system -----------------------------------------
                for (int i = 0; i < n; ++i) S.A1[i*n+i] = S.A2[i*n+i] = 1.0;
                for (int i = 0; i < n; ++i)
                    for (int j = i + 1; j < n; ++j) {
                        double base = sigma * gauss(rng);
                        double back = (ens == 1) ? -base : sigma * gauss(rng);
                        S.A1[i*n+j] = base * (1.0 + eta * (2*uni(rng)-1));
                        S.A2[i*n+j] = base * (1.0 + eta * (2*uni(rng)-1));
                        S.A1[j*n+i] = back * (1.0 + eta * (2*uni(rng)-1));
                        S.A2[j*n+i] = back * (1.0 + eta * (2*uni(rng)-1));
                    }
                for (int i = 0; i < n; ++i) {
                    double xi = gauss(rng);
                    S.r1[i] = std::max(0.05, 1.0 + eps * xi);
                    S.r2[i] = std::max(0.05, 1.0 - eps * xi);
                    double cb = (0.5 + uni(rng))
                              * (cscale ? 1.0 / std::sqrt((double)n) : 1.0);
                    S.c1[i] = cb * (1.0 + eta * (2*uni(rng)-1));
                    S.c2[i] = cb * (1.0 + eta * (2*uni(rng)-1));
                }
                S.g1 = S.g2 = 0.0;
            #pragma omp atomic
                drawn++;

                if (!relax(S, 0, 0, K1.data(), nullptr, wk)) continue;
                if (!relax(S, 1, 0, K2.data(), nullptr, wk)) continue;

                double d1 = 0.01 + 0.19 * uni(rng), d2 = 0.01 + 0.19 * uni(rng);
                double s1 = 0, s2 = 0;
                for (int i = 0; i < n; ++i) { s1 += S.c1[i]*K1[i]; s2 += S.c2[i]*K2[i]; }
                S.g1 = s1 - d1;
                S.g2 = s2 - d2;
            #pragma omp atomic
                setup_ok++;

                bool fast_works = false;
                for (size_t ip = 0; ip < plist.size(); ++ip) {
                    double hb;
                    if (!relax(S, 2, plist[ip], Kb.data(), &hb, wk)) {
                        lam_fast[ip] = NAN; continue;
                    }
                    lam_fast[ip] = hb;
                    if (hb > -LAM_MARGIN) { fast_works = true; break; }
                }
                if (fast_works) continue;

                bool claimed = false;
            #pragma omp critical
                { if (fastfail < target) { fastfail++; claimed = true; } }
                if (!claimed) break;

                double best = -1e300, Tbest = NAN, gap = 0.0;
                for (size_t ip = 0; ip < plist.size(); ++ip)
                    for (size_t it = 0; it < Tlist.size(); ++it) {
                        double lam = lambda_switched(S, Tlist[it], plist[ip], wk);
                        if (!std::isfinite(lam)) continue;
                        if (lam > best) { best = lam; Tbest = Tlist[it]; }
                        if (it == 0 && std::isfinite(lam_fast[ip]))
                            gap = std::max(gap, std::fabs(lam - lam_fast[ip]));
                    }
                int win = (std::isfinite(best) && best > LAM_MARGIN) ? 1 : 0;
            #pragma omp critical
                {
                    saved += win;
                    fprintf(f, "%d\t%d\t%d\t%g\t%g\t%g\t%d\t%.4f\t%.6g\t%.3e\n",
                            n, n + 1, ens, s_int, eps, eta, win,
                            win ? Tbest : NAN, win ? best : NAN, gap);
                    fflush(f);
                }
            }
        }

        long total = fastfail;
        double fs = (total - have) ? (double)saved / (total - have) : NAN;
        fprintf(stderr, "n=%d (dim %d): drawn %ld  setup %ld  new systems %ld"
                        "  (total %ld)  saved %ld -> %.3f   %.0f s\n",
                n, n + 1, drawn, setup_ok, total - have, total, saved, fs,
                omp_get_wtime() - t0);
    }
    fclose(f);
    return 0;
}
