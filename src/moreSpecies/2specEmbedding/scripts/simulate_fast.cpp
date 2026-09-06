// Embed the two-species switching-rescue pair in a random background community.
//
// Species 0 = x (resource), 1 = y (consumer, the invader we care about),
// 2..S+1   = S background species with random interactions.
//
// Generalised Lotka-Volterra:  dn_i/dt = n_i ( g_i^E - sum_j M_ij^E n_j )
//
// Focal block reproduces the paper's model
//     dx/dt = r_E x (1 - x/K_E) - x y
//     dy/dt = y (x - gamma_E)
// i.e.  g_x = r_E, M_xx = r_E/K_E, M_xy = 1, g_y = -gamma_E, M_yx = -1, M_yy = 0.
//
// Background: g_k = 1, M_kk = 1, all other random entries ~ N(0, sigma^2/S)
// (May scaling, so the total interaction felt by any one species is O(sigma)).
//
// We work in the FAST-SWITCHING LIMIT, where the trajectory follows the
// time-averaged vector field.  Then all three questions (static A, static B,
// fast switching) reduce to finding the saturated equilibrium of a static gLV
// and evaluating y's invasion rate there.  No ODE integration needed.
//
//   lambda_E = g_y^E - sum_j M_yj^E n*_j(E)     evaluated with y absent.
//
// "Rescued" = lambda_A < 0 and lambda_B < 0 but lambda_fast > 0.
//
// Build: g++ -O3 -march=native -fopenmp -o simulate_fast simulate_fast.cpp

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <string>
#include <random>
#include <algorithm>
#include <omp.h>

// ---------------------------------------------------------------- environments
struct Env { double r, K, gamma; };
static constexpr Env ENV_A{1.0, 1.0, 1.1};
static constexpr Env ENV_B{4.0, 2.0, 2.1};

// ------------------------------------------------------------- dense linear solve
// Solve A x = b for n x n A (row-major, destroyed).  Partial pivoting.
static bool solve_dense(std::vector<double> &A, std::vector<double> &b, int n) {
    for (int c = 0; c < n; ++c) {
        int piv = c;
        double best = std::fabs(A[c * n + c]);
        for (int r = c + 1; r < n; ++r) {
            double v = std::fabs(A[r * n + c]);
            if (v > best) { best = v; piv = r; }
        }
        if (best < 1e-12) return false;
        if (piv != c) {
            for (int k = c; k < n; ++k) std::swap(A[c * n + k], A[piv * n + k]);
            std::swap(b[c], b[piv]);
        }
        double d = A[c * n + c];
        for (int r = c + 1; r < n; ++r) {
            double f = A[r * n + c] / d;
            if (f == 0.0) continue;
            for (int k = c; k < n; ++k) A[r * n + k] -= f * A[c * n + k];
            b[r] -= f * b[c];
        }
    }
    for (int r = n - 1; r >= 0; --r) {
        double s = b[r];
        for (int k = r + 1; k < n; ++k) s -= A[r * n + k] * b[k];
        b[r] = s / A[r * n + r];
    }
    return true;
}

// -------------------------------------------------- saturated gLV equilibrium
// Find the equilibrium of the resident set (all species in `cand`) such that
// every present species has n_i > 0 and every absent species has a non-positive
// invasion rate.  Standard drop-the-negative / re-add-the-invader iteration.
// Fills `n` (length N, zeros for absent species).  Returns false if it fails.
static bool saturated_equilibrium(const std::vector<double> &M,
                                  const std::vector<double> &g,
                                  int N,
                                  const std::vector<int> &cand,
                                  std::vector<double> &n) {
    std::vector<int> active = cand;
    std::vector<double> Asub, bsub;
    const int maxit = 8 * N + 40;

    for (int it = 0; it < maxit; ++it) {
        int m = (int)active.size();
        std::fill(n.begin(), n.end(), 0.0);
        if (m == 0) return true;

        Asub.assign((size_t)m * m, 0.0);
        bsub.assign(m, 0.0);
        for (int a = 0; a < m; ++a) {
            bsub[a] = g[active[a]];
            for (int b = 0; b < m; ++b)
                Asub[(size_t)a * m + b] = M[(size_t)active[a] * N + active[b]];
        }
        if (!solve_dense(Asub, bsub, m)) return false;

        // drop the most negative species
        int worst = -1; double worstv = 0.0;
        for (int a = 0; a < m; ++a)
            if (bsub[a] < worstv) { worstv = bsub[a]; worst = a; }
        if (worst >= 0) { active.erase(active.begin() + worst); continue; }

        for (int a = 0; a < m; ++a) n[active[a]] = bsub[a];

        // re-admit the strongest excluded invader, if any
        int best = -1; double bestr = 1e-10;
        for (int j : cand) {
            if (n[j] > 0.0) continue;
            double rate = g[j];
            for (int a = 0; a < m; ++a) rate -= M[(size_t)j * N + active[a]] * bsub[a];
            if (rate > bestr) { bestr = rate; best = j; }
        }
        if (best < 0) return true;
        active.push_back(best);
    }
    return false;
}

// -------------------------------------------------------------------- one draw
struct Result {
    double lamA, lamB, lamF;      // y's invasion rate: static A, static B, fast switching
    double xA, xB, xF;            // resource abundance in each case
    int    nsurvA, nsurvB, nsurvF;
    bool   ok;
};

static Result one_realisation(int S, double sigma, double eps_env, uint64_t seed) {
    const int N = S + 2;                       // 0=x, 1=y, 2..S+1 background
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> gauss(0.0, 1.0);
    const double s = (S > 0) ? sigma / std::sqrt((double)S) : 0.0;

    std::vector<double> MA((size_t)N * N, 0.0), MB((size_t)N * N, 0.0);
    std::vector<double> gA(N, 0.0), gB(N, 0.0);

    // focal 2x2 block
    auto set_focal = [&](std::vector<double> &M, std::vector<double> &g, const Env &e) {
        M[0 * N + 0] = e.r / e.K;  M[0 * N + 1] = 1.0;
        M[1 * N + 0] = -1.0;       M[1 * N + 1] = 0.0;
        g[0] = e.r;                g[1] = -e.gamma;
    };
    set_focal(MA, gA, ENV_A);
    set_focal(MB, gB, ENV_B);

    // background: identical interactions in both environments
    for (int k = 2; k < N; ++k) {
        MA[(size_t)k * N + k] = MB[(size_t)k * N + k] = 1.0;
        double xi = gauss(rng);
        gA[k] = 1.0 + eps_env * xi;
        gB[k] = 1.0 - eps_env * xi;
        for (int j = 0; j < N; ++j) {
            if (j == k) continue;
            double a = s * gauss(rng);           // effect of j on k
            MA[(size_t)k * N + j] = MB[(size_t)k * N + j] = a;
        }
        for (int i = 0; i < 2; ++i) {            // effect of background k on x and y
            double a = s * gauss(rng);
            MA[(size_t)i * N + k] = MB[(size_t)i * N + k] = a;
        }
    }

    // averaged (fast-switching) system
    std::vector<double> MF((size_t)N * N), gF(N);
    for (size_t i = 0; i < MF.size(); ++i) MF[i] = 0.5 * (MA[i] + MB[i]);
    for (int i = 0; i < N; ++i) gF[i] = 0.5 * (gA[i] + gB[i]);

    // resident set = everything except the invader y
    std::vector<int> cand;
    cand.push_back(0);
    for (int k = 2; k < N; ++k) cand.push_back(k);

    Result R{};
    R.ok = true;
    std::vector<double> n(N);

    auto measure = [&](const std::vector<double> &M, const std::vector<double> &g,
                       double &lam, double &xab, int &nsurv) {
        if (!saturated_equilibrium(M, g, N, cand, n)) { R.ok = false; return; }
        lam = g[1];
        for (int j : cand) lam -= M[(size_t)1 * N + j] * n[j];
        xab = n[0];
        nsurv = 0;
        for (int j : cand) if (n[j] > 0.0) ++nsurv;
    };

    measure(MA, gA, R.lamA, R.xA, R.nsurvA);
    measure(MB, gB, R.lamB, R.xB, R.nsurvB);
    measure(MF, gF, R.lamF, R.xF, R.nsurvF);
    return R;
}

// ------------------------------------------------------------------------ main
// usage: simulate_fast scan <nrep> <eps_env> <out.tsv>
//        simulate_fast raw  <nrep> <eps_env> <out.tsv> <S>
static uint64_t mkseed(int rep, int S, double sigma, double eps_env) {
    return 0x9E3779B97F4A7C15ULL * (uint64_t)(rep + 1)
         ^ (uint64_t)(S * 7919 + (int)llround(sigma * 1e6) * 104729
                              + (int)llround(eps_env * 1e6) * 15485863);
}

static int run_scan(int nrep, double eps_env, const char *out) {
    std::vector<int>    Slist = {1, 2, 4, 8, 16, 32, 64, 128};
    std::vector<double> siglist;
    for (int i = 0; i <= 24; ++i) siglist.push_back(0.05 * i);   // 0 .. 1.2

    FILE *f = fopen(out, "w");
    if (!f) { fprintf(stderr, "cannot open %s\n", out); return 1; }
    fprintf(f, "S\tsigma\teps_env\tnrep\tn_valid\tn_alive\tn_loserboth\tn_rescued\t"
               "n_ysurv_fast\tmean_lamF\tmean_lamA\tmean_lamB\tmean_xF\t"
               "mean_bonus\tsd_bonus\tmean_need_lb\n");

    for (int S : Slist) {
        for (double sigma : siglist) {
            long n_valid = 0, n_alive = 0, n_loserboth = 0, n_rescued = 0, n_ysurv = 0;
            double s_lamF = 0, s_lamA = 0, s_lamB = 0, s_xF = 0;
            double s_bon = 0, s_bon2 = 0, s_need = 0;

            #pragma omp parallel for schedule(dynamic, 64) \
                reduction(+:n_valid,n_alive,n_loserboth,n_rescued,n_ysurv, \
                            s_lamF,s_lamA,s_lamB,s_xF,s_bon,s_bon2,s_need)
            for (int rep = 0; rep < nrep; ++rep) {
                Result R = one_realisation(S, sigma, eps_env, mkseed(rep, S, sigma, eps_env));
                if (!R.ok) continue;
                ++n_valid;
                if (R.xA <= 0.0 || R.xB <= 0.0 || R.xF <= 0.0) continue;
                ++n_alive;
                s_lamA += R.lamA; s_lamB += R.lamB; s_lamF += R.lamF; s_xF += R.xF;
                // "switching bonus": how far the switched growth rate sits above the
                // average of the two static ones.
                double bon = R.lamF - 0.5 * (R.lamA + R.lamB);
                s_bon += bon; s_bon2 += bon * bon;
                if (R.lamF > 0.0) ++n_ysurv;
                if (R.lamA < 0.0 && R.lamB < 0.0) {
                    ++n_loserboth;
                    s_need += -0.5 * (R.lamA + R.lamB);   // bonus needed to be rescued
                    if (R.lamF > 0.0) ++n_rescued;
                }
            }
            double na = (n_alive > 0) ? (double)n_alive : 1.0;
            double nl = (n_loserboth > 0) ? (double)n_loserboth : 1.0;
            double mb = s_bon / na;
            double vb = s_bon2 / na - mb * mb; if (vb < 0) vb = 0;
            fprintf(f, "%d\t%.6f\t%.6f\t%d\t%ld\t%ld\t%ld\t%ld\t%ld\t"
                       "%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\t%.6f\n",
                    S, sigma, eps_env, nrep, n_valid, n_alive, n_loserboth, n_rescued,
                    n_ysurv, s_lamF / na, s_lamA / na, s_lamB / na, s_xF / na,
                    mb, std::sqrt(vb), s_need / nl);
            fflush(f);
        }
        fprintf(stderr, "S=%d done\n", S);
    }
    fclose(f);
    return 0;
}

static int run_raw(int nrep, double eps_env, const char *out, int S) {
    std::vector<double> siglist = {0.0, 0.1, 0.2, 0.4, 0.8};
    FILE *f = fopen(out, "w");
    if (!f) { fprintf(stderr, "cannot open %s\n", out); return 1; }
    fprintf(f, "S\tsigma\teps_env\tlamA\tlamB\tlamF\txF\n");
    for (double sigma : siglist) {
        std::vector<Result> buf(nrep);
        #pragma omp parallel for schedule(dynamic, 64)
        for (int rep = 0; rep < nrep; ++rep)
            buf[rep] = one_realisation(S, sigma, eps_env, mkseed(rep, S, sigma, eps_env));
        for (const Result &R : buf) {
            if (!R.ok || R.xA <= 0.0 || R.xB <= 0.0 || R.xF <= 0.0) continue;
            fprintf(f, "%d\t%.4f\t%.4f\t%.6f\t%.6f\t%.6f\t%.6f\n",
                    S, sigma, eps_env, R.lamA, R.lamB, R.lamF, R.xF);
        }
    }
    fclose(f);
    return 0;
}

int main(int argc, char **argv) {
    std::string mode  = (argc > 1) ? argv[1] : "scan";
    int    nrep       = (argc > 2) ? std::atoi(argv[2]) : 20000;
    double eps_env    = (argc > 3) ? std::atof(argv[3]) : 0.0;
    const char *out   = (argc > 4) ? argv[4] : "outputs/fast_scan.tsv";
    int S             = (argc > 5) ? std::atoi(argv[5]) : 16;
    if (mode == "raw") return run_raw(nrep, eps_env, out, S);
    return run_scan(nrep, eps_env, out);
}
