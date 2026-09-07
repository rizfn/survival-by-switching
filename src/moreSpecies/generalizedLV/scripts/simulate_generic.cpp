// Which species are eliminated in BOTH environments, and can any of them survive
// by switching?
//
// Random community of S species, generalised Lotka-Volterra:
//
//     dn_i/dt = n_i ( g_i^E - n_i - sum_{j!=i} a_ij n_j )
//
// Exactly two knobs:
//
//     S  = number of species          (community size)
//     a  = competition strength       a_ij ~ Uniform(0, 2a),  i != j
//
// There is NO 1/S or 1/sqrt(S) scaling anywhere: a_ij is the raw pairwise
// interaction strength, and self-limitation is fixed at 1 to set the abundance
// scale.  So "bigger community" and "stronger interactions" are two genuinely
// separate axes and we can ask how each one matters.
//
// The two environments differ in the species' growth rates only:
//
//     g_i^A = 1 + eg * xi_i,     g_i^B = 1 - eg * xi_i,     xi_i ~ N(0,1)
//
// and (unless eK > 0) share the SAME interaction matrix.  That is deliberately
// the hard case: for two species it gives a switching boost of exactly zero.
// With eK > 0 the self-limitation also differs, 1 +- eK*chi_i, which switches
// the paper's own two-species channel back on.
//
// For every species in turn we remove it, find where the other S-1 settle, and
// read off its growth rate while rare:
//
//     lambda_i^E = g_i^E - sum_{j!=i} a_ij n_j^*(E)
//
// in environment A, in environment B, and in the fast-switching limit (where the
// community follows the averaged system).  A species is
//
//     eliminated in both    if  lambda^A < 0  and  lambda^B < 0
//     rescued by switching  if in addition  lambda^fast > 0
//
// Interaction mode 1 swaps the competitive draw for a zero-mean one,
// a_ij ~ N(0, a^2), as a control.
//
// Build: g++ -O3 -march=native -fopenmp -o simulate_generic simulate_generic.cpp

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <string>
#include <random>
#include <algorithm>
#include <omp.h>

// ---------------------------------------------------------- dense linear solve
static bool solve_dense(std::vector<double> &A, std::vector<double> &b, int n) {
    for (int c = 0; c < n; ++c) {
        int piv = c; double best = std::fabs(A[c * n + c]);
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

// Equilibrium of the resident set: every present species positive, every absent
// one unable to invade.  Drop-the-negative / re-admit-the-invader iteration.
static bool saturated_equilibrium(const std::vector<double> &M,
                                  const std::vector<double> &g, int N,
                                  const std::vector<int> &cand,
                                  std::vector<double> &n) {
    std::vector<int> active = cand;
    std::vector<double> Asub, bsub;
    const int maxit = 8 * N + 40;
    for (int it = 0; it < maxit; ++it) {
        int m = (int)active.size();
        std::fill(n.begin(), n.end(), 0.0);
        if (m == 0) return true;
        Asub.assign((size_t)m * m, 0.0); bsub.assign(m, 0.0);
        for (int p = 0; p < m; ++p) {
            bsub[p] = g[active[p]];
            for (int q = 0; q < m; ++q)
                Asub[(size_t)p * m + q] = M[(size_t)active[p] * N + active[q]];
        }
        if (!solve_dense(Asub, bsub, m)) return false;
        int worst = -1; double worstv = 0.0;
        for (int p = 0; p < m; ++p) if (bsub[p] < worstv) { worstv = bsub[p]; worst = p; }
        if (worst >= 0) { active.erase(active.begin() + worst); continue; }
        for (int p = 0; p < m; ++p) n[active[p]] = bsub[p];
        int best = -1; double bestr = 1e-10;
        for (int j : cand) {
            if (n[j] > 0.0) continue;
            double rate = g[j];
            for (int p = 0; p < m; ++p) rate -= M[(size_t)j * N + active[p]] * bsub[p];
            if (rate > bestr) { bestr = rate; best = j; }
        }
        if (best < 0) return true;
        active.push_back(best);
    }
    return false;
}

// ------------------------------------------------------------------------ tally
struct Tally {
    long n_species = 0;      // species successfully tested as invaders
    long n_loserboth = 0;    // eliminated in both static environments
    long n_rescued = 0;      //   ... of those, able to invade the switched system
    long n_winnerboth = 0;   // present in both static environments
    long n_killed = 0;       //   ... of those, lost under switching
    long n_fail = 0;         // solver failures
    long n_same = 0, n_diff = 0;             // resident set identical in A, B, fast?
    double sum_boost = 0, sum_boost2 = 0;
    double sum_abs_same = 0, sum_abs_diff = 0;
    double sum_survfrac = 0;
};

static void one_community(int S, double a, double eg, double eK, int mode,
                          uint64_t seed, Tally &t) {
    const int N = S;
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> gauss(0.0, 1.0);
    std::uniform_real_distribution<double> uni(0.0, 2.0 * a);

    std::vector<double> MA((size_t)N * N, 0.0), MB((size_t)N * N, 0.0);
    std::vector<double> gA(N), gB(N);
    for (int i = 0; i < N; ++i) {
        double xi = gauss(rng), chi = gauss(rng);
        gA[i] = 1.0 + eg * xi;   gB[i] = 1.0 - eg * xi;
        MA[(size_t)i * N + i] = 1.0 + eK * chi;
        MB[(size_t)i * N + i] = 1.0 - eK * chi;
        for (int j = 0; j < N; ++j) {
            if (i == j) continue;
            double v = (mode == 0) ? uni(rng) : a * gauss(rng);
            MA[(size_t)i * N + j] = MB[(size_t)i * N + j] = v;
        }
    }
    std::vector<double> MF((size_t)N * N), gF(N);
    for (size_t k = 0; k < MF.size(); ++k) MF[k] = 0.5 * (MA[k] + MB[k]);
    for (int i = 0; i < N; ++i) gF[i] = 0.5 * (gA[i] + gB[i]);

    std::vector<int> cand; cand.reserve(N - 1);
    std::vector<double> n(N);
    std::vector<char> supp[3];

    for (int foc = 0; foc < N; ++foc) {
        cand.clear();
        for (int j = 0; j < N; ++j) if (j != foc) cand.push_back(j);

        double lam[3]; bool ok = true;
        const std::vector<double> *Ms[3] = {&MA, &MB, &MF};
        const std::vector<double> *gs[3] = {&gA, &gB, &gF};
        for (int e = 0; e < 3; ++e) {
            if (!saturated_equilibrium(*Ms[e], *gs[e], N, cand, n)) { ok = false; break; }
            double l = (*gs[e])[foc];
            for (int j : cand) l -= (*Ms[e])[(size_t)foc * N + j] * n[j];
            lam[e] = l;
            supp[e].assign(N, 0);
            for (int j : cand) supp[e][j] = (n[j] > 0.0);
        }
        if (!ok) { ++t.n_fail; continue; }

        ++t.n_species;
        long nsurv = 0; for (int j : cand) nsurv += supp[2][j];
        t.sum_survfrac += (double)nsurv / (double)(N - 1);

        double boost = lam[2] - 0.5 * (lam[0] + lam[1]);
        if (std::fabs(boost) < 1e3) {
            t.sum_boost += boost; t.sum_boost2 += boost * boost;
            if (supp[0] == supp[1] && supp[1] == supp[2]) {
                ++t.n_same; t.sum_abs_same += std::fabs(boost);
            } else {
                ++t.n_diff; t.sum_abs_diff += std::fabs(boost);
            }
        }
        if (lam[0] < 0.0 && lam[1] < 0.0) {
            ++t.n_loserboth;
            if (lam[2] > 0.0) ++t.n_rescued;
        }
        if (lam[0] > 0.0 && lam[1] > 0.0) {
            ++t.n_winnerboth;
            if (lam[2] < 0.0) ++t.n_killed;
        }
    }
}

// ------------------------------------------------------------------------ main
// usage: simulate_generic <eg> <eK> <mode 0=competitive 1=mixed> <out.tsv>
int main(int argc, char **argv) {
    double eg   = (argc > 1) ? std::atof(argv[1]) : 0.4;
    double eK   = (argc > 2) ? std::atof(argv[2]) : 0.0;
    int    mode = (argc > 3) ? std::atoi(argv[3]) : 0;
    const char *out = (argc > 4) ? argv[4] : "outputs/generic_competitive.tsv";
    int    only_S = (argc > 5) ? std::atoi(argv[5]) : 0;   // 0 = the whole list

    // Scan the total competitive pressure  C = a*(S-1) -- the combination that
    // sets how hard the rest of the community leans on any one species -- so that
    // every S is sampled over the same physically relevant range.
    std::vector<int>    Slist = {4, 8, 16, 32, 64, 128};
    if (only_S > 0) Slist = {only_S};
    // Dense log grid over the window where every community size has usable
    // points (below this nothing is eliminated, above it the equilibrium is no
    // longer unique).
    std::vector<double> alist;
    for (int k = 0; k <= 49; ++k)
        alist.push_back(0.004 * std::pow(0.35 / 0.004, k / 49.0));

    FILE *f = fopen(out, "w");
    if (!f) { fprintf(stderr, "cannot open %s\n", out); return 1; }
    fprintf(f, "S\ta\tC\teg\teK\tmode\tnrep\tn_species\tn_loserboth\tn_rescued\t"
               "n_winnerboth\tn_killed\tn_fail\tn_same\tn_diff\tmean_boost\tsd_boost\t"
               "absboost_same\tabsboost_diff\tmean_survfrac\n");

    for (int S : Slist) {
        int nrep = (int)std::max(60.0, 12800.0 / S);
        for (double a : alist) {
            const double C = a * (double)(S - 1);
            Tally tot;
            #pragma omp declare reduction(tsum : Tally : \
                omp_out.n_species     += omp_in.n_species,     \
                omp_out.n_loserboth   += omp_in.n_loserboth,   \
                omp_out.n_rescued     += omp_in.n_rescued,     \
                omp_out.n_winnerboth  += omp_in.n_winnerboth,  \
                omp_out.n_killed      += omp_in.n_killed,      \
                omp_out.n_fail        += omp_in.n_fail,        \
                omp_out.n_same        += omp_in.n_same,        \
                omp_out.n_diff        += omp_in.n_diff,        \
                omp_out.sum_boost     += omp_in.sum_boost,     \
                omp_out.sum_boost2    += omp_in.sum_boost2,    \
                omp_out.sum_abs_same  += omp_in.sum_abs_same,  \
                omp_out.sum_abs_diff  += omp_in.sum_abs_diff,  \
                omp_out.sum_survfrac  += omp_in.sum_survfrac)  \
                initializer(omp_priv = Tally())
            #pragma omp parallel for schedule(dynamic, 2) reduction(tsum : tot)
            for (int rep = 0; rep < nrep; ++rep) {
                uint64_t seed = 0x9E3779B97F4A7C15ULL * (uint64_t)(rep + 1)
                              ^ (uint64_t)(S * 7919 + (int)llround(a * 1e6) * 104729
                                         + (int)llround(eg * 1e4) * 15485863
                                         + (int)llround(eK * 1e4) * 32452843
                                         + mode * 999983);
                one_community(S, a, eg, eK, mode, seed, tot);
            }
            double nb  = std::max<double>(tot.n_same + tot.n_diff, 1);
            double ns  = std::max<double>(tot.n_same, 1);
            double nd  = std::max<double>(tot.n_diff, 1);
            double nsp = std::max<double>(tot.n_species, 1);
            double mb  = tot.sum_boost / nb;
            double vb  = tot.sum_boost2 / nb - mb * mb; if (vb < 0) vb = 0;
            fprintf(f, "%d\t%.6f\t%.4f\t%.4f\t%.4f\t%d\t%d\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\t"
                       "%ld\t%ld\t%.8f\t%.8f\t%.3e\t%.3e\t%.6f\n",
                    S, a, C, eg, eK, mode, nrep, tot.n_species, tot.n_loserboth,
                    tot.n_rescued, tot.n_winnerboth, tot.n_killed, tot.n_fail,
                    tot.n_same, tot.n_diff, mb, std::sqrt(vb),
                    tot.sum_abs_same / ns, tot.sum_abs_diff / nd,
                    tot.sum_survfrac / nsp);
            fflush(f);
        }
        fprintf(stderr, "S=%d done\n", S);
    }
    fclose(f);
    return 0;
}
