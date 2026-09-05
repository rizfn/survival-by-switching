#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#pragma GCC optimize("inline", "unroll-loops", "no-stack-protector")
#pragma GCC target("sse,sse2,sse3,ssse3,sse4,popcnt,abm,mmx,avx,avx2,tune=native", "f16c")

static auto _ = []()
{
    std::ios_base::sync_with_stdio(false);
    std::cin.tie(nullptr);
    std::cout.tie(nullptr);
    return 0;
}();

struct Env
{
    double r;
    double K;
    double gamma;
};

struct State
{
    double x;
    double logy;
};

constexpr Env ENV_A{1.0, 1.0, 1.0};
constexpr Env ENV_B{4.0, 2.0, 2.2};

// Window chosen so the regimes visibly differ: with barrier Delta~7.3 the mean
// extinction times are ~245 / 509 / 1723 (sub / crit / super), so over ~450
// time units the sub-critical walks mostly plunge to the barrier while the
// super-critical ones mostly persist.
constexpr double DEFAULT_T_MAX = 450.0;
constexpr int DEFAULT_N_TRAJ = 30;     // a handful of example walks per regime
constexpr double DEFAULT_DT = 0.01;
constexpr double DEFAULT_SAMPLE_DT = 1.0; // how often log y is written out
constexpr double DEFAULT_Y_EXT = 1e-3;
constexpr double LOG_Y_MIN = -700.0;
constexpr double LOG_Y_MAX = 700.0;
constexpr double X_MIN = 1e-14;

inline double safe_exp(double value)
{
    if (value <= LOG_Y_MIN)
        return 0.0;
    if (value >= LOG_Y_MAX)
        return std::exp(LOG_Y_MAX);
    return std::exp(value);
}

inline double clamp_positive(double value, double floor_value)
{
    return (value > floor_value) ? value : floor_value;
}

inline void rhs(const Env &env, const State &state, double &dx, double &dlogy)
{
    double y = safe_exp(state.logy);
    dx = env.r * state.x * (1.0 - state.x / env.K) - state.x * y;
    dlogy = state.x - env.gamma;
}

inline void rk4_step(const Env &env, State &state, double dt)
{
    double k1x = 0.0, k1logy = 0.0;
    rhs(env, state, k1x, k1logy);
    State s2{state.x + 0.5 * dt * k1x, state.logy + 0.5 * dt * k1logy};
    double k2x = 0.0, k2logy = 0.0;
    rhs(env, s2, k2x, k2logy);
    State s3{state.x + 0.5 * dt * k2x, state.logy + 0.5 * dt * k2logy};
    double k3x = 0.0, k3logy = 0.0;
    rhs(env, s3, k3x, k3logy);
    State s4{state.x + dt * k3x, state.logy + dt * k3logy};
    double k4x = 0.0, k4logy = 0.0;
    rhs(env, s4, k4x, k4logy);
    state.x += (dt / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x);
    state.logy += (dt / 6.0) * (k1logy + 2.0 * k2logy + 2.0 * k3logy + k4logy);
    state.x = clamp_positive(state.x, X_MIN);
}

int main(int argc, char *argv[])
{
    if (argc < 2)
    {
        std::cerr << "Usage: " << argv[0]
                  << " alpha [t_max] [n_traj] [dt] [sample_dt] [y_ext] [seed]\n";
        return 1;
    }

    const double alpha = std::stod(argv[1]);
    const double t_max = (argc > 2) ? std::stod(argv[2]) : DEFAULT_T_MAX;
    const int n_traj = (argc > 3) ? std::stoi(argv[3]) : DEFAULT_N_TRAJ;
    const double dt = (argc > 4) ? std::stod(argv[4]) : DEFAULT_DT;
    const double sample_dt = (argc > 5) ? std::stod(argv[5]) : DEFAULT_SAMPLE_DT;
    const double y_ext = (argc > 6) ? std::stod(argv[6]) : DEFAULT_Y_EXT;
    const std::uint64_t base_seed =
        (argc > 7) ? static_cast<std::uint64_t>(std::stoull(argv[7])) : 0x9E3779B97F4A7C15ULL;

    const double x0 = 0.5 * (ENV_A.K + ENV_B.K);
    const double y0 = 0.5 * (ENV_A.K + ENV_B.K);
    const double log_y_ext = std::log(y_ext);

    std::filesystem::path exe_dir = std::filesystem::path(argv[0]).parent_path();
    std::ostringstream adir;
    adir << "alpha_" << std::fixed << std::setprecision(5) << alpha;
    std::filesystem::path out_dir = exe_dir / "outputs" / "trajectories" / adir.str();
    std::filesystem::create_directories(out_dir);
    std::filesystem::path out_path = out_dir / "traj.tsv";

    std::ofstream file(out_path);
    if (!file.is_open())
    {
        std::cerr << "Failed to open output file: " << out_path.string() << "\n";
        return 1;
    }
    file << "# alpha\t" << std::setprecision(16) << alpha << '\n';
    file << "# y0\t" << y0 << '\n';
    file << "# y_ext\t" << y_ext << '\n';
    file << "# t_max\t" << t_max << '\n';
    file << "traj\tt\tlogy\n";

    const double sample_every = std::max(1.0, sample_dt / dt);

    for (int i = 0; i < n_traj; ++i)
    {
        std::uint64_t seed = base_seed + 0x100000001B3ULL * static_cast<std::uint64_t>(i);
        std::mt19937_64 rng(seed);
        std::exponential_distribution<double> dwell(alpha);
        std::bernoulli_distribution coin(0.5);

        State state{x0, std::log(y0)};
        const Env *env = coin(rng) ? &ENV_A : &ENV_B;

        double t = 0.0;
        long long step_count = 0;
        long long next_sample = 0;
        file << i << '\t' << std::setprecision(8) << t << '\t' << state.logy << '\n';

        bool dead = false;
        while (t < t_max && !dead)
        {
            double dwell_end = std::min(t + dwell(rng), t_max);
            while (t < dwell_end)
            {
                double step = std::min(dt, dwell_end - t);
                rk4_step(*env, state, step);
                t += step;
                ++step_count;
                if (state.logy <= log_y_ext)
                {
                    // record the extinction point and stop this trajectory
                    file << i << '\t' << t << '\t' << log_y_ext << '\n';
                    dead = true;
                    break;
                }
                if (step_count >= next_sample)
                {
                    file << i << '\t' << t << '\t' << state.logy << '\n';
                    next_sample += static_cast<long long>(sample_every);
                }
            }
            if (dead)
                break;
            env = (env == &ENV_A) ? &ENV_B : &ENV_A;
        }
    }

    file.close();
    std::cout << "Saved " << out_path.string() << " | alpha=" << alpha << "\n";
    return 0;
}
