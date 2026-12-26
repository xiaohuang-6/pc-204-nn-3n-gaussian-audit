// Portable ISO C++17 repair and replay engine for PC-204.
// Replaces non-portable <bits/stdc++.h>, unguarded argv indexing, M_PI,
// shadowed loop counter n, unused variables/dead branches, setprecision(11)
// truncation, and the dimensionally mixed diagnostic D = 3*(q - p) + q^2.
//
// Compile (strictly portable):
//   g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror solve_fixed.cpp -o solve_fixed
// Optional OpenMP acceleration for full 32,768-row midpoint replay:
//   g++ -O3 -std=c++17 -fopenmp -Wall -Wextra -Wpedantic -Werror solve_fixed.cpp -o solve_fixed

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;
constexpr double kPi32 = 5.568327996831707845284817982118835702;   // pi^(3/2)
constexpr double kPi3 = 31.006276680299820175476315067101395202;   // pi^3
constexpr double kPi92 = 172.65310397848367666113950317976938603;  // pi^(9/2)
constexpr double kCutoffR = 12.0;
constexpr double kDefaultMassScale = 76.0;
constexpr int kDefaultA = 3;
constexpr int kDefaultRows = 8192;
constexpr int kDefaultGrid = 65536;
constexpr int kProblemId = 204;

inline double sq(double x) noexcept { return x * x; }

inline double exact_pair_density(double b, double r0) noexcept {
    const double s = b * b + r0 * r0;
    return 1.0 / (kPi32 * s * std::sqrt(s));
}

// Exact correlated 3-nucleon harmonic-oscillator contact expectation
// <g_{r0}(r_12) g_{r0}(r_23)> matched to pair variance <r_12^2> = (3/2) b^2.
inline double exact_corr_triplet(double b, double r0) noexcept {
    const double b2 = b * b;
    const double r02 = r0 * r0;
    const double det = (0.5 * b2 + r02) * (1.5 * b2 + r02);
    return 1.0 / (kPi3 * det * std::sqrt(det));
}

// Exact symmetric 3-pair expectation <g_{r0}(r_12) g_{r0}(r_23) g_{r0}(r_31)>.
// Carries the redundant-constraint factor r0^(-3) from r_12 + r_23 + r_31 = 0.
inline double exact_three_pair(double b, double r0) noexcept {
    const double s = 1.5 * b * b + r0 * r0;
    return 1.0 / (kPi92 * r0 * r0 * r0 * s * s * s);
}

// Exact truncated Gaussian radial moment I(a, R) = int_0^R r^2 exp(-r^2/a^2) dr.
inline double exact_trunc_norm(double a, double R) noexcept {
    const double x = R / a;
    const double tail = 0.5 * a * a * R * std::exp(-x * x);
    return 0.25 * std::sqrt(kPi) * a * a * a * std::erf(x) - tail;
}

// Exact finite-R pair density p_R(b, r0) = int_0^R w g / int_0^R w.
inline double exact_pair_finite_R(double b, double r0, double R) noexcept {
    const double bbar = 1.0 / std::sqrt(1.0 / (b * b) + 1.0 / (r0 * r0));
    const double num = exact_trunc_norm(bbar, R) / (kPi32 * r0 * r0 * r0);
    const double den = exact_trunc_norm(b, R);
    return num / den;
}

struct MidpointResult {
    double p = 0.0;
    double q = 0.0;
    double z_sep = 0.0;
    double D = 0.0;
};

// Reproduces the exact arithmetic order of archived solve.cpp for id==204.
MidpointResult eval_archive_midpoint(double b, double r0, double c, int grid_n, double R) noexcept {
    double p = 0.0, q = 0.0, d = 0.0, n = 0.0;
    const double b_eff = b * (1.0 + 0.06 * c);
    const double k_norm = 1.0 / (std::pow(kPi, 1.5) * std::pow(r0, 3.0));
    for (int j = 0; j < grid_n; ++j) {
        const double r = R * (static_cast<double>(j) + 0.5) / static_cast<double>(grid_n);
        const double w = r * r * std::exp(-sq(r / b));
        const double f = std::exp(sq(r / b) - sq(r / b_eff));
        const double k = std::exp(-sq(r / r0)) * k_norm;
        n += w;
        d += w * f;
        p += w * k;
        q += w * f * k;
    }
    p /= n;
    q /= d;
    const double z = q * q;
    const double D = 3.0 * (q - p) + z;
    return {p, q, z, D};
}

// Reproduces the exact RNG stream of archived solve.cpp for id==204.
struct RowParams {
    int A;
    double b;
    double r0;
    double c;
};

RowParams sample_row(int id, int task, int i, bool use_mass_factor) {
    const uint64_t seed = (static_cast<uint64_t>(id) << 32)
                        + (static_cast<uint64_t>(task) << 24)
                        + static_cast<uint64_t>(i);
    std::mt19937_64 gen(seed);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    const double u0 = uni(gen);
    const double scale = use_mass_factor ? std::pow(static_cast<double>(kDefaultA) / kDefaultMassScale, 0.08) : 1.0;
    const double b = (1.2 + 1.1 * u0) * scale;
    const double r0 = 0.3 + 0.16 * static_cast<double>(task);
    const double c = uni(gen);
    return {kDefaultA, b, r0, c};
}

int parse_int(const char* s, const char* name) {
    if (!s || *s == '\0') {
        throw std::invalid_argument(std::string("Empty integer argument for ") + name);
    }
    char* end = nullptr;
    const long val = std::strtol(s, &end, 10);
    if (end == s || *end != '\0' || val < 0 || val > 100000000L) {
        throw std::invalid_argument(std::string("Invalid integer for ") + name + ": " + s);
    }
    return static_cast<int>(val);
}

void write_exact_task(int task, int nrows, const std::string& out_path, bool use_mass_factor) {
    std::ofstream out(out_path);
    if (!out) {
        throw std::runtime_error("Failed to open output file: " + out_path);
    }
    out << std::setprecision(17);
    out << "{\"pc\":" << kProblemId
        << ",\"task\":" << task
        << ",\"mode\":\"exact\""
        << ",\"mass_factor\":" << (use_mass_factor ? "true" : "false")
        << ",\"columns\":[\"A\",\"width\",\"range\",\"nuisance\",\"p_exact\",\"q_exact\",\"z_sep_exact\",\"D_arch_exact\",\"p_R12\",\"q_R12\",\"z_corr_exact\",\"z_3pair_exact\",\"D_dimless_b\"]"
        << ",\"rows\":[";
    for (int i = 0; i < nrows; ++i) {
        if (i > 0) out << ',';
        const RowParams rp = sample_row(kProblemId, task, i, use_mass_factor);
        const double b_eff = rp.b * (1.0 + 0.06 * rp.c);
        const double p = exact_pair_density(rp.b, rp.r0);
        const double q = exact_pair_density(b_eff, rp.r0);
        const double z_sep = q * q;
        const double D_arch = 3.0 * (q - p) + z_sep;
        const double p_R = exact_pair_finite_R(rp.b, rp.r0, kCutoffR);
        const double q_R = exact_pair_finite_R(b_eff, rp.r0, kCutoffR);
        const double z_corr = exact_corr_triplet(b_eff, rp.r0);
        const double z_3pair = exact_three_pair(b_eff, rp.r0);
        const double b3 = rp.b * rp.b * rp.b;
        const double D_dimless = 3.0 * (q - p) * b3 + z_corr * b3 * b3;
        out << '[' << rp.A << ',' << rp.b << ',' << rp.r0 << ',' << rp.c
            << ',' << p << ',' << q << ',' << z_sep << ',' << D_arch
            << ',' << p_R << ',' << q_R << ',' << z_corr << ',' << z_3pair
            << ',' << D_dimless << ']';
    }
    out << "]}\n";
}

void write_replay_task(int task, int nrows, int grid_n, const std::string& out_path, int precision) {
    std::vector<std::string> rows(static_cast<std::size_t>(nrows));
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 64)
#endif
    for (int i = 0; i < nrows; ++i) {
        const RowParams rp = sample_row(kProblemId, task, i, true);
        const MidpointResult mr = eval_archive_midpoint(rp.b, rp.r0, rp.c, grid_n, kCutoffR);
        std::ostringstream ss;
        ss << std::setprecision(precision)
           << '[' << rp.A << ',' << rp.b << ',' << rp.r0 << ',' << rp.c
           << ',' << mr.p << ',' << mr.q << ',' << mr.z_sep << ',' << mr.D << ']';
        rows[static_cast<std::size_t>(i)] = ss.str();
    }
    std::ofstream out(out_path);
    if (!out) {
        throw std::runtime_error("Failed to open output file: " + out_path);
    }
    out << "{\"pc\":" << kProblemId
        << ",\"task\":" << task
        << ",\"mode\":\"replay\""
        << ",\"grid\":" << grid_n
        << ",\"precision\":" << precision
        << ",\"columns\":[\"A\",\"width\",\"range\",\"nuisance\",\"pair_value\",\"corrected_value\",\"short_value\",\"diagnostic\"]"
        << ",\"rows\":[";
    for (int i = 0; i < nrows; ++i) {
        if (i > 0) out << ',';
        out << rows[static_cast<std::size_t>(i)];
    }
    out << "]}\n";
}

void write_convergence_json(const std::string& out_path) {
    // Representative worst-case (smallest r0=0.30, smallest b=0.9267) and largest b_eff=1.8828.
    struct Case { const char* name; double b; double r0; double c; };
    const Case cases[] = {
        {"min_b_r030", 1.2 * std::pow(3.0 / 76.0, 0.08), 0.30, 0.0},
        {"max_b_c1_r030", 2.3 * std::pow(3.0 / 76.0, 0.08), 0.30, 1.0},
        {"mid_b_r046", 1.75 * std::pow(3.0 / 76.0, 0.08), 0.46, 0.5},
        {"max_b_c1_r078", 2.3 * std::pow(3.0 / 76.0, 0.08), 0.78, 1.0},
    };
    const int grids[] = {32, 64, 128, 256, 512, 1024, 4096, 16384, 65536};
    const double cutoffs[] = {6.0, 8.0, 10.0, 12.0, 16.0, 20.0};

    std::ofstream out(out_path);
    if (!out) {
        throw std::runtime_error("Failed to open output file: " + out_path);
    }
    out << std::setprecision(17);
    out << "{\"cases\":[";
    for (std::size_t ci = 0; ci < sizeof(cases) / sizeof(cases[0]); ++ci) {
        if (ci > 0) out << ',';
        const auto& cs = cases[ci];
        const double b_eff = cs.b * (1.0 + 0.06 * cs.c);
        const double p_ex = exact_pair_density(cs.b, cs.r0);
        const double q_ex = exact_pair_density(b_eff, cs.r0);
        const double z_ex = q_ex * q_ex;
        const double D_ex = 3.0 * (q_ex - p_ex) + z_ex;
        out << "{\"name\":\"" << cs.name << "\""
            << ",\"b\":" << cs.b << ",\"r0\":" << cs.r0 << ",\"c\":" << cs.c
            << ",\"p_exact\":" << p_ex << ",\"q_exact\":" << q_ex
            << ",\"grid_sweep\":[";
        for (std::size_t gi = 0; gi < sizeof(grids) / sizeof(grids[0]); ++gi) {
            if (gi > 0) out << ',';
            const MidpointResult mr = eval_archive_midpoint(cs.b, cs.r0, cs.c, grids[gi], kCutoffR);
            out << "{\"N\":" << grids[gi]
                << ",\"p_err\":" << std::abs(mr.p - p_ex)
                << ",\"q_err\":" << std::abs(mr.q - q_ex)
                << ",\"z_err\":" << std::abs(mr.z_sep - z_ex)
                << ",\"D_err\":" << std::abs(mr.D - D_ex) << '}';
        }
        out << "],\"cutoff_sweep\":[";
        for (std::size_t ri = 0; ri < sizeof(cutoffs) / sizeof(cutoffs[0]); ++ri) {
            if (ri > 0) out << ',';
            const double p_r = exact_pair_finite_R(cs.b, cs.r0, cutoffs[ri]);
            const double q_r = exact_pair_finite_R(b_eff, cs.r0, cutoffs[ri]);
            out << "{\"R\":" << cutoffs[ri]
                << ",\"p_trunc_err\":" << std::abs(p_r - p_ex)
                << ",\"q_trunc_err\":" << std::abs(q_r - q_ex) << '}';
        }
        out << "]}";
    }
    out << "]}\n";
}

}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc < 2) {
            std::cerr << "Usage:\n"
                      << "  " << (argc > 0 ? argv[0] : "solve_fixed") << " --exact <task> <nrows> <out.json> [mass_factor:0|1]\n"
                      << "  " << (argc > 0 ? argv[0] : "solve_fixed") << " --replay <task> <nrows> <gridN> <out.json> [precision]\n"
                      << "  " << (argc > 0 ? argv[0] : "solve_fixed") << " --convergence <out.json>\n";
            return 2;
        }
        const std::string mode(argv[1]);
        if (mode == "--exact") {
            if (argc != 5 && argc != 6) {
                throw std::invalid_argument("--exact expects 3 or 4 arguments");
            }
            const int task = parse_int(argv[2], "task");
            if (task < 0 || task > 3) throw std::invalid_argument("task must be in [0,3]");
            const int nrows = parse_int(argv[3], "nrows");
            const bool mf = (argc == 6) ? (parse_int(argv[5], "mass_factor") != 0) : true;
            write_exact_task(task, nrows, argv[4], mf);
            return 0;
        }
        if (mode == "--replay") {
            if (argc != 6 && argc != 7) {
                throw std::invalid_argument("--replay expects 4 or 5 arguments");
            }
            const int task = parse_int(argv[2], "task");
            if (task < 0 || task > 3) throw std::invalid_argument("task must be in [0,3]");
            const int nrows = parse_int(argv[3], "nrows");
            const int grid_n = parse_int(argv[4], "gridN");
            if (grid_n < 1) throw std::invalid_argument("gridN must be >= 1");
            const int prec = (argc == 7) ? parse_int(argv[6], "precision") : 11;
            if (prec < 1 || prec > 17) throw std::invalid_argument("precision must be in [1,17]");
            write_replay_task(task, nrows, grid_n, argv[5], prec);
            return 0;
        }
        if (mode == "--convergence") {
            if (argc != 3) {
                throw std::invalid_argument("--convergence expects 1 argument");
            }
            write_convergence_json(argv[2]);
            return 0;
        }
        throw std::invalid_argument("Unknown mode: " + mode);
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << '\n';
        return 1;
    }
}
