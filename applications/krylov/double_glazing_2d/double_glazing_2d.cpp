// double_glazing_2d: how does heat cross the air between two window panes, and
// which of the eight nonsymmetric Krylov solvers gets there?
//
// -eps lap u + w . grad u = 0 with a recirculating wind w, solved with the method
// and arithmetic of your choice (epic #55, docs/applications/double-glazing-2d.md).
// Without arguments it solves the standard case with GMRES(30) and ILU(0) in
// double. `double_glazing_2d --help` lists the options.
//
// The studies are the epic's test cases, as CSV on stdout:
//
//   order         a known solution, for the first-order upwind scheme
//   peclet        diffusion 1/10 to 1/2000 against the solvers
//   solvers       the eight solvers without, with a diagonal and with ILU(0)
//   restart       GMRES(m) for m = 5 to 100
//   accumulators  naive or in a quire, separately in A x and in the dots
//   precond       ILU(0) factored and applied in 8 to 48 bits
//   flexible      GMRES with the preconditioner on the left, on the right, and flexible
//   grids         how many bits ILU(0) and the whole solve need as the grid is refined
//   cost          run time predicted by the cost model, and measured
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <future>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

#include <sw/mp_iterative/benchmark/accumulator_choice.hpp>
#include <sw/mp_iterative/benchmark/calibration.hpp>
#include <sw/mp_iterative/benchmark/command_line.hpp>
#include <sw/mp_iterative/benchmark/nonsymmetric_solvers.hpp>
#include <sw/mp_iterative/benchmark/output_files.hpp>
#include <universal/number/cfloat/cfloat.hpp>
#include <universal/number/posit/posit.hpp>
#include <universal/number/takum/takum.hpp>

namespace {

using namespace sw::mp_iterative;
using namespace sw::mp_iterative::benchmark;

constexpr const char* usage = R"(usage: double_glazing_2d [--option value]...

problem    --grid 48            cells per side
           --eps 0.005          diffusion
           --wind 1             speed of the vortex
solve      --solver gmres       gmres, bicg, cgs, bicgstab, bicgstab_ell, idr_s, qmr, tfqmr
                                and gmres_right, fgmres (flexible)
           --param N            restart of these three gmres (30), ell of bicgstab_ell (4), s of idr_s (4)
           --precond ilu0       none, jacobi, ilu0
           --precond-type T     factor and apply the preconditioner in T, inside a solve in
                                double: also posit<6,2>, posit<8,2>, posit<12,2>,
                                posit<16,2>, posit<20,2>, posit<24,2>, posit<32,2>,
                                posit<40,2>, posit<48,2>, cfloat<16,5>, cfloat<24,8>,
                                takum<16>, takum<24>
           --precond-apply double  apply ILU(0) in double, only factor it in --precond-type
           --type double        double, float, cfloat<40,8>, cfloat<48,11>,
                                posit<32,2>, posit<40,2>, posit<48,2>, takum<48>
           --matvec naive       naive, fma, quire: how A x is summed
           --dot naive          the same for the dot products
           --rtol 1e-8          relative residual to stop at
           --max-iterations 5000
output     --trace FILE         CSV of about --samples iterations, one solve each
                                without a tolerance, up to --max-iterations
           --iterates FILE      CSV without a header: -1 and the reference solution,
                                then the same iterations and their temperatures
           --samples 60
           --study NAME         order, peclet, solvers, restart, accumulators, precond, grids,
                                flexible, cost; --solver, --type, --precond-type and --grid
                                narrow a study that covers several
           --repeats 9          runs of each case of accumulators, precond, grids
                                and flexible, a thread each
)";

/// Calls f.template operator()<T>() for the type called `name`.
template <typename F>
auto with_type(const std::string& name, F f) {
    using namespace sw::universal;
    if (name == "double") return f.template operator()<double>();
    if (name == "float") return f.template operator()<float>();
    if (name == "cfloat<40,8>") return f.template operator()<cfloat<40, 8, std::uint32_t, true>>();
    if (name == "cfloat<48,11>") return f.template operator()<cfloat<48, 11, std::uint32_t, true>>();
    if (name == "posit<32,2>") return f.template operator()<posit<32, 2>>();
    if (name == "posit<40,2>") return f.template operator()<posit<40, 2>>();
    if (name == "posit<48,2>") return f.template operator()<posit<48, 2>>();
    if (name == "takum<48>") return f.template operator()<takum<48>>();
    throw std::invalid_argument("unknown type: " + name);
}

/// The same for the preconditioner's type.
template <typename F>
auto with_precond_type(const std::string& name, F f) {
    using namespace sw::universal;
    if (name == "double") return f.template operator()<double>();
    if (name == "float") return f.template operator()<float>();
    if (name == "posit<6,2>") return f.template operator()<posit<6, 2>>();
    if (name == "posit<8,2>") return f.template operator()<posit<8, 2>>();
    if (name == "posit<12,2>") return f.template operator()<posit<12, 2>>();
    if (name == "posit<16,2>") return f.template operator()<posit<16, 2>>();
    if (name == "posit<20,2>") return f.template operator()<posit<20, 2>>();
    if (name == "posit<24,2>") return f.template operator()<posit<24, 2>>();
    if (name == "cfloat<16,5>") return f.template operator()<cfloat<16, 5, std::uint16_t, true>>();
    if (name == "cfloat<24,8>") return f.template operator()<cfloat<24, 8, std::uint32_t, true>>();
    if (name == "posit<32,2>") return f.template operator()<posit<32, 2>>();
    if (name == "posit<40,2>") return f.template operator()<posit<40, 2>>();
    if (name == "posit<48,2>") return f.template operator()<posit<48, 2>>();
    if (name == "takum<16>") return f.template operator()<takum<16>>();
    if (name == "takum<24>") return f.template operator()<takum<24>>();
    throw std::invalid_argument("unknown preconditioner type: " + name);
}

struct solver_choice { krylov_method method; int param; };

const std::vector<std::string> all_solvers{"gmres", "bicg", "cgs", "bicgstab", "bicgstab_ell", "idr_s", "qmr", "tfqmr"};

/// `param` 0 stands for the usual one.
solver_choice solver_from(const std::string& name, int param = 0) {
    const auto with = [&](krylov_method m, int usual) { return solver_choice{m, param == 0 ? usual : param}; };
    if (name == "gmres") return with(krylov_method::gmres, 30);
    if (name == "gmres_right") return with(krylov_method::gmres_right, 30);
    if (name == "fgmres") return with(krylov_method::fgmres, 30);
    if (name == "bicgstab_ell") return with(krylov_method::bicgstab_ell, 4);
    if (name == "idr_s") return with(krylov_method::idr_s, 4);
    if (param != 0) throw std::invalid_argument("--param: only gmres, gmres_right, fgmres, bicgstab_ell and idr_s have one");
    if (name == "bicg") return {krylov_method::bicg, 0};
    if (name == "cgs") return {krylov_method::cgs, 0};
    if (name == "bicgstab") return {krylov_method::bicgstab, 0};
    if (name == "qmr") return {krylov_method::qmr, 0};
    if (name == "tfqmr") return {krylov_method::tfqmr, 0};
    throw std::invalid_argument("unknown solver: " + name);
}

struct solve_options : nonsymmetric_options {
    precond pc = precond::ilu0;
    std::string pc_type{};   ///< of the preconditioner; empty for the type of the solve
    bool pc_applied_in_double = false;   ///< only ILU(0)'s factors are in pc_type
};

void choose(solve_options& o, const solver_choice& s) { o.method = s.method; o.param = s.param; }

/// "150", or "no" when the solve stopped without converging.
std::string iterations(const solve_outcome& o) { return o.error_code == 0 ? std::to_string(o.iterations) : "no"; }

template <typename T>
std::unique_ptr<const any_precond<T>> precond_for(const application_problem& p, const solve_options& o) {
    if (o.pc_type.empty() || o.pc == precond::none) return make_precond<T>(p, o.pc);
    if constexpr (std::is_same_v<T, double>)
        return with_precond_type(o.pc_type, [&]<typename P>() -> std::unique_ptr<const any_precond<T>> {
            if (o.pc_applied_in_double) return std::make_unique<ilu0_applied_in_double<P>>(p.A);
            return make_precond<T, P>(p, o.pc);
        });
    else throw std::invalid_argument("--precond-type needs a solve in double");
}

nonsymmetric_outcome solve(const application_problem& p, const solve_options& o, const std::string& type = "double",
                           const std::string& matvec = "naive", const std::string& dot = "naive") {
    return with_type(type, [&]<typename T>() {
        const auto M = precond_for<T>(p, o);
        const auto op = [&](const mtl::mat::compressed2D<T>& A) {
            return with_accumulator<T>(matvec, [&]<typename Acc>() { return chosen_operator<T>::template with<Acc>(A); });
        };
        return with_accumulator<T>(dot, [&]<typename DotAcc>() { return solve_nonsymmetric<T, DotAcc>(p, o, op, *M); });
    });
}

bool has_accumulator(const std::string& type, const std::string& name) {
    return with_type(type, [&]<typename T>() { return accumulator_exists<T>(name); });
}

/// Products with A or its transpose in `n` iterations.
long products(const nonsymmetric_options& s, int n) { return std::lround(n * kernels_per_iteration(s.method, s.param).matvecs); }

/// The solvers a study covers: `usual`, or the one asked for.
std::vector<std::string> study_solvers(const std::string& only, std::vector<std::string> usual) {
    return only.empty() ? std::move(usual) : std::vector{only};
}

// u = exp(x) cos(y), which has no Laplacian: the source is what the wind carries.
void study_order(solve_options o) {
    std::printf("grid,unknowns,max_error,order\n");
    o.rtol = 1e-11;
    double previous = 0;
    for (const std::size_t m : {16, 32, 64, 128}) {
        double_glazing_params s{.eps = 0.1};
        s.wall = [](double x, double y) { return std::exp(x) * std::cos(y); };
        s.source = [](double x, double y) {
            return std::exp(x) * (2 * y * (1 - x * x) * std::cos(y) + 2 * x * (1 - y * y) * std::sin(y));
        };
        const auto p = double_glazing_2d(m, s);
        const auto r = solve(p, o);
        if (r.error_code != 0) throw std::runtime_error("no convergence on the grid of " + std::to_string(m));
        double e = 0;
        for (std::size_t j = 0; j < m; ++j)
            for (std::size_t i = 0; i < m; ++i)
                e = std::max(e, std::abs(r.x[j * m + i] - s.wall(-1 + (2 * i + 1.0) / m, -1 + (2 * j + 1.0) / m)));
        std::printf("%zu,%zu,%.3e,", m, p.n(), e);
        if (previous > 0) std::printf("%.2f", std::log2(previous / e));
        std::printf("\n");
        previous = e;
    }
}

void print_solve(const std::string& name, const nonsymmetric_options& s, const nonsymmetric_outcome& r) {
    std::printf("%s,%s,%ld,%.2e,%.2e,%.4f\n", name.c_str(), iterations(r).c_str(), products(s, r.iterations), r.residual, r.peak, r.seconds);
    std::fflush(stdout);
}

void study_peclet(std::size_t m, double_glazing_params s, solve_options o, const std::string& only) {
    std::printf("eps,cell_peclet,solver,iterations,products,residual,peak_residual,seconds\n");
    for (const double inverse : {10, 50, 200, 500, 1000, 2000}) {
        s.eps = 1 / inverse;
        const auto p = double_glazing_2d(m, s);
        for (const auto& name : study_solvers(only, all_solvers)) {
            if (only.empty()) choose(o, solver_from(name));
            std::printf("1/%.0f,%.3g,", inverse, 2 * std::abs(s.wind) * (2.0 / m) / s.eps);   // |w| is at most 2
            print_solve(name, o, solve(p, o));
        }
    }
}

void study_robustness(const application_problem& p, solve_options o, const std::string& only) {
    std::printf("precond,solver,iterations,products,residual,peak_residual,seconds\n");
    for (const precond pc : {precond::none, precond::jacobi, precond::ilu0})
        for (const auto& name : study_solvers(only, all_solvers)) {
            o.pc = pc;
            if (only.empty()) choose(o, solver_from(name));
            std::printf("%s,", precond_name(pc));
            print_solve(name, o, solve(p, o));
        }
}

void study_restart(const application_problem& p, solve_options o) {
    std::printf("restart,iterations,products,dots,vectors_stored,residual,seconds\n");
    for (const int m : {5, 10, 20, 30, 50, 75, 100, 200}) {
        choose(o, {krylov_method::gmres, m});
        const auto r = solve(p, o);
        // Arnoldi step j of a cycle orthogonalizes against j vectors.
        const long cycles = r.iterations / m, rest = r.iterations % m;
        const long dots = cycles * (static_cast<long>(m) * (m + 1) / 2) + rest * (rest + 1) / 2;
        std::printf("%d,%s,%ld,%ld,%d,%.2e,%.4f\n", m, iterations(r).c_str(), products(o, r.iterations), dots, m + 1, r.residual, r.seconds);
        std::fflush(stdout);
    }
}

/// Double's iterations to the tolerance, which set the limits of the other types.
int baseline_iterations(const application_problem& p, const solve_options& o) {
    const auto r = solve(p, o);
    if (r.error_code != 0) throw std::runtime_error("double did not converge in " + std::to_string(r.iterations) + " iterations: raise --max-iterations");
    return r.iterations;
}

/// The same problem `repeats` times, with winds that differ by parts in 1e9.
/// One run says little about the solvers with a shadow sequence: a different
/// rounding error sends them down another path.
std::vector<application_problem> variations(std::size_t m, double_glazing_params s, int repeats) {
    std::vector<application_problem> out;
    const double wind = s.wind;
    for (int k = 0; k < repeats; ++k) {
        s.wind = wind * (1 + 1e-9 * k);
        out.push_back(double_glazing_2d(m, s));
    }
    return out;
}

/// Prints how many runs converged, the median iterations of those, the median
/// residual of all, and the largest residual on the way. A thread per run.
/// "Converged" is the solver's own test, in its type; the residual is recomputed
/// for the double system, so it can lie a little above the tolerance.
void print_repeated(const std::vector<application_problem>& problems, const solve_options& o, const std::string& type,
                    const std::string& matvec, const std::string& dot) {
    std::vector<std::future<nonsymmetric_outcome>> runs;
    for (const auto& p : problems) runs.push_back(std::async(std::launch::async, [&] { return solve(p, o, type, matvec, dot); }));
    std::vector<int> counts;
    std::vector<double> residuals;
    double peak = 0;
    for (auto& run : runs) {
        const auto r = run.get();
        if (r.error_code == 0) counts.push_back(r.iterations);
        residuals.push_back(std::isnan(r.residual) ? std::numeric_limits<double>::infinity() : r.residual);
        peak = std::max(peak, r.peak);
    }
    std::sort(counts.begin(), counts.end());
    std::sort(residuals.begin(), residuals.end());
    std::printf("%zu,%zu,%s,%.2e,%.2e\n", problems.size(), counts.size(),
                counts.empty() ? "" : std::to_string(counts[(counts.size() - 1) / 2]).c_str(), residuals[(residuals.size() - 1) / 2], peak);
    std::fflush(stdout);
}

// At most 3 times double's iterations.
void study_accumulators(const std::vector<application_problem>& problems, solve_options o, const std::string& only_type,
                        const std::string& only_solver) {
    const auto types = !only_type.empty() ? std::vector{only_type}
                                          : std::vector<std::string>{"posit<32,2>", "cfloat<40,8>", "posit<40,2>", "posit<48,2>"};
    std::printf("solver,type,matvec,dot,runs,converged,median,median_residual,largest_peak\n");
    for (const auto& name : study_solvers(only_solver, {"bicg", "cgs", "bicgstab"})) {
        if (only_solver.empty()) choose(o, solver_from(name));
        auto limited = o;
        limited.max_iterations = 3 * baseline_iterations(problems[0], o);
        for (const auto& type : types)
            for (const std::string matvec : {"naive", "quire"})
                for (const std::string dot : {"naive", "quire"}) {
                    if (!has_accumulator(type, matvec) || !has_accumulator(type, dot)) continue;
                    std::printf("%s,\"%s\",%s,%s,", name.c_str(), type.c_str(), matvec.c_str(), dot.c_str());
                    print_repeated(problems, limited, type, matvec, dot);
                }
    }
}

// At most 5 times the iterations with the preconditioner in double.
void study_precond(const std::vector<application_problem>& problems, solve_options o, const std::string& only_type,
                   const std::string& only_solver) {
    const auto types = !only_type.empty() ? std::vector{only_type}
                                          : std::vector<std::string>{"posit<8,2>", "posit<12,2>", "posit<16,2>", "cfloat<16,5>", "takum<16>",
                                                                     "posit<20,2>", "posit<24,2>", "cfloat<24,8>", "takum<24>", "float",
                                                                     "posit<32,2>", "posit<40,2>", "posit<48,2>", "double"};
    std::printf("solver,precond_type,runs,converged,median,median_residual,largest_peak\n");
    for (const auto& name : study_solvers(only_solver, all_solvers)) {
        if (only_solver.empty()) choose(o, solver_from(name));
        auto limited = o;
        limited.max_iterations = 5 * baseline_iterations(problems[0], o);
        for (const auto& type : types) {
            limited.pc_type = type;
            std::printf("%s,\"%s\",", name.c_str(), type.c_str());
            print_repeated(problems, limited, "double", "naive", "naive");
        }
    }
}

// The same GMRES three times: only where the preconditioner stands differs, and what
// is made of a rounded one. At most --max-iterations.
void study_flexible(const std::vector<std::size_t>& grids, const double_glazing_params& s, int repeats, solve_options o,
                    const std::vector<int>& restarts, const std::string& only_precond, const std::string& only_solver) {
    const auto types = only_precond.empty() ? std::vector<std::string>{"posit<6,2>", "posit<8,2>", "posit<12,2>", "posit<16,2>", "double"}
                                            : std::vector{only_precond};
    std::printf("grid,unknowns,restart,precond_type,applied_in,solver,runs,converged,median,median_residual,largest_peak\n");
    for (const std::size_t m : grids) {
        const auto problems = variations(m, s, repeats);
        for (const int restart : restarts)
            for (const auto& type : types)
                for (const bool in_double : {false, true}) {
                    if (in_double && type == "double") continue;
                    for (const auto& name : study_solvers(only_solver, {"gmres", "gmres_right", "fgmres"})) {
                        choose(o, solver_from(name, restart));
                        o.pc_type = type;
                        o.pc_applied_in_double = in_double;
                        std::printf("%zu,%zu,%d,\"%s\",\"%s\",%s,", m, problems[0].n(), restart, type.c_str(),
                                    in_double ? "double" : type.c_str(), name.c_str());
                        print_repeated(problems, o, "double", "naive", "naive");
                    }
                }
    }
}

// First ILU(0) in fewer bits inside a solve in double, then the whole solve in the
// type. At most 5 times the iterations of double throughout.
void study_grids(const std::vector<std::size_t>& grids, const double_glazing_params& s, int repeats, solve_options o,
                 const std::string& only_precond, const std::string& only_type, const std::string& only_solver) {
    using names = std::vector<std::string>;
    const bool all = only_precond.empty() && only_type.empty();
    const names preconds = all ? names{"posit<8,2>", "posit<12,2>", "posit<16,2>", "posit<20,2>", "posit<24,2>", "posit<32,2>", "double"}
                         : only_precond.empty() ? names{} : names{only_precond};
    const names types = all ? names{"float", "posit<32,2>", "cfloat<40,8>", "posit<40,2>", "posit<48,2>"}
                      : only_type.empty() ? names{} : names{only_type};
    std::printf("grid,unknowns,solver,double_iterations,precond_type,solve_type,runs,converged,median,median_residual,largest_peak\n");
    for (const std::size_t m : grids) {
        const auto problems = variations(m, s, repeats);
        for (const auto& name : study_solvers(only_solver, {"gmres", "idr_s", "bicgstab"})) {
            if (only_solver.empty()) choose(o, solver_from(name));
            const int base = baseline_iterations(problems[0], o);
            auto limited = o;
            limited.max_iterations = 5 * base;
            const auto run = [&](const std::string& precond_type, const std::string& type) {
                limited.pc_type = type == "double" ? precond_type : "";
                std::printf("%zu,%zu,%s,%d,\"%s\",\"%s\",", m, problems[0].n(), name.c_str(), base, precond_type.c_str(), type.c_str());
                print_repeated(problems, limited, type, "naive", "naive");
            };
            for (const auto& t : preconds) run(t, "double");
            for (const auto& t : types) run(t, t);
        }
    }
}

// The estimate uses double's iteration count, the operations of an iteration and
// the speed of the arithmetic, measured just now. time_ratio compares equal
// iterations: measured time over the model's.
void study_cost(const std::vector<std::size_t>& grids, const double_glazing_params& s, const solve_options& o, const std::string& only) {
    std::printf("grid,unknowns,type,accumulation,double_iterations,iterations,residual,estimated_seconds,seconds,time_ratio\n");
    const auto types = only.empty() ? std::vector<std::string>{"posit<40,2>", "cfloat<48,11>", "posit<48,2>", "takum<48>"} : std::vector{only};
    for (const std::size_t m : grids) {
        const auto p = double_glazing_2d(m, s);
        const int base = baseline_iterations(p, o);
        auto limited = o;
        limited.max_iterations = std::max(1, 3 * base / 2);
        for (const auto& type : types) {
            const auto rates = with_type(type, []<typename T>() { return calibrate<T, typename exact_accumulator<T>::type>(); });
            for (const std::string sums : {"naive", "quire"}) {
                if (!has_accumulator(type, sums)) continue;
                const double each = predict_seconds(krylov_iteration_cost(o.method, o.param, shape_of(p), o.pc, sums == "quire"), rates);
                const auto r = solve(p, limited, type, sums, sums);
                std::printf("%zu,%zu,\"%s\",%s,%d,%s,%.2e,%.3g,%.3g,%.2f\n", m, p.n(), type.c_str(), sums.c_str(), base,
                            iterations(r).c_str(), r.residual, base * each, r.seconds, r.seconds / (r.iterations * each));
                std::fflush(stdout);
            }
        }
    }
}

// Most of the solvers do not hold their iterate in x, or not between restarts, so
// each sample is a solve of its own, stopped at that iteration. Up to half the
// hardware threads solve, a sample each, as long as their vectors fit in 2 GB.
void write_samples(output_files& out, const application_problem& p, solve_options o, const std::string& type,
                   const std::string& matvec, const std::string& dot, int samples, const std::vector<double>& reference) {
    int written = -1;
    const auto write = [&](int k, double residual, const std::vector<double>& x) {
        if (k <= written) return;   // a solve that broke down where the one before it was stopped
        written = k;
        if (out.trace.is_open()) out.trace << k << ',' << products(o, k) << ',' << residual << ',' << forward_error(p, x, reference) << '\n';
        out.iterate(k, x);
    };
    if (out.trace.is_open()) out.trace << "iteration,products,true_residual,forward_error\n";
    out.iterate(-1, reference);
    write(0, 1, std::vector<double>(p.n(), 0.0));

    std::vector<int> stops;
    for (int i = 1; i <= samples; ++i) {
        const int k = static_cast<int>(std::lround(static_cast<double>(o.max_iterations) * i / samples));
        if (k > (stops.empty() ? 0 : stops.back())) stops.push_back(k);
    }
    o.rtol = 1e-30;
    // A solve holds the vectors that --param counts, in three sets for idr_s and two
    // for bicgstab_ell and fgmres, and matrix, factors and work vectors that are fewer than 30
    // more, of 16 bytes an entry at most.
    const std::size_t sets = o.method == krylov_method::idr_s ? 3 : o.method == krylov_method::bicgstab_ell || o.method == krylov_method::fgmres ? 2 : 1;
    const std::size_t each = 16 * p.n() * (sets * static_cast<std::size_t>(o.param) + 30);
    const std::size_t threads = std::clamp<std::size_t>(std::thread::hardware_concurrency() / 2, 1, std::max<std::size_t>(1, 2'000'000'000 / each));
    for (std::size_t first = 0; first < stops.size(); first += threads) {
        std::vector<std::future<nonsymmetric_outcome>> runs;
        for (std::size_t i = first; i < std::min(first + threads, stops.size()); ++i)
            runs.push_back(std::async(std::launch::async, [&, limited = o, k = stops[i]]() mutable {
                limited.max_iterations = k;
                return solve(p, limited, type, matvec, dot);
            }));
        for (std::size_t i = 0; i < runs.size(); ++i) {
            const auto r = runs[i].get();
            write(r.iterations, r.residual, r.x);
            if (r.iterations < stops[first + i]) return;   // broke down
        }
    }
}

} // namespace

int main(int argc, char* argv[]) try {
    if (argc == 2 && (std::string(argv[1]) == "--help" || std::string(argv[1]) == "-h")) {
        std::fputs(usage, stdout);
        return 0;
    }
    const options cl(argc, argv, {
        {"--grid", ""}, {"--eps", "0.005"}, {"--wind", "1"}, {"--solver", ""}, {"--param", ""}, {"--precond", "ilu0"},
        {"--precond-type", ""}, {"--precond-apply", ""}, {"--type", ""}, {"--matvec", "naive"}, {"--dot", "naive"}, {"--rtol", "1e-8"},
        {"--max-iterations", "5000"}, {"--trace", ""}, {"--iterates", ""}, {"--samples", "60"}, {"--repeats", "9"}, {"--study", ""}});
    const double_glazing_params s{.eps = cl.number("--eps"), .wind = cl.number("--wind")};
    const auto m = static_cast<std::size_t>(cl.count("--grid", 2048, "48"));

    const std::string only_solver = cl.text("--solver"), solver = cl.text("--solver", "gmres");
    if (only_solver.empty() && !cl.text("--param").empty() && cl.text("--study") != "flexible")
        throw std::invalid_argument("--param needs a --solver, or the flexible study");
    solve_options o;
    choose(o, solver_from(solver, cl.text("--param").empty() ? 0 : cl.count("--param", 1000)));
    const std::string& pc = cl.text("--precond");
    if (pc == "none") o.pc = precond::none;
    else if (pc == "jacobi") o.pc = precond::jacobi;
    else if (pc == "ilu0") o.pc = precond::ilu0;
    else throw std::invalid_argument("unknown preconditioner: " + pc);
    o.rtol = cl.number("--rtol");
    if (!(o.rtol > 0)) throw std::invalid_argument("--rtol: must be positive");
    o.max_iterations = cl.count("--max-iterations", 100000000);

    const std::string only = cl.text("--type"), type = cl.text("--type", "double");
    const std::string &matvec = cl.text("--matvec"), &dot = cl.text("--dot"), &pc_type = cl.text("--precond-type");
    const std::string& study = cl.text("--study");
    const std::string& pc_apply = cl.text("--precond-apply");
    if (!pc_apply.empty() && (pc_apply != "double" || !study.empty() || pc_type.empty() || o.pc != precond::ilu0))
        throw std::invalid_argument("--precond-apply: only double, for a single solve with ilu0 in a --precond-type");
    o.pc_applied_in_double = !pc_apply.empty();
    if (study == "order") return study_order(o), 0;
    if (study == "peclet") return study_peclet(m, s, o, only_solver), 0;
    const int repeats = cl.count("--repeats", 1000);
    if (study == "accumulators") return study_accumulators(variations(m, s, repeats), o, only, only_solver), 0;
    if (study == "precond") {
        if (o.pc == precond::none) throw std::invalid_argument("the precond study needs a preconditioner");
        return study_precond(variations(m, s, repeats), o, pc_type, only_solver), 0;
    }
    if (study == "flexible") {
        if (o.pc != precond::ilu0) throw std::invalid_argument("the flexible study needs ilu0");
        if (!only_solver.empty() && !is_gmres(o.method)) throw std::invalid_argument("the flexible study is of gmres, gmres_right and fgmres");
        const auto grids = cl.text("--grid").empty() ? std::vector<std::size_t>{24, 48, 96} : std::vector{m};
        const auto restarts = cl.text("--param").empty() ? std::vector{30, 100} : std::vector{o.param};
        return study_flexible(grids, s, repeats, o, restarts, pc_type, only_solver), 0;
    }
    if (study == "grids") {
        if (o.pc == precond::none) throw std::invalid_argument("the grids study needs a preconditioner");
        const auto grids = cl.text("--grid").empty() ? std::vector<std::size_t>{24, 48, 96} : std::vector{m};
        return study_grids(grids, s, repeats, o, pc_type, only, only_solver), 0;
    }
    if (study == "cost") {
        const auto grids = cl.text("--grid").empty() ? std::vector<std::size_t>{48, 96} : std::vector{m};
        return study_cost(grids, s, o, only), 0;
    }
    const auto p = double_glazing_2d(m, s);
    if (study == "solvers") return study_robustness(p, o, only_solver), 0;
    if (study == "restart") {
        if (solver != "gmres" || !cl.text("--param").empty()) throw std::invalid_argument("the restart study is of gmres and sets its --param");
        return study_restart(p, o), 0;
    }
    if (!study.empty()) throw std::invalid_argument("unknown study: " + study);

    if (!pc_type.empty() && (type != "double" || o.pc == precond::none))
        throw std::invalid_argument("--precond-type needs a preconditioner and a solve in double");
    o.pc_type = pc_type;
    const int samples = cl.count("--samples", 100000);
    const auto r = solve(p, o, type, matvec, dot);
    const auto reference = reference_solution(p);
    output_files out(cl);   // after the solve, which refuses unknown types: a refused command keeps the files
    if (out.any()) write_samples(out, p, o, type, matvec, dot, samples, reference);
    out.close();

    double mean = 0;
    for (const double v : r.x) mean += v / static_cast<double>(p.n());
    std::printf("%zu x %zu cells, %zu unknowns, %zu matrix entries\n", m, m, p.n(), p.A.nnz());
    std::printf("%s with %s in %s, A x %s, dots %s: %s after %d iterations and %ld products with A, %.3f s\n", solver.c_str(), pc.c_str(),
                (pc_type.empty() ? type : "double, preconditioner in " + pc_type).c_str(), matvec.c_str(), dot.c_str(),
                r.error_code == 0 ? "converged" : "did not converge", r.iterations, products(o, r.iterations), r.seconds);
    std::printf("relative residual %.2e, largest on the way %.2e, error against the reference %.2e\n", r.residual, r.peak,
                forward_error(p, r.x, reference));
    std::printf("mean temperature %.4f, with the hot wall at 1 and the others at 0\n", mean);
    return r.error_code == 0 ? 0 : 3;
} catch (const std::invalid_argument& e) {
    std::fprintf(stderr, "double_glazing_2d: %s\n%s", e.what(), usage);
    return 2;
} catch (const std::exception& e) {
    std::fprintf(stderr, "double_glazing_2d: %s\n", e.what());
    return 1;
}
