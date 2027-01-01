// heat_sink_2d: how hot does the chip get, and how much arithmetic does it take
// to find out?
//
// Steady heat conduction through a die, a thermal interface, a copper base and
// fins, solved with CG in the arithmetic of your choice (epic #54,
// docs/applications/heat-sink-2d.md). Without arguments it solves the standard
// case in double. `heat_sink_2d --help` lists the options.
//
// The studies are the epic's test cases, as CSV on stdout:
//
//   order         uniform conductivity against a known solution
//   contrast      material contrast 1 to 1e6
//   solvers       Jacobi, Gauss-Seidel, SOR, steepest descent and CG
//   accumulators  naive, FMA and quire, separately in A x and in the dots
//   cost          run time predicted by the cost model, and measured
//   precond       IC(0) stored in one precision and applied in another
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <sw/mp_iterative/benchmark/command_line.hpp>
#include <sw/mp_iterative/benchmark/output_files.hpp>
#include <sw/mp_iterative/benchmark/spd_application.hpp>

namespace {

using namespace sw::mp_iterative;
using namespace sw::mp_iterative::benchmark;

constexpr const char* usage = R"(usage: heat_sink_2d [--option value]...

problem    --grid 48            cells per side
           --k-die 150  --k-interface 5  --k-sink 400  --k-air 0.026      W/mK
           --power 1e4          heat in the two hot spots, W/m^3
           --width 1            m
           --fins 5
solve      --solver cg          cg, sd (steepest descent), sor, jacobi
           --precond jacobi     none, jacobi, ic0 (cg and sd)
           --ic0-store double   the type that holds the factor of ic0, and
           --ic0-work double    the type that applies it: also posit<4,0>, posit<5,1>,
                                posit<6,1>, posit<8,1>, posit<8,2>, posit<12,2>,
                                posit<16,2>, posit<20,2>, posit<24,2>, cfloat<8,4>,
                                cfloat<16,5>, cfloat<24,8>, takum<16>, takum<24>
           --ic0-scaled yes     factor the matrix scaled to a diagonal near 1, or no
           --omega 1            of sor; 1 is Gauss-Seidel
           --type double        double, float, cfloat<40,8>, cfloat<48,11>,
                                posit<32,2>, posit<40,2>, posit<48,2>, posit<56,2>,
                                takum<48>
           --matvec naive       naive, fma, quire: how A x is summed
           --dot naive          the same for the dot products
           --rtol 1e-8          relative residual to stop at
           --max-iterations 5000
output     --trace FILE         CSV, one row per iteration
           --iterates FILE      CSV without a header: -1 and the reference solution,
                                then each iteration and its temperatures, row by row
           --study NAME         order, contrast, solvers, accumulators, cost, precond;
                                the types of contrast, accumulators and cost, the grids
                                and accumulators of cost, and the --ic0 options of
                                precond can be narrowed to the one given
)";

// Uniform conductivity k with T = f(x) (1 - y^2), f = 1 + 3 x^2 - 2 x^3:
// insulated sides and bottom, ambient at the top.
void study_order() {
    std::printf("grid,unknowns,cg_iterations,cg_jacobi_iterations,max_error,order\n");
    const auto f = [](double x) { return 1 + x * x * (3 - 2 * x); };
    const auto exact = [&](double x, double y) { return f(x) * (1 - y * y); };
    double previous = 0;
    for (const std::size_t m : {16, 32, 64, 128}) {
        auto s = heat_sink_params::uniform(400);
        s.source = [&](double x, double y) { return -400 * ((6 - 12 * x) * (1 - y * y) - 2 * f(x)); };
        const auto p = heat_sink_2d(m, s);
        solve_options o{{.rtol = 1e-12, .max_iterations = 5000}};
        const auto with = solve(p, o);
        o.pc = precond::none;
        const auto without = solve(p, o);
        double e = 0;
        for (std::size_t j = 0; j < m; ++j)
            for (std::size_t i = 0; i < m; ++i) e = std::max(e, std::abs(with.x[j * m + i] - exact((i + 0.5) / m, (j + 0.5) / m)));
        std::printf("%zu,%zu,%s,%s,%.3e,", m, p.n(), iterations(without).c_str(), iterations(with).c_str(), e);
        if (previous > 0) std::printf("%.2f", std::log2(previous / e));
        std::printf("\n");
        previous = e;
    }
}

void study_contrast(std::size_t m, const solve_options& o, const std::string& only) {
    std::printf("contrast,double_unpreconditioned,type,iterations,residual,forward_error,floor_residual\n");
    for (const double c : {1.0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6}) {
        const auto p = heat_sink_2d(m, heat_sink_params::with_contrast(c));
        const auto reference = reference_solution(p);
        const int base = baseline_iterations(p, o);
        auto plain = o;
        plain.pc = precond::none;
        plain.max_iterations = 100000;
        const auto unpreconditioned = iterations(solve(p, plain));
        for (const auto& type : study_types(only)) {
            const auto [r, floor] = solve_to_floor(p, o, base, type);
            std::printf("%.0e,%s,\"%s\",%s,%.2e,%.2e,%.2e\n", c, unpreconditioned.c_str(), type.c_str(), iterations(r).c_str(),
                        r.residual, forward_error(p, r.x, reference), floor);
            std::fflush(stdout);
        }
    }
}

void study_solvers(const application_problem& p, solve_options o) {
    std::printf("solver,omega,iterations,seconds,residual\n");
    o.max_iterations = 1000000;
    const auto run = [&](const char* name, spd_method method, double omega) {
        o.method = method;
        o.omega = omega;
        const auto r = solve(p, o);
        std::printf("%s,%.3g,%s,%.4f,%.2e\n", name, omega, iterations(r).c_str(), r.seconds, r.residual);
        std::fflush(stdout);
    };
    run("jacobi", spd_method::jacobi, 1);
    run("gauss-seidel", spd_method::sor, 1);
    for (const double w : {1.5, 1.8, 1.9, 1.95, 1.98, 1.99}) run("sor", spd_method::sor, w);
    run("steepest descent", spd_method::steepest_descent, 1);
    run("cg", spd_method::cg, 1);
}

// The factor is computed in double, rounded to the storage type, and applied in
// the work type. The megabytes are calculated, for a machine that reads the factor
// in the storage type and all else in the type of the solve, without column
// indices. The emulation itself unpacks the factor to the work type once.
void study_precond(const std::size_t m, const application_problem& p, solve_options o, const std::string& type,
                   const std::string& store, const std::string& work, std::optional<bool> scaled) {
    const std::vector<std::string> stores = !store.empty() ? std::vector{store} : std::vector<std::string>{
        "posit<4,0>", "posit<5,1>", "posit<6,1>", "posit<8,1>", "posit<8,2>", "cfloat<8,4>", "posit<12,2>", "double"};
    const std::vector<std::string> works = !work.empty() ? std::vector{work} : std::vector<std::string>{
        "posit<8,1>", "posit<12,2>", "posit<16,2>", "cfloat<16,5>", "takum<16>", "posit<20,2>", "posit<24,2>",
        "cfloat<24,8>", "takum<24>", "float", "double"};
    for (const auto& name : stores) with_ic0_type(name, []<typename T>() {});   // refuse an unknown name before the first solve
    for (const auto& name : works) with_ic0_type(name, []<typename T>() {});
    std::printf("grid,type,precond,store,work,scaled,iterations,residual,model_megabytes\n");
    const auto row = [&](const char* pc, const std::string& s, const std::string& w, const char* yes, const solve_options& with, int pc_bits) {
        const auto r = solve(p, with, type);
        const double bytes = value_bytes_per_iteration(krylov_method::cg, 0, shape_of(p), with.pc, bits_of(type), pc_bits);
        std::printf("%zu,\"%s\",%s,\"%s\",\"%s\",%s,%s,%.2e,%.2f\n", m, type.c_str(), pc, s.c_str(), w.c_str(), yes, iterations(r).c_str(),
                    r.residual, 1e-6 * bytes * r.iterations);
        std::fflush(stdout);
    };
    o.pc = precond::jacobi;
    row("jacobi", type, type, "", o, bits_of(type));
    o.pc = precond::ic0;
    o.max_iterations = 5 * baseline_iterations(p, o);
    row("ic0", type, type, "", o, bits_of(type));
    for (const bool s : {true, false}) {
        if (scaled && *scaled != s) continue;
        const auto L = factor_ic0(p.A, s);
        for (const auto& a : stores)
            for (const auto& b : works) {
                auto with = o;
                try {
                    with.own_precond = make_ic0(L, a, b);
                } catch (const std::runtime_error&) {   // the factor does not fit one of the types
                    std::printf("%zu,\"%s\",ic0,\"%s\",\"%s\",%s,no,,\n", m, type.c_str(), a.c_str(), b.c_str(), s ? "yes" : "no");
                    continue;
                }
                row("ic0", a, b, s ? "yes" : "no", with, bits_of(a));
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
        {"--grid", ""}, {"--k-die", "150"}, {"--k-interface", "5"}, {"--k-sink", "400"}, {"--k-air", "0.026"},
        {"--power", "1e4"}, {"--width", "1"}, {"--fins", "5"}, {"--solver", "cg"}, {"--precond", "jacobi"},
        {"--omega", "1"}, {"--type", ""}, {"--matvec", ""}, {"--dot", ""}, {"--ic0-store", ""}, {"--ic0-work", ""}, {"--ic0-scaled", ""}, {"--rtol", "1e-8"},
        {"--max-iterations", "5000"}, {"--trace", ""}, {"--iterates", ""}, {"--study", ""}});
    heat_sink_params s;
    s.k_die = cl.number("--k-die");
    s.k_interface = cl.number("--k-interface");
    s.k_sink = cl.number("--k-sink");
    s.k_air = cl.number("--k-air");
    s.power = cl.number("--power");
    s.width = cl.number("--width");
    s.fins = static_cast<std::size_t>(cl.count("--fins", 1000));
    const auto m = static_cast<std::size_t>(cl.count("--grid", 2048, "48"));

    solve_options o;
    o.method = spd_method_from(cl.text("--solver"));
    const std::string& pc = cl.text("--precond");
    if (pc == "none") o.pc = precond::none;
    else if (pc == "jacobi") o.pc = precond::jacobi;
    else if (pc == "ic0") o.pc = precond::ic0;
    else throw std::invalid_argument("unknown preconditioner: " + pc);
    o.omega = cl.number("--omega");
    o.rtol = cl.number("--rtol");
    o.max_iterations = cl.count("--max-iterations", 100000000);

    const std::string only = cl.text("--type"), type = cl.text("--type", "double");
    const std::string matvec = cl.text("--matvec", "naive"), dot = cl.text("--dot", "naive");
    const std::string& study = cl.text("--study");
    if (!study.empty() && o.method != spd_method::cg) throw std::invalid_argument("the studies choose the solver: leave out --solver");
    if (study == "order") return study_order(), 0;
    if (study == "contrast") return study_contrast(m, o, only), 0;
    if (study == "cost") {
        const auto grids = cl.text("--grid").empty() ? std::vector<std::size_t>{48, 96, 192} : std::vector{m};
        return study_cost(grids, [&](std::size_t cells) { return heat_sink_2d(cells, s); }, o, only, cl.text("--matvec"), cl.text("--dot")), 0;
    }
    const auto p = heat_sink_2d(m, s);
    if (study == "solvers") return study_solvers(p, o), 0;
    if (study == "accumulators") return study_accumulators(p, o, only), 0;
    const std::string &store = cl.text("--ic0-store"), &work = cl.text("--ic0-work");
    const auto scaled = yes_or_no("--ic0-scaled", cl.text("--ic0-scaled"));
    if (study == "precond") return study_precond(m, p, o, type, store, work, scaled), 0;
    if (!study.empty()) throw std::invalid_argument("unknown study: " + study);

    if (!store.empty() || !work.empty() || scaled) {
        if (o.pc != precond::ic0) throw std::invalid_argument("the --ic0 options need --precond ic0");
        o.own_precond = make_ic0(factor_ic0(p.A, scaled.value_or(true)), store.empty() ? "double" : store, work.empty() ? "double" : work);
    }

    // Refuse an unknown type or accumulator before a file that is there is overwritten.
    with_type(type, [&]<typename T>() {
        for (const auto& name : {matvec, dot}) with_accumulator<T>(name, []<typename>() {});
    });
    const auto reference = reference_solution(p);
    output_files out(cl);
    out.iterate(-1, reference);
    if (out.trace.is_open()) {
        out.trace << "iteration,solver_residual,true_residual,forward_error,energy_error,peak\n";
    }
    const iterate_observer write = [&](int k, const std::vector<double>& x, double believed) {
        out.iterate(k, x);
        if (!out.trace.is_open()) return;
        const std::vector<long double> xl(x.begin(), x.end());
        const double peak = *std::max_element(x.begin(), x.end());
        out.trace << k << ',' << believed << ',' << relative(norm2(double_residual(p, xl, p.b)), norm2(p.b)) << ','
              << forward_error(p, x, reference) << ',' << energy_error(p, x, reference) << ',' << peak << '\n';
    };
    const auto r = solve(p, o, type, matvec, dot, out.any() ? write : iterate_observer{});
    out.close();

    std::size_t hot = 0;
    for (std::size_t i = 0; i < p.n(); ++i)
        if (r.x[i] > r.x[hot]) hot = i;
    std::printf("%zu x %zu cells, %zu unknowns, %zu matrix entries\n", m, m, p.n(), p.A.nnz());
    std::printf("%s in %s, A x %s, dots %s: %s after %d iterations, %.3f s\n", cl.text("--solver").c_str(), type.c_str(),
                matvec.c_str(), dot.c_str(), r.error_code == 0 ? "converged" : "did not converge",
                r.iterations, r.seconds);
    std::printf("relative residual %.2e, error against the reference %.2e\n", r.residual, forward_error(p, r.x, reference));
    std::printf("hottest cell %.4g K above ambient, at x = %.3f, y = %.3f of the width\n", r.x[hot], (hot % m + 0.5) / m,
                (hot / m + 0.5) / m);
    return r.error_code == 0 ? 0 : 3;
} catch (const std::invalid_argument& e) {
    std::fprintf(stderr, "heat_sink_2d: %s\n%s", e.what(), usage);
    return 2;
} catch (const std::exception& e) {
    std::fprintf(stderr, "heat_sink_2d: %s\n", e.what());
    return 1;
}
