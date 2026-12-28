// mixed_precision_probe: how low can parts of a Krylov solve go?
//
//   mixed_precision_probe [precond|refine|scaling|all] [problem] [scale] [rtol]
//
// CSV on stdout, one row per experiment, problem and type:
//
//   precond   the solve in double, IC(0) or ILU(0) factored and applied in the type
//   refine    double residuals around Krylov solves wholly in the type
//   scaling   the semiconductor in raw densities and in units of the doping,
//             solved wholly in the type
//
// `iterations` against `double_iterations` is the price of the low precision.
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <string>

#include <sw/mp_iterative/benchmark/application_solver.hpp>

#include <universal/number/cfloat/cfloat.hpp>
#include <universal/number/posit/posit.hpp>

namespace {

using namespace sw::mp_iterative::benchmark;

template <typename F>
void for_each_low_precision(F f) {
    using namespace sw::universal;
    f.template operator()<posit<8, 2>>("posit<8,2>");
    f.template operator()<posit<12, 2>>("posit<12,2>");
    f.template operator()<posit<16, 2>>("posit<16,2>");
    f.template operator()<cfloat<16, 5, std::uint16_t, true>>("cfloat<16,5>");
    f.template operator()<posit<20, 2>>("posit<20,2>");
    f.template operator()<posit<24, 2>>("posit<24,2>");
    f.template operator()<posit<32, 2>>("posit<32,2>");
    f.template operator()<float>("float");
}

void row(const char* experiment, const std::string& problem, const char* type, bool converged, int outer,
         int iterations, int double_iterations, double residual) {
    std::printf("%s,%s,\"%s\",%d,%d,%d,%d,%.2e\n", experiment, problem.c_str(), type, converged ? 1 : 0, outer, iterations,
                double_iterations, residual);
    std::fflush(stdout);
}

} // namespace

int main(int argc, char* argv[]) try {
    const std::string experiment = argc > 1 ? argv[1] : "all", problem = argc > 2 ? argv[2] : "all";
    const double scale = argc > 3 ? std::atof(argv[3]) : 1.0, rtol = argc > 4 ? std::atof(argv[4]) : 1e-8;
    const auto wanted = [&](const char* e) { return experiment == "all" || experiment == e; };
    // Judged by the true residual: a solver in T converges on T's rounded system.
    const auto met = [&](const solve_outcome& o) { return o.error_code == 0 && o.residual <= 1.5 * rtol; };
    std::printf("experiment,problem,type,converged,outer,iterations,double_iterations,residual\n");
    for (const auto& [name, make] : application_suite(scale)) {
        if (problem != "all" && problem != name) continue;
        const auto p = make();
        const int base = solve_application<double>(p, rtol, 20000).iterations;
        for_each_low_precision([&]<typename T>(const char* type) {
            if (wanted("precond") && (p.pc == precond::ic0 || p.pc == precond::ilu0)) {
                try {
                    const auto o = solve_application<double, void, T>(p, p.method, p.param, p.pc, rtol, 5 * base, p.b);
                    row("precond", name, type, met(o), 0, o.iterations, base, o.residual);
                } catch (const std::exception&) {   // a zero or negative pivot
                    row("precond", name, type, false, 0, 0, base, 1.0);
                }
            }
            if (wanted("refine")) {
                try {
                    const auto o = refine<T>(p, rtol, 1e-2, 5 * base);
                    row("refine", name, type, o.converged, o.outer, o.inner, base, o.residual);
                } catch (const std::exception&) {
                    row("refine", name, type, false, 0, 0, base, 1.0);
                }
            }
            if (wanted("scaling") && name == "semiconductor_3d") {
                const auto scaled = semiconductor_3d(p.grid[0], 28.0, 1e17);
                for (const auto* q : {&p, &scaled}) {
                    const char* label = q == &p ? "scaling-raw" : "scaling-doping";
                    try {
                        const auto o = solve_application<T>(*q, rtol, 5 * base);
                        row(label, name, type, met(o), 0, o.iterations, base, o.residual);
                    } catch (const std::exception&) {
                        row(label, name, type, false, 0, 0, base, 1.0);
                    }
                }
            }
        });
    }
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr, "mixed_precision_probe: %s\n", e.what());
    return 1;
}
