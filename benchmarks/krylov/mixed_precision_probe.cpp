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
#include <stdexcept>
#include <string>

#include <sw/mp_iterative/benchmark/application_solver.hpp>

#include <universal/number/bposit/bposit.hpp>
#include <universal/number/cfloat/cfloat.hpp>
#include <universal/number/lns/lns.hpp>
#include <universal/number/posit/posit.hpp>
#include <universal/number/takum/takum.hpp>
#include <universal/number/takum/takum_log.hpp>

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
    // The standard bposit<n,6,5> needs more than 12 bits; below, a smaller exponent.
    f.template operator()<bposit<8, 4, 2>>("bposit<8,4,2>");
    f.template operator()<bposit<12, 6, 2>>("bposit<12,6,2>");
    f.template operator()<bposit<16, 6, 5>>("bposit<16,6,5>");
    f.template operator()<bposit<20, 6, 5>>("bposit<20,6,5>");
    f.template operator()<bposit<24, 6, 5>>("bposit<24,6,5>");
    f.template operator()<bposit<32, 6, 5>>("bposit<32,6,5>");
    f.template operator()<takum<12>>("takum<12>");
    f.template operator()<takum<16>>("takum<16>");
    f.template operator()<takum<20>>("takum<20>");
    f.template operator()<takum<24>>("takum<24>");
    f.template operator()<takum<32>>("takum<32>");
    // Logarithmic: lns<n, fraction bits of the log>, and the tapered takum_log.
    f.template operator()<lns<8, 3, std::uint8_t>>("lns<8,3>");
    f.template operator()<lns<12, 6, std::uint16_t>>("lns<12,6>");
    f.template operator()<lns<16, 10, std::uint16_t>>("lns<16,10>");
    f.template operator()<lns<20, 13, std::uint32_t>>("lns<20,13>");
    f.template operator()<lns<24, 15, std::uint32_t>>("lns<24,15>");
    f.template operator()<lns<32, 23, std::uint32_t>>("lns<32,23>");
    f.template operator()<takum_log<12>>("takum_log<12>");
    f.template operator()<takum_log<16>>("takum_log<16>");
    f.template operator()<takum_log<24>>("takum_log<24>");
    f.template operator()<takum_log<32>>("takum_log<32>");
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
    if (experiment != "all" && experiment != "precond" && experiment != "refine" && experiment != "scaling")
        throw std::invalid_argument("unknown experiment: " + experiment);
    const auto wanted = [&](const char* e) { return experiment == "all" || experiment == e; };
    // Judged by the true residual: a solver in T converges on T's rounded system.
    const auto met = [&](const solve_outcome& o) { return o.error_code == 0 && o.residual <= 1.5 * rtol; };
    std::printf("experiment,problem,type,converged,outer,iterations,double_iterations,residual\n");
    for (const auto& [name, make] : application_suite(scale, problem)) {
        if (experiment == "scaling" && name != "semiconductor_3d") continue;
        const auto p = make();
        if (experiment == "precond" && p.pc != precond::ic0 && p.pc != precond::ilu0) continue;
        const int base = double_iterations(p, rtol);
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
