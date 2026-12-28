// application_probe: the ten application problems across number types.
//
//   application_probe [problem] [type] [scale] [rtol]     each defaults to all, all, 1, 1e-8
//
// For each problem, type and accumulator (naive, quire) one CSV row on stdout. A
// type without a quire has the naive row only; a preconditioner that cannot be
// factored in the type gives a row with error code -1.
//
//   to tolerance   iterations and time to rtol, at most 3x double's iterations;
//                  forward and worst componentwise error there
//   at the floor   true residual and forward error after running on with no
//                  tolerance for 2.5 times double's iterations (or those at the
//                  tolerance, if smaller): what the arithmetic can attain
//
// plus the counts of the cost model. Give one problem and one type per process
// to spread a sweep over cores. Set MTL5_NUM_THREADS=1 when timing.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <string>

#include <sw/mp_iterative/benchmark/application_solver.hpp>

#include "number_types.hpp"

namespace {

using namespace sw::mp_iterative::benchmark;

template <typename T, typename Accumulator>
void row(const application_problem& p, const std::string& type, const char* accumulator,
         double rtol, int reference_iterations, const std::vector<double>& reference) try {
    const int cap = 3 * reference_iterations;
    const auto o = solve_application<T, Accumulator>(p, rtol, cap);
    double floor_residual = o.residual, floor_error = forward_error(p, o.x, reference);
    const auto deep = solve_application<T, Accumulator>(p, 1e-30, 5 * reference_iterations / 2);
    floor_residual = std::min(floor_residual, deep.residual);
    floor_error = std::min(floor_error, forward_error(p, deep.x, reference));
    const bool exact = !std::is_void_v<Accumulator>;
    const auto c = krylov_iteration_cost(p.method, p.param, shape_of(p), p.pc, exact);
    std::printf("%s,%zu,%.0f,%s,\"%s\",%s,%d,%d,%.3f,%.2e,%.2e,%.2e,%.2e,%.2e,%.0f\n", p.name.c_str(), p.n(), shape_of(p).nnz,
                krylov_name(p.method), type.c_str(), accumulator, o.iterations, o.error_code, o.seconds, o.residual,
                forward_error(p, o.x, reference), componentwise_error(p, o.x, reference),
                floor_residual, floor_error, c.total());
    std::fflush(stdout);
} catch (const std::exception&) {   // a zero or negative pivot in T
    const auto s = shape_of(p);
    const auto c = krylov_iteration_cost(p.method, p.param, s, p.pc, !std::is_void_v<Accumulator>);
    std::printf("%s,%zu,%.0f,%s,\"%s\",%s,0,-1,0,1,1,1,1,1,%.0f\n", p.name.c_str(), p.n(), s.nnz, krylov_name(p.method),
                type.c_str(), accumulator, c.total());
    std::fflush(stdout);
}

} // namespace

int main(int argc, char* argv[]) try {
    const std::string problem = argc > 1 ? argv[1] : "all", type = argc > 2 ? argv[2] : "all";
    const double scale = argc > 3 ? std::atof(argv[3]) : 1.0, rtol = argc > 4 ? std::atof(argv[4]) : 1e-8;
    std::printf("problem,n,nnz,method,type,accumulator,iterations,error_code,seconds,residual,forward_error,"
                "componentwise_error,floor_residual,floor_forward_error,ops_per_iteration\n");
    for (const auto& entry : application_suite(scale, problem)) {
        const auto p = entry.second();
        const auto reference = reference_solution(p);
        const int iterations = double_iterations(p, rtol);
        for_each_number_type(type, [&]<typename T, typename Quire>(const std::string& t, int) {
            row<T, void>(p, t, "naive", rtol, iterations, reference);
            if constexpr (!std::is_void_v<Quire>) row<T, Quire>(p, t, "quire", rtol, iterations, reference);
        });
    }
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr, "application_probe: %s\n", e.what());
    return 1;
}
