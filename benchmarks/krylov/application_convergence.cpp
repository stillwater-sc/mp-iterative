// application_convergence: an application's error and residual, by iteration.
//
//   application_convergence <problem> <type> [scale] [threads]
//
// <type> is double, float, posit<32,2>, posit<40,2> or posit<48,2>.
//
// CSV on stdout: the residual the solver goes by, the true one, and the error,
// normwise and by the worst component, for 2.5 times the iterations double takes
// to 1e-8 and no tolerance, as in the "lowest residual" columns of
// docs/applications/. scripts/plot_convergence.py draws them. For the solvers
// that do not show their iterate (all but cg and minres) every point is a solve
// of its own, shared out over `threads` (default 1).
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <stdexcept>
#include <string>

#include <sw/mp_iterative/benchmark/convergence_history.hpp>

#include <universal/number/posit/posit.hpp>

namespace {

/// Only the types the graphs draw: each compiles all ten solvers.
template <typename F>
void with_type(const std::string& name, F f) {
    using namespace sw::universal;
    if (name == "double") f.template operator()<double>();
    else if (name == "float") f.template operator()<float>();
    else if (name == "posit<32,2>") f.template operator()<posit<32, 2>>();
    else if (name == "posit<40,2>") f.template operator()<posit<40, 2>>();
    else if (name == "posit<48,2>") f.template operator()<posit<48, 2>>();
    else throw std::invalid_argument("not double, float, posit<32,2>, posit<40,2> or posit<48,2>: " + name);
}

} // namespace

int main(int argc, char* argv[]) try {
    using namespace sw::mp_iterative::benchmark;
    if (argc < 3) {
        std::fprintf(stderr, "usage: application_convergence <problem> <type> [scale] [threads]\n");
        return 2;
    }
    const double scale = argc > 3 ? std::atof(argv[3]) : 1.0;
    const int threads = argc > 4 ? std::atoi(argv[4]) : 1;
    if (threads < 1 || threads > 1024) throw std::invalid_argument("threads must be from 1 to 1024");
    const auto p = application_suite(scale, argv[1]).at(0).second();
    const auto reference = reference_solution(p);
    const int iterations = 5 * double_iterations(p, 1e-8) / 2;
    std::printf("iteration,solver_residual,true_residual,forward_error,componentwise_error\n");
    with_type(argv[2], [&]<typename T>() {
        for (const auto& c : convergence_history<T>(p, iterations, 100, reference, static_cast<unsigned>(threads)))
            std::printf("%d,%.6e,%.6e,%.6e,%.6e\n", c.iteration, c.solver_residual, c.true_residual, c.forward_error, c.componentwise_error);
    });
    return 0;
} catch (const std::exception& e) {
    std::fprintf(stderr, "application_convergence: %s\n", e.what());
    return 1;
}
