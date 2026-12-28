// Every point of a convergence history is the iterate a solve stopped there
// returns, for solvers that show their iterate and for those that do not.
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>

#include <sw/mp_iterative/benchmark/convergence_history.hpp>

namespace {

using namespace sw::mp_iterative::benchmark;

int g_failures = 0;

void check(bool ok, const std::string& what) {
    if (!ok) { std::cerr << "FAIL: " << what << '\n'; ++g_failures; }
}

/// Equal but for rounding: where long double is double (Apple on ARM), two inlined
/// copies of one sum can differ in the last place.
bool same(double a, double b) { return std::abs(a - b) <= 1e-9 * std::abs(b); }

template <typename T>
void agrees(const application_problem& p, int iterations, std::size_t points) {
    const auto reference = reference_solution(p);
    const auto h = convergence_history<T>(p, iterations, 5, reference, 2);
    check(h.size() == points, p.name + ": " + std::to_string(h.size()) + " points");
    check(!h.empty() && h.front().iteration == 0 && h.front().true_residual == 1 && std::abs(h.front().forward_error - 1) < 1e-12,
          p.name + ": starts from zero");
    int previous = -1;
    for (const auto& c : h) {
        check(c.iteration > previous, p.name + ": in order");
        previous = c.iteration;
        check(c.solver_residual > 0, p.name + ": has the solver's residual");
        if (c.iteration == 0) continue;
        const auto o = solve_application<T>(p, 1e-30, c.iteration);
        check(same(o.residual, c.true_residual) && same(forward_error(p, o.x, reference), c.forward_error),
              p.name + ": iterate " + std::to_string(c.iteration) + " is what a solve stopped there returns");
    }
    check(previous == iterations, p.name + ": reaches the last iteration");
}

/// cg on diag(1, 0) and a faint b steps once, then breaks down on p^T A p == 0:
/// its last x is still scaled, but the history must not be.
void scaled_breakdown() {
    const double beta = 1e-20;
    assembly A(2, 2);
    A.add(0, 0, 1.0);
    A.add(1, 1, 0.0);
    const application_problem p{.name = "singular", .A = A, .b = {beta, beta}, .method = krylov_method::cg};
    const std::vector<double> reference{beta, beta};
    const auto stopped = solve_application<float>(p, 1e-30, 1);
    const auto h = convergence_history<float>(p, 5, 5, reference);
    check(h.size() >= 2 && h[1].iteration == 1 && same(h[1].true_residual, stopped.residual)
              && same(h[1].forward_error, forward_error(p, stopped.x, reference)),
          "scaled breakdown: iterate 1 is in the units of b");
}

/// b = 0: the zero iterate is exact, for a sampled solver too.
void zero_rhs() {
    auto p = double_glazing_2d(6);
    p.b.assign(p.n(), 0.0);
    const auto h = convergence_history<double>(p, 5, 5, p.b);
    check(h.size() == 1 && h[0].iteration == 0 && h[0].true_residual == 0 && h[0].forward_error == 0, "zero b: solved from the start");
}

/// An observer may change its own state.
void mutable_observer() {
    const auto p = reservoir_3d(3);
    int seen = 0;
    solve_application<double, void, double>(p, p.method, p.param, p.pc, 1e-30, 3, p.b,
                                            [&seen, own = 0](int, const auto&, double) mutable { seen = ++own; });
    check(seen == 4, "a mutable observer sees every iteration");
}

} // namespace

int main() {
    agrees<double>(reservoir_3d(5), 12, 13);        // cg
    agrees<float>(stokes_3d(4), 15, 16);            // minres, singular
    agrees<double>(double_glazing_2d(10), 15, 6);   // gmres: sampled
    agrees<double>(semiconductor_3d(5), 5, 6);      // bicgstab: sampled
    // cg scales a faint system in float, so its x is not the iterate: sampled.
    heat_sink_params faint;
    faint.power = 1e-20;
    agrees<float>(heat_sink_2d(8, faint), 20, 6);
    scaled_breakdown();
    zero_rhs();
    mutable_observer();
    if (g_failures == 0) std::cout << "test_convergence_history: PASS\n";
    return g_failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
