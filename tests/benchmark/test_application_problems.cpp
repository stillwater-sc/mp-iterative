// The ten application problems have the structure their applications need, and
// the solver each leads with solves it. Small grids: this checks the assembly
// and the harness, not the arithmetic studies.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <exception>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include <sw/mp_iterative/benchmark/application_solver.hpp>
#include <universal/number/bposit/bposit.hpp>
#include <universal/number/lns/lns.hpp>
#include <universal/number/takum/takum.hpp>
#include <universal/number/takum/takum_log.hpp>

namespace {

using namespace sw::mp_iterative::benchmark;

int g_failures = 0;

void check(bool ok, const std::string& what) {
    if (!ok) { std::cerr << "FAIL: " << what << '\n'; ++g_failures; }
}

bool symmetric(const assembly& A) {
    for (std::size_t i = 0; i < A.num_rows(); ++i)
        for (const auto& [j, v] : A.row(i)) {
            const auto it = A.row(j).find(i);
            if (it == A.row(j).end() || std::abs(it->second - v) > 1e-14 * std::abs(A.diagonal(i)) + 1e-18) return false;
        }
    return true;
}

double worst_row_sum(const assembly& A) {
    double worst = 0;
    for (std::size_t i = 0; i < A.num_rows(); ++i) {
        double s = 0;
        for (const auto& [j, v] : A.row(i)) s += v;
        worst = std::max(worst, std::abs(s));
    }
    return worst;
}

} // namespace

template <typename F>
bool throws(F f) {
    try { f(); } catch (const std::exception&) { return true; }
    return false;
}

template <typename T>
void solves(const std::string& type) {
    const auto p = reservoir_3d(6);
    const auto o = solve_application<T>(p, 1e-8, 200);
    check(o.error_code == 0 && o.residual <= 2e-8, type + ": solves the reservoir, residual " + std::to_string(o.residual));
}

int main() {
    std::size_t count = 0;
    for (const auto& [name, make] : application_suite(0.5)) {
        ++count;
        const auto p = make();
        check(p.name == name, name + ": carries its name");
        if (!p.normal_equations) check(p.A.num_rows() == p.n() && p.A.num_cols() == p.n(), name + ": is square");
        check(p.field_offset + p.field_stride * (p.grid[0] * p.grid[1] * p.grid[2] - 1) < p.n(), name + ": the plotted field is in range");
        if (p.method == krylov_method::cg || p.method == krylov_method::minres)
            check(p.normal_equations || symmetric(p.A), name + ": is symmetric for " + krylov_name(p.method));
        else
            check(!symmetric(p.A), name + ": is nonsymmetric");

        const auto reference = reference_solution(p);
        const auto o = solve_application<double>(p, 1e-10, 2000);
        check(o.error_code == 0 && o.residual <= 2e-10, name + ": converges in double, residual " + std::to_string(o.residual));
        check(forward_error(p, o.x, reference) < 1e-5, name + ": agrees with the reference solution");
        const auto f = refine<float>(p, 1e-8, 1e-2, 4000);
        check(f.converged || name == "helmholtz_3d", name + ": refinement around float converges");
    }
    check(count == 10, "ten applications");

    // The element stiffness has the six rigid-body motions in its null space;
    // translations and one rotation are checked.
    const auto K = hex_stiffness(0.3);
    for (const auto& row : K) {
        double translate = 0, rotate = 0;
        for (int a = 0; a < 8; ++a) {
            const double x = a & 1, y = (a >> 1) & 1;
            translate += row[3 * a];
            rotate += -y * row[3 * a] + x * row[3 * a + 1];
        }
        check(std::abs(translate) < 1e-14 && std::abs(rotate) < 1e-14, "elasticity: rigid motions cost no energy");
    }

    // All walls solid: a constant pressure is free, and b is orthogonal to it.
    const auto pressure = pressure_projection_3d(6);
    double sum = 0;
    for (const double v : pressure.b) sum += v;
    check(worst_row_sum(pressure.A) == 0 && std::abs(sum) < 1e-14, "pressure projection: singular and consistent");

    // Raw densities and densities in units of the doping are the same problem.
    const auto raw = semiconductor_3d(8), scaled = semiconductor_3d(8, 28.0, 1e17);
    auto x = reference_solution(scaled);
    for (double& v : x) v *= 1e17;
    check(componentwise_error(raw, x, reference_solution(raw)) < 1e-10, "semiconductor: the unit does not change the solution");

    // The error measures: a NaN is not hidden by later entries, and a zero
    // reference gives the absolute error.
    auto small = double_glazing_2d(4);
    std::vector<double> ones(small.n(), 1.0), bad = ones;
    bad[0] = std::numeric_limits<double>::quiet_NaN();
    check(std::isnan(componentwise_error(small, bad, ones)), "componentwise_error keeps a NaN");
    check(forward_error(small, ones, std::vector<double>(small.n(), 0.0)) == 4.0, "forward_error with a zero reference");
    auto zero = ones;
    zero[0] = 0;
    check(std::isnan(componentwise_error(small, bad, zero)), "componentwise_error keeps a NaN where the reference is zero");
    check(std::isnan(componentwise_error(small, ones, bad)), "componentwise_error keeps a NaN of the reference");

    // Bad requests are refused: a scale that would wrap, a name that is not
    // there, an inner solve out of iterations, a preconditioner of the projector.
    check(throws([] { application_suite(-0.1); }) && throws([] { application_suite(std::nan("")); }), "a bad scale throws");
    check(throws([] { application_suite(1.0, "heat_sink"); }), "an unknown problem throws");
    check(application_suite(1.0, "stokes_3d").size() == 1, "one problem by name");
    check(throws([&] { reference_solution(small, 0); }), "a reference without iterations throws");
    check(throws([&] { double_iterations(small, 1e-8, 1); }), "a baseline that does not converge throws");
    const auto scan = tomography_3d(6);
    check(throws([&] { solve_application<double>(scan, scan.method, scan.param, precond::jacobi, 1e-8, 10, scan.b); }),
          "the normal equations refuse a preconditioner");
    for (const double scale : {1e-200, 1.0, 1e200}) {   // the product of two diagonal entries overflows or is zero
        assembly A(2, 2);
        for (std::size_t i = 0; i < 2; ++i) A.add(i, i, scale);
        A.add(0, 1, 0.5 * scale);
        A.add(1, 0, 0.5 * scale * (1 + 1e-15));
        check(detail::is_symmetric(A), "symmetric but for rounding");
        A.add(1, 0, 0.1 * scale);
        check(!detail::is_symmetric(A), "not symmetric");
    }
    const auto flow = double_glazing_2d(8);
    const auto beam = elasticity_3d(3);
    for (const auto method : {krylov_method::bicg, krylov_method::qmr}) {
        check(throws([&] { solve_application<double>(flow, method, 0, precond::ssor, 1e-8, 500, flow.b); }), "no adjoint of SSOR for a nonsymmetric matrix");
        check(solve_application<double>(beam, method, 0, precond::ssor, 1e-8, 500, beam.b).error_code == 0, "SSOR in BiCG and QMR for a symmetric one");
    }

    // Even the smallest heat sink is heated.
    for (std::size_t m = 4; m <= 24; ++m) check(norm2(heat_sink_2d(m).b) > 0, "heat sink: heated at m = " + std::to_string(m));

    // One correction that meets the tolerance without halving the residual.
    application_problem two{"two", assembly(2, 2), {1.0, 1.0}, krylov_method::cg};
    two.A.add(0, 0, 1.0);
    two.A.add(1, 1, 4.0);
    const auto once = refine<double>(two, 0.75, 0.9, 1);
    check(once.outer == 1 && once.converged, "refine: converged is judged after the last correction");

    // Without a preconditioner its type has no effect.
    const auto cooler = heat_sink_2d(12);
    const auto plain = solve_application<double>(cooler, cooler.method, cooler.param, precond::none, 1e-8, 500, cooler.b);
    const auto same = solve_application<double, void, float>(cooler, cooler.method, cooler.param, precond::none, 1e-8, 500, cooler.b);
    check(plain.x == same.x, "precond::none ignores the preconditioner type");

    // The tapered and logarithmic formats run through the solvers.
    solves<sw::universal::bposit<48, 6, 5>>("bposit<48,6,5>");
    solves<sw::universal::takum<48>>("takum<48>");
    solves<sw::universal::takum_log<48>>("takum_log<48>");
    solves<sw::universal::lns<48, 36, std::uint32_t>>("lns<48,36>");

    small.b.assign(small.n(), 0.0);
    check(refine<double>(small, 1e-8, 1e-2, 10).converged, "refine: a zero right-hand side is solved by zero");

    // A single-precision ILU(0) inside a double solve still reaches double's tolerance.
    const auto glazing = double_glazing_2d(24);
    const auto mixed = solve_application<double, void, float>(glazing, glazing.method, glazing.param, glazing.pc, 1e-10, 500, glazing.b);
    check(mixed.error_code == 0 && mixed.residual <= 2e-10, "a low-precision preconditioner leaves the attainable residual alone");

    if (g_failures == 0) std::cout << "test_application_problems: PASS\n";
    return g_failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
