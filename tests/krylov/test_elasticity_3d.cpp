// The elasticity application (epic #57) in the small: the elements, the beam
// against theory, locking, the preconditioners, exact sums in the long rows, and
// IC(0) stored in few bits.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include <sw/mp_iterative/benchmark/spd_application.hpp>

namespace {

using namespace sw::mp_iterative;
using namespace sw::mp_iterative::benchmark;
using vector3 = elastic_body::vector3;

int g_failures = 0;

void check(bool ok, const std::string& what) {
    if (!ok) { std::cerr << "FAIL: " << what << '\n'; ++g_failures; }
}

template <typename E = std::invalid_argument, typename F>
bool refused(F f) {
    try { f(); } catch (const E&) { return true; }
    return false;
}

solve_options with(precond pc, double rtol = 1e-8) { return {{.pc = pc, .rtol = rtol, .max_iterations = 20000}}; }

// A displacement linear in x, y and z on the surface: the inner nodes fall in line,
// also where the elements differ in shape from the strain.
void patch() {
    const auto exact = [](double x, double y, double z) { return vector3{0.3 * x - 0.2 * y + 0.5 * z, 0.1 * x + 0.4 * y - 0.3 * z, -0.6 * x + 0.2 * y + 0.1 * z}; };
    for (const double nu : {0.0, 0.3, 0.49}) {
        elastic_body body{.elements = {4, 3, 5}, .nu = nu};
        body.held = [&](std::size_t x, std::size_t y, std::size_t z) {
            const bool outside = x == 0 || x == 4 || y == 0 || y == 3 || z == 0 || z == 5;
            return outside ? std::optional(exact(x, y, z)) : std::nullopt;
        };
        const auto s = elasticity(body);
        check(s.problem.n() == 3 * 3 * 2 * 4, "the unknowns are those of the inner nodes");
        const auto r = solve(s.problem, with(precond::jacobi, 1e-13));
        double e = 0;
        for (std::size_t i = 0; i < s.unknown.size(); ++i)
            if (const auto at = s.unknown[i]; at >= 0)
                for (std::size_t d = 0; d < 3; ++d) e = std::max(e, std::abs(r.x[static_cast<std::size_t>(at) + d] - exact(i % 5, i / 5 % 4, i / 20)[d]));
        check(r.error_code == 0 && e < 1e-10, "patch test, error " + std::to_string(e));
    }
}

// Two elements in a row, pulled apart. Without contraction they are two springs.
void stretch() {
    elastic_body body{.elements = {2, 1, 1}, .nu = 0};
    body.stiffness = [](std::size_t x, std::size_t, std::size_t) { return x == 0 ? 1.0 : 3.0; };
    body.held = [](std::size_t x, std::size_t, std::size_t) { return x == 1 ? std::nullopt : std::optional(vector3{x / 2.0, 0, 0}); };
    const auto s = elasticity(body);
    const auto r = solve(s.problem, with(precond::none, 1e-13));
    check(std::abs(r.x[0] - 0.75) < 1e-12, "springs in series share the stretch by stiffness");
    body.load = [](std::size_t, std::size_t, std::size_t) { return vector3{0.25, 0, 0}; };   // on each of four nodes
    check(std::abs(solve(elasticity(body).problem, with(precond::none, 1e-13)).x[0] - 1.0) < 1e-12, "a force moves the middle by force over stiffness, 1 / (1 + 3)");
}

void beam() {
    beam_params solid{.length = 10, .pore = 0};
    const auto ratio = [&](std::size_t m) {
        const auto c = cantilever_case(m, solid);
        return c.deflection(solve(c.problem, with(precond::jacobi)).x) / timoshenko_deflection(m, solid);
    };
    const double coarse = ratio(2), fine = ratio(4);
    std::printf("solid beam over theory: %.4f, %.4f\n", coarse, fine);
    check(coarse < fine && fine < 1, "the elements are too stiff, less so when smaller");
    check(fine > 0.95, "the beam bends as the theory says");

    const auto c = cantilever_case(3, {});
    const auto p = elasticity_3d(3);
    check(c.problem.b == p.b && c.problem.A.nnz() == p.A.nnz(), "the prototype is the standard case");
    const auto x = solve(c.problem, with(precond::jacobi)).x;
    solid = {.pore = 0};
    check(c.deflection(x) > cantilever_case(3, solid).deflection(solve(elasticity_3d(3, solid), with(precond::jacobi)).x), "pores make it softer");

    // Near 0.5 the elements cannot bend without changing volume.
    solid.nu = 0.4999;
    check(cantilever_case(3, solid).deflection(solve(elasticity_3d(3, solid), with(precond::jacobi)).x) < 0.5 * timoshenko_deflection(3, solid), "locking");

    check(refused([] { elasticity_3d(0); }), "no elements");
    check(refused([] { elasticity_3d(2, 0.5); }) && refused([] { elasticity_3d(2, std::nan("")); }), "Poisson's ratio out of range");
    check(refused([] { elasticity_3d(2, {.length = 0}); }), "no length");
    check(refused([] { elasticity_3d(2, {.softness = 0}); }), "pores of nothing");
    check(refused([] { elasticity_3d(2, {.pore = 0.6}); }), "spheres that touch the surface");
    check(refused([] { elasticity({.elements = {2, 2, 2}}); }), "a body that is not held");
    check(refused([] { elasticity({.elements = {1, 1, 1}, .held = [](std::size_t, std::size_t, std::size_t) { return std::optional(vector3{}); }}); }), "a body with no free node");
}

void preconditioners() {
    const auto p = elasticity_3d(4);
    const auto count = [&](const solve_options& o) {
        const auto r = solve(p, o);
        return r.error_code == 0 && r.residual < 2e-8 ? r.iterations : 1000000;
    };
    const int none = count(with(precond::none)), jacobi = count(with(precond::jacobi)), block = count(with(precond::block_jacobi)), ssor = count(with(precond::ssor)),
              ic0 = count(with(precond::ic0));
    std::printf("iterations: none %d, jacobi %d, block %d, ssor %d, ic0 %d\n", none, jacobi, block, ssor, ic0);
    check(none < 1000000, "CG without a preconditioner converges");
    check(none > jacobi && jacobi >= block && block > ssor && ssor > ic0, "each preconditioner is better than the one before");

    for (const auto pc : {precond::jacobi, precond::block_jacobi, precond::ssor, precond::ic0}) {
        auto o = with(pc);
        o.own_precond = make_rounded(p, pc, "double");
        check(std::abs(count(o) - count(with(pc))) <= 1, std::string(precond_name(pc)) + " in double is itself");
        o.own_precond = make_rounded(p, pc, "posit<16,2>");
        check(count(o) < 1000000, std::string(precond_name(pc)) + " in 16 bits converges");
    }
    auto o = with(precond::ic0);
    o.own_precond = make_ic0(factor_ic0(p.A, false), "posit<8,2>", "double");
    check(count(o) <= ic0 * 1.1 + 1, "IC(0) stored in 8 bits");
    // At 0.43 the factor survives only with the entries that are zero but for rounding.
    // In float the count would depend on whether the compiler fuses multiply and add.
    const auto stiff = elasticity_3d(4, 0.43);
    auto rounded = with(precond::ic0);
    const auto in_double = solve(stiff, rounded);
    rounded.own_precond = make_rounded(stiff, precond::ic0, "posit<32,2>");
    const auto in_posit = solve(stiff, rounded);
    check(in_double.error_code == 0 && in_double.residual < 2e-8 && in_posit.error_code == 0 && in_posit.residual < 2e-8, "IC(0) at a Poisson's ratio of 0.43");
    check(in_posit.iterations <= in_double.iterations * 1.1 + 1, "rounding keeps the pattern of IC(0)");
    assembly large(3, 3);
    for (std::size_t i = 0; i < 3; ++i) large.add(i, i, 1e100);
    const application_problem q{"large", large, {1, 1, 1}, krylov_method::cg};
    check(refused<std::runtime_error>([&] { make_rounded(q, precond::jacobi, "float"); }), "an entry that float cannot hold");
    check(refused([&] { application_precond<double>({"four", assembly(4, 4), {1, 1, 1, 1}, krylov_method::cg}, precond::block_jacobi, nullptr); }), "blocks that do not fit");
}

// 81 products in a row, and the quire rounds their sum once.
void long_rows() {
    const auto p = elasticity_3d(3);
    const int base = baseline_iterations(p, with(precond::jacobi));
    const auto naive = solve_to_floor(p, with(precond::jacobi), base, "posit<32,2>"), exact = solve_to_floor(p, with(precond::jacobi), base, "posit<32,2>", "quire", "quire");
    std::printf("floor of posit<32,2>: %.1e, with a quire %.1e\n", naive.floor, exact.floor);
    check(exact.floor < naive.floor / 4, "a quire lowers the floor");
    const auto posit = solve_to_floor(p, with(precond::jacobi), base, "posit<48,2>"), ieee = solve_to_floor(p, with(precond::jacobi), base, "cfloat<48,11>");
    check(posit.at_tolerance.error_code == 0 && posit.floor < ieee.floor / 4, "at 48 bits the posit goes lower than the IEEE format");

    // Double residuals around CG in float.
    const auto r = refine_with(p, 1e-10, 10 * base, [&](const std::vector<double>& rhs, int k) {
        auto q = p;
        q.b = rhs;
        auto o = with(precond::jacobi, 1e-2);
        o.max_iterations = k;
        return solve(q, o, "float");
    });
    check(r.converged && r.residual <= 1e-10, "refinement takes float to double's residual");
}

} // namespace

int main() try {
    patch();
    stretch();
    beam();
    preconditioners();
    long_rows();
    if (g_failures == 0) std::cout << "test_elasticity_3d: all tests passed\n";
    return g_failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
} catch (const std::exception& e) {
    std::cerr << "FAIL: " << e.what() << '\n';
    return EXIT_FAILURE;
}
