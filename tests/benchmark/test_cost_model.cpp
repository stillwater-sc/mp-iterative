// The Krylov cost model's closed forms must match what the solvers do.
//
// Each solver runs on the counting scalar for k and for k + d iterations; the
// difference, over d, is its count per iteration without the setup. It must be
// within 3% of krylov_iteration_cost in every class of operation (small classes
// get 0.1% of the total, for the scalar work the model leaves out), for the
// default accumulation and for an exact accumulator. A failure after an MTL5
// update means a solver's loop changed: update kernels_per_iteration.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>

#include <sw/mp_iterative/benchmark/application_solver.hpp>
#include <sw/mp_iterative/benchmark/cost_model.hpp>
#include <sw/mp_iterative/benchmark/counting_scalar.hpp>
#include <sw/mp_iterative/benchmark/spd_solvers.hpp>

namespace {

using namespace sw::mp_iterative::benchmark;

// The tally is not atomic, so MTL5 must run serially.
const int g_serial = [] {
#if defined(_WIN32)
    return _putenv_s("MTL5_NUM_THREADS", "1");
#else
    return setenv("MTL5_NUM_THREADS", "1", 1);
#endif
}();

int g_failures = 0;

void check(bool ok, const std::string& what) {
    if (!ok) { std::cerr << "FAIL: " << what << '\n'; ++g_failures; }
}

/// An SPD system every solver iterates on without a breakdown.
application_problem model_problem() {
    const std::size_t m = 12;
    const detail::grid3 g{m, m, m};
    application_problem p{"model", assembly(g.size(), g.size()), std::vector<double>(g.size()), krylov_method::cg};
    detail::for_each_face(g, [&](auto a, auto b, int) {
        const auto r = g(a[0], a[1], a[2]), s = g(b[0], b[1], b[2]);
        p.A.add(r, s, -1); p.A.add(s, r, -1);
    });
    for (std::size_t i = 0; i < g.size(); ++i) {
        p.A.add(i, i, 6);
        p.b[i] = 1 + 0.3 * std::sin(static_cast<double>(i * i));
    }
    return p;
}

template <typename Accumulator>
op_counts measured(const application_problem& p, krylov_method m, int param, precond pc, int k, int d) {
    const auto run = [&](int iterations) {
        tally() = {};
        const auto o = solve_application<counted, Accumulator>(p, m, param, pc, 1e-30, iterations, p.b);
        check(o.iterations == iterations, std::string(krylov_name(m)) + ": ran the requested iterations");
        return tally();
    };
    const auto first = run(k);
    return (1.0 / d) * (run(k + d) - first);
}

void compare(const std::string& what, double expected, double actual, double total) {
    check(std::abs(expected - actual) <= std::max(0.03 * expected, 0.001 * total),
          what + ": the model says " + std::to_string(expected) + ", MTL5 does " + std::to_string(actual));
}

template <typename Accumulator>
void check_method(const application_problem& p, krylov_method m, int param, precond pc, int k, int d) {
    const bool exact = !std::is_void_v<Accumulator>;
    const auto is = measured<Accumulator>(p, m, param, pc, k, d);
    const auto model = krylov_iteration_cost(m, param, shape_of(p), pc, exact);
    const std::string name = std::string(krylov_name(m)) + "(" + std::to_string(param) + ")/" + precond_name(pc) + (exact ? " exact " : " naive ");
    const double total = model.total();
    compare(name + "add", model.add, is.add, total);
    compare(name + "mul", model.mul, is.mul, total);
    compare(name + "div", model.div, is.div, total);
    compare(name + "sqrt", model.sqrt, is.sqrt, total);
    compare(name + "accumulated products", model.acc_mac, is.acc_mac, total);
    compare(name + "round-outs", model.acc_round, is.acc_round, total);
}

void check_both(const application_problem& p, krylov_method m, int param = 0, int k = 4, int d = 6, precond pc = precond::none) {
    check_method<void>(p, m, param, pc, k, d);
    check_method<counting_accumulator>(p, m, param, pc, k, d);
}

template <typename Accumulator>
void check_mean_removal() {
    const bool exact = !std::is_void_v<Accumulator>;
    auto p = model_problem();
    p.nullspace = {{0, p.n()}};
    const detail::mean_remover<counted, Accumulator> remove(p);
    mtl::vec::dense_vector<counted> v(p.n(), counted(2));
    tally() = {};
    remove(v);
    const auto is = tally(), model = mean_removal_cost(static_cast<double>(p.n()), exact);
    const std::string name = exact ? "mean removal exact " : "mean removal naive ";
    compare(name + "add", model.add, is.add, 0);
    compare(name + "mul", model.mul, is.mul, 0);
    compare(name + "accumulated products", model.acc_mac, is.acc_mac, 0);
    compare(name + "round-outs", model.acc_round, is.acc_round, 0);
}

} // namespace

int main() {
    check(g_serial == 0, "MTL5_NUM_THREADS was set");
    const auto p = model_problem();
    check_both(p, krylov_method::cg);
    check_both(p, krylov_method::minres);
    check_both(p, krylov_method::bicg);
    check_both(p, krylov_method::cgs);
    check_both(p, krylov_method::bicgstab);
    check_both(p, krylov_method::qmr);
    check_both(p, krylov_method::tfqmr);
    check_both(p, krylov_method::gmres, 10, 10, 20);        // whole restart cycles
    check_both(p, krylov_method::gmres_right, 10, 10, 20);
    check_both(p, krylov_method::fgmres, 10, 10, 20);
    check_both(p, krylov_method::bicgstab_ell, 2, 1, 3);
    check_both(p, krylov_method::bicgstab_ell, 4, 1, 2);
    check_both(p, krylov_method::idr_s, 4, 5, 10);          // whole cycles of s + 1
    check_mean_removal<void>();
    check_mean_removal<counting_accumulator>();
    for (const auto pc : {precond::jacobi, precond::ic0, precond::ilu0, precond::block_jacobi, precond::ssor})
        check_both(p, krylov_method::cg, 0, 3, 5, pc);
    for (const auto m : {krylov_method::gmres_right, krylov_method::fgmres})
        check_both(p, m, 5, 5, 10, precond::ilu0);          // one applies M in each step, the other once more in a cycle

    check_both(tomography_3d(8), krylov_method::cg);        // matrix-free normal equations

    // The estimate is the counts times the rates.
    op_counts c;
    c.add = 2e9; c.mul = 1e9; c.acc_mac = 1e8;
    arithmetic_rates r;
    r.add = 50; r.mul = 40; r.acc_mac = 400;
    check(std::abs(predict_seconds(c, r) - 180) < 1e-9, "predict_seconds");

    // Traffic is proportional to the width of the values.
    const auto bytes = [&](double bits) { return value_bytes_per_iteration(krylov_method::cg, 0, shape_of(p), precond::ic0, bits); };
    check(std::abs(bytes(48) / bytes(64) - 0.75) < 1e-12, "value_bytes_per_iteration scales with the width");
    check(value_bytes_per_iteration(krylov_method::cg, 0, shape_of(p), precond::ic0, 64, 8) == bytes(64) - 7 * shape_of(p).nnz,
          "a preconditioner in 8 bits saves 7 bytes per stored value");
    // One CG iteration on A^T A: two products with their four vectors, the
    // shift, the identity preconditioner's copy, two dots and the vector updates.
    const auto scan = tomography_3d(8);
    const double rows = static_cast<double>(scan.A.num_rows()), n = static_cast<double>(scan.n()), nnz = static_cast<double>(scan.A.nnz());
    const double other = 2 * n + 4 * n + 3 * kernels_per_iteration(krylov_method::cg).vec_mul * n;
    check(value_bytes_per_iteration(krylov_method::cg, 0, shape_of(scan), precond::none, 64) ==
              8 * (2 * nnz + 2 * (rows + n) + 3 * n + other), "value_bytes_per_iteration counts both products of the normal equations");

    bool threw = false;
    try { kernels_per_iteration(krylov_method::gmres); } catch (const std::invalid_argument&) { threw = true; }
    check(threw, "gmres without a restart length is refused");

    if (g_failures == 0) std::cout << "test_cost_model: PASS\n";
    return g_failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
