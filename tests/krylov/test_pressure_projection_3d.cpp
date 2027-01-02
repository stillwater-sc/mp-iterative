// The pressure projection (epic #58) in the small: the closed box and a sphere in
// it, the free constant, multigrid in few bits, and the steps of a flow.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <universal/number/takum/takum_log.hpp>

#include <sw/mp_iterative/benchmark/cell_multigrid.hpp>
#include <sw/mp_iterative/benchmark/counting_scalar.hpp>
#include <sw/mp_iterative/benchmark/smoke_plume.hpp>
#include <sw/mp_iterative/benchmark/spd_application.hpp>

namespace {

using namespace sw::mp_iterative;
using namespace sw::mp_iterative::benchmark;

int g_failures = 0;

void check(bool ok, const std::string& what) {
    if (!ok) { std::cerr << "FAIL: " << what << '\n'; ++g_failures; }
}

template <typename F>
bool refused(F f) {
    try { f(); } catch (const std::invalid_argument&) { return true; }
    return false;
}

solve_options with(bool mean_free, precond pc = precond::jacobi, double rtol = 1e-8) {
    return {{.pc = pc, .rtol = rtol, .max_iterations = 2000, .mean_free = mean_free}};
}

double mean(const std::vector<double>& v) {
    double s = 0;
    for (const double x : v) s += x;
    return s / static_cast<double>(v.size());
}

bool symmetric_without_row_sums(const assembly& A) {
    for (std::size_t i = 0; i < A.num_rows(); ++i) {
        double sum = 0;
        for (const auto& [j, v] : A.row(i)) {
            sum += v;
            const auto& other = A.row(j);
            const auto back = other.find(i);
            if (back == other.end() || back->second != v) return false;
        }
        if (sum != 0) return false;
    }
    return true;
}

void boxes() {
    const auto open = projection_case(8), sphere = projection_case(8, {.obstacle = 0.2});
    check(open.problem.n() == 512 && open.problem.A.nnz() == 512 + 6 * 8 * 8 * 7, "a cell couples to those beside it");
    std::size_t solid = 0;
    for (const auto u : sphere.unknown) solid += u < 0;
    check(solid > 0 && sphere.problem.n() + solid == 512, "the sphere takes cells away");
    for (const auto* box : {&open, &sphere}) {
        check(symmetric_without_row_sums(box->problem.A), "symmetric, and blind to a constant");
        check(std::abs(mean(box->problem.b)) < 1e-15, "what flows in flows out");
    }
    for (std::size_t n = 0; n < sphere.cell.size(); ++n) {
        const auto [i, j, k] = sphere.cell[n];
        if (sphere.unknown[i + 8 * (j + 8 * k)] != static_cast<std::ptrdiff_t>(n)) check(false, "cells and unknowns name each other");
    }
    const auto leaking = projection_case(8, {.leak = 0.5});
    check(std::abs(mean(leaking.problem.b) / (norm2(open.problem.b) / std::sqrt(512.0)) - 0.5) < 1e-12, "the leak is the mean over the root mean square");

    check(refused([] { closed_box({5, 2, 2}, [](std::size_t i, std::size_t, std::size_t) { return i == 2; }); }), "two rooms have two constants");
    check(refused([] { closed_box({2, 2, 2}, [](std::size_t, std::size_t, std::size_t) { return true; }); }), "no fluid");
    check(refused([] { closed_box({std::size_t(1) << 32, std::size_t(1) << 32, 1}); }) && refused([] { closed_box({4, 0, 4}); }), "a size that wraps, or none");
    check(refused([] { projection_case(1); }) && refused([] { projection_case(8, {.obstacle = 0.4}); }) && refused([] { projection_case(8, {.leak = -1}); }),
          "sizes out of range");
}

// The constant removed in each iteration, or not.
void constants() {
    const auto closed = projection_case(8).problem, leaking = projection_case(8, {.leak = 1e-3}).problem;
    const auto x = reference_solution(closed);
    const auto good = solve(closed, with(true)), kept = solve(leaking, with(false)), removed = solve(leaking, with(true));
    check(good.error_code == 0 && forward_error(closed, good.x, x) < 1e-8, "a closed box");
    check(kept.error_code != 0, "a leak cannot be solved for");
    check(removed.error_code == 0 && removed.iterations <= good.iterations + 1 && removed.residual < 1.1e-8, "without its mean it can");
    check(forward_error(leaking, removed.x, x) < 1e-8, "and the answer is that of the closed box");

    // Far past convergence: what rounding adds stays, or is taken out.
    auto on = with(true, precond::jacobi, 1e-30);
    on.max_iterations = 5 * good.iterations;
    const auto still = solve(closed, on, "posit<32,2>");
    on.mean_free = false;
    const auto drifts = solve(closed, on, "posit<32,2>");
    check(std::abs(mean(still.x)) < 1e-7 * norm2(still.x), "no constant after five times the iterations");
    check(forward_error(closed, still.x, x) < 1e-6, "the answer stays");
    check(std::abs(mean(drifts.x)) > 1e3 * std::abs(mean(still.x)), "the constant that is not removed");

    auto other = with(true);
    other.method = spd_method::steepest_descent;
    check(refused([&] { solve(closed, other); }), "only cg removes constants");
    check(refused([&] { solve(heat_sink_2d(8), with(true)); }), "no constant is free in a heat sink");
    auto scaled = with(true);
    scaled.scaled = true;
    check(refused([&] { solve(closed, scaled); }), "scaling moves the constant");
}

// More unknowns than the largest number of the type.
void long_range() {
    using half = sw::universal::cfloat<16, 5, std::uint16_t, true>;
    const std::size_t n = 70000;
    application_problem p{"constants", assembly(0, 0), {}, krylov_method::cg, 0, precond::none};
    p.nullspace = {{0, n}};
    mtl::vec::dense_vector<half> v(n);
    for (std::size_t i = 0; i < n; ++i) v(i) = half(i % 2 ? 0.75 : -0.25);
    benchmark::detail::mean_remover<half, sw::universal::quire<half>>{p}(v);
    check(static_cast<double>(v(0)) == -0.5 && static_cast<double>(v(1)) == 0.5, "the mean of more values than the type can count");
    // Here the sum is too large as well. Only a quire holds it.
    for (std::size_t i = 0; i < n; ++i) v(i) = half(i % 2 ? 1.5 : 0.5);
    benchmark::detail::mean_remover<half, sw::universal::quire<half>>{p}(v);
    check(static_cast<double>(v(0)) == -0.5 && static_cast<double>(v(1)) == 0.5, "the mean of a sum beyond the type's range");
}

// The linear takum has a fused multiply-add and an exact quire; the logarithmic one can have no quire.
void takum_sums() {
#if __has_include(<universal/number/takum/fdp.hpp>)
    using sw::universal::takum;
    using Quire = exact_accumulator<takum<32>>::type;
    check(accumulator_exists<takum<32>>("fma") && accumulator_exists<takum<32>>("quire"), "a takum has an fma and a quire");
    check(!accumulator_exists<sw::universal::takum_log<32>>("quire"), "a logarithmic takum has no quire");
    mtl::vec::dense_vector<takum<32>> a(3), b(3, takum<32>(1));
    a(0) = takum<32>(1e9);
    a(1) = takum<32>(1e-9);
    a(2) = -a(0);
    check(mtl::dot<Quire, takum<32>>(a, b) == a(1), "the quire keeps what a takum sum loses");
    check(mtl::dot<void, takum<32>>(a, b) != a(1), "and an ordinary sum does lose it");
#endif
}

void multigrid() {
    for (const double obstacle : {0.0, 0.2}) {
        const auto box = projection_case(16, {.obstacle = obstacle});
        const auto h = coarsen(box);
        bool exact = true;
        for (const auto& A : h.matrices) {
            check(symmetric_without_row_sums(A), "every grid is a closed box");
            for (std::size_t i = 0; i < A.num_rows(); ++i)
                for (const auto& [j, v] : A.row(i)) exact = exact && static_cast<double>(sw::universal::posit<8, 2>(v)) == v;
        }
        if (obstacle == 0) check(exact && h.matrices.size() == 4, "the matrices are exact in posit<8,2>");

        const auto M = make_multigrid(h);
        const std::size_t n = box.problem.n();
        std::vector<double> u(n), v(n), Mu(n), Mv(n);
        for (std::size_t i = 0; i < n; ++i) {
            u[i] = std::sin(1.0 + static_cast<double>(i));
            v[i] = std::cos(0.7 * static_cast<double>(i));
        }
        remove_nullspace(box.problem, u);
        remove_nullspace(box.problem, v);
        M->solve(u, Mu);
        M->solve(v, Mv);
        double uMv = 0, vMu = 0, uMu = 0;
        for (std::size_t i = 0; i < n; ++i) {
            uMv += u[i] * Mv[i];
            vMu += v[i] * Mu[i];
            uMu += u[i] * Mu[i];
        }
        check(std::abs(uMv - vMu) < 1e-12 * uMu && uMu > 0, "a V-cycle is symmetric and positive");

        const auto diagonal = solve(box.problem, with(true));
        check(diagonal.error_code == 0, "Jacobi converges");
        const int jacobi = diagonal.iterations;
        const auto count = [&](const char* type) {
            auto o = with(true);
            o.own_precond = make_multigrid(h, type);
            const auto r = solve(box.problem, o);
            check(r.error_code == 0, std::string("multigrid in ") + type);
            return r.iterations;
        };
        const int base = count("double");
        check(base < 25 && 3 * base < jacobi, "multigrid takes " + std::to_string(base) + " iterations, Jacobi " + std::to_string(jacobi));
        check(count("posit<16,2>") <= base + 2 && count("posit<12,2>") <= base + 5, "and in few bits hardly more");
    }

    // What one cycle does against what the model says.
    const auto box = projection_case(16);
    const auto h = coarsen(box);
    const cell_multigrid<counted> M(h);
    std::vector<double> z(box.problem.n());
    tally() = {};
    M.solve(box.problem.b, z);
    const auto is = tally(), model = v_cycle_cost(h);
    check(std::abs(is.add - model.add) < 0.05 * is.add && std::abs(is.mul - model.mul) < 0.05 * is.mul && is.div == 0,
          "V-cycle: the model says " + std::to_string(model.add) + " + " + std::to_string(model.mul) + ", MTL5 does " + std::to_string(is.add) + " + " + std::to_string(is.mul));
}

// Returns the iterations of 12 steps. Each must leave at most rtol of the divergence.
template <typename T>
int flow(const projection& box, double rtol, bool warm, double each) {
    smoke_plume plume(box);
    auto p = box.problem;
    int iterations = 0;
    for (int k = 0; k < 12; ++k) {
        plume.step(rtol, warm, [&](const std::vector<double>& b, double tolerance) {
            const double size = norm2(b);
            p.b = b;
            for (double& v : p.b) v /= size;
            auto r = solve_spd<T>(p, with(true, precond::jacobi, tolerance / size));
            iterations += r.iterations;
            for (double& v : r.x) v *= size;
            return r.x;
        }, each);
        check(plume.divergence_left() <= 1.01 * rtol, "step " + std::to_string(k + 1) + " leaves " + std::to_string(plume.divergence_left() / rtol) + " of its tolerance");
    }
    const auto [least, most] = std::minmax_element(plume.smoke().begin(), plume.smoke().end());
    check(*least >= 0 && *most <= 1 + 1e-12 && plume.fastest() > 0.01, "the smoke moves, and is neither made nor lost beyond its bounds");
    for (std::size_t i = 0; i < box.unknown.size(); ++i)
        if (box.unknown[i] < 0 && plume.smoke()[i] != 0) check(false, "smoke inside the sphere");
    return iterations;
}

void steps() {
    const auto open = projection_case(8), sphere = projection_case(8, {.obstacle = 0.2});
    const int cold = flow<double>(open, 1e-3, false, 0), warm = flow<double>(open, 1e-3, true, 0);
    check(warm < cold, "a warm start takes " + std::to_string(warm) + " iterations, a cold one " + std::to_string(cold));
    flow<double>(sphere, 1e-6, true, 0);

    // Under a solid lid in the smoke nothing lifts: the faces beside solid cells stay still.
    const auto lid = closed_box({8, 8, 8}, [](std::size_t i, std::size_t j, std::size_t k) { return k == 1 && i > 1 && i < 6 && j > 1 && j < 6; });
    smoke_plume under(lid);
    bool still = true;
    under.step(1e-3, false, [&](const std::vector<double>& b, double) { return std::vector<double>(b.size(), 0.0); });
    for (std::size_t j = 2; j < 6; ++j)
        for (std::size_t i = 2; i < 6; ++i)
            for (const std::size_t k : {1, 2}) still = still && under.velocity()[2][i + 8 * (j + 8 * k)] == 0;
    check(still, "no flow through a solid face");
    flow<sw::universal::posit<20, 2>>(open, 1e-9, true, 1e-2);   // three times what it can do in one solve
}

} // namespace

int main() {
    boxes();
    constants();
    long_range();
    takum_sums();
    multigrid();
    steps();
    if (g_failures) { std::cerr << g_failures << " check(s) failed\n"; return EXIT_FAILURE; }
    std::cout << "pressure projection: ok\n";
    return EXIT_SUCCESS;
}
