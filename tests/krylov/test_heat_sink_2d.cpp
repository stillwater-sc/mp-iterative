// The heat sink application (epic #54) in the small: physics, solvers, observer
// and accumulators, on grids that solve in milliseconds.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include <sw/mp_iterative/benchmark/counting_scalar.hpp>
#include <sw/mp_iterative/benchmark/spd_solvers.hpp>
#include <universal/number/posit/posit.hpp>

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

// Uniform conductivity, T = f(x) (1 - y^2) with f = 1 + 3 x^2 - 2 x^3.
double error_against_known_solution(std::size_t m) {
    const auto f = [](double x) { return 1 + x * x * (3 - 2 * x); };
    auto s = heat_sink_params::uniform(400);
    s.source = [&](double x, double y) { return -400 * ((6 - 12 * x) * (1 - y * y) - 2 * f(x)); };
    const auto r = solve_spd<double>(heat_sink_2d(m, s), {.rtol = 1e-12});
    double e = 0;
    for (std::size_t j = 0; j < m; ++j)
        for (std::size_t i = 0; i < m; ++i) {
            const double x = (i + 0.5) / m, y = (j + 0.5) / m;
            e = std::max(e, std::abs(r.x[j * m + i] - f(x) * (1 - y * y)));
        }
    return e;
}

void physics() {
    const double order = std::log2(error_against_known_solution(16) / error_against_known_solution(32));
    check(order > 1.9 && order < 2.1, "second order on uniform copper, got " + std::to_string(order));

    // All the heat that goes in leaves through the top.
    const std::size_t m = 24;
    const heat_sink_params s;
    const auto p = heat_sink_2d(m, s);
    const auto r = solve_spd<double>(p, {.rtol = 1e-12});
    double in = 0, out = 0;
    for (const double v : p.b) in += v;
    for (std::size_t i = 0; i < m; ++i) {
        const bool fin = static_cast<std::size_t>((i + 0.5) / m * 10) % 2 == 0;
        out += 2 * (fin ? s.k_sink : s.k_air) * r.x[(m - 1) * m + i];
    }
    check(std::abs(in - out) < 1e-9 * in, "heat is conserved");
    check(*std::min_element(r.x.begin(), r.x.end()) > 0, "nowhere is colder than ambient");

    // The temperature is proportional to the power and to the width squared.
    auto t = s;
    t.power *= 3;
    t.width = 2;
    const auto scaled = solve_spd<double>(heat_sink_2d(m, t), {.rtol = 1e-12});
    check(std::abs(scaled.x[0] / r.x[0] - 12) < 1e-8, "scales with power and width");

    // Conductivities whose product is out of range.
    for (const double k : {1e200, 1e-200}) {
        const auto extreme = heat_sink_2d(4, heat_sink_params::uniform(k));
        const auto one = heat_sink_2d(4, heat_sink_params::uniform(1));
        bool scaled_matrix = true;
        for (std::size_t i = 0; i < 16; ++i)
            for (const auto& [j, v] : extreme.A.row(i))
                scaled_matrix = scaled_matrix && std::abs(v / k - one.A.row(i).at(j)) < 1e-12;
        check(scaled_matrix, "a uniform conductivity only scales the matrix");
    }

    // At a face between extremes the poor conductor decides: 2 lo.
    const auto face = heat_sink_2d(20, {.k_die = 1e-200, .k_interface = 1e200});
    check(std::abs(face.A.row(2 * 20).at(3 * 20) / -2e-200 - 1) < 1e-12, "a face keeps the poor conductor's 2 lo");

    check(refused([] { heat_sink_2d(8, {.k_air = 0}); }), "a zero conductivity is refused");
    check(refused([] { heat_sink_2d(8, {.width = -1}); }), "a negative width is refused");
    check(refused([] { heat_sink_2d(8, heat_sink_params::uniform(1e308)); }), "a matrix out of range is refused");
    check(refused([] { heat_sink_2d(8, {.power = 1e300, .width = 1e50}); }), "a right-hand side out of range is refused");
    check(refused([] { heat_sink_2d(8, {.power = 1e-300, .width = 1e-150}); }), "a right-hand side that underflows is refused");
    check(refused([] { solve_spd<float>(heat_sink_2d(8, {.power = 1e-60}), {}); }), "and one that underflows in the solver's type");
    check(refused([] { solve_spd<float>(heat_sink_2d(8, {.power = 1e100}), {}); }), "or overflows in it");
    check(refused([] { solve_spd<float>(heat_sink_2d(8, {.power = 0x1p-124}), {}); }), "or is subnormal in it");
    for (const double k : {1e-50, 1e50})
        check(refused([&] { solve_spd<float>(heat_sink_2d(8, heat_sink_params::uniform(k)), {}); }), "so is a matrix out of its range");
    using posit = sw::universal::posit<32, 2>;
    check(refused([] { solve_spd<posit>(heat_sink_2d(8, {.power = 0x1.8p126}), {}); }), "a posit does not saturate silently");
    check(!refused([] { solve_spd<posit>(heat_sink_2d(8, {.power = 0x1p126}), {.max_iterations = 1}); }), "its largest value is accepted");
    for (const double w : {1e200, 1e-200}) check(refused([&] { heat_sink_2d(8, {.width = w}); }), "an area out of range is refused");
    check(refused([] { heat_sink_2d(8, {.fins = 0}); }), "no fins are refused");
}

void contrast() {
    // With the diagonal preconditioner, material contrast hardly costs CG anything.
    const auto uniform = solve_spd<double>(heat_sink_2d(24, heat_sink_params::with_contrast(1)), {});
    const auto extreme = solve_spd<double>(heat_sink_2d(24, heat_sink_params::with_contrast(1e6)), {});
    check(uniform.error_code == 0 && extreme.error_code == 0 && extreme.iterations < 2 * uniform.iterations,
          "contrast 1e6: " + std::to_string(extreme.iterations) + " iterations, " + std::to_string(uniform.iterations) + " at contrast 1");
}

void solvers() {
    const auto p = heat_sink_2d(16);
    const auto run = [&](spd_method m, double omega = 1) {
        const auto r = solve_spd<double>(p, {.method = m, .omega = omega, .rtol = 1e-6, .max_iterations = 100000});
        check(r.error_code == 0 && r.residual <= 1.01e-6, "a comparison solver converges");
        return r.iterations;
    };
    const int jacobi = run(spd_method::jacobi), gs = run(spd_method::sor), sor = run(spd_method::sor, 1.8);
    const int sd = run(spd_method::steepest_descent), cg = run(spd_method::cg);
    check(cg < sor && sor < gs && gs < jacobi && 10 * cg < sd, "CG beats SOR beats Gauss-Seidel beats Jacobi: " +
          std::to_string(cg) + ' ' + std::to_string(sor) + ' ' + std::to_string(gs) + ' ' + std::to_string(jacobi) + ", steepest descent " + std::to_string(sd));
    // Quadratic forms of a faint or fierce source are out of float's range.
    for (const double power : {1e-25, 1e25}) {
        auto s = heat_sink_params::uniform(1);
        s.power = power;
        std::vector<double> last(64);
        const auto r = solve_spd<float>(heat_sink_2d(8, s), {.method = spd_method::steepest_descent, .rtol = 1e-3}, [&](int, const auto& x, double) {
            for (std::size_t i = 0; i < 64; ++i) last[i] = x(i);
        });
        check(r.error_code == 0 && r.residual < 1.1e-3 && last == r.x, "steepest descent scales a right-hand side far from 1");
    }
    check(refused([&] { run(spd_method::sor, 2); }), "omega = 2 is refused");
    check(refused([] { spd_method_from("cgs"); }), "an unknown solver is refused");
}

void observer() {
    const auto p = heat_sink_2d(16);
    const auto reference = reference_solution(p);
    std::vector<int> seen;
    std::vector<double> energy, last;
    const auto r = solve_spd<double>(p, {}, [&](int k, const auto& x, double) {
        seen.push_back(k);
        last.assign(p.n(), 0);
        for (std::size_t i = 0; i < p.n(); ++i) last[i] = x(i);
        energy.push_back(energy_error(p, last, reference));
    });
    bool in_order = static_cast<int>(seen.size()) == r.iterations + 1, falling = true;
    for (std::size_t k = 0; k < seen.size(); ++k) in_order = in_order && seen[k] == static_cast<int>(k);
    for (std::size_t k = 1; k < energy.size(); ++k) falling = falling && energy[k] < energy[k - 1];
    check(in_order, "the observer sees every iterate once, from 0");
    check(falling, "CG lowers the energy norm of the error in every iteration");
    check(last == r.x, "the last iterate seen is the solution");

    // MTL5 scales a system this small in float; the observer must not notice.
    heat_sink_params faint;
    faint.power = 1e-20;
    const auto f = solve_spd<float>(heat_sink_2d(16, faint), {.rtol = 1e-3}, [&](int, const auto& x, double) {
        for (std::size_t i = 0; i < p.n(); ++i) last[i] = x(i);
    });
    check(f.error_code == 0 && f.x[0] > 0 && last == f.x, "iterates of a scaled solve are in the units of b");

    // Watching, and routing the product through an operator, change nothing.
    const auto plain = solve_application<double>(p, 1e-8, 1000);
    check(plain.iterations == r.iterations && plain.x == r.x, "bit for bit MTL5's own CG");
}

template <typename MatvecAcc, typename DotAcc>
op_counts counts(const application_problem& p) {
    tally() = {};
    const auto r = solve_spd<counted, MatvecAcc, DotAcc>(p, {.rtol = 1e-30, .max_iterations = 5});
    check(r.iterations == 5, "ran the requested iterations");
    return tally();
}

void accumulators() {
    // Each accumulator gets its own part of CG: the product with A sums nnz
    // terms into n results, a dot product sums n terms into one.
    const auto p = heat_sink_2d(12);
    const double n = static_cast<double>(p.n()), nnz = static_cast<double>(p.A.nnz());
    const auto matvec = counts<counting_accumulator, void>(p), dot = counts<void, counting_accumulator>(p);
    const auto both = counts<counting_accumulator, counting_accumulator>(p), none = counts<void, void>(p);
    check(matvec.acc_round >= 5 * n && matvec.acc_mac * n == matvec.acc_round * nnz, "the first accumulator sums the rows of A x only");
    check(dot.acc_round >= 10 && dot.acc_mac == dot.acc_round * n, "the second sums the dot products only");
    // What the cost study prices: five iterations, plus the first and last look
    // at the true residual.
    for (const auto& [measured, a, d] : {std::tuple{none, false, false}, {matvec, true, false}, {dot, false, true}, {both, true, true}}) {
        const auto model = krylov_iteration_cost(krylov_method::cg, 0, shape_of(p), precond::jacobi, a, d);
        const auto near = [&](double counted, double predicted) { return counted >= 5 * predicted && counted <= 7 * predicted + 4 * n; };
        check(near(measured.add, model.add) && near(measured.mul, model.mul) && near(measured.acc_mac, model.acc_mac) &&
                  near(measured.acc_round, model.acc_round), "the cost model counts each accumulator's sums");
    }
    check(both.acc_mac == matvec.acc_mac + dot.acc_mac && none.acc_mac == 0, "together they cover both");
}

void stored_ic0() {
    const auto p = heat_sink_2d(24);
    using small = sw::universal::posit<8, 1>;
    const auto run = [&]<typename Store, typename Work>(bool scaled) {
        auto L = factor_ic0(p.A, scaled);
        round_factor<Store>(L);
        return solve_spd<double>(p, {.pc = precond::ic0, .own_precond = std::make_shared<ic0_solver<Work>>(L)});
    };
    // In double, MTL5's ic_0 to the last bit or two, scaled or not.
    const auto mtl5 = solve_spd<double>(p, {.pc = precond::ic0}), jacobi = solve_spd<double>(p, {});
    for (const bool scaled : {false, true}) {
        const auto r = run.template operator()<double, double>(scaled);
        double worst = 0;
        for (std::size_t i = 0; i < p.n(); ++i) worst = std::max(worst, std::abs(r.x[i] / mtl5.x[i] - 1));
        check(r.error_code == 0 && std::abs(r.iterations - mtl5.iterations) <= 1 && worst < 1e-7, "the stored IC(0) in double is MTL5's");
    }
    const auto stored = run.template operator()<small, double>(true), applied = run.template operator()<double, small>(true);
    check(stored.error_code == 0 && stored.iterations <= 1.1 * mtl5.iterations,
          "8 bits are enough to store the factor: " + std::to_string(stored.iterations) + " iterations, " + std::to_string(mtl5.iterations) + " in double");
    check(applied.iterations > 1.3 * mtl5.iterations, "but not to apply it: " + std::to_string(applied.iterations));
    check(mtl5.iterations < jacobi.iterations, "IC(0) beats the diagonal");

    // A factor out of the storage type's range is refused; steepest descent takes one too.
    const auto does_not_fit = [](const auto& f) {
        try { f(); } catch (const std::runtime_error&) { return true; }
        return false;
    };
    for (const double k : {1e100, 1e-120}) {
        auto L = factor_ic0(heat_sink_2d(8, heat_sink_params::uniform(k)).A, false);
        check(does_not_fit([&] { ic0_solver<float> M(L); }), "a diagonal out of the work type's range is refused");
        check(does_not_fit([&] { round_factor<float>(L); }), "a diagonal out of the storage type's range is refused");
    }
    // The diagonal of this factor, 1 and 2^106, fits float; the entry 2^130 below it does not.
    assembly steep(2, 2);
    steep.add(0, 0, 1.0);
    steep.add(0, 1, 0x1p130);
    steep.add(1, 0, 0x1p130);
    steep.add(1, 1, 0x1p260 + 0x1p212);
    auto S = factor_ic0(steep, false);
    check(does_not_fit([&] { ic0_solver<float> M(S); }) && does_not_fit([&] { round_factor<float>(S); }), "so is an entry below it");
    // Scaled, a matrix at the edge of double's range is no trouble: x = (32, -32).
    assembly tiny(2, 2);
    for (const std::size_t i : {0, 1}) {
        tiny.add(i, i, 0x1p-1020);
        tiny.add(i, 1 - i, 0x1p-1020 * 31 / 32);
    }
    std::vector<double> z(2);
    ic0_solver<double>(factor_ic0(tiny, true)).solve({0x1p-1020, -0x1p-1020}, z);
    check(std::abs(z[0] - 32) < 1e-12 && std::abs(z[1] + 32) < 1e-12, "the scaled factor does not need range");
    assembly wide(2, 2);   // S r underflows before it is normalized
    wide.add(0, 0, 0x1p1020);
    wide.add(0, 1, 0.5);
    wide.add(1, 0, 0.5);
    wide.add(1, 1, 0x1p-1020);
    ic0_solver<double>(factor_ic0(wide, true)).solve({0x1p-565, 0}, z);
    check(std::abs(z[1] / (-0x1p-565 * 2 / 3) - 1) < 1e-12, "nor does the residual");
    assembly indefinite(1, 1);
    indefinite.add(0, 0, -1.0);
    for (const bool scaled : {false, true}) {
        bool thrown = false;
        try { factor_ic0(indefinite, scaled); } catch (const std::runtime_error&) { thrown = true; }
        check(thrown, "a negative pivot is refused");
    }
    const auto q = heat_sink_2d(8);
    const auto sd = [&](std::shared_ptr<const opaque_precond> M) {
        return solve_spd<double>(q, {.method = spd_method::steepest_descent, .pc = precond::ic0, .rtol = 1e-6, .max_iterations = 100000, .own_precond = M});
    };
    struct recorder final : opaque_precond {
        explicit recorder(const ic0_factor& f) : M(f) {}
        void solve(const std::vector<double>& r, std::vector<double>& z) const override { ++calls; M.solve(r, z); }
        ic0_solver<double> M;
        mutable int calls = 0;
    };
    const auto recorded = std::make_shared<recorder>(factor_ic0(q.A, false));
    const auto own = sd(recorded), other = sd(nullptr);
    check(own.error_code == 0 && other.error_code == 0 && std::abs(own.iterations - other.iterations) <= 1, "steepest descent converges with it");
    check(recorded->calls == own.iterations, "and calls it once per iteration");
}

} // namespace

int main() {
    physics();
    contrast();
    solvers();
    observer();
    accumulators();
    stored_ic0();
    if (g_failures == 0) std::cout << "test_heat_sink_2d: PASS\n";
    return g_failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
