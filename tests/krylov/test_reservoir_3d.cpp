// The reservoir application (epic #56) in the small: the rock, the flow, the
// barrier that hides an error from the residual, IC(0) computed in few bits,
// the scaled solve and the SPE10 reader.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include <sw/mp_iterative/benchmark/spd_application.hpp>
#include <sw/mp_iterative/benchmark/spe10.hpp>

namespace {

using namespace sw::mp_iterative;
using namespace sw::mp_iterative::benchmark;

int g_failures = 0;

void check(bool ok, const std::string& what) {
    if (!ok) { std::cerr << "FAIL: " << what << '\n'; ++g_failures; }
}

template <typename E = std::invalid_argument, typename F>
bool refused(F f) {
    try { f(); } catch (const E&) { return true; }
    return false;
}

const spd_options with_ic0{.pc = precond::ic0, .rtol = 1e-10, .max_iterations = 5000};

// Homogeneous rock in the unit cube, p = cos(pi x) cos(pi y) cos(pi z).
double error_against_known_solution(std::size_t m) {
    const double h = 1.0 / m;
    const auto exact = [](double x, double y, double z) { return std::cos(pi * x) * std::cos(pi * y) * std::cos(pi * z); };
    const rock box{.cells = {m, m, m}, .k = std::vector<double>(m * m * m, 1.0), .anisotropy = 0.1, .size = {h, h, h}};
    const auto p = darcy_flow(box, {.source = [&](double x, double y, double z) { return 2.1 * pi * pi * exact(x, y, z); }, .pressure = exact}).problem;
    const auto r = solve_spd<double>(p, with_ic0);
    const auto& x = r.x;
    check(r.error_code == 0 && std::all_of(x.begin(), x.end(), [](double v) { return std::isfinite(v); }), "the known solution converges");
    double e = 0;
    for (std::size_t i = 0; i < p.n(); ++i) e = std::max(e, std::abs(x[i] - exact((i % m + 0.5) * h, (i / m % m + 0.5) * h, (i / (m * m) + 0.5) * h)));
    return e;
}

double contrast_of(const rock& r) {
    const auto [lo, hi] = std::minmax_element(r.k.begin(), r.k.end());
    return *hi / *lo;
}

void physics() {
    const double order = std::log2(error_against_known_solution(8) / error_against_known_solution(16));
    check(order > 1.7 && order < 2.1, "close to second order, got " + std::to_string(order));

    const auto c = reservoir_case(8);
    const auto r = solve_spd<double>(c.problem, with_ic0);
    double produced = 0;
    for (std::size_t w = 1; w < 5; ++w) {
        check(c.rate(w, r.x) < 0, "a producer produces");
        produced -= c.rate(w, r.x);
    }
    check(std::abs(c.rate(0, r.x) / produced - 1) < 1e-8, "what is injected is produced");
    check(*std::min_element(r.x.begin(), r.x.end()) > -1e-6 && *std::max_element(r.x.begin(), r.x.end()) < 1 + 1e-6, "pressures between those of the wells");

    // Along a row of cells of unequal size: transmissibility k dy dz / dx.
    const auto line = darcy_flow({.cells = {3, 1, 1}, .k = {2, 2, 2}, .size = {4, 3, 5}}).problem;
    check(std::abs(line.A.row(0).at(1) + 2 * 3 * 5 / 4.0) < 1e-12, "the shape of a cell enters the matrix");
}

void rocks() {
    check(std::abs(contrast_of(reservoir_rock(8, {.contrast = 1})) - 1) < 1e-12, "contrast 1 is homogeneous");
    check(std::abs(contrast_of(reservoir_rock(8, {.contrast = 1e6})) / 1e6 - 1) < 1e-9, "the contrast asked for");
    const auto at = [](const reservoir_params& s) { return reservoir_rock(8, s).k[4 * 64]; };   // in the hole
    check(at({.barrier = shale::closed}) == std::exp(-12.0), "a closed barrier has no hole");
    check(at({.barrier = shale::hole}) != std::exp(-12.0), "a barrier with a hole has one");
    check(reservoir_case(8, {.upper_wells = true}).wells[0].size() == 4, "the upper wells end at the barrier");
    check(reservoir_rock(8, {.seed = 8}).k != reservoir_rock(8).k, "another seed is other rock");

    check(refused([] { reservoir_3d(0); }), "no cells");
    check(refused([] { reservoir_3d(4, {.contrast = 0.5}); }), "a contrast below 1");
    check(refused([] { reservoir_3d(4, {.contrast = std::nan("")}); }), "a contrast that is not a number");
    check(refused([] { reservoir_3d(4, {.vertical = 0}); }), "no vertical permeability");
    check(refused([] { darcy_flow({.cells = {2, 2, 2}, .k = {1, 1}}); }), "too few permeabilities");
    check(refused([] { darcy_flow({.cells = {2, 1, 1}, .k = {1e200, 1e200}}); }), "products out of range");
    check(refused([] { darcy_flow({.cells = {1, 1, 1}, .k = {1e-300}}, {.well = 1e-100}); }), "a well that rounds to nothing");
    check(refused([] { darcy_flow({.cells = {3, 3, 1}, .k = std::vector<double>(9, 1.0)}, {.well = 1e-20}); }), "a well that the rock's coefficients swallow");
    const auto half = std::size_t(1) << (std::numeric_limits<std::size_t>::digits - 1);
    check(refused([&] { darcy_flow({.cells = {half + 1, 2, 1}, .k = {1, 1}}); }), "a number of cells that wraps around");
}

// Cut off below the barrier, the pressure there hardly shows in the residual:
// CG stops at 1e-8 with the lower half still wrong, and gets there at 1e-13.
void hidden_error() {
    const auto p = reservoir_3d(8, {.barrier = shale::closed, .upper_wells = true});
    const auto reference = reference_solution(p);
    const auto below = [&](double rtol) {
        const auto r = solve_spd<double>(p, {.pc = precond::ic0, .rtol = rtol, .max_iterations = 5000});
        check(r.error_code == 0 && r.residual < 2 * rtol, "converged to " + std::to_string(rtol));
        double e = 0, n = 0;
        for (std::size_t i = p.n() / 2; i < p.n(); ++i) { e += std::pow(r.x[i] - reference[i], 2); n += std::pow(reference[i], 2); }
        return std::sqrt(e / n);
    };
    // The reference itself must not be fooled: here the third unknown hardly shows.
    application_problem q{"hidden", assembly(3, 3), {1, 1e-32, 1e-40}, krylov_method::cg, 0, precond::none};
    for (const auto& [i, v] : {std::pair{0, 1.0}, {1, 1e-20}, {2, 1e-40}}) q.A.add(i, i, v);
    bool right = true;
    try { right = std::abs(reference_solution(q, 1)[2] - 1) < 1e-9; } catch (const std::runtime_error&) {}
    check(right, "a reference solution is right or refused");
    // Two blocks singular but for the last digit: one iteration a pass leaves a third of the error.
    const double tiny = std::numeric_limits<double>::epsilon();
    application_problem s{"blocks", assembly(4, 4), {1, 1, 1, 1}, krylov_method::cg, 0, precond::none};
    for (const auto& [i, t] : {std::pair{0, tiny}, {2, 2 * tiny}}) { s.A.add(i, i, 1); s.A.add(i + 1, i + 1, 1 + t); s.A.add(i, i + 1, -1); s.A.add(i + 1, i, -1); }
    right = true;
    try { right = std::abs(reference_solution(s, 1)[3] * tiny - 1) < 1e-2; } catch (const std::runtime_error&) {}
    check(right, "and so is one whose corrections are still large");

    const double loose = below(1e-8), tight = below(1e-13);
    std::printf("error below the closed barrier: %.2e at 1e-8, %.2e at 1e-13\n", loose, tight);
    check(loose > 0.1, "a small residual hides the error below the barrier");
    check(tight < 1e-2, "a smaller one does not");
}

void preconditioners() {
    using sw::universal::posit;
    const auto p = reservoir_3d(8);
    const int base = solve_spd<double>(p, with_ic0).iterations;
    const auto count = [&](const ic0_factor& L) {
        auto o = with_ic0;
        o.own_precond = make_ic0(L, "double", "double");
        const auto r = solve_spd<double>(p, o);
        return r.error_code == 0 ? r.iterations : 1000000;
    };
    for (const bool scaled : {false, true}) {
        check(std::abs(count(factor_ic0(p.A, scaled)) - base) <= 2, "a factor computed in double");
        check(count(factor_ic0<posit<20, 2>>(p.A, scaled)) <= base * 1.2, "a factor computed in 20 bits");
    }
    check(refused<std::runtime_error>([&] { factor_ic0<posit<4, 0>>(p.A, true); }), "the breakdown in 4 bits is reported");
    assembly large(1, 1);
    large.add(0, 0, 1e100);
    check(refused<std::runtime_error>([&] { factor_ic0<float>(large, false); }), "an entry that float cannot hold");
}

void scaled_solves() {
    const auto p = reservoir_3d(8);
    const auto [q, e] = scaled_by_diagonal(p);
    for (std::size_t i = 0; i < p.n(); ++i) {
        check(q.A.diagonal(i) >= 0.5 && q.A.diagonal(i) <= 2, "a diagonal near 1");
        for (const auto& [j, v] : q.A.row(i)) check(std::ldexp(v, -e[i] - e[j]) == p.A.row(i).at(j), "scaling is exact");
    }
    solve_options o{with_ic0, true};
    std::vector<double> last;
    int calls = 0;
    const auto r = solve(p, o, "posit<48,2>", "naive", "naive", [&](int, const std::vector<double>& x, double) { last = x; ++calls; });
    check(r.error_code == 0 && r.residual < 1e-8, "a scaled solve solves the system given");
    check(forward_error(p, r.x, reference_solution(p)) < 1e-6, "in its own unknowns");
    check(last == r.x && calls >= r.iterations, "and so does its observer");
    o.own_precond = make_ic0(factor_ic0(p.A, true), "double", "double");
    check(refused([&] { solve(p, o); }), "a preconditioner of the unscaled matrix");
}

// A file of 2 x 1 x 3 cells in the layout of spe_perm.dat.
void spe10_files() {
    std::random_device any;   // tests in two build trees can run at once
    const auto file = std::filesystem::temp_directory_path() / ("mp_iterative_test_reservoir_3d_" + std::to_string(any()) + "_" + std::to_string(any()) + ".dat");
    const auto write = [&](const std::string& text) { std::ofstream(file) << text; };
    const auto read = [&](std::size_t first, std::size_t last) { return read_spe10(file.string(), first, last, {2, 1, 3}); };
    write("1 2 3 4\n5 6\n  1 2 3 4 5 6 \n .1 .2 .3 .4 .5 .6\n");
    const auto r = read(2, 3);
    check(r.cells == std::array<std::size_t, 3>{2, 1, 2}, "two layers");
    check(r.k == std::vector<double>{3, 4, 5, 6} && r.k_vertical == std::vector<double>{.3, .4, .5, .6}, "their permeabilities");
    const auto p = darcy_flow(r, spe10_wells(r)).problem;
    check(solve_spd<double>(p, with_ic0).error_code == 0, "a solve on them");
    check(refused([&] { read(0, 1); }) && refused([&] { read(3, 2); }) && refused([&] { read(1, 4); }), "layers that are not there");
    write("1 2 3 4 5 6 1 2 3 4 5 6 1 2");
    check(refused<std::runtime_error>([&] { read(1, 1); }), "a file cut short");
    write("1 2 3 4 5 6 1 2 3 4 5 7 1 2 3 4 5 6");
    check(refused<std::runtime_error>([&] { read(1, 3); }), "Kx and Ky that differ");
    std::filesystem::remove(file);
    check(refused<std::runtime_error>([&] { read(1, 1); }), "no file");
}

} // namespace

int main() try {
    physics();
    rocks();
    hidden_error();
    preconditioners();
    scaled_solves();
    spe10_files();
    if (g_failures == 0) std::cout << "test_reservoir_3d: all tests passed\n";
    return g_failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
} catch (const std::exception& e) {
    std::cerr << "FAIL: " << e.what() << '\n';
    return EXIT_FAILURE;
}
