// The double glazing application (epic #55): the problem against known answers,
// the eight solvers with everything chosen at run time against solve_application,
// and what a low-precision preconditioner does to each family of solvers.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <sw/mp_iterative/benchmark/accumulator_choice.hpp>
#include <sw/mp_iterative/benchmark/nonsymmetric_solvers.hpp>
#include <universal/number/posit/posit.hpp>

using namespace sw::mp_iterative;
using namespace sw::mp_iterative::benchmark;
using posit12 = sw::universal::posit<12, 2>;
using posit32 = sw::universal::posit<32, 2>;

int failures = 0;
void check(bool ok, const std::string& what) {
    if (!ok) { std::printf("FAIL: %s\n", what.c_str()); ++failures; }
}

template <typename F>
bool refuses(F f) {
    try { f(); } catch (const std::invalid_argument&) { return true; }
    return false;
}

template <typename T, typename MatvecAcc = void>
chosen_operator<T> product(const mtl::mat::compressed2D<T>& A) { return chosen_operator<T>::template with<MatvecAcc>(A); }

template <typename T = double, typename P = T>
nonsymmetric_outcome run(const application_problem& p, krylov_method m, int param, precond pc = precond::ilu0, int limit = 3000, double rtol = 1e-8) {
    return solve_nonsymmetric<T>(p, {m, param, rtol, limit}, product<T>, *make_precond<T, P>(p, pc));
}

struct choice { krylov_method method; int param; };
const std::vector<choice> eight{{krylov_method::gmres, 30}, {krylov_method::bicg, 0}, {krylov_method::cgs, 0}, {krylov_method::bicgstab, 0},
                                {krylov_method::bicgstab_ell, 4}, {krylov_method::idr_s, 4}, {krylov_method::qmr, 0}, {krylov_method::tfqmr, 0}};

// First-order upwind on u = exp(x) cos(y): halving the cells halves the error.
void order() {
    double previous = 0;
    for (const std::size_t m : {16, 32}) {
        double_glazing_params s{.eps = 0.1};
        s.wall = [](double x, double y) { return std::exp(x) * std::cos(y); };
        s.source = [](double x, double y) { return std::exp(x) * (2 * y * (1 - x * x) * std::cos(y) + 2 * x * (1 - y * y) * std::sin(y)); };
        const auto r = run(double_glazing_2d(m, s), krylov_method::gmres, 30, precond::ilu0, 3000, 1e-11);
        // std::max skips a NaN, so a broken solve would have no error at all.
        check(std::all_of(r.x.begin(), r.x.end(), [](double v) { return std::isfinite(v); }), "the manufactured solution is finite");
        double e = 0;
        for (std::size_t j = 0; j < m; ++j)
            for (std::size_t i = 0; i < m; ++i)
                e = std::max(e, std::abs(r.x[j * m + i] - s.wall(-1 + (2 * i + 1.0) / m, -1 + (2 * j + 1.0) / m)));
        if (m > 16) check(previous / e > 1.8 && previous / e < 2.2, "the error halves with the cell size: " + std::to_string(previous / e));
        previous = e;
    }
}

// Turned by a quarter four times, the solutions add up to 1. So the mean is 1/4,
// and by the maximum principle every temperature is between the walls'.
void physics() {
    for (const double wind : {0.0, 1.0, -1.0}) {
        const auto p = double_glazing_2d(20, double_glazing_params{.wind = wind});
        const auto r = run(p, krylov_method::gmres, 30, precond::ilu0, 3000, 1e-12);
        double mean = 0;
        for (const double v : r.x) mean += v / static_cast<double>(p.n());
        check(std::abs(mean - 0.25) < 1e-9, "the mean temperature is 1/4");
        const auto [low, high] = std::minmax_element(r.x.begin(), r.x.end());
        check(*low > 0 && *high < 1, "the temperatures are between the walls'");
    }
    bool symmetric = true, still = true;
    const auto moving = double_glazing_2d(8), calm = double_glazing_2d(8, double_glazing_params{.wind = 0});
    const auto entry = [](const application_problem& p, std::size_t i, std::size_t j) {
        for (const auto& [c, v] : p.A.row(i)) if (c == j) return v;
        return 0.0;
    };
    for (std::size_t i = 0; i < moving.n(); ++i)
        for (std::size_t j = 0; j < i; ++j) {
            symmetric = symmetric && entry(moving, i, j) == entry(moving, j, i);
            still = still && entry(calm, i, j) == entry(calm, j, i);
        }
    check(!symmetric && still, "the wind, and only the wind, makes the matrix nonsymmetric");
    check(refuses([] { double_glazing_2d(8, 0.0); }) && refuses([] { double_glazing_2d(8, -1.0); }) && refuses([] { double_glazing_2d(0); })
              && refuses([] { double_glazing_2d(8, double_glazing_params{.wind = std::numeric_limits<double>::infinity()}); }),
          "no diffusion, no cells and an infinite wind are refused");
}

// Choosing at run time changes nothing in the arithmetic.
template <typename T, typename P>
void same_as_templates(const application_problem& p, const std::string& what) {
    for (const auto& [method, param] : eight) {
        const auto a = run<T, P>(p, method, param, precond::ilu0, 200);
        const auto b = solve_application<T, void, P>(p, method, param, precond::ilu0, 1e-8, 200, p.b);
        std::size_t differ = 0;
        double most = 0;
        for (std::size_t i = 0; i < a.x.size(); ++i)
            if (a.x[i] != b.x[i]) { ++differ; most = std::max(most, std::abs(a.x[i] - b.x[i])); }
        char detail[160];
        std::snprintf(detail, sizeof detail, " (%zu values differ, by up to %.2e; iterations %d and %d, codes %d and %d)", differ, most, a.iterations,
                      b.iterations, a.error_code, b.error_code);
        check(differ == 0 && a.iterations == b.iterations && a.error_code == b.error_code,
              what + ", " + krylov_name(method) + ": as solve_application" + detail);
    }
}

void operators() {
    const auto p = double_glazing_2d(12);
    same_as_templates<double, double>(p, "double");
    same_as_templates<double, posit12>(p, "double with ILU(0) in posit<12,2>");
    same_as_templates<posit32, posit32>(p, "posit<32,2>");

    // The quire rounds each row sum once: compare with long double, which holds these sums.
    const auto A = p.A.matrix<posit32>();
    mtl::vec::dense_vector<posit32> v(p.n());
    for (std::size_t i = 0; i < p.n(); ++i) v(i) = posit32(1.0 / static_cast<double>(i + 3));
    using quire = typename exact_accumulator<posit32>::type;
    const auto naive = product<posit32>(A), exact = product<posit32, quire>(A);
    const auto off = [&](const auto& op, bool turned) {
        std::vector<long double> want(p.n(), 0.0L);
        for (std::size_t i = 0; i < p.n(); ++i)
            for (const auto& [j, a] : p.A.row(i))
                want[turned ? j : i] += static_cast<long double>(static_cast<double>(posit32(a))) * static_cast<double>(v(turned ? i : j));
        const auto y = turned ? trans(op) * v : op * v;
        double e = 0;
        for (std::size_t i = 0; i < p.n(); ++i) e += std::abs(static_cast<double>(static_cast<double>(y(i)) - want[i]));
        return e;
    };
    check(off(exact, false) < off(naive, false), "A x in a quire is more accurate");
    check(off(exact, true) < off(naive, true), "A^T x in a quire is more accurate");
    check(off(naive, true) < 1e-5, "trans is the transpose");
}

// <M^-1 r, s> = <r, M^-T s>, to the precision of M. BiCG and QMR rely on it.
double adjoint_mismatch(const application_problem& p, const any_precond<double>& M) {
    mtl::vec::dense_vector<double> r(p.n()), s(p.n()), z(p.n()), w(p.n());
    for (std::size_t i = 0; i < p.n(); ++i) { r(i) = std::sin(1.0 + i); s(i) = std::cos(2.0 * i); }
    M.solve(z, r);
    M.adjoint_solve(w, s);
    double a = 0, b = 0, size = 0;
    for (std::size_t i = 0; i < p.n(); ++i) { a += z(i) * s(i); b += r(i) * w(i); size += std::abs(z(i) * s(i)); }
    return std::abs(a - b) / size;
}
template <typename P>
double adjoint_mismatch(const application_problem& p) { return adjoint_mismatch(p, *make_precond<double, P>(p, precond::ilu0)); }

/// The identity once, a thousandth of it afterwards: GMRES then expects its first step to help, and it does harm.
struct changing_precond final : any_precond<double> {
    using vector = mtl::vec::dense_vector<double>;
    mutable int calls = 0;
    void solve(vector& z, const vector& r) const override {
        const double scale = calls++ == 0 ? 1 : 1e-3;
        for (std::size_t i = 0; i < r.size(); ++i) z(i) = scale * r(i);
    }
    void adjoint_solve(vector& z, const vector& r) const override { solve(z, r); }
};

// GMRES tests its estimate and, at the end of a cycle, the true residual, both in the same iteration.
void peak_of_a_closing_test() {
    const auto r = solve_nonsymmetric<double>(double_glazing_2d(8), {krylov_method::gmres, 30, 1e-8, 1}, product<double>, changing_precond{});
    check(r.residual > 2 && std::abs(r.peak / r.residual - 1) < 1e-9,
          "the peak includes the true residual at the end of a cycle: " + std::to_string(r.peak) + ", " + std::to_string(r.residual));
}

void solvers() {
    const auto p = double_glazing_2d(24);
    for (const auto& [method, param] : eight) {
        const auto r = run(p, method, param);
        check(r.error_code == 0 && r.residual < 2e-8, std::string(krylov_name(method)) + " converges with ILU(0)");
        if (method == krylov_method::gmres) check(r.peak == 1, "the residual of GMRES does not grow");
        if (method == krylov_method::cgs) check(r.peak > 1, "the residual of CGS does");
    }
    check(adjoint_mismatch<double>(p) < 1e-14 && adjoint_mismatch<float>(p) < 1e-6 && adjoint_mismatch<posit12>(p) < 1e-2,
          "the adjoint of the preconditioner is its adjoint, to its precision");

    // GMRES corrects itself at each restart. BiCG needs the same operator in both of its sequences.
    const auto large = double_glazing_2d(48);   // several restarts
    const auto gmres = run(large, krylov_method::gmres, 30), rough = run<double, posit12>(large, krylov_method::gmres, 30);
    check(gmres.error_code == 0 && gmres.residual < 2e-8, "GMRES with ILU(0) in double converges on the large problem");
    check(rough.error_code == 0 && rough.residual < 2e-8 && 10 * rough.iterations <= 13 * gmres.iterations,
          "GMRES with ILU(0) in posit<12,2>: " + std::to_string(rough.iterations) + " iterations, " + std::to_string(gmres.iterations) + " in double");
    const int limit = 5 * run(p, krylov_method::bicg, 0).iterations;
    check(run<double, posit12>(p, krylov_method::bicg, 0, precond::ilu0, limit).error_code != 0, "BiCG with ILU(0) in posit<12,2> does not converge");

    check(refuses([&] { run(p, krylov_method::cg, 0); }) && refuses([&] { run(p, krylov_method::minres, 0); }), "cg and minres are refused");
    check(refuses([&] { run(p, krylov_method::gmres, 0); }), "a restart of 0 is refused");
}

template <typename F>
bool refuses_pivot(F f) {
    try { f(); } catch (const std::runtime_error&) { return true; }
    return false;
}

/// Scales each entry by 1 or 1/2, others in each call.
struct wandering_precond final : any_precond<double> {
    using vector = mtl::vec::dense_vector<double>;
    mutable std::size_t calls = 0;
    void solve(vector& z, const vector& r) const override {
        ++calls;
        for (std::size_t i = 0; i < r.size(); ++i) z(i) = (i * calls) % 7 < 3 ? r(i) : r(i) / 2;
    }
    void adjoint_solve(vector& z, const vector& r) const override { solve(z, r); }
};

/// The identity, and NaN from call `good` on.
template <typename Value>
struct broken_precond final : any_precond<Value> {
    using vector = mtl::vec::dense_vector<Value>;
    explicit broken_precond(int calls) : good(calls) {}
    mutable int good;
    void solve(vector& z, const vector& r) const override {
        const bool ok = good-- > 0;
        for (std::size_t i = 0; i < r.size(); ++i) z(i) = ok ? r(i) : Value(std::nan(""));
    }
    void adjoint_solve(vector& z, const vector& r) const override { solve(z, r); }
};

/// The identity, but for a NaN in the last entry of the first result.
template <typename Value>
struct hiding_precond final : any_precond<Value> {
    using vector = mtl::vec::dense_vector<Value>;
    mutable int calls = 0;
    void solve(vector& z, const vector& r) const override {
        for (std::size_t i = 0; i < r.size(); ++i) z(i) = i + 1 < r.size() || calls > 0 ? r(i) : Value(std::nan(""));
        ++calls;
    }
    void adjoint_solve(vector& z, const vector& r) const override { solve(z, r); }
};

/// A NaN of the preconditioner ends the solve, and x is what the last whole cycle left.
template <typename Value>
void broken_after(const application_problem& p, krylov_method m, const std::string& name) {
    const auto solve = [&](int good, int max_iterations) {
        return solve_nonsymmetric<Value>(p, {m, 5, 1e-8, max_iterations}, product<Value>, broken_precond<Value>{good});
    };
    const int cycle = m == krylov_method::gmres_right ? 6 : 5;   // calls of M: one more for the update of x
    const auto start = std::vector<double>(p.n(), 0), first = solve(1000, 5).x;
    check(first != start, name + " moves in its first cycle");
    for (const int good : {0, 3, cycle - 1, cycle, cycle + 2}) {
        const auto nan = solve(good, 100);
        check(nan.error_code == 6 && nan.x == (good < cycle ? start : first),
              name + " keeps its last solution when the preconditioner breaks after " + std::to_string(good) + " calls: error " + std::to_string(nan.error_code));
    }
}

void flexible() {
    constexpr auto left = krylov_method::gmres, right = krylov_method::gmres_right, flex = krylov_method::fgmres;
    // With a linear preconditioner the two forms are the same method.
    const auto p = double_glazing_2d(24), large = double_glazing_2d(48);
    const auto a = run(large, right, 30), b = run(large, flex, 30);
    double apart = 0;
    for (std::size_t i = 0; i < large.n(); ++i) apart = std::max(apart, std::abs(a.x[i] - b.x[i]));
    check(a.error_code == 0 && b.error_code == 0 && a.residual < 2e-8 && b.residual < 2e-8, "GMRES on the right converges, in both forms");
    check(std::abs(a.iterations - b.iterations) <= 2 && apart < 1e-6,
          "both forms agree for a linear preconditioner: " + std::to_string(a.iterations) + " and " + std::to_string(b.iterations));

    // Only the flexible form has the residual it minimized when the preconditioner changes: it never grows.
    const auto changing = [&](krylov_method m) {
        return solve_nonsymmetric<double>(p, {m, 10, 1e-8, 5000}, product<double>, wandering_precond{});
    };
    const auto steady = changing(flex), misled = changing(right);
    check(steady.peak <= 1 + 1e-12 && misled.peak > 1.01,
          "largest residual under a changing preconditioner: " + std::to_string(steady.peak) + " flexible, " + std::to_string(misled.peak) + " not");

    // ILU(0) in 8 bits.
    using posit8 = sw::universal::posit<8, 2>;
    const int best = run(p, flex, 30).iterations, l = run<double, posit8>(p, left, 30).iterations,
              r = run<double, posit8>(p, right, 30).iterations;
    const auto f = run<double, posit8>(p, flex, 30);
    check(f.error_code == 0 && f.residual < 2e-8 && f.iterations <= 2 * best && r > 4 * best && l > r,
          "ILU(0) in posit<8,2>: " + std::to_string(l) + " iterations on the left, " + std::to_string(r) + " on the right, " +
              std::to_string(f.iterations) + " flexible, " + std::to_string(best) + " in double");

    // Factors in 8 bits applied in double are linear again, and nearly as good as the best.
    const auto with = [&](const any_precond<double>& M, krylov_method m) {
        return solve_nonsymmetric<double>(p, {m, 30, 1e-8, 3000}, product<double>, M);
    };
    const ilu0_applied_in_double<posit8> factors(p.A);
    const auto fr = with(factors, right), ff = with(factors, flex);
    check(fr.error_code == 0 && ff.error_code == 0 && fr.residual < 2e-8 && ff.residual < 2e-8 && fr.iterations <= 2 * best
              && std::abs(fr.iterations - ff.iterations) <= 2,
          "ILU(0) factored in posit<8,2>, applied in double: " + std::to_string(fr.iterations) + " and " + std::to_string(ff.iterations));
    for (const std::size_t other : {0, 2}) {   // before the diagonal, and after it
        assembly hole(3, 3);
        for (const std::size_t i : {0, 1, 2}) hole.add(i, i == 1 ? other : i, 1);
        check(refuses_pivot([&] { ilu0_applied_in_double<double>{hole}; }), "ILU(0) refuses a row without a diagonal entry");
    }
    check(refuses_pivot([&] { ilu0_applied_in_double<double>{assembly(1, 1)}; }), "and an empty one");
    const ilu0_applied_in_double<double> own(p.A);
    const auto mtl5 = make_precond<double>(p, precond::ilu0);
    check(adjoint_mismatch(p, factors) < 1e-13 && adjoint_mismatch(p, own) < 1e-13, "its adjoint is its adjoint");
    mtl::vec::dense_vector<double> rhs(p.n()), y(p.n()), z(p.n());
    for (std::size_t i = 0; i < p.n(); ++i) rhs(i) = std::sin(1.0 + static_cast<double>(i));
    own.solve(y, rhs);
    mtl5->solve(z, rhs);
    double off = 0;
    for (std::size_t i = 0; i < p.n(); ++i) off = std::max(off, std::abs(y(i) - z(i)) / std::abs(z(i)));
    check(off < 1e-11, "in double it is MTL5's ILU(0): " + std::to_string(off));

    // What ILU(0) in 8 bits returns is 8-bit numbers times one power of two: so small can the second basis be stored.
    make_precond<double, posit8>(p, precond::ilu0)->solve(z, rhs);
    const int e = mtl::itl::detail::max_abs_exponent(rhs);
    int lost = 0;
    for (std::size_t i = 0; i < p.n(); ++i) lost += static_cast<double>(posit8(std::ldexp(z(i), -e))) != std::ldexp(z(i), -e);
    check(lost == 0, "the result of ILU(0) in posit<8,2> fits 8 bits: " + std::to_string(lost) + " entries do not");

    // The ends of the range.
    for (const auto m : {right, flex}) {
        const std::string name = krylov_name(m);
        const auto one = run(double_glazing_2d(1), m, 30);
        check(one.error_code == 0 && one.iterations == 1, name + " solves one equation in one step");
        broken_after<double>(p, m, name + " in double");
        broken_after<posit32>(p, m, name + " in posit<32,2>");
        check(refuses([&] { run(p, m, 0); }), name + " refuses a restart of 0");

        // x = 1 with an unknown y that no equation has: a NaN there does not show in any product with A.
        application_problem gap{"gap", assembly(2, 2), {1, 0}, m};
        gap.A.add(0, 0, 1);
        const auto hidden = solve_nonsymmetric<double>(gap, {m, 5, 1e-8, 50}, product<double>, hiding_precond<double>{});
        check(hidden.error_code == 6 && hidden.x[0] == 0 && hidden.x[1] == 0, name + " finds a NaN that A does not see: error " + std::to_string(hidden.error_code));

        // x + y = 1 and x + y = 0: no solution, and the Krylov space ends after one step.
        application_problem q{"singular", assembly(2, 2), {1, 0}, m};
        for (const std::size_t i : {0, 1})
            for (const std::size_t j : {0, 1}) q.A.add(i, j, 1);
        const auto stuck = run(q, m, 5, precond::none, 50);
        check(stuck.error_code == 2 && std::isfinite(stuck.x[0]) && std::isfinite(stuck.x[1]), name + " reports a singular system");
        q.b = {1, 1};
        const auto fine = run(q, m, 5, precond::none, 50);
        check(fine.error_code == 0 && fine.residual < 1e-12, name + " solves it for a right-hand side that fits");
        q.b = {0, 0};
        check(run(q, m, 5, precond::none, 50).iterations == 0, name + " has nothing to do for b = 0");
    }
}

// On a finer grid ILU(0) in 12 bits costs IDR(4) a larger factor. The whole solve in 40 bits does not.
// Over nine winds a part in 1e9 apart the factor is 1.4 to 2.0 on 16 cells per side and 3.2 to 8.0 on 64.
void finer_grids() {
    using posit40 = sw::universal::posit<40, 2>;
    for (const std::size_t m : {16, 64}) {
        const auto p = double_glazing_2d(m);
        const auto best = run(p, krylov_method::idr_s, 4), rough = run<double, posit12>(p, krylov_method::idr_s, 4),
                   narrow = run<posit40, posit40>(p, krylov_method::idr_s, 4);
        const std::string on = " on " + std::to_string(m) + " cells per side, " + std::to_string(best.iterations) + " in double";
        check(best.error_code == 0 && rough.error_code == 0 && narrow.error_code == 0, "IDR(4) converges" + on);
        check((2 * rough.iterations > 5 * best.iterations) == (m == 64),
              "ILU(0) in posit<12,2>: " + std::to_string(rough.iterations) + " iterations" + on);
        check(4 * narrow.iterations <= 5 * best.iterations && narrow.residual < 2e-8,
              "the solve in posit<40,2>: " + std::to_string(narrow.iterations) + " iterations" + on);
    }
}

int main() {
    order();
    physics();
    operators();
    solvers();
    finer_grids();
    flexible();
    peak_of_a_closing_test();
    std::printf("%s\n", failures == 0 ? "PASS" : "FAILED");
    return failures == 0 ? 0 : 1;
}
