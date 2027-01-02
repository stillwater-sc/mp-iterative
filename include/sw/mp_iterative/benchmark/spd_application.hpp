#pragma once
// mp-iterative benchmarking -- what the applications of CG have in common: the
// number types they offer by name, a solve with everything chosen at run time,
// and the studies that do not depend on the application.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <functional>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <universal/number/cfloat/cfloat.hpp>
#include <universal/number/posit/posit.hpp>
#include <universal/number/takum/takum.hpp>

#include <sw/mp_iterative/benchmark/accumulator_choice.hpp>
#include <sw/mp_iterative/benchmark/calibration.hpp>
#include <sw/mp_iterative/benchmark/spd_solvers.hpp>

namespace sw::mp_iterative::benchmark {

/// Calls f.template operator()<T>() for the type called `name`.
template <typename F>
auto with_type(const std::string& name, F f) {
    using namespace sw::universal;
    if (name == "double") return f.template operator()<double>();
    if (name == "float") return f.template operator()<float>();
    if (name == "cfloat<40,8>") return f.template operator()<cfloat<40, 8, std::uint32_t, true>>();
    if (name == "cfloat<48,11>") return f.template operator()<cfloat<48, 11, std::uint32_t, true>>();
    if (name == "posit<32,2>") return f.template operator()<posit<32, 2>>();
    if (name == "posit<40,2>") return f.template operator()<posit<40, 2>>();
    if (name == "posit<48,2>") return f.template operator()<posit<48, 2>>();
    if (name == "posit<56,2>") return f.template operator()<posit<56, 2>>();
    if (name == "takum<48>") return f.template operator()<takum<48>>();
    throw std::invalid_argument("unknown type: " + name);
}

/// The same for the types of the stored and applied IC(0) factor.
template <typename F>
auto with_ic0_type(const std::string& name, F f) {
    using namespace sw::universal;
    if (name == "posit<4,0>") return f.template operator()<posit<4, 0>>();
    if (name == "posit<5,1>") return f.template operator()<posit<5, 1>>();
    if (name == "posit<6,1>") return f.template operator()<posit<6, 1>>();
    if (name == "posit<8,1>") return f.template operator()<posit<8, 1>>();
    if (name == "posit<8,2>") return f.template operator()<posit<8, 2>>();
    if (name == "posit<12,2>") return f.template operator()<posit<12, 2>>();
    if (name == "posit<16,2>") return f.template operator()<posit<16, 2>>();
    if (name == "posit<20,2>") return f.template operator()<posit<20, 2>>();
    if (name == "posit<24,2>") return f.template operator()<posit<24, 2>>();
    if (name == "cfloat<8,4>") return f.template operator()<cfloat<8, 4, std::uint8_t, true>>();
    if (name == "cfloat<16,5>") return f.template operator()<cfloat<16, 5, std::uint16_t, true>>();
    if (name == "cfloat<24,8>") return f.template operator()<cfloat<24, 8, std::uint32_t, true>>();
    if (name == "takum<16>") return f.template operator()<takum<16>>();
    if (name == "takum<24>") return f.template operator()<takum<24>>();
    return with_type(name, f);
}

/// The types too short for a whole solve, but not for one inside a refinement or
/// to a loose tolerance. with_type does not know them.
inline const std::vector<std::string> low_solve_types{"cfloat<16,5>", "posit<16,2>", "posit<20,2>", "cfloat<24,8>", "posit<24,2>"};

/// Calls f.template operator()<T>() for one of them.
template <typename F>
auto with_low_type(const std::string& name, F f) {
    using namespace sw::universal;
    if (name == "cfloat<16,5>") return f.template operator()<cfloat<16, 5, std::uint16_t, true>>();
    if (name == "posit<16,2>") return f.template operator()<posit<16, 2>>();
    if (name == "posit<20,2>") return f.template operator()<posit<20, 2>>();
    if (name == "cfloat<24,8>") return f.template operator()<cfloat<24, 8, std::uint32_t, true>>();
    if (name == "posit<24,2>") return f.template operator()<posit<24, 2>>();
    throw std::invalid_argument("unknown type: " + name);
}

/// Bits of the type called `name`: the first number in the angle brackets.
inline int bits_of(const std::string& name) {
    if (name == "double") return 64;
    if (name == "float") return 32;
    return std::stoi(name.substr(name.find('<') + 1));
}

/// A factor stored in one type and applied in another.
inline std::shared_ptr<const opaque_precond> make_ic0(ic0_factor L, const std::string& store, const std::string& work) {
    with_ic0_type(store, [&]<typename T>() { round_factor<T>(L); });
    return with_ic0_type(work, [&]<typename T>() -> std::shared_ptr<const opaque_precond> { return std::make_shared<ic0_solver<T>>(L); });
}

/// A preconditioner built and applied in P around a solve in double. Each vector
/// is scaled by a power of two to a largest entry in [1, 2) and the result scaled
/// back, so P needs precision but not range. Throws std::runtime_error when an
/// entry is too large for P, or a diagonal one rounds to zero.
template <typename P>
class rounded_precond final : public opaque_precond {
public:
    rounded_precond(const application_problem& p, precond kind) : in_(p.n()), out_(p.n()) {
        for (std::size_t i = 0; i < p.n(); ++i)
            for (const auto& [j, v] : p.A.row(i)) detail::factor_entry<P>(v, i == j);
        const auto A = p.A.matrix<P>();
        M_ = std::make_unique<application_precond<P>>(p, kind, &A);
    }
    void solve(const std::vector<double>& r, std::vector<double>& z) const override {
        int e = std::numeric_limits<int>::min();
        for (const double v : r)
            if (v != 0 && std::isfinite(v)) e = std::max(e, std::ilogb(v));
        if (e == std::numeric_limits<int>::min()) e = 0;
        for (std::size_t i = 0; i < r.size(); ++i) in_(i) = P(std::ldexp(r[i], -e));
        M_->solve(out_, in_);
        for (std::size_t i = 0; i < z.size(); ++i) z[i] = std::ldexp(static_cast<double>(out_(i)), e);
    }

private:
    std::unique_ptr<const application_precond<P>> M_;
    mutable mtl::vec::dense_vector<P> in_, out_;
};

/// The same, for the type called `name`.
inline std::shared_ptr<const opaque_precond> make_rounded(const application_problem& p, precond kind, const std::string& name) {
    return with_ic0_type(name, [&]<typename P>() -> std::shared_ptr<const opaque_precond> { return std::make_shared<rounded_precond<P>>(p, kind); });
}

/// The value of the option `key`: nothing when not given.
inline std::optional<bool> yes_or_no(const std::string& key, const std::string& s) {
    if (s.empty()) return {};
    if (s != "yes" && s != "no") throw std::invalid_argument(key + ": yes or no, not " + s);
    return s == "yes";
}

inline bool has_accumulator(const std::string& type, const std::string& name) {
    return with_type(type, [&]<typename T>() { return accumulator_exists<T>(name); });
}

/// A solve as the applications offer it.
struct solve_options : spd_options {
    /// Solve S A S y = S b and return x = S y, with S the powers of two that bring
    /// the diagonal of S A S to between 1/2 and 2. The tolerance is then for S r.
    bool scaled = false;
};

/// S A S and S b, and the exponents of S. Throws std::invalid_argument when a
/// diagonal entry is not positive.
inline std::pair<application_problem, std::vector<int>> scaled_by_diagonal(application_problem p) {
    std::vector<int> e(p.n());
    for (std::size_t i = 0; i < p.n(); ++i) {
        if (!(p.A.diagonal(i) > 0)) throw std::invalid_argument(p.name + ": a diagonal entry is not positive");
        e[i] = -static_cast<int>(std::lround(std::log2(p.A.diagonal(i)) / 2));
    }
    assembly A(p.n(), p.n());
    for (std::size_t i = 0; i < p.n(); ++i) {
        for (const auto& [j, v] : p.A.row(i)) A.add(i, j, std::ldexp(v, e[i] + e[j]));
        p.b[i] = std::ldexp(p.b[i], e[i]);
    }
    p.A = std::move(A);
    return {std::move(p), std::move(e)};
}

/// Sees iterate k in double, and the relative residual the solver believes in.
using iterate_observer = std::function<void(int, const std::vector<double>&, double)>;

/// solve_spd in the type and with the accumulators of these names. This is one
/// function, not a template over the observer, because it holds a solver for
/// each of the 81 combinations, which takes the compiler minutes.
inline solve_outcome solve(const application_problem& p, const solve_options& o, const std::string& type = "double",
                           const std::string& matvec = "naive", const std::string& dot = "naive", const iterate_observer& observe = {}) {
    if (o.scaled) {
        if (o.own_precond) throw std::invalid_argument(p.name + ": a preconditioner of A does not fit S A S");
        if (o.mean_free) throw std::invalid_argument(p.name + ": the free constant of A is not that of S A S");
        const auto scaled = scaled_by_diagonal(p);
        const auto back = [&e = scaled.second](std::vector<double> y) {
            for (std::size_t i = 0; i < y.size(); ++i) y[i] = std::ldexp(y[i], e[i]);
            return y;
        };
        auto plain = o;
        plain.scaled = false;
        iterate_observer inner;
        if (observe) inner = [&](int k, const std::vector<double>& y, double believed) { observe(k, back(y), believed); };
        auto out = solve(scaled.first, plain, type, matvec, dot, inner);
        out.x = back(std::move(out.x));
        out.residual = relative(norm2(double_residual(p, {out.x.begin(), out.x.end()}, p.b)), norm2(p.b));
        return out;
    }
    std::vector<double> seen(observe ? p.n() : 0);
    return with_type(type, [&]<typename T>() {
        return with_accumulator<T>(matvec, [&]<typename MatvecAcc>() {
            return with_accumulator<T>(dot, [&]<typename DotAcc>() {
                return solve_spd<T, MatvecAcc, DotAcc>(p, o, [&](int k, const mtl::vec::dense_vector<T>& x, double believed) {
                    if (!observe) return;
                    for (std::size_t i = 0; i < seen.size(); ++i) seen[i] = static_cast<double>(x(i));
                    observe(k, seen, believed);
                });
            });
        });
    });
}

/// "340", or "no" when the solve stopped without converging.
inline std::string iterations(const solve_outcome& o) { return o.error_code == 0 ? std::to_string(o.iterations) : "no"; }

/// A run to the tolerance, and the lower of the final residuals of that run and
/// a longer one: application_probe's definition. An iterate on the way can be lower.
struct limits { solve_outcome at_tolerance; double floor; };

// At most 3 times double's iterations to the tolerance. If it got there, on to
// 2.5 times with no tolerance, to see how low the arithmetic goes.
inline limits solve_to_floor(const application_problem& p, solve_options o, int double_iterations, const std::string& type,
                      const std::string& matvec = "naive", const std::string& dot = "naive") {
    o.max_iterations = 3 * double_iterations;
    limits l{solve(p, o, type, matvec, dot), 0};
    l.floor = l.at_tolerance.residual;
    if (l.at_tolerance.error_code == 0) {
        o.rtol = 1e-30;
        o.max_iterations = 5 * double_iterations / 2;
        l.floor = std::min(l.floor, solve(p, o, type, matvec, dot).residual);
    }
    return l;
}

/// Double's iterations to the tolerance, which set the limits of the other types.
inline int baseline_iterations(const application_problem& p, const solve_options& o) {
    const auto r = solve(p, o);
    if (r.error_code != 0) throw std::runtime_error("double did not converge in " + std::to_string(r.iterations) + " iterations: raise --max-iterations");
    return r.iterations;
}

/// The types a study covers: all, or the one asked for.
inline std::vector<std::string> study_types(const std::string& only) {
    if (!only.empty()) return {only};
    return {"float", "posit<32,2>", "cfloat<40,8>", "posit<40,2>", "cfloat<48,11>", "posit<48,2>", "takum<48>", "double"};
}

/// Each pair of accumulators in each type that has them, as CSV on stdout.
/// in(type) gives the options of a solve in that type, `base` the iterations of double.
inline void study_accumulators(const application_problem& p, const std::function<solve_options(const std::string&)>& in, const std::string& only, int base) {
    std::printf("type,matvec,dot,iterations,residual,floor_residual,seconds\n");
    for (const auto& type : study_types(only)) {
        const auto o = in(type);
        for (const char* matvec : {"naive", "fma", "quire"})
            for (const char* dot : {"naive", "fma", "quire"}) {
                if (!has_accumulator(type, matvec) || !has_accumulator(type, dot)) continue;
                const auto [r, floor] = solve_to_floor(p, o, base, type, matvec, dot);
                std::printf("\"%s\",%s,%s,%s,%.2e,%.2e,%.3f\n", type.c_str(), matvec, dot, iterations(r).c_str(), r.residual, floor,
                            r.seconds);
                std::fflush(stdout);
            }
    }
}

inline void study_accumulators(const application_problem& p, const solve_options& o, const std::string& only) {
    study_accumulators(p, [&](const std::string&) { return o; }, only, baseline_iterations(p, o));
}

/// The run time of CG, estimated and measured, as CSV on stdout. The estimate
/// uses only what is known beforehand: double's iteration count, the operations of
/// an iteration and the speed of the arithmetic, measured just now. time_ratio
/// compares equal iterations: measured time over the model's.
inline void study_cost(const std::vector<std::size_t>& grids, const std::function<application_problem(std::size_t)>& make, const solve_options& o, const std::string& only,
                const std::string& matvec, const std::string& dot) {
    std::vector<std::pair<std::string, std::string>> sums{{"naive", "naive"}, {"quire", "naive"}, {"quire", "quire"}};
    if (!matvec.empty() || !dot.empty()) sums = {{matvec.empty() ? "naive" : matvec, dot.empty() ? "naive" : dot}};
    const auto types = only.empty() ? std::vector<std::string>{"posit<40,2>", "cfloat<48,11>", "posit<48,2>", "takum<48>", "posit<56,2>"}
                                    : std::vector{only};
    bool possible = false;
    for (const auto& [a, d] : sums) {
        for (const auto& name : {a, d}) {
            if (name == "fma") throw std::invalid_argument("the cost model has no fused multiply-add");
            if (name != "naive" && name != "quire") throw std::invalid_argument("unknown accumulation: " + name);
        }
        for (const auto& type : types) possible = possible || (has_accumulator(type, a) && has_accumulator(type, d));
    }
    if (!possible) throw std::invalid_argument("this type has no quire");
    std::printf("grid,unknowns,type,matvec,dot,double_iterations,iterations,residual,estimated_seconds,seconds,time_ratio\n");
    for (const std::size_t m : grids) {
        const auto p = make(m);
        const int base = baseline_iterations(p, o);
        auto limited = o;
        limited.max_iterations = 3 * base / 2;
        for (const auto& type : types) {
            const auto rates = with_type(type, []<typename T>() { return calibrate<T, typename exact_accumulator<T>::type>(); });
            for (const auto& [a, d] : sums) {
                if (!has_accumulator(type, a) || !has_accumulator(type, d)) continue;
                const double each = predict_seconds(krylov_iteration_cost(krylov_method::cg, 0, shape_of(p), o.pc, a == "quire", d == "quire"), rates);
                const auto r = solve(p, limited, type, a, d);
                std::printf("%zu,%zu,\"%s\",%s,%s,%d,%s,%.2e,%.3g,%.3g,%.2f\n", m, p.n(), type.c_str(), a.c_str(), d.c_str(),
                            base, iterations(r).c_str(), r.residual, base * each, r.seconds,
                            r.seconds / (r.iterations * each));
                std::fflush(stdout);
            }
        }
    }
}

} // namespace sw::mp_iterative::benchmark
