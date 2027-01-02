#pragma once
// mp-iterative benchmarking -- CG and the methods it replaced, iterate by iterate.
//
// solve_spd<T, MatvecAcc, DotAcc> runs one of five methods on a symmetric
// positive definite application problem. All stop on the same test, a residual
// norm below rtol ||b||, count one product with A per iteration, and show each
// iterate to an observer, so their histories compare directly.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include <mtl/itl/smoother/jacobi.hpp>
#include <mtl/itl/smoother/sor.hpp>

#include <sw/mp_iterative/benchmark/application_solver.hpp>
#include <sw/mp_iterative/benchmark/stored_ic0.hpp>
#include <sw/mp_iterative/observing_iteration.hpp>
#include <sw/mp_iterative/split_accumulator.hpp>

namespace sw::mp_iterative::benchmark {

enum class spd_method { jacobi, sor, steepest_descent, cg };

/// Throws std::invalid_argument for an unknown name. Gauss-Seidel is SOR with omega = 1.
inline spd_method spd_method_from(const std::string& name) {
    if (name == "jacobi") return spd_method::jacobi;
    if (name == "sor") return spd_method::sor;
    if (name == "sd") return spd_method::steepest_descent;
    if (name == "cg") return spd_method::cg;
    throw std::invalid_argument("unknown solver: " + name);
}

struct spd_options {
    spd_method method = spd_method::cg;
    precond pc = precond::jacobi;   ///< of cg and steepest descent
    double omega = 1;               ///< of sor
    double rtol = 1e-8;
    int max_iterations = 1000;
    std::shared_ptr<const opaque_precond> own_precond{};   ///< when set, in place of pc
    /// Of cg on a singular system: take the free constants out of b, of every
    /// A p and of every M^-1 r, in T. The residual is then that of the b without them.
    bool mean_free = false;
};

namespace detail {

/// Throws std::invalid_argument when a nonzero entry of A or b is not between
/// T's smallest normal and largest value: it would become zero, subnormal,
/// infinite or a posit's largest value, and the solve one of another problem.
template <typename T>
void require_range(const application_problem& p) {
    if constexpr (std::numeric_limits<T>::is_specialized) {
        const double least = static_cast<double>(std::numeric_limits<T>::min());
        const double greatest = static_cast<double>(std::numeric_limits<T>::max());
        const auto check = [&](double v, const char* what) {
            if (v != 0 && !(std::abs(v) >= least && std::abs(v) <= greatest))
                throw std::invalid_argument(p.name + ": " + what + " is out of the type's range");
        };
        for (std::size_t i = 0; i < p.n(); ++i) {
            check(p.b[i], "the right-hand side");
            for (const auto& [j, v] : p.A.row(i)) check(v, "the matrix");
        }
    }
}

/// M, and the power of two by which MTL5's cg scaled the system it is solving.
/// From x = 0 the first residual M sees is s b.
template <typename T, typename Precond>
struct scale_reading_precond {
    const Precond& M;
    const mtl::vec::dense_vector<T>& b;
    double& scale;
    mutable bool read = false;

    template <typename VecZ, typename VecR>
    void solve(VecZ& z, const VecR& r) const {
        if (!read) {
            read = true;
            double largest = 0, seen = 0;
            for (std::size_t i = 0; i < b.size(); ++i)
                if (const double v = std::abs(static_cast<double>(b(i))); v > largest) {
                    largest = v;
                    seen = std::abs(static_cast<double>(r(i)));
                }
            if (largest > 0 && seen > 0 && std::isfinite(seen / largest)) scale = std::exp2(std::round(std::log2(seen / largest)));
        }
        M.solve(z, r);
    }
};

/// An opaque preconditioner between vectors of T.
template <typename T>
class opaque_adapter {
public:
    opaque_adapter(const opaque_precond& M, std::size_t n) : M_(M), r_(n), z_(n) {}
    template <typename VecZ, typename VecR>
    void solve(VecZ& z, const VecR& r) const {
        for (std::size_t i = 0; i < r_.size(); ++i) r_[i] = static_cast<double>(r(i));
        M_.solve(r_, z_);
        for (std::size_t i = 0; i < z_.size(); ++i) z(i) = T(z_[i]);
    }

private:
    const opaque_precond& M_;
    mutable std::vector<double> r_, z_;
};

/// Takes the mean out of each free range of a vector, its sum formed in Accumulator.
template <typename T, typename Accumulator>
class mean_remover {
public:
    explicit mean_remover(const application_problem& p) {
        for (const auto& [lo, hi] : p.nullspace) ranges_.push_back({lo, mtl::vec::dense_vector<T>(hi - lo, T(1)), mtl::vec::dense_vector<T>(hi - lo)});
    }
    template <typename Vec>
    void operator()(Vec& v) const {
        for (auto& [lo, ones, part] : ranges_) {
            for (std::size_t i = 0; i < part.size(); ++i) part(i) = v(lo + i);
            // Delivered and divided in double: a short type may hold neither the sum nor the
            // length, which is above 65504 for 48^3 cells. An ordinary sum is formed in T.
            using delivered = std::conditional_t<std::is_void_v<Accumulator>, T, double>;
            const T mean(static_cast<double>(mtl::dot<Accumulator, delivered>(ones, part)) / static_cast<double>(part.size()));
            for (std::size_t i = 0; i < part.size(); ++i) v(lo + i) = part(i) - mean;
        }
    }

private:
    struct range { std::size_t lo; mtl::vec::dense_vector<T> ones, part; };
    mutable std::vector<range> ranges_;
};

/// A linear operator, or a preconditioner, whose results have no mean.
template <typename Operator, typename Remover>
struct mean_free {
    const Operator& M;
    const Remover& remove;

    template <typename Vec>
    Vec operator*(const Vec& x) const {
        Vec y = M * x;
        remove(y);
        return y;
    }
    template <typename VecZ, typename VecR>
    void solve(VecZ& z, const VecR& r) const {
        M.solve(z, r);
        remove(z);
    }
};

} // namespace detail

/// observe(k, x, r) sees iterate k as a dense_vector<T> and the relative
/// residual the solver believes in; k = 0 is the zero initial guess.
template <typename T, typename MatvecAcc = void, typename DotAcc = void, typename Observer>
solve_outcome solve_spd(const application_problem& p, const spd_options& o, Observer observe) {
    using vector = mtl::vec::dense_vector<T>;
    if (p.normal_equations) throw std::invalid_argument(p.name + ": solve_spd needs the matrix itself");
    if (o.mean_free && (o.method != spd_method::cg || p.nullspace.empty())) throw std::invalid_argument(p.name + ": mean_free is for cg on a singular system");
    const std::size_t n = p.n();
    detail::require_range<T>(p);
    const auto A = p.A.matrix<T>();
    vector b(n), x(n, T(0));
    // Steepest descent's dots are quadratic in b. Far from 1 it solves for
    // scale x, as MTL5's cg does by itself; a power of two is exact.
    double scale = 1;   // of x during the solve
    if (o.method == spd_method::steepest_descent) {
        double largest = 0;
        for (const double v : p.b) largest = std::max(largest, std::abs(v));
        if (largest > 0 && std::abs(std::ilogb(largest)) > 32) scale = std::scalbn(1.0, -std::ilogb(largest));
    }
    for (std::size_t i = 0; i < n; ++i) b(i) = T(p.b[i] * scale);
    const detail::mean_remover<T, DotAcc> remove(p);
    if (o.mean_free) remove(b);
    const double b_norm = static_cast<double>(mtl::two_norm(b));

    using clock = std::chrono::steady_clock;
    clock::time_point start, stop;
    vector unscaled(n);
    observing_iteration iter(mtl::itl::basic_iteration<T>(b, o.max_iterations, T(o.rtol)), [&](int k, T r) {
        const double believed = relative(static_cast<double>(r), b_norm);
        if (scale == 1) return observe(k, static_cast<const vector&>(x), believed);
        for (std::size_t i = 0; i < n; ++i) unscaled(i) = x(i) * T(1 / scale);
        observe(k, static_cast<const vector&>(unscaled), believed);
    });

    // r = b - A x
    vector r(n), q(n);
    const auto residual = [&] {
        mtl::mult<MatvecAcc>(A, x, q);
        for (std::size_t i = 0; i < n; ++i) r(i) = b(i) - q(i);
    };
    const auto sweeps = [&](const auto& smoother) {
        start = clock::now();
        for (residual(); !iter.finished(r); residual()) {
            smoother(x, b);
            ++iter;
        }
        stop = clock::now();
    };

    const auto with_precond = [&](const auto& run) {
        if (o.own_precond) run(detail::opaque_adapter<T>(*o.own_precond, n));
        else run(application_precond<T>(p, o.pc, &A));
    };

    switch (o.method) {
        case spd_method::jacobi: sweeps(mtl::itl::smoother::jacobi<mtl::mat::compressed2D<T>, MatvecAcc>(A)); break;
        case spd_method::sor:
            if (!(o.omega > 0 && o.omega < 2)) throw std::invalid_argument("sor: omega must be between 0 and 2");
            sweeps(mtl::itl::smoother::sor<mtl::mat::compressed2D<T>, MatvecAcc>(A, T(o.omega)));
            break;
        case spd_method::steepest_descent: with_precond([&](const auto& M) {
            vector z(n);
            start = clock::now();
            for (residual(); !iter.finished(r);) {
                M.solve(z, r);
                mtl::mult<MatvecAcc>(A, z, q);
                const T zq = mtl::dot<DotAcc, T>(z, q);
                if (!(zq > T(0))) { iter.fail(2, "steepest descent: z^T A z is not positive"); break; }
                const T alpha = mtl::dot<DotAcc, T>(r, z) / zq;
                for (std::size_t i = 0; i < n; ++i) x(i) += alpha * z(i);
                for (std::size_t i = 0; i < n; ++i) r(i) -= alpha * q(i);
                ++iter;
            }
            stop = clock::now();
            if (scale != 1)
                for (std::size_t i = 0; i < n; ++i) x(i) *= T(1 / scale);
        }); break;
        case spd_method::cg: with_precond([&](const auto& M) {
            const detail::scale_reading_precond<T, std::remove_cvref_t<decltype(M)>> reading{M, b, scale};
            const accumulating_operator<T, MatvecAcc> op(A);
            start = clock::now();
            if (o.mean_free) mtl::itl::cg<DotAcc>(detail::mean_free<std::remove_cvref_t<decltype(op)>, std::remove_cvref_t<decltype(remove)>>{op, remove}, x, b,
                                                  detail::mean_free<std::remove_cvref_t<decltype(reading)>, std::remove_cvref_t<decltype(remove)>>{reading, remove}, iter);
            else mtl::itl::cg<DotAcc>(op, x, b, reading, iter);
            stop = clock::now();
        }); break;
    }

    solve_outcome out;
    out.seconds = std::chrono::duration<double>(stop - start).count();
    out.iterations = iter.iterations();
    out.error_code = iter.error_code();
    out.x.resize(n);
    std::vector<long double> xl(n);
    for (std::size_t i = 0; i < n; ++i) xl[i] = out.x[i] = static_cast<double>(x(i));
    auto left = double_residual(p, xl, p.b), rhs = p.b;
    if (o.mean_free) {
        remove_nullspace(p, left);
        remove_nullspace(p, rhs);
    }
    out.residual = relative(norm2(left), norm2(rhs));
    return out;
}

template <typename T, typename MatvecAcc = void, typename DotAcc = void>
solve_outcome solve_spd(const application_problem& p, const spd_options& o) {
    return solve_spd<T, MatvecAcc, DotAcc>(p, o, [](int, const auto&, double) {});
}

/// sqrt(e^T A e) for e = x - reference: what CG minimizes.
inline double energy_error(const application_problem& p, const std::vector<double>& x, const std::vector<double>& reference) {
    long double s = 0;
    for (std::size_t i = 0; i < p.n(); ++i) {
        long double row = 0;
        for (const auto& [j, v] : p.A.row(i)) row += static_cast<long double>(v) * (x[j] - reference[j]);
        s += (x[i] - reference[i]) * row;
    }
    return static_cast<double>(std::sqrt(std::max(s, 0.0L)));
}

} // namespace sw::mp_iterative::benchmark
