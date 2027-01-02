#pragma once
// mp-iterative benchmarking -- run one application problem in one arithmetic.
//
// solve_application<T, Accumulator> casts the system to T, solves it with any
// of MTL5's ten Krylov methods, and judges the answer against the double
// system: the relative residual, and the error against a reference solution
// obtained by iterative refinement with double-double residuals.

#include <algorithm>
#include <chrono>
#include <limits>
#include <cmath>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include <mtl/itl/iteration/basic_iteration.hpp>
#include <mtl/itl/krylov/bicg.hpp>
#include <mtl/itl/krylov/bicgstab.hpp>
#include <mtl/itl/krylov/bicgstab_ell.hpp>
#include <mtl/itl/krylov/cg.hpp>
#include <mtl/itl/krylov/cgs.hpp>
#include <mtl/itl/krylov/gmres.hpp>
#include <mtl/itl/krylov/idr_s.hpp>
#include <mtl/itl/krylov/minres.hpp>
#include <mtl/itl/krylov/pow2_rescale.hpp>
#include <mtl/itl/krylov/qmr.hpp>
#include <mtl/itl/krylov/tfqmr.hpp>
#include <mtl/itl/pc/block_diagonal.hpp>
#include <mtl/itl/pc/ic_0.hpp>
#include <mtl/itl/pc/ilu_0.hpp>
#include <mtl/itl/pc/ssor.hpp>
#include <mtl/operation/mult.hpp>
#include <mtl/operation/operators.hpp>
#include <mtl/operation/trans.hpp>

#include <universal/number/dd/dd.hpp>

#include <sw/mp_iterative/benchmark/application_problems.hpp>
#include <sw/mp_iterative/flexible_gmres.hpp>
#include <sw/mp_iterative/observing_iteration.hpp>

namespace sw::mp_iterative::benchmark {

/// (A^T A + shift I) x without forming the product. The accumulator reaches
/// both sparse products. Symmetric, so it is its own transpose.
template <typename T, typename Accumulator>
class normal_operator {
public:
    normal_operator(mtl::mat::compressed2D<T> A, mtl::mat::compressed2D<T> At, T shift)
        : A_(std::move(A)), At_(std::move(At)), shift_(shift) {}

    mtl::vec::dense_vector<T> operator*(const mtl::vec::dense_vector<T>& x) const {
        mtl::vec::dense_vector<T> t(A_.num_rows()), y(x.size());
        mtl::mult<Accumulator>(A_, x, t);
        mtl::mult<Accumulator>(At_, t, y);
        for (std::size_t i = 0; i < x.size(); ++i) y(i) += shift_ * x(i);
        return y;
    }
    friend const normal_operator& trans(const normal_operator& a) { return a; }

private:
    mtl::mat::compressed2D<T> A_, At_;
    T shift_;
};

/// The preconditioners the applications use, chosen at run time.
template <typename T>
class application_precond {
public:
    using matrix = mtl::mat::compressed2D<T>;

    application_precond(const application_problem& p, precond kind, const matrix* A) {
        if (kind == precond::jacobi) {
            inv_.resize(p.n());
            for (std::size_t i = 0; i < p.n(); ++i)
                inv_[i] = T(1) / T(p.diag.empty() ? p.A.diagonal(i) : p.diag[i]);
        } else if (kind == precond::ic0) {
            ic_ = std::make_unique<mtl::itl::pc::ic_0<T>>(*A);
        } else if (kind == precond::ilu0) {
            ilu_ = std::make_unique<mtl::itl::pc::ilu_0<T>>(*A);
        } else if (kind == precond::block_jacobi) {
            if (p.n() % 3 != 0) throw std::invalid_argument(p.name + ": block Jacobi is for three unknowns to a node");
            block_ = std::make_unique<mtl::itl::pc::block_diagonal<matrix>>(*A, 3);
        } else if (kind == precond::ssor) {
            swept_ = std::make_unique<matrix>(*A);   // it keeps a reference, and A may go before this does
            ssor_ = std::make_unique<mtl::itl::pc::ssor<matrix>>(*swept_);
        }
    }

    template <typename X, typename B>
    void solve(X& x, const B& b) const {
        if (ic_) ic_->solve(x, b);
        else if (ilu_) ilu_->solve(x, b);
        else if (block_) block_->solve(x, b);
        else if (ssor_) ssor_->solve(x, b);
        else diagonal(x, b);
    }
    template <typename X, typename B>
    void adjoint_solve(X& x, const B& b) const {
        if (ic_) ic_->adjoint_solve(x, b);
        else if (ilu_) ilu_->adjoint_solve(x, b);
        else if (block_) block_->adjoint_solve(x, b);
        else if (ssor_) ssor_->adjoint_solve(x, b);
        else diagonal(x, b);
    }

private:
    template <typename X, typename B>
    void diagonal(X& x, const B& b) const {
        for (std::size_t i = 0; i < b.size(); ++i) x(i) = inv_.empty() ? T(b(i)) : T(inv_[i] * b(i));
    }
    std::vector<T> inv_;
    std::unique_ptr<mtl::itl::pc::ic_0<T>> ic_;
    std::unique_ptr<mtl::itl::pc::ilu_0<T>> ilu_;
    std::unique_ptr<mtl::itl::pc::block_diagonal<matrix>> block_;
    std::unique_ptr<const matrix> swept_;
    std::unique_ptr<mtl::itl::pc::ssor<matrix>> ssor_;
};

/// A preconditioner factored and applied in P inside a solve in T. Each vector
/// is scaled by a power of two to a largest entry in [1, 2) on the way in, and
/// scaled back on the way out, so P needs precision but not T's range.
template <typename P, typename T>
class low_precision_precond {
public:
    low_precision_precond(const application_problem& p, precond kind, const mtl::mat::compressed2D<P>* A)
        : M_(p, kind, A), in_(p.n()), out_(p.n()) {}

    template <typename X, typename B> void solve(X& x, const B& b) const {
        apply(x, b, [this] { M_.solve(out_, in_); });
    }
    template <typename X, typename B> void adjoint_solve(X& x, const B& b) const {
        apply(x, b, [this] { M_.adjoint_solve(out_, in_); });
    }

private:
    template <typename X, typename B, typename F>
    void apply(X& x, const B& b, F f) const {
        const int e = mtl::itl::detail::max_abs_exponent(b);
        for (std::size_t i = 0; i < in_.size(); ++i)
            in_(i) = P(static_cast<double>(mtl::itl::detail::by_pow2(T(b(i)), -e)));
        f();
        for (std::size_t i = 0; i < in_.size(); ++i)
            x(i) = mtl::itl::detail::by_pow2(T(static_cast<double>(out_(i))), e);
    }
    application_precond<P> M_;
    mutable mtl::vec::dense_vector<P> in_, out_;
};

struct solve_outcome {
    int iterations = 0;
    int error_code = 0;          ///< MTL5's: 0 converged, 1 at the limit, 2.. breakdown
    double seconds = 0;          ///< the solve alone, without assembly and factorization
    double residual = 0;         ///< ||b - A x|| / ||b||, for the double system
    std::vector<double> x;
};

/// rhs - A x for the double system, accumulated in X: long double, or dd where
/// the digits must be there on every platform (long double can be double).
template <typename X = long double>
std::vector<double> double_residual(const application_problem& p, const std::vector<X>& x, const std::vector<double>& rhs) {
    std::vector<double> r(p.n());
    if (!p.normal_equations) {
        for (std::size_t i = 0; i < p.n(); ++i) {
            X s(rhs[i]);
            for (const auto& [j, v] : p.A.row(i)) s -= X(v) * x[j];
            r[i] = static_cast<double>(s);
        }
        return r;
    }
    std::vector<X> y(p.n());
    for (std::size_t j = 0; j < p.n(); ++j) y[j] = X(rhs[j]) - X(p.shift) * x[j];
    for (std::size_t i = 0; i < p.A.num_rows(); ++i) {
        X t(0);
        for (const auto& [j, v] : p.A.row(i)) t += X(v) * x[j];
        for (const auto& [j, v] : p.A.row(i)) y[j] -= X(v) * t;
    }
    for (std::size_t j = 0; j < p.n(); ++j) r[j] = static_cast<double>(y[j]);
    return r;
}

inline double norm2(const std::vector<double>& v) {
    long double s = 0;
    for (double a : v) s += static_cast<long double>(a) * a;
    return static_cast<double>(std::sqrt(s));
}

/// value / scale, or the absolute value when the scale is zero.
inline double relative(double value, double scale) { return scale > 0 ? value / scale : value; }

namespace detail {

/// Is A its own transpose, but for the rounding of its assembly?
inline bool is_symmetric(const assembly& A) {
    for (std::size_t i = 0; i < A.num_rows(); ++i)
        for (const auto& [j, v] : A.row(i)) {
            const auto mirrored = A.row(j).find(i);
            const double w = mirrored == A.row(j).end() ? 0.0 : mirrored->second;
            if (!(std::abs(v - w) <= 1e-12 * std::sqrt(std::abs(A.diagonal(i))) * std::sqrt(std::abs(A.diagonal(j))))) return false;
        }
    return true;
}

} // namespace detail

/// Solve A x = rhs with an explicit method, parameter and preconditioner, the
/// latter in PrecondT. BiCG and QMR take SSOR for a symmetric matrix only, since
/// MTL5 has no adjoint of it for another. The normal equations are only solved
/// without one: p.A is the projector there, not the matrix a preconditioner
/// would approximate.
///
/// observe(k, x, r), when given, is called once per iteration with the solver's
/// x and the relative residual norm it goes by. See observing_iteration.hpp for
/// the solvers and right-hand sides for which x is iterate k at that moment.
template <typename T, typename Accumulator = void, typename PrecondT = T, typename Observer = std::nullptr_t>
solve_outcome solve_application(const application_problem& p, krylov_method method, int param, precond pc,
                                double rtol, int max_iterations, const std::vector<double>& rhs, Observer observe = nullptr) {
    if constexpr (!std::is_same_v<T, PrecondT>)   // no preconditioner: nothing to round to PrecondT
        if (pc == precond::none) return solve_application<T, Accumulator, T>(p, method, param, pc, rtol, max_iterations, rhs, observe);
    using vector = mtl::vec::dense_vector<T>;
    if (p.normal_equations && pc != precond::none)
        throw std::invalid_argument(p.name + ": the normal equations take no preconditioner");
    if (pc == precond::ssor && (method == krylov_method::bicg || method == krylov_method::qmr) && !detail::is_symmetric(p.A))
        throw std::invalid_argument(p.name + ": BiCG and QMR take SSOR for a symmetric matrix only");
    const std::size_t n = p.n();
    const auto A = p.A.matrix<T>();
    const auto M = [&] {
        if constexpr (std::is_same_v<T, PrecondT>) {
            return application_precond<T>(p, pc, &A);
        } else {
            const auto Ap = p.A.matrix<PrecondT>();
            return low_precision_precond<PrecondT, T>(p, pc, &Ap);
        }
    }();
    vector b(n), x(n, T(0));
    for (std::size_t i = 0; i < n; ++i) b(i) = T(rhs[i]);
    auto iter = [&] {
        const mtl::itl::basic_iteration<T> control(b, max_iterations, T(rtol));
        if constexpr (std::is_same_v<Observer, std::nullptr_t>) {
            return control;
        } else {
            const double b_norm = static_cast<double>(mtl::two_norm(b));
            return observing_iteration(control, [&x, observe, b_norm](int k, T r) mutable {
                observe(k, static_cast<const vector&>(x), relative(static_cast<double>(r), b_norm));
            });
        }
    }();

    const auto run = [&](const auto& op) {
        using mtl::itl::idrs_options;
        switch (method) {
            case krylov_method::cg:           mtl::itl::cg<Accumulator>(op, x, b, M, iter); break;
            case krylov_method::minres:       mtl::itl::minres<Accumulator>(op, x, b, M, iter); break;
            case krylov_method::gmres:        mtl::itl::gmres<Accumulator>(op, x, b, M, iter, param); break;
            case krylov_method::gmres_right:  gmres_right<Accumulator>(op, x, b, M, iter, param); break;
            case krylov_method::fgmres:       flexible_gmres<Accumulator>(op, x, b, M, iter, param); break;
            case krylov_method::bicg:         mtl::itl::bicg<Accumulator>(op, x, b, M, iter); break;
            case krylov_method::cgs:          mtl::itl::cgs<Accumulator>(op, x, b, M, iter); break;
            case krylov_method::bicgstab:     mtl::itl::bicgstab<Accumulator>(op, x, b, M, iter); break;
            case krylov_method::bicgstab_ell: mtl::itl::bicgstab_ell<Accumulator>(op, x, b, M, iter, static_cast<std::size_t>(param)); break;
            case krylov_method::idr_s:        mtl::itl::idr_s<Accumulator>(op, x, b, M, iter, static_cast<std::size_t>(param)); break;
            case krylov_method::qmr:          mtl::itl::qmr<Accumulator>(op, x, b, M, iter); break;
            case krylov_method::tfqmr:        mtl::itl::tfqmr<Accumulator>(op, x, b, M, iter); break;
        }
    };
    using clock = std::chrono::steady_clock;
    clock::time_point start, stop;
    if (p.normal_equations) {
        assembly t(p.A.num_cols(), p.A.num_rows());
        for (std::size_t i = 0; i < p.A.num_rows(); ++i)
            for (const auto& [j, v] : p.A.row(i)) t.add(j, i, v);
        const normal_operator<T, Accumulator> op(A, t.matrix<T>(), T(p.shift));
        start = clock::now();
        run(op);
        stop = clock::now();
    } else {
        start = clock::now();
        run(A);
        stop = clock::now();
    }
    solve_outcome out;
    out.seconds = std::chrono::duration<double>(stop - start).count();
    out.iterations = iter.iterations();
    out.error_code = iter.error_code();
    out.x.resize(n);
    std::vector<long double> xl(n);
    for (std::size_t i = 0; i < n; ++i) xl[i] = out.x[i] = static_cast<double>(x(i));
    out.residual = relative(norm2(double_residual(p, xl, rhs)), norm2(rhs));
    return out;
}

/// Solve the problem's own system with the method it leads with.
template <typename T, typename Accumulator = void>
solve_outcome solve_application(const application_problem& p, double rtol, int max_iterations) {
    return solve_application<T, Accumulator>(p, p.method, p.param, p.pc, rtol, max_iterations, p.b);
}

/// Iterations double takes to rtol, the yardstick of the probes. Throws when it does not get there.
inline int double_iterations(const application_problem& p, double rtol, int max_iterations = 20000) {
    const auto o = solve_application<double>(p, rtol, max_iterations);
    if (o.error_code != 0) throw std::runtime_error(p.name + ": double did not converge to the tolerance");
    return o.iterations;
}

/// Remove the free constants of a singular system, so that errors compare.
inline void remove_nullspace(const application_problem& p, std::vector<double>& x) {
    for (const auto& [lo, hi] : p.nullspace) {
        long double mean = 0;
        for (std::size_t i = lo; i < hi; ++i) mean += x[i];
        mean /= static_cast<long double>(hi - lo);
        for (std::size_t i = lo; i < hi; ++i) x[i] = static_cast<double>(x[i] - mean);
    }
}

struct refinement_outcome {
    int outer = 0;               ///< corrections applied
    int inner = 0;               ///< Krylov iterations in the low precision, in total
    double residual = 0;
    bool converged = false;
};

/// Iterative refinement: double residuals and updates around Krylov solves
/// wholly in T, each to `inner_rtol`. The right-hand side of each inner solve
/// has unit norm, so T needs no range. Gives up when a correction fails to
/// halve the residual, or after `max_inner` Krylov iterations in total.
/// inner(rhs, k) solves A d = rhs in at most k iterations.
template <typename Inner>
refinement_outcome refine_with(const application_problem& p, double rtol, int max_inner, Inner inner) {
    refinement_outcome out;
    std::vector<long double> x(p.n(), 0.0L);
    const double b_norm = norm2(p.b);
    double r_norm = b_norm;
    auto r = p.b;
    while (true) {
        out.residual = relative(r_norm, b_norm);
        out.converged = out.residual <= rtol;
        if (out.converged || out.inner >= max_inner) return out;
        auto unit = r;
        for (double& v : unit) v /= r_norm;
        const solve_outcome d = inner(unit, max_inner - out.inner);
        ++out.outer;
        out.inner += d.iterations;
        for (std::size_t i = 0; i < p.n(); ++i) x[i] = static_cast<double>(x[i] + r_norm * d.x[i]);
        r = double_residual(p, x, p.b);
        const double next = norm2(r);
        if (!(next < 0.5 * r_norm)) {
            out.residual = relative(next, b_norm);
            out.converged = out.residual <= rtol;
            return out;
        }
        r_norm = next;
    }
}

/// The same, with the solver and the preconditioner the application leads with.
template <typename T, typename Accumulator = void>
refinement_outcome refine(const application_problem& p, double rtol, double inner_rtol, int max_inner) {
    return refine_with(p, rtol, max_inner, [&](const std::vector<double>& rhs, int k) {
        return solve_application<T, Accumulator>(p, p.method, p.param, p.pc, inner_rtol, k, rhs);
    });
}

namespace detail {
/// Every equation of A x = b holds to a double's rounding of its own terms, so x
/// is exact for a matrix that differs by no more than that in each entry. A norm
/// would not do: it hides the equations with small coefficients.
inline bool residual_is_rounding(const application_problem& p, const std::vector<sw::universal::dd>& x, const std::vector<double>& r) {
    if (p.normal_equations) return false;   // r is that of A^T A x = A^T b
    for (std::size_t i = 0; i < p.n(); ++i) {
        double terms = std::abs(p.b[i]);
        for (const auto& [j, a] : p.A.row(i)) terms += std::abs(a * static_cast<double>(x[j]));
        if (!(std::abs(r[i]) <= std::numeric_limits<double>::epsilon() * terms)) return false;
    }
    return true;
}
} // namespace detail

/// Reference solution: double solves inside a double-double residual loop, until
/// the correction is at the last place of a double, or the residual that cannot
/// be solved for is rounding in every equation, after corrections that were small already. Throws when a problem is
/// too ill-conditioned for that to contract.
inline std::vector<double> reference_solution(const application_problem& p, int max_iterations = 20000) {
    std::vector<sw::universal::dd> x(p.n(), sw::universal::dd(0.0));
    double previous = std::numeric_limits<double>::infinity();
    bool converged = false, limited = false;
    double change = previous;
    for (int pass = 0; pass < 12; ++pass) {
        auto r = double_residual(p, x, p.b);
        remove_nullspace(p, r);   // symmetric: the range is orthogonal to the free constants
        if (norm2(r) == 0) { converged = true; break; }
        // A residual that is only rounding can lie outside what a nearly singular
        // matrix reaches, and then there is nothing left to solve for. Only a solve
        // that did converge (previous) shows that no large error is left.
        if (limited && previous <= 1e-6 && change <= 1e-9 && detail::residual_is_rounding(p, x, r)) { converged = true; break; }
        auto inner = solve_application<double>(p, p.method, p.param, p.pc, 1e-9, max_iterations, r);
        auto& d = inner.x;
        remove_nullspace(p, d);
        std::vector<double> xd(p.n());
        for (std::size_t i = 0; i < p.n(); ++i) { x[i] += sw::universal::dd(d[i]); xd[i] = static_cast<double>(x[i]); }
        change = relative(norm2(d), norm2(xd));
        if (inner.error_code != 0) { limited = true; continue; }
        // At the last place, or as far as double corrections go.
        if (change < 1e-15 || (change >= previous && change <= 1e-12)) { converged = true; break; }
        if (!(change < previous)) limited = true;
        previous = change;
    }
    if (!converged) throw std::runtime_error(p.name + ": the reference solution did not converge");
    std::vector<double> out(p.n());
    for (std::size_t i = 0; i < p.n(); ++i) out[i] = static_cast<double>(x[i]);
    remove_nullspace(p, out);
    return out;
}

/// ||x - reference|| / ||reference||, free constants removed.
inline double forward_error(const application_problem& p, std::vector<double> x, const std::vector<double>& reference) {
    remove_nullspace(p, x);
    for (std::size_t i = 0; i < x.size(); ++i) x[i] -= reference[i];
    return relative(norm2(x), norm2(reference));
}

/// max_i |x_i - ref_i| / |ref_i|: what matters when the solution spans decades.
inline double componentwise_error(const application_problem& p, std::vector<double> x, const std::vector<double>& reference) {
    remove_nullspace(p, x);
    double e = 0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (std::isnan(x[i])) return x[i];
        if (reference[i] == 0) continue;
        const double c = std::abs((x[i] - reference[i]) / reference[i]);
        if (std::isnan(c)) return c;
        e = std::max(e, c);
    }
    return e;
}

/// The size the cost model sees. One application of A^T A + shift I is two
/// sparse products and a vector update.
inline problem_shape shape_of(const application_problem& p) {
    const double nnz = static_cast<double>(p.A.nnz()), n = static_cast<double>(p.n());
    if (p.normal_equations) return {n, 2 * nnz, static_cast<double>(p.A.num_rows()) + n, n};
    return {n, nnz, n, 0};
}

} // namespace sw::mp_iterative::benchmark
