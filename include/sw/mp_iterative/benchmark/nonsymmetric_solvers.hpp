#pragma once
// mp-iterative benchmarking -- the Krylov solvers for nonsymmetric systems.
//
// solve_nonsymmetric<T, DotAcc>(p, options, matvec, M) gives what
// solve_application gives, with the accumulator of A x and the precision of the
// preconditioner chosen at run time. As template parameters they would multiply:
// ten solvers for each type, two accumulators and a preconditioner type are
// hundreds of instantiations, and minutes of compiling.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <sw/mp_iterative/benchmark/application_solver.hpp>
#include <sw/mp_iterative/benchmark/spd_solvers.hpp>
#include <sw/mp_iterative/split_accumulator.hpp>

namespace sw::mp_iterative::benchmark {

/// Products with a matrix and its transpose, in an accumulator only its maker knows.
template <typename T>
class chosen_operator {
public:
    using vector = mtl::vec::dense_vector<T>;

    template <typename Accumulator>
    static chosen_operator with(const mtl::mat::compressed2D<T>& A) {
        const accumulating_operator<T, Accumulator> op(A);
        return {[op](const vector& x) { return op * x; }, [op](const vector& x) { return trans(op) * x; }};
    }
    vector operator*(const vector& x) const { return forward_(x); }
    friend chosen_operator trans(const chosen_operator& a) { return {a.transposed_, a.forward_}; }

private:
    using product = std::function<vector(const vector&)>;
    chosen_operator(product forward, product transposed) : forward_(std::move(forward)), transposed_(std::move(transposed)) {}
    product forward_, transposed_;
};

/// A preconditioner of a solve in T, whatever it computes in.
template <typename T>
class any_precond {
public:
    using vector = mtl::vec::dense_vector<T>;
    virtual ~any_precond() = default;
    virtual void solve(vector& z, const vector& r) const = 0;
    virtual void adjoint_solve(vector& z, const vector& r) const = 0;
};

/// The preconditioner `kind`, factored and applied in P. Not for two threads at once.
template <typename T, typename P = T>
std::unique_ptr<const any_precond<T>> make_precond(const application_problem& p, precond kind) {
    using inner = std::conditional_t<std::is_same_v<T, P>, application_precond<T>, low_precision_precond<P, T>>;
    class holder final : public any_precond<T> {
    public:
        using vector = mtl::vec::dense_vector<T>;
        holder(const application_problem& q, precond k, const mtl::mat::compressed2D<P>& A) : M_(q, k, &A) {}
        void solve(vector& z, const vector& r) const override { M_.solve(z, r); }
        void adjoint_solve(vector& z, const vector& r) const override { M_.adjoint_solve(z, r); }

    private:
        inner M_;
    };
    const auto A = p.A.matrix<P>();
    return std::make_unique<holder>(p, kind, A);
}

/// ILU(0) factored in F, and applied in double. It rounds the factors as
/// make_precond<double, F> does and nothing after that, so it is a linear operator.
template <typename F>
class ilu0_applied_in_double final : public any_precond<double> {
public:
    using vector = mtl::vec::dense_vector<double>;

    /// Throws std::runtime_error at a pivot that is zero or not there.
    explicit ilu0_applied_in_double(const assembly& A) : diagonal_(A.num_rows()) {
        std::vector<F> f;
        for (std::size_t i = 0; i < A.num_rows(); ++i) {
            const std::size_t first = columns_.size();
            for (const auto& [j, a] : A.row(i)) {
                if (j == i) diagonal_[i] = columns_.size();
                columns_.push_back(j);
                f.push_back(F(a));
            }
            if (columns_.size() == first || columns_[diagonal_[i]] != i) throw std::runtime_error("ilu0: a row has no diagonal entry");
            // Subtract multiples of the rows k < i, at the entries that are there.
            for (std::size_t p = first; columns_[p] < i; ++p) {
                const std::size_t k = columns_[p];
                f[p] /= f[diagonal_[k]];
                for (std::size_t q = diagonal_[k] + 1, t = p + 1; q < starts_[k + 1]; ++q) {
                    while (t < columns_.size() && columns_[t] < columns_[q]) ++t;
                    if (t < columns_.size() && columns_[t] == columns_[q]) f[t] -= f[p] * f[q];
                }
            }
            if (f[diagonal_[i]] == F(0)) throw std::runtime_error("ilu0: zero pivot");
            starts_.push_back(columns_.size());
        }
        for (const F& v : f) values_.push_back(static_cast<double>(v));
    }
    void solve(vector& z, const vector& r) const override {
        for (std::size_t i = 0; i < diagonal_.size(); ++i) {
            double s = 0;
            for (std::size_t k = starts_[i]; k < diagonal_[i]; ++k) s += values_[k] * z(columns_[k]);
            z(i) = r(i) - s;
        }
        for (std::size_t i = diagonal_.size(); i-- > 0;) {
            double s = 0;
            for (std::size_t k = diagonal_[i] + 1; k < starts_[i + 1]; ++k) s += values_[k] * z(columns_[k]);
            z(i) = (z(i) - s) / values_[diagonal_[i]];
        }
    }
    void adjoint_solve(vector& z, const vector& r) const override {
        for (std::size_t i = 0; i < diagonal_.size(); ++i) z(i) = r(i);
        for (std::size_t i = 0; i < diagonal_.size(); ++i) {
            z(i) /= values_[diagonal_[i]];
            for (std::size_t k = diagonal_[i] + 1; k < starts_[i + 1]; ++k) z(columns_[k]) -= values_[k] * z(i);
        }
        for (std::size_t i = diagonal_.size(); i-- > 0;)
            for (std::size_t k = starts_[i]; k < diagonal_[i]; ++k) z(columns_[k]) -= values_[k] * z(i);
    }

private:
    std::vector<std::size_t> starts_{0}, columns_, diagonal_;   // L without its diagonal of ones, and U, in one
    std::vector<double> values_;
};

struct nonsymmetric_options {
    krylov_method method = krylov_method::gmres;
    int param = 30;   ///< restart of the gmres family, ell of bicgstab_ell, s of idr_s
    double rtol = 1e-8;
    int max_iterations = 5000;
};

/// Keeps the largest residual norm that finished() was asked about. Unlike
/// observing_iteration it counts every question: gmres asks twice in the last
/// iteration of a cycle, about its estimate and then about the true residual.
template <typename T>
class peak_iteration : public mtl::itl::basic_iteration<T> {
    using base = mtl::itl::basic_iteration<T>;
public:
    explicit peak_iteration(const base& control) : base(control) {}

    bool finished(T r) {
        const double seen = static_cast<double>(r);
        peak_ = std::isfinite(seen) ? std::max(peak_, seen) : std::numeric_limits<double>::infinity();
        return base::finished(r);
    }
    template <mtl::Vector V>
    bool finished(const V& r) { return finished(T(mtl::two_norm(r))); }

    peak_iteration& operator++() { base::operator++(); return *this; }
    double peak() const { return peak_; }

private:
    double peak_ = 0;
};

struct nonsymmetric_outcome : solve_outcome {
    /// The largest relative residual norm the solver tested at the end of an iteration
    /// or a cycle; infinite if one was not finite.
    double peak = 0;
};

/// `matvec` makes the operator: chosen_operator<T>::template with<Accumulator>.
template <typename T, typename DotAcc = void>
nonsymmetric_outcome solve_nonsymmetric(const application_problem& p, const nonsymmetric_options& o,
                                        const std::function<chosen_operator<T>(const mtl::mat::compressed2D<T>&)>& matvec,
                                        const any_precond<T>& M) {
    if (p.normal_equations) throw std::invalid_argument(p.name + ": solve_nonsymmetric needs the matrix itself");
    detail::require_range<T>(p);
    using vector = mtl::vec::dense_vector<T>;
    const std::size_t n = p.n();
    const auto A = p.A.matrix<T>();
    const auto op = matvec(A);
    vector b(n), x(n, T(0));
    for (std::size_t i = 0; i < n; ++i) b(i) = T(p.b[i]);
    const double b_norm = static_cast<double>(mtl::two_norm(b));
    nonsymmetric_outcome out;
    peak_iteration<T> iter(mtl::itl::basic_iteration<T>(b, o.max_iterations, T(o.rtol)));
    const auto size = static_cast<std::size_t>(o.param);
    using clock = std::chrono::steady_clock;
    const auto start = clock::now();
    switch (o.method) {
        case krylov_method::gmres:        mtl::itl::gmres<DotAcc>(op, x, b, M, iter, o.param); break;
        case krylov_method::gmres_right:  gmres_right<DotAcc>(op, x, b, M, iter, o.param); break;
        case krylov_method::fgmres:       flexible_gmres<DotAcc>(op, x, b, M, iter, o.param); break;
        case krylov_method::bicg:         mtl::itl::bicg<DotAcc>(op, x, b, M, iter); break;
        case krylov_method::cgs:          mtl::itl::cgs<DotAcc>(op, x, b, M, iter); break;
        case krylov_method::bicgstab:     mtl::itl::bicgstab<DotAcc>(op, x, b, M, iter); break;
        case krylov_method::bicgstab_ell: mtl::itl::bicgstab_ell<DotAcc>(op, x, b, M, iter, size); break;
        case krylov_method::idr_s:        mtl::itl::idr_s<DotAcc>(op, x, b, M, iter, size); break;
        case krylov_method::qmr:          mtl::itl::qmr<DotAcc>(op, x, b, M, iter); break;
        case krylov_method::tfqmr:        mtl::itl::tfqmr<DotAcc>(op, x, b, M, iter); break;
        default: throw std::invalid_argument(std::string("solve_nonsymmetric: ") + krylov_name(o.method) + " needs a symmetric matrix");
    }
    out.seconds = std::chrono::duration<double>(clock::now() - start).count();
    out.iterations = iter.iterations();
    out.error_code = iter.error_code();
    out.peak = relative(iter.peak(), b_norm);
    out.x.resize(n);
    std::vector<long double> xl(n);
    for (std::size_t i = 0; i < n; ++i) xl[i] = out.x[i] = static_cast<double>(x(i));
    out.residual = relative(norm2(double_residual(p, xl, p.b)), norm2(p.b));
    return out;
}

} // namespace sw::mp_iterative::benchmark
