#pragma once
// mp-iterative benchmarking -- IC(0) factored, stored and applied in three
// precisions.
//
// An incomplete Cholesky factor costs memory traffic, which its storage format
// sets, and arithmetic, which the format of the two substitutions sets. MTL5's
// ic_0<T> uses T for both. Here they are chosen apart:
//
//   auto L = factor_ic0(A, true);          // in double, on the scaled matrix;
//                                          // factor_ic0<float> does it in float
//   round_factor<posit<8, 1>>(L);          // the values that format can hold
//   const ic0_solver<float> M(L);          // how it is applied
//
// This gives the numerical result of such a machine, not its memory traffic:
// ic0_solver<T> holds the rounded values unpacked, in T.
//
// Scaled: the factor is that of S A S, with S the powers of two that bring the
// diagonal to between 1/2 and 2, where small formats have their digits. In exact
// arithmetic the preconditioner is the same.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#include <sw/mp_iterative/benchmark/application_problems.hpp>

namespace sw::mp_iterative::benchmark {

/// A preconditioner whose arithmetic is its own business.
class opaque_precond {
public:
    virtual ~opaque_precond() = default;
    /// z = M^-1 r. Not for two threads at once.
    virtual void solve(const std::vector<double>& r, std::vector<double>& z) const = 0;
};

/// The strictly lower L by rows, its diagonal, and S as exponents of two.
struct ic0_factor {
    std::vector<std::size_t> starts{0}, columns;
    std::vector<double> values, diagonal;
    std::vector<int> exponents;
};

namespace detail {
/// v in T. Throws std::runtime_error for a v beyond T's largest value, which a
/// native conversion leaves undefined and a posit saturates. A small one may
/// round to zero, but not on the diagonal.
template <typename T>
T factor_entry(double v, bool diagonal) {
    if (!(std::abs(v) <= static_cast<double>(std::numeric_limits<T>::max()))) throw std::runtime_error("preconditioner: an entry is out of the type's range");
    const T t(v);
    if (diagonal && !(t > T(0))) throw std::runtime_error("preconditioner: a diagonal entry rounds to zero");
    return t;
}

} // namespace detail

/// IC(0), computed in F. Throws std::runtime_error at a pivot that is not positive.
template <typename F = double>
ic0_factor factor_ic0(const assembly& A, bool scaled) {
    const std::size_t n = A.num_rows();
    ic0_factor L;
    L.exponents.assign(n, 0);
    if (scaled)
        for (std::size_t i = 0; i < n; ++i) {
            if (!(A.diagonal(i) > 0)) throw std::runtime_error("ic0: a diagonal entry is not positive");
            L.exponents[i] = -static_cast<int>(std::lround(std::log2(A.diagonal(i)) / 2));
        }
    std::vector<F> values, diagonal;
    for (std::size_t i = 0; i < n; ++i) {
        F pivot = detail::factor_entry<F>(std::ldexp(A.diagonal(i), 2 * L.exponents[i]), true), squares(0);
        const std::size_t first = L.columns.size();
        for (const auto& [j, a] : A.row(i)) {
            if (j >= i) break;
            // Rows i and j of L, both in order: the products of their common columns.
            F sum(0);
            for (std::size_t p = first, q = L.starts[j]; p < L.columns.size() && q < L.starts[j + 1];) {
                if (L.columns[p] < L.columns[q]) ++p;
                else if (L.columns[q] < L.columns[p]) ++q;
                else sum += values[p++] * values[q++];
            }
            const F v = (detail::factor_entry<F>(std::ldexp(a, L.exponents[i] + L.exponents[j]), false) - sum) / diagonal[j];
            L.columns.push_back(j);
            values.push_back(v);
            squares += v * v;
        }
        pivot -= squares;
        if (!(pivot > F(0))) throw std::runtime_error("ic0: a pivot is not positive");
        using std::sqrt;
        diagonal.push_back(sqrt(pivot));
        L.starts.push_back(L.columns.size());
    }
    for (const F& v : values) L.values.push_back(static_cast<double>(v));
    for (const F& v : diagonal) L.diagonal.push_back(static_cast<double>(v));
    return L;
}

/// Rounds the stored values to T. Throws std::runtime_error when they do not fit.
template <typename T>
void round_factor(ic0_factor& L) {
    for (double& v : L.values) v = static_cast<double>(detail::factor_entry<T>(v, false));
    for (double& v : L.diagonal) v = static_cast<double>(detail::factor_entry<T>(v, true));
}

/// z = S (L L^T)^-1 S r in T. S r is scaled by a power of two to a largest entry
/// in [1, 2) and the result scaled back, so with a scaled factor T needs
/// precision but not range. An unscaled factor is applied as it is, on purpose:
/// what a matrix far from 1 then does to T, overflow included, is T's to show.
template <typename T>
class ic0_solver final : public opaque_precond {
public:
    /// Throws std::runtime_error when the factor does not fit T.
    explicit ic0_solver(const ic0_factor& L)
        : starts_(L.starts), columns_(L.columns), exponents_(L.exponents), by_column_(L.diagonal.size() + 1, 0), x_(L.diagonal.size()) {
        const std::size_t n = L.diagonal.size();
        for (const double v : L.values) values_.push_back(detail::factor_entry<T>(v, false));
        for (const double v : L.diagonal) diagonal_.push_back(detail::factor_entry<T>(v, true));
        // L^T by rows: row j lists the rows i > j of L that have a column j.
        for (const std::size_t j : columns_) ++by_column_[j + 1];
        for (std::size_t j = 0; j < n; ++j) by_column_[j + 1] += by_column_[j];
        rows_.resize(columns_.size());
        transposed_.resize(columns_.size());
        auto next = by_column_;
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t k = starts_[i]; k < starts_[i + 1]; ++k) {
                const std::size_t at = next[columns_[k]]++;
                rows_[at] = i;
                transposed_[at] = values_[k];
            }
    }

    void solve(const std::vector<double>& r, std::vector<double>& z) const override {
        const std::size_t n = x_.size();
        // From the exponents, since scaling an entry first can take it out of double's range.
        int e = std::numeric_limits<int>::min();
        for (std::size_t i = 0; i < n; ++i)
            if (r[i] != 0 && std::isfinite(r[i])) e = std::max(e, std::ilogb(r[i]) + exponents_[i]);
        if (e == std::numeric_limits<int>::min()) e = 0;
        for (std::size_t i = 0; i < n; ++i) {
            T sum(0);
            for (std::size_t k = starts_[i]; k < starts_[i + 1]; ++k) sum += values_[k] * x_[columns_[k]];
            x_[i] = (T(std::ldexp(r[i], exponents_[i] - e)) - sum) / diagonal_[i];
        }
        for (std::size_t i = n; i-- > 0;) {
            T sum(0);
            for (std::size_t k = by_column_[i]; k < by_column_[i + 1]; ++k) sum += transposed_[k] * x_[rows_[k]];
            x_[i] = (x_[i] - sum) / diagonal_[i];
        }
        for (std::size_t i = 0; i < n; ++i) z[i] = std::ldexp(static_cast<double>(x_[i]), exponents_[i] + e);
    }

private:
    std::vector<std::size_t> starts_, columns_;
    std::vector<int> exponents_;
    std::vector<std::size_t> by_column_, rows_;
    std::vector<T> values_, diagonal_, transposed_;
    mutable std::vector<T> x_;
};

} // namespace sw::mp_iterative::benchmark
