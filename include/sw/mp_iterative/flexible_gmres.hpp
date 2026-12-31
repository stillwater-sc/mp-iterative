#pragma once
// mp-iterative -- GMRES with the preconditioner on the right, and its flexible form.
//
// MTL5's gmres has M on the left: it minimizes ||M^-1 (b - A x)||, and between
// restarts knows only an estimate of the true residual. On the right the
// residual it minimizes is the true one, and the solution of a cycle is
//
//   gmres_right      x += M^-1 (V y)     what M does to the sum
//   flexible_gmres   x += Z y            the sum of what M did, Z(j) = M^-1 V(j)
//
// They are equal for a linear M. An M applied in few bits is not linear: rounding
// M^-1 (V y) gives something else than the Z(j) that y was computed for. Then only
// the flexible form gets the residual it minimized (Y. Saad, SIAM J. Sci. Comput.
// 14, 1993), and M may even be another one in each step. It stores a second basis,
// here in full. A Z(j) from an M in few bits would fit those bits and an exponent.
//
// A prototype for epic #55 (stillwater-sc/mp-iterative#55). Unlike MTL5's gmres it
// does not rescale a b of extreme size.
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#include <mtl/itl/krylov/apply_operator.hpp>
#include <mtl/mat/dense2D.hpp>
#include <mtl/operation/dot.hpp>
#include <mtl/operation/givens.hpp>
#include <mtl/operation/norms.hpp>
#include <mtl/vec/dense_vector.hpp>

namespace sw::mp_iterative {
namespace detail {

/// By its range, from both sides: posits order their NaR below every number.
template <typename Value>
bool is_finite(const Value& v) {
    return std::numeric_limits<Value>::lowest() <= v && v <= std::numeric_limits<Value>::max();
}

template <typename Value>
bool is_finite(const mtl::vec::dense_vector<Value>& v) {
    for (std::size_t i = 0; i < v.size(); ++i)
        if (!is_finite(v(i))) return false;
    return true;
}

template <bool Flexible, typename Accumulator, typename LinearOp, typename Value, typename PC, typename Iter>
int right_gmres(const LinearOp& A, mtl::vec::dense_vector<Value>& x, const mtl::vec::dense_vector<Value>& b, const PC& M,
                Iter& iter, int restart) {
    if (restart < 1) throw std::invalid_argument("gmres: restart must be at least 1");
    using vector = mtl::vec::dense_vector<Value>;
    const std::size_t n = x.size();
    const auto m = static_cast<std::size_t>(restart);
    std::vector<vector> V(m + 1, vector(n)), Z(Flexible ? m : 1, vector(n));
    mtl::mat::dense2D<Value> H(m + 1, m);
    vector g(m + 1), cs(m), sn(m), y(m), r(n), w(n);

    const auto true_residual = [&] {
        mtl::itl::apply_operator<Accumulator>(A, x, w);
        for (std::size_t i = 0; i < n; ++i) r(i) = b(i) - w(i);
        return mtl::two_norm(r);
    };
    auto beta = true_residual();
    if (iter.finished(beta)) return iter;
    for (;;) {
        for (std::size_t i = 0; i < n; ++i) V[0](i) = r(i) / beta;
        for (std::size_t i = 0; i <= m; ++i) g(i) = Value(0);
        g(0) = beta;

        std::size_t k = 0;
        bool stop = false;
        while (k < m && !stop) {
            for (std::size_t i = 0; i <= m; ++i) H(i, k) = Value(0);
            vector& z = Z[Flexible ? k : 0];
            M.solve(z, V[k]);
            if (!is_finite(z)) {   // here, since A may have an empty column that hides it
                iter.fail(6, "gmres: M^-1 v is not finite");
                return iter;
            }
            mtl::itl::apply_operator<Accumulator>(A, z, w);
            for (std::size_t j = 0; j <= k; ++j) {
                H(j, k) = mtl::dot<Accumulator, Value>(V[j], w);
                for (std::size_t i = 0; i < n; ++i) w(i) -= H(j, k) * V[j](i);
            }
            const auto norm = mtl::two_norm(w);
            H(k + 1, k) = norm;
            const bool invariant = norm == decltype(norm)(0);
            if (!invariant)
                for (std::size_t i = 0; i < n; ++i) V[k + 1](i) = w(i) / norm;
            for (std::size_t j = 0; j < k; ++j) mtl::apply_stored_rotation(H, cs, sn, j, k);
            mtl::apply_givens_rotation(H, g, cs, sn, k);
            ++iter;
            ++k;
            using std::abs;
            stop = iter.finished(abs(g(k))) || invariant;   // the estimate; the true residual decides below
        }

        // A NaN from A stays out of x.
        if (!is_finite(g(k))) {
            iter.fail(6, "gmres: the residual is not finite");
            return iter;
        }

        // R y = g. Only the last column of an invariant space can have a zero pivot: it is left out.
        std::size_t used = k;
        const bool singular = H(used - 1, used - 1) == Value(0);
        if (singular) --used;
        for (std::size_t i = used; i-- > 0;) {
            y(i) = g(i);
            for (std::size_t j = i + 1; j < used; ++j) y(i) -= H(i, j) * y(j);
            y(i) /= H(i, i);
        }
        const auto& basis = Flexible ? Z : V;
        for (std::size_t i = 0; i < n; ++i) w(i) = Value(0);
        for (std::size_t j = 0; j < used; ++j)
            for (std::size_t i = 0; i < n; ++i) w(i) += y(j) * basis[j](i);
        if constexpr (!Flexible) M.solve(Z[0], w);
        const vector& correction = Flexible ? w : Z[0];
        if (!is_finite(correction)) {
            iter.fail(6, "gmres: the correction of x is not finite");
            return iter;
        }
        for (std::size_t i = 0; i < n; ++i) x(i) += correction(i);
        beta = true_residual();
        if (iter.finished(beta)) return iter;
        if (singular) {
            iter.fail(2, "gmres breakdown: A M^-1 is singular on an invariant Krylov space");
            return iter;
        }
    }
}

} // namespace detail

/// Restarted GMRES with M on the right. A is anything with A * x, M has solve(z, r).
/// Returns iter's error code: 0 converged, by the true residual.
template <typename Accumulator = void, typename LinearOp, typename Value, typename PC, typename Iter>
int gmres_right(const LinearOp& A, mtl::vec::dense_vector<Value>& x, const mtl::vec::dense_vector<Value>& b, const PC& M,
                Iter& iter, int restart = 30) {
    return detail::right_gmres<false, Accumulator>(A, x, b, M, iter, restart);
}

/// The same for an M that is not linear, or not the same in each step. Stores `restart` more vectors.
template <typename Accumulator = void, typename LinearOp, typename Value, typename PC, typename Iter>
int flexible_gmres(const LinearOp& A, mtl::vec::dense_vector<Value>& x, const mtl::vec::dense_vector<Value>& b, const PC& M,
                   Iter& iter, int restart = 30) {
    return detail::right_gmres<true, Accumulator>(A, x, b, M, iter, restart);
}

} // namespace sw::mp_iterative
