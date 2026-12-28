#pragma once
// mp-iterative -- look at every iterate of an MTL5 solver.
//
// MTL5's Krylov solvers take any iteration object and ask it, once per
// iteration, whether the residual norm is small enough. observing_iteration
// answers as basic_iteration does and passes the question on to an observer,
// which can then read x:
//
//   observing_iteration iter(basic_iteration<T>(b, 500, rtol),
//                            [&](int k, T residual_norm) { ... x ... });
//   mtl::itl::cg(A, x, b, M, iter);
//
// This shows the iterates of the solvers that update x in every iteration: cg,
// minres, bicg, cgs, bicgstab, qmr. gmres, bicgstab_ell and idr_s do not hold
// the current iterate in x between their cycles. Where ||b|| is near the ends
// of T's range the solver works on a scaled system, and x is scaled meanwhile.

#include <utility>

#include <mtl/itl/iteration/basic_iteration.hpp>

namespace sw::mp_iterative {

template <typename Real, typename Observer>
class observing_iteration : public mtl::itl::basic_iteration<Real> {
    using base = mtl::itl::basic_iteration<Real>;
public:
    observing_iteration(const base& control, Observer observe) : base(control), observe_(std::move(observe)) {}

    /// Called with k = 0 for the initial guess, then once for each iteration.
    /// The solvers' second look at the final residual is not passed on.
    bool finished(Real r) {
        if (this->iterations() != last_) {
            last_ = this->iterations();
            observe_(last_, r);
        }
        return base::finished(r);
    }
    template <mtl::Vector V>
    bool finished(const V& r) { return finished(Real(mtl::two_norm(r))); }

    observing_iteration& operator++() { base::operator++(); return *this; }

private:
    Observer observe_;
    int last_ = -1;
};

} // namespace sw::mp_iterative
