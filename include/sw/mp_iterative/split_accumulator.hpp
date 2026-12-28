#pragma once
// mp-iterative -- one accumulator for the matrix product, another for the dots.
//
// MTL5's Krylov solvers have a single Accumulator parameter. For an operator
// that is not a Matrix it governs only the dot products, and the operator does
// its own accumulation. accumulating_operator uses that to separate the two:
//
//   accumulating_operator<T, MatvecAcc> op(A);
//   mtl::itl::cg<DotAcc>(op, x, b, M, iter);
//
// reaches all four combinations of the CG dynamics study (issue #32).

#include <utility>

#include <mtl/mat/compressed2D.hpp>
#include <mtl/operation/mult.hpp>
#include <mtl/vec/dense_vector.hpp>

namespace sw::mp_iterative {

/// A, applied with row sums in Accumulator (void: in T). Refers to A, which
/// must outlive it.
template <typename T, typename Accumulator>
class accumulating_operator {
public:
    explicit accumulating_operator(const mtl::mat::compressed2D<T>& A) : A_(A) {}
    explicit accumulating_operator(const mtl::mat::compressed2D<T>&&) = delete;

    mtl::vec::dense_vector<T> operator*(const mtl::vec::dense_vector<T>& x) const {
        mtl::vec::dense_vector<T> y(A_.num_rows());
        mtl::mult<Accumulator>(A_, x, y);
        return y;
    }

private:
    const mtl::mat::compressed2D<T>& A_;
};

} // namespace sw::mp_iterative
