#pragma once
// mp-iterative benchmarking -- multigrid for a pressure on a grid of cells.
//
// Each coarse cell stands for the 2 x 2 x 2 fine cells it covers, or for those of
// them that are fluid. Values go down as sums and come up as copies. Two coarse
// cells couple by half the couplings of the fine cells they join, which is what
// the same equation gives on a grid twice as coarse. So with couplings of 1 every
// matrix holds small multiples of powers of two, exact in very few bits; only the
// vectors, the diagonal's inverse and the coarsest inverse round.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <mtl/itl/mg/multigrid.hpp>

#include <sw/mp_iterative/benchmark/spd_application.hpp>

namespace sw::mp_iterative::benchmark {

/// The matrices from fine to coarse, and for each fine cell its coarse one.
struct cell_hierarchy {
    std::vector<assembly> matrices;
    std::vector<std::vector<std::size_t>> parent;   ///< one fewer than matrices
    std::vector<std::vector<double>> coarsest;      ///< inverse of the last, the constant excepted
};

/// Coarsens until at most `enough` cells are left.
inline cell_hierarchy coarsen(const projection& box, std::size_t enough = 32) {
    cell_hierarchy h;
    h.matrices.push_back(box.problem.A);
    auto cells = box.cell;
    while (cells.size() > std::max<std::size_t>(enough, 1) || h.matrices.size() < 2) {
        std::map<std::array<std::size_t, 3>, std::size_t> numbered;
        std::vector<std::array<std::size_t, 3>> next;
        std::vector<std::size_t> parent;
        for (const auto& c : cells) {
            const std::array<std::size_t, 3> up{c[0] / 2, c[1] / 2, c[2] / 2};
            const auto [at, added] = numbered.try_emplace(up, next.size());
            if (added) next.push_back(up);
            parent.push_back(at->second);
        }
        assembly coarse(next.size(), next.size());
        const auto& fine = h.matrices.back();
        for (std::size_t i = 0; i < cells.size(); ++i)
            for (const auto& [j, v] : fine.row(i))
                if (parent[i] != parent[j]) {   // the rest cancels: every row sums to zero
                    coarse.add(parent[i], parent[j], v / 2);
                    coarse.add(parent[i], parent[i], -v / 2);
                }
        h.matrices.push_back(std::move(coarse));
        h.parent.push_back(std::move(parent));
        cells = std::move(next);
    }
    // (A + 1 1^T / n)^-1 - 1 1^T / n, by Gauss-Jordan on a positive definite matrix.
    const std::size_t n = cells.size();
    const double each = 1.0 / static_cast<double>(n);
    std::vector<std::vector<double>> a(n, std::vector<double>(2 * n, 0.0));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) a[i][j] = each;
        for (const auto& [j, v] : h.matrices.back().row(i)) a[i][j] += v;
        a[i][n + i] = 1;
    }
    for (std::size_t k = 0; k < n; ++k) {
        if (!(a[k][k] > 0)) throw std::runtime_error("multigrid: the coarsest matrix has another free constant");
        const double pivot = a[k][k];
        for (double& v : a[k]) v /= pivot;
        for (std::size_t i = 0; i < n; ++i)
            if (const double f = a[i][k]; i != k && f != 0)
                for (std::size_t j = k; j < 2 * n; ++j) a[i][j] -= f * a[k][j];
    }
    h.coarsest.assign(n, std::vector<double>(n));
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) h.coarsest[i][j] = (a[i][n + j] + a[j][n + i]) / 2 - each;
    return h;
}

/// Operations of one V-cycle with one sweep before and one after.
inline op_counts v_cycle_cost(const cell_hierarchy& h) {
    op_counts c;
    for (std::size_t l = 0; l + 1 < h.matrices.size(); ++l) {
        const double n = static_cast<double>(h.matrices[l].num_rows()), nnz = static_cast<double>(h.matrices[l].nnz());
        c.add += 3 * nnz + 8 * n;
        c.mul += 3 * nnz + 4 * n;
    }
    const double last = static_cast<double>(h.coarsest.size());
    c.add += last * last;
    c.mul += last * last;
    return c;
}

/// One V-cycle of MTL5's multigrid in T, with a sweep of damped Jacobi before and
/// one after, which keeps it symmetric. Vectors are scaled as by rounded_precond.
template <typename T>
class cell_multigrid final : public opaque_precond {
    using matrix = mtl::mat::compressed2D<T>;
    using vector = mtl::vec::dense_vector<T>;

    struct damped_jacobi {
        const matrix* A;
        std::vector<T> inverse;
        void operator()(vector& x, const vector& b) const {
            const vector Ax = *A * x;
            for (std::size_t i = 0; i < inverse.size(); ++i) x(i) += inverse[i] * (b(i) - Ax(i));
        }
    };
    struct dense {
        std::vector<std::vector<T>> inverse;
        void operator()(vector& x, const vector& b) const {
            for (std::size_t i = 0; i < inverse.size(); ++i) {
                T sum(0);
                for (std::size_t j = 0; j < inverse.size(); ++j) sum += inverse[i][j] * b(j);
                x(i) = sum;
            }
        }
    };

public:
    explicit cell_multigrid(const cell_hierarchy& h, double damping = 0.8) : in_(h.matrices.front().num_rows()), out_(in_.size()) {
        std::vector<matrix> levels, down, up;
        for (const auto& A : h.matrices) {
            for (std::size_t i = 0; i < A.num_rows(); ++i)
                for (const auto& [j, v] : A.row(i)) detail::factor_entry<T>(v, i == j);
            levels.push_back(A.template matrix<T>());
        }
        for (std::size_t l = 0; l < h.parent.size(); ++l) {
            assembly P(h.matrices[l].num_rows(), h.matrices[l + 1].num_rows()), R(P.num_cols(), P.num_rows());
            for (std::size_t i = 0; i < h.parent[l].size(); ++i) {
                P.add(i, h.parent[l][i], 1);
                R.add(h.parent[l][i], i, 1);
            }
            up.push_back(P.template matrix<T>());
            down.push_back(R.template matrix<T>());
        }
        dense last;
        for (const auto& row : h.coarsest) {
            last.inverse.emplace_back();
            for (const double v : row) last.inverse.back().push_back(detail::factor_entry<T>(v, false));
        }
        std::size_t level = 0;
        const auto smoother = [&](const matrix& A) {
            damped_jacobi s{&A, {}};
            const auto& exact = h.matrices[level++];
            for (std::size_t i = 0; i < exact.num_rows(); ++i) s.inverse.push_back(detail::factor_entry<T>(damping / exact.diagonal(i), true));
            return s;
        };
        cycle_ = std::make_unique<mtl::itl::mg::multigrid<T>>(levels, down, up, smoother, last, 1, 1);
    }
    void solve(const std::vector<double>& r, std::vector<double>& z) const override {
        int e = std::numeric_limits<int>::min();
        for (const double v : r)
            if (v != 0 && std::isfinite(v)) e = std::max(e, std::ilogb(v));
        if (e == std::numeric_limits<int>::min()) e = 0;
        for (std::size_t i = 0; i < r.size(); ++i) in_(i) = T(std::ldexp(r[i], -e));
        cycle_->solve(out_, in_);
        for (std::size_t i = 0; i < z.size(); ++i) z[i] = std::ldexp(static_cast<double>(out_(i)), e);
    }

private:
    std::unique_ptr<mtl::itl::mg::multigrid<T>> cycle_;
    mutable vector in_, out_;
};

/// The same, for the type called `name`.
inline std::shared_ptr<const opaque_precond> make_multigrid(const cell_hierarchy& h, const std::string& name = "double") {
    return with_ic0_type(name, [&]<typename T>() -> std::shared_ptr<const opaque_precond> { return std::make_shared<cell_multigrid<T>>(h); });
}

} // namespace sw::mp_iterative::benchmark
