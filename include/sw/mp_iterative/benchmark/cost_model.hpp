#pragma once
// mp-iterative benchmarking -- compute complexity of the MTL5 Krylov solvers,
// and the run time it predicts for an emulated number type.
//
// Universal's types run in software at roughly 1 to 100 million operations per
// second, so a 3D solve that takes a second in double can take an hour in a
// posit. This header answers "how long" before the run:
//
//   op_counts per iteration = krylov_iteration_cost(method, param, shape, ...)
//   seconds                 = iterations * predict_seconds(counts, rates)
//
// The counts are closed forms in n, nnz(A) and the preconditioner, read off the
// solver loops and tested against an instrumented scalar
// (tests/benchmark/test_cost_model.cpp). The rates are measured on the machine
// at hand by benchmarks/krylov/calibrate_arithmetic.
//
// The model holds where arithmetic dominates, which is the emulated case. A
// native float or double runs as fast as memory and SIMD allow, and one rate
// per operation does not describe it. It is serial: MTL5 threads the products
// with A, the dots and the norms, but not the vector updates.

#include <cstddef>
#include <stdexcept>
#include <string>

#include <sw/mp_iterative/benchmark/counting_scalar.hpp>

namespace sw::mp_iterative::benchmark {

/// gmres has its preconditioner on the left. gmres_right and fgmres are those of flexible_gmres.hpp.
enum class krylov_method { cg, minres, gmres, gmres_right, fgmres, bicg, cgs, bicgstab, bicgstab_ell, idr_s, qmr, tfqmr };

inline bool is_gmres(krylov_method m) {
    return m == krylov_method::gmres || m == krylov_method::gmres_right || m == krylov_method::fgmres;
}

inline const char* krylov_name(krylov_method m) {
    switch (m) {
        case krylov_method::cg:           return "cg";
        case krylov_method::minres:       return "minres";
        case krylov_method::gmres:        return "gmres";
        case krylov_method::gmres_right:  return "gmres_right";
        case krylov_method::fgmres:       return "fgmres";
        case krylov_method::bicg:         return "bicg";
        case krylov_method::cgs:          return "cgs";
        case krylov_method::bicgstab:     return "bicgstab";
        case krylov_method::bicgstab_ell: return "bicgstab_ell";
        case krylov_method::idr_s:        return "idr_s";
        case krylov_method::qmr:          return "qmr";
        case krylov_method::tfqmr:        return "tfqmr";
    }
    return "unknown";
}

/// What one iteration does, in kernels: products with A (or A^T),
/// preconditioner applies, dot products, and the vector updates and norms,
/// which round in the value type whatever the accumulator.
struct krylov_kernels {
    double matvecs;      ///< products with A or A^T
    double pc_applies;   ///< M^-1 (or M^-T) applies
    double dots;         ///< inner products through the Accumulator
    double vec_add;      ///< updates and norms: additions per unknown
    double vec_mul;      ///< updates and norms: multiplications per unknown
    double vec_div;      ///< updates and norms: divisions per unknown
};

/// Kernels per iteration, as MTL5's iteration object counts iterations. `param`
/// is the restart length of GMRES, ell of BiCGSTAB(ell), s of IDR(s), and
/// unused elsewhere. GMRES and IDR(s) are averages over a cycle. An iteration
/// of BiCGSTAB(ell) is a whole cycle of 2 ell products with A.
inline krylov_kernels kernels_per_iteration(krylov_method m, int param = 0) {
    const double p = param;
    const bool needs_param = is_gmres(m) || m == krylov_method::bicgstab_ell || m == krylov_method::idr_s;
    if (needs_param && param < 1)
        throw std::invalid_argument(std::string(krylov_name(m)) + ": param must be at least 1");
    switch (m) {
        //                                       A        M        dots  add          mul          div
        case krylov_method::cg:       return {1,       1,       2,   4,           4,           0};
        case krylov_method::minres:   return {1,       1,       2,   5,           5,           3};
        case krylov_method::bicg:     return {2,       2,       2,   6,           6,           0};
        case krylov_method::cgs:      return {2,       2,       2,   8,           7,           0};
        case krylov_method::bicgstab: return {2,       2,       4,   8,           8,           0};
        case krylov_method::qmr:      return {2,       2,       2,   11,          11,          4};
        case krylov_method::tfqmr:    return {2,       2,       2,   12,          12,          0};
        case krylov_method::gmres:
            return {1 + 1 / p, 1 + 1 / p, (p + 1) / 2,
                    (p + 1) / 2 + 2 + 4 / p, (p + 1) / 2 + 2 + 3 / p, 1 + 1 / p};
        case krylov_method::gmres_right:
            return {1 + 1 / p, 1 + 1 / p, (p + 1) / 2,
                    (p + 1) / 2 + 2 + 3 / p, (p + 1) / 2 + 2 + 1 / p, 1 + 1 / p};
        case krylov_method::fgmres:
            return {1 + 1 / p, 1,         (p + 1) / 2,
                    (p + 1) / 2 + 2 + 3 / p, (p + 1) / 2 + 2 + 1 / p, 1 + 1 / p};
        case krylov_method::bicgstab_ell: {
            const double v = p * (p + 1) + p * (p - 1) / 2 + 5 * p + 1;
            return {2 * p, 2 * p, 4 * p + p * (p - 1) / 2, v, v, 0};
        }
        case krylov_method::idr_s:
            return {1, 1, p + 1 / (p + 1),
                    (2 * p * p + 5 * p + 7) / (p + 1), (2 * p * p + 6 * p + 7) / (p + 1), 1 / (p + 1)};
    }
    return {};
}

/// The size of the system: what the closed forms are functions of.
struct problem_shape {
    double n = 0;        ///< unknowns
    double nnz = 0;      ///< products summed in one application of A
    double row_sums = 0; ///< sums rounded in one application of A; 0 stands for n
    double updates = 0;  ///< multiply-adds of one application outside those sums
};

/// block_jacobi: 3 x 3 blocks, the unknowns of a node. ssor: two Gauss-Seidel sweeps, there and back.
enum class precond { none, jacobi, ic0, ilu0, block_jacobi, ssor };

inline const char* precond_name(precond p) {
    switch (p) {
        case precond::none:   return "none";
        case precond::jacobi: return "jacobi";
        case precond::ic0:    return "ic0";
        case precond::ilu0:   return "ilu0";
        case precond::block_jacobi: return "block";
        case precond::ssor:   return "ssor";
    }
    return "unknown";
}

/// Operations of one preconditioner apply. IC(0) and ILU(0) keep A's pattern,
/// so both substitutions together pass once over the off-diagonal entries.
inline op_counts precond_cost(precond p, const problem_shape& s) {
    op_counts c;
    switch (p) {
        case precond::none:   break;
        case precond::jacobi: c.mul = s.n; break;
        case precond::ic0:    c.add = s.nnz + s.n; c.mul = s.nnz - s.n; c.div = 2 * s.n; break;
        case precond::ilu0:   c.add = s.nnz + s.n; c.mul = s.nnz - s.n; c.div = s.n; break;
        case precond::block_jacobi: c.add = 4 * s.n; c.mul = 2 * s.n; c.div = s.n; break;
        case precond::ssor:   c.add = 2 * s.nnz + 4 * s.n; c.mul = 2 * s.nnz + 4 * s.n; break;
    }
    return c;
}

/// Operations of one iteration. With `matvec_accumulator` the row sums of the
/// products with A go through a super-accumulator and are rounded once each,
/// with `dot_accumulator` the dot products.
inline op_counts krylov_iteration_cost(krylov_method m, int param, const problem_shape& s,
                                       precond pc, bool matvec_accumulator, bool dot_accumulator) {
    const krylov_kernels k = kernels_per_iteration(m, param);
    op_counts c;
    const auto sums = [&c](bool accumulator, double products, double results) {
        if (accumulator) {
            c.acc_mac += products;
            c.acc_round += results;
        } else {
            c.add += products;
            c.mul += products;
        }
    };
    sums(matvec_accumulator, k.matvecs * s.nnz, k.matvecs * (s.row_sums > 0 ? s.row_sums : s.n));
    sums(dot_accumulator, k.dots * s.n, k.dots);
    c.add += k.vec_add * s.n + k.matvecs * s.updates;
    c.mul += k.vec_mul * s.n + k.matvecs * s.updates;
    c.div += k.vec_div * s.n;
    return c + k.pc_applies * precond_cost(pc, s);
}

/// The same with both kinds of sum in the accumulator, or neither.
inline op_counts krylov_iteration_cost(krylov_method m, int param, const problem_shape& s,
                                       precond pc, bool accumulator) {
    return krylov_iteration_cost(m, param, s, pc, accumulator, accumulator);
}

/// Taking the mean out of n numbers: a dot with ones and a subtraction from each.
/// The one division is in double, and not counted.
inline op_counts mean_removal_cost(double n, bool accumulator) {
    op_counts c;
    (accumulator ? c.acc_mac : c.mul) = n;
    c.add = accumulator ? n : 2 * n;
    c.acc_round = accumulator ? 1 : 0;
    return c;
}

/// Nanoseconds per operation of one number type on one machine.
struct arithmetic_rates {
    double add = 0, mul = 0, div = 0, sqrt = 0, acc_mac = 0, acc_round = 0;
};

inline double predict_seconds(const op_counts& c, const arithmetic_rates& r) {
    return 1e-9 * (c.add * r.add + c.mul * r.mul + c.div * r.div + c.sqrt * r.sqrt
                   + c.acc_mac * r.acc_mac + c.acc_round * r.acc_round);
}

/// Bytes one iteration moves from memory for values: the matrix, the
/// preconditioner and the vectors, at `bits` per value, with no cache reuse
/// between kernels. Column indices are extra and do not depend on the type.
/// This is the figure a custom memory system sees. The preconditioner's values
/// can have a width of their own, `pc_bits`.
inline double value_bytes_per_iteration(krylov_method m, int param, const problem_shape& s,
                                        precond pc, double bits, double pc_bits) {
    const krylov_kernels k = kernels_per_iteration(m, param);
    const double pc_vals = pc == precond::none ? 0 : pc == precond::jacobi ? s.n : pc == precond::block_jacobi ? 3 * s.n
                         : pc == precond::ssor ? 2 * s.nnz : s.nnz;
    // A product reads one entry of a vector and writes one per row, an update touches three.
    const double sums = s.row_sums > 0 ? s.row_sums : s.n;
    const double values = k.matvecs * (s.nnz + 2 * sums + 3 * s.updates) + k.pc_applies * 2 * s.n
                        + 2 * k.dots * s.n + 3 * k.vec_mul * s.n;
    return (values * bits + k.pc_applies * pc_vals * pc_bits) / 8;
}

inline double value_bytes_per_iteration(krylov_method m, int param, const problem_shape& s, precond pc, double bits) {
    return value_bytes_per_iteration(m, param, s, pc, bits, bits);
}

} // namespace sw::mp_iterative::benchmark
