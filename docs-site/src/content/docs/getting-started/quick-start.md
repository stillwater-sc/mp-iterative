---
title: Quick Start
description: Run the precision demos and benchmarks, and solve a system with a posit and its quire
---

This guide walks through the core workflow: run the precision demos, run a
benchmark sweep, and write a solve of your own with a Universal number type and
an accumulator strategy.

## Run the precision demos

The demos under `applications/` print the residual reached by each number type
under each accumulator strategy (naive, FMA, quire):

```bash
# Jacobi precision demo (optional args: problem size, iterations)
./build/applications/stationary/jacobi_precision/jacobi_precision
```

`gauss_seidel_precision` and `sor_precision` sit next to it under
`applications/stationary/`, and `cg_precision` under `applications/krylov/`.

## Run a benchmark sweep

The measurement benchmarks are off by default. Enable them and run a sweep:

```bash
cmake -B build -DMPITERATIVE_BUILD_BENCHMARKS=ON && cmake --build build -j
./build/benchmarks/stationary/benchmark_sor 3d 12     # 1d|2d|3d, grid m; CSV on stdout
```

Or run on a real SPD matrix from the SuiteSparse collection. The script fetches
the matrices into `data/`, which is not committed:

```bash
scripts/fetch_matrices.sh
./build/benchmarks/stationary/benchmark_gauss_seidel --matrix data/gr_30_30/gr_30_30.mtx
```

The [stationary methods characterization](/mp-iterative/stationary/characterization/)
describes what the drivers measure and reports the results.

## Solve with a posit and its quire

The number type and the accumulator are independent template parameters. This
runs MTL5's Jacobi smoother on a shifted 1D Poisson system in `posit<16,2>`,
accumulating each row sum exactly in the posit's quire:

```cpp
#include <cstddef>
#include <iostream>

#include <mtl/mat/dense2D.hpp>
#include <mtl/vec/dense_vector.hpp>

#include <sw/mp_ir/lu_iterative_refinement.hpp>
#include <universal/number/posit/posit.hpp>

int main() {
    constexpr std::size_t n = 8;

    // A, b and x live in the Residual precision (double).
    mtl::mat::dense2D<double> A(n, n);
    mtl::vec::dense_vector<double> b(n, 1.0), x;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
            A(i, j) = (i == j) ? double(n) : 1.0 / double(i + j + 2);

    sw::mp_ir::ir_options opt;
    opt.max_iter = 30;

    // Factor in posit<16,2>, refine with a double residual.
    using Working = sw::universal::posit<16, 2>;
    auto res = sw::mp_ir::lu_iterative_refine<Working>(A, b, x, opt);

    std::cout << "iterations: " << res.iters
              << "  relative residual: " << res.rel_residual << '\n';
    return 0;
}
```

Change `Real` to try another number type, or the smoother's accumulator to
compare strategies. `jacobi_precision` does exactly this across a table of
types, and evaluates the residual $\|Ax - b\|_\infty$ in `double`.
