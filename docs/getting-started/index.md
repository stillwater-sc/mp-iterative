# Getting started

mp-iterative is header-only C++20. It composes two header-only sister
libraries:

- [MTL5](https://github.com/stillwater-sc/mtl5) for linear algebra;
- [Universal](https://github.com/stillwater-sc/universal) for parameterized
  number systems (`cfloat`, `posit`, ...).

MTL5 deliberately has no dependency on Universal: it is the general
linear-algebra layer. mp-iterative is the integration layer where MTL5's
algorithms meet Universal's number types.

## Build

```bash
git clone https://github.com/stillwater-sc/mp-iterative.git
cd mp-iterative
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

CMake looks for an installed Universal and an installed MTL5 of at least 5.27
through `find_package`. When it does not find one, it fetches it from `main`
with FetchContent.

| option | default | builds |
|---|---|---|
| `MPITERATIVE_BUILD_APPLICATIONS` | ON | the demonstration programs under `applications/` |
| `MPITERATIVE_BUILD_TESTS` | ON | the tests under `tests/` |
| `MPITERATIVE_BUILD_BENCHMARKS` | OFF | the measurement drivers under `benchmarks/` |

## Use local MTL5 and Universal checkouts

The `FETCHCONTENT_SOURCE_DIR_*` variables apply only on the FetchContent path,
so an installed MTL5 or Universal found by `find_package` would take
precedence. The two `DISABLE` flags make CMake use the checkouts:

```bash
cmake -B build \
  -DCMAKE_DISABLE_FIND_PACKAGE_MTL5=ON -DCMAKE_DISABLE_FIND_PACKAGE_universal=ON \
  -DFETCHCONTENT_SOURCE_DIR_MTL5=../mtl5 \
  -DFETCHCONTENT_SOURCE_DIR_UNIVERSAL=../universal
```

## Run the demos

```bash
# Jacobi precision demo (optional args: problem size, iterations)
./build/applications/stationary/jacobi_precision/jacobi_precision
```

`gauss_seidel_precision` and `sor_precision` sit next to it under
`applications/stationary/`, and `cg_precision` under `applications/krylov/`.

## Run the benchmarks

The measurement benchmarks are OFF by default. Enable them and run a sweep:

```bash
cmake -B build -DMPITERATIVE_BUILD_BENCHMARKS=ON && cmake --build build -j
./build/benchmarks/stationary/benchmark_sor 3d 12     # 1d|2d|3d, grid m; CSV on stdout
```

Or run on a real SPD matrix from the SuiteSparse collection. The matrices are
fetched into `data/` and are not committed:

```bash
scripts/fetch_matrices.sh
./build/benchmarks/stationary/benchmark_gauss_seidel --matrix data/gr_30_30/gr_30_30.mtx
```

The [stationary methods study](../benchmarks-stationary.md) describes what the
drivers measure and reports the results.

## Layout

```
applications/
  stationary/{jacobi,gauss_seidel,sor}_precision/  # residual per number type x strategy
  krylov/cg_precision/             # CG convergence per number type x strategy
benchmarks/                        # measurement drivers (MPITERATIVE_BUILD_BENCHMARKS=ON)
  stationary/                      #   benchmark_{jacobi,gauss_seidel,sor}: CSV sweeps
include/sw/mp_iterative/           # shared composition-layer headers
  accumulator_strategies.hpp       #   naive/fma/quire capability gating
  benchmark/                       #   harness: problems, matrix_source, reference, metrics, runner
scripts/fetch_matrices.sh          # fetch SPD SuiteSparse matrices into data/ (not committed)
tests/
  stationary/                      # Jacobi/GS/SOR: quire + strategy tests
  krylov/                          # CG/BiCGSTAB/GMRES with quire accumulation
  benchmark/                       # harness unit tests (+ data/ Matrix Market fixture)
  multigrid/                       # (no tests yet)
docs/                              # this site's content
docs-site/                         # the Astro/Starlight site that publishes it
```
