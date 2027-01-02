# Changelog

All notable changes to mp-iterative are documented in this file.
Format follows [Conventional Commits](https://www.conventionalcommits.org/).

## [Unreleased]

### Added

#### 2D heat sink application (epic #54)
- `applications/krylov/heat_sink_2d`: the prototype grown into an application, with materials, heat, geometry,
  solver, number type and accumulators on the command line, a per-iteration trace, and studies of the
  order of accuracy, material contrast, solvers and accumulators.
- Its fifth study, `--study cost`, sets the run time the cost model predicts next to the measured one, for grids up to
  192². At that size `posit<48,2>` and `takum<48>` still reach 1e-8 and `cfloat<48,11>` does not.
- Its sixth study, `--study precond`: IC(0) with the factor stored in one precision and applied in another
  (`benchmark/stored_ic0.hpp`). Storing takes 8 bits, applying 24 to 32.
- `scripts/animate_iterates.py`: every iterate in double and in float side by side, with the error field, as a video. `--iterates` writes
  the fields.
- `scripts/plot_convergence.py`: graphs of error and residual against iteration, for the heat sink's solvers and, for all ten
  applications, in five number types.
- `benchmark/convergence_history.hpp` and `application_convergence`: the data behind them. `solve_application` takes an observer.
- `benchmark/calibration.hpp`: the speed of a number type, measured where it is needed.
- `observing_iteration.hpp`: an observer that sees the iterates of MTL5's solvers without re-solving.
- `split_accumulator.hpp`: separate accumulators for the matrix product and the dot products (#32).
- `benchmark/spd_solvers.hpp`: CG, steepest descent, SOR and Jacobi behind one interface.

#### 2D double glazing application (epic #55)
- `applications/krylov/double_glazing_2d`: eight solvers for a nonsymmetric system, with diffusion, wind, number type, accumulators and
  the precision of ILU(0) on the command line, a trace, and nine studies.
- Its `--study precond`: GMRES takes ILU(0) in 8 bits, IDR(4) in 12, BiCG and QMR need 40 to 48. Drawn by `scripts/plot_double_glazing.py`.
- Its `--study grids`, on 24² to 384² cells: with IDR(4) ILU(0) needs about two bits more for each halving of the cells, while the whole
  solve in 40 bits stays within 13% of double's iterations up to 192².
- `flexible_gmres.hpp`: a prototype of flexible GMRES, and GMRES with the preconditioner on the right to compare it with. `--solver fgmres` and
  `gmres_right`, also in the cost model. `--study flexible` shows that it undoes most of the harm of applying ILU(0) in 6 to 12 bits, but not
  that of rounded factors on fine grids. `--precond-apply double` separates the two:
  that way all eight solvers converge with factors in 8 and even 6 bits.
- Its iterates as a video, GMRES with ILU(0) in double and in `posit<8,2>` side by side. `--iterates` writes the fields. The samples of a trace
  are solved in parallel.
- `benchmark/output_files.hpp`: the trace and iterates files, shared with the heat sink.
- `benchmark/nonsymmetric_solvers.hpp`: the eight solvers with the accumulator of A x and the preconditioner's type chosen at run time.
- `benchmark/command_line.hpp` and `benchmark/accumulator_choice.hpp`: shared by the applications. `accumulating_operator` has a transpose.

#### 3D reservoir application (epic #56)
- `applications/krylov/reservoir_3d`: Darcy flow with five wells, with the rock's contrast, shale and wells, the number type, accumulators
  and the precision of IC(0) on the command line, a trace, and eight studies. It reports the rate of each well.
- It shows a converged solve that is wrong: with the shale closed and the wells ending above it, CG with IC(0) stops at 1e-8 with the pressure
  below the shale 95% off. Drawn by `scripts/plot_reservoir.py`.
- `benchmark/spe10.hpp`: `--spe10` solves on layers of SPE10 model 2, from the file `scripts/fetch_spe10.sh` fetches.
- IC(0) can be computed in few bits too (`factor_ic0<F>`): that takes 12 to 16, storing 8, applying 24.
- `benchmark/spd_application.hpp`: what the heat sink and the reservoir share, and `--scaled`, a solve scaled to a diagonal near 1. It does not
  help posits here.
- `darcy_flow` assembles any box of rock; `reservoir_3d(m)` is unchanged. `reference_solution` accepts a nearly singular system solved
  to the rounding of its residual, and computes that residual in double-double, so it is as good where `long double` is `double`.
- Its iterates as a video, with the shale closed, in double and in `posit<32,2>` side by side: a block cut open at the injector, with the error and
  the residual. `scripts/animate_iterates.py` draws 3D applications too.

#### 3D elasticity application (epic #57)
- `applications/krylov/elasticity_3d`: a porous beam with its length, pores and Poisson's ratio, the preconditioner, the number type,
  accumulators and the types that store and apply the preconditioner on the command line, a trace, and eleven studies. It reports how far the tip goes down.
- It shows that a quire lowers the residual up to 11 times and the error of `posit<32,2>` not at all: the rounded matrix sets that. Drawn by
  `scripts/plot_elasticity.py`.
- `elasticity` assembles any box of elements, held and loaded at its nodes; `elasticity_3d(m)` is unchanged.
- Block-Jacobi (3 x 3) and SSOR for all applications, with their cost in the model. `make_rounded` builds and applies any preconditioner in few bits.
- `refine_with`: double refinement around an inner solver of your choice.
- Every iterate of CG on a slender beam as a video, in `double` and in `float`, which ends 18% too low (`scripts/animate_iterates.py`).

#### 3D pressure projection application (epic #58)
- `applications/krylov/pressure_projection_3d`: the pressure of a closed box, with a sphere in the flow, a leak, the preconditioner and its type, the number type and the accumulators
  on the command line, a trace, and nine studies. Drawn by `scripts/plot_pressure.py`.
- It shows that 16 bits are enough for all of CG and multigrid, if each step projects several times and computes the divergence in double: 1e-9 over 100 time steps.
- `mean_free` in `spd_options` takes the free constants out of CG on a singular system. With it a right-hand side that leaks can be solved for, and too many iterations do no harm.
  The docs said that a quire stops that drift. It does not, and they are corrected.
- `benchmark/cell_multigrid.hpp`: a multigrid preconditioner for cell-centered grids with solid cells, whose matrices are exact in 8 bits, and the cost of its V-cycle.
- `benchmark/smoke_plume.hpp`: a small smoke simulation in double around a projection of your choice.
- The linear takum has its quire in all studies, and the pages of all ten applications its results. They said that Universal had none.
- `closed_box` assembles the pressure equation of any connected region of cells; `pressure_projection_3d(m)` is unchanged.

#### Documentation site
- Type names in tables stay on one line.

#### Krylov applications (epics #54 to #63)
- Prototypes of ten applications in `benchmark/application_problems.hpp` and
  `application_solver.hpp`: heat sink, recirculating flow, reservoir, elasticity, pressure
  projection, Stokes, Helmholtz, semiconductor, quantum orbital and tomography.
- `benchmark/cost_model.hpp`: operations per iteration of MTL5's ten Krylov solvers, tested against
  a counting scalar, and the run time they predict for an emulated type.
- `benchmarks/krylov/`: `application_probe`, `mixed_precision_probe`, `calibrate_arithmetic`,
  `estimate_runtime` and `application_snapshots`; `scripts/plot_krylov_applications.py` draws the
  iterates in 3D.
- `bposit`, `takum`, `lns` and `takum_log` beside `posit` and `cfloat` in the precision and mixed-precision sweeps.
- `docs/applications/`: a page per application, a comparison of the number formats, the hardware
  opportunities, and the cost model.

#### Composition scaffold and category structure
- Repo organized by iterative-method category, in order: `stationary/`
  (Jacobi, Gauss-Seidel, SOR), `krylov/` (CG, BiCGSTAB, GMRES, ...),
  `multigrid/` — mirrored across `applications/`, `tests/`, and `benchmarks/` (#1).
- **`include/mtl/math/quire_accumulator.hpp`** — the posit + quire
  `accumulator_traits` specialization, migrated out of MTL5 (which must stay
  Universal-free) into this composition layer. The `MTL5_HAS_UNIVERSAL` opt-in
  guard was dropped: here the coupling is unconditional. A quire is a fixed-size
  super-accumulator for *any* fixed-size arithmetic (integer, fixpnt, posit, lns,
  cfloat); posit is the first instance wired up.
- **`include/sw/mp_iterative/accumulator_strategies.hpp`** — shared naive / FMA /
  quire capability gating (`quire_of`, `has_quire`, `has_fused_multiply_add`).

#### Stationary methods with accumulator strategies (epic #7)
- **Jacobi** (#8), **Gauss-Seidel** (#10), **SOR** (#11): each exercises MTL5's
  accumulator-aware smoother (mtl5 #265/#266/#267) through the naive / FMA /
  quire strategies, with a `tests/stationary/test_<m>_quire.cpp` asserting
  `quire <= naive` for posits and a `applications/stationary/<m>_precision`
  residual table across number types × strategies.
- Method-specific studies: GS-vs-Jacobi convergence rate (in-place sweep
  dampens per-sweep error — 19 vs 30 sweeps to 1e-8, #10); SOR ω-vs-precision
  sweep showing the empirical optimum drifts down as precision drops, and
  over-relaxation *hurts* at posit⟨16,2⟩ (#11).

#### Benchmarking harness (epic #7, issues #6/#25/#27)
- **`benchmarks/`** measurement category, gated by `MPITERATIVE_BUILD_BENCHMARKS`
  (OFF by default; drivers are for measurement, not CI). Shared header-only
  harness under `include/sw/mp_iterative/benchmark/`: model `problems`,
  high-accuracy `reference_solve` (double CG), error/rate `metrics`, `csv`
  writer, `matrix_source` (SuiteSparse), and a `runner` driving each smoother
  across a value-type × accumulator-strategy grid (#24).
- **1D / 2D / 3D Poisson** problem families (#26) and a **SuiteSparse Matrix
  Market loader** (#27, reusing MTL5's `mm_read`; `scripts/fetch_matrices.sh`).
- CI coverage via `tests/benchmark/` unit tests (metrics + loader against a
  committed SPD fixture) even with the drivers OFF.
- Characterization report `docs/benchmarks-stationary.md`.

#### Krylov methods (epic #13)
- Quire-accumulation tests: **CG** (#1), **BiCGSTAB** (#2), **GMRES** (#9),
  **IDR(s)** (#12, assertion tightened to `quire <= naive` in #39), **QMR**
  (#31) — 5 of 10 solvers; MTL5's accumulator wiring now covers all ten.
- **`applications/krylov/cg_precision`** — CG across number types × accumulator
  strategy (#29), the Krylov analogue of `jacobi_precision`.

### Removed
- **`include/mtl/math/quire_accumulator.hpp`**. Universal now defines the
  quire's `accumulator_*` functions next to `quire`
  (stillwater-sc/universal#1699), and MTL5's `accumulator_traits` finds them by
  argument-dependent lookup (stillwater-sc/mtl5#581). So `quire<T>` is an MTL5
  accumulator without a bridge header, and the copy kept in sync across the
  mp-* repos is gone (stillwater-sc/mtl5#582). `value<double>` of a quire now
  rounds to nearest even, where the bridge truncated to 53 bits.

### Fixed
- Quire `value()` routes through `quire_resolve`, plus a fixpnt accumulator, with
  the mtl-math mirrors kept in sync (#34).

### Key result
As the operator's `nnz/row` grows, the quire super-accumulator separates from
naive/FMA (FMA ties naive throughout — only quire accumulates the whole row sum
exactly): inert on the 2-term tridiagonal row sum, but −44% to −48% on the 3D
7-point residual floor for posits, and −40% to −42% on the real well-conditioned
SuiteSparse `gr_30_30` Laplacian. Ill-conditioned high-`nnz/row` stiffness
matrices are convergence-limited, masking the effect until a preconditioner is
added. The number system is the dominant lever on sparse problems (posit⟨32,2⟩
edges out IEEE `float` at matched width on GS/SOR).
