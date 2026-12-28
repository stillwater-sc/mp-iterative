# Session: ten Krylov applications, a cost model, and the number-format comparison

**Date**: 2026-12-27
**Participants**: Theodore Omtzigt (Ravenwater), Claude Code

## Objective

Ten full application examples for MTL5's Krylov solvers that show where precision matters, an epic
for each, 3D figures of the iterates, and a way to predict how long an emulated run takes.

## Work completed

- **Epics #54 to #63**, one per application, each with architecture, numerical issues, test cases,
  measurements and hardware opportunities. They track the full applications and are open.
- **PR #64**: working prototypes of all ten, the cost model with its test, the measurement drivers in
  `benchmarks/krylov/`, and the pages in `docs/applications/`.
- **Number formats**: `bposit`, `takum`, `lns` and `takum_log` joined `posit` and `cfloat` during the
  review, with a page that compares them.

## Findings

- At 48 bits `posit`, `takum`, `takum_log` and `bposit` reach a residual of 1e-8 on all ten problems.
  `cfloat<48,11>` and `lns<48,36>` miss elasticity and the quantum orbital.
- `posit<48,2>` did not go as low as double on any problem. The expectation that 40 or 48 bits beat
  double holds for reaching a tolerance, not for attainable accuracy.
- Takums and b-posits lose far less than posits on data in bad units: `posit<40,2>` fails on the
  semiconductor in raw densities, the others pass.
- `lns` gains nothing as a working type. It is worth a study at 12 to 20 bits inside IC(0) and ILU(0).
- That any of these units is cheaper in silicon remains an argument. Nothing was synthesized.

## Decisions

- `lns` and the takums run without a quire: Universal has none for takums, and most `lns` products are
  irrational. 56- and 64-bit `lns` are left out, as one addition takes microseconds in emulation.
- The elasticity matrix keeps unit-cube elements; the displacement is in units of the element size.
- The published run-time tables add 25% to the model, which ran 13 to 22% low for posits and floats.

## Open

- All measurements are at 1,700 to 5,500 unknowns.
- Missing in MTL5: an observer for the iterates, flexible GMRES, LSQR/LSMR, a null-space projection and
  3D grid transfer.
- Helmholtz resists low precision, and its iteration counts are erratic. The small saving seen with
  takums needs checking at larger sizes.
- `pr-watch.sh --limit-seen` misses the end of a CodeRabbit limit when the limit comment is edited
  away; the watch waited for a comment that no longer existed.
