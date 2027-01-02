# Hardware opportunities

What custom arithmetic would pay for itself in a Krylov solver? This page collects what the
[ten applications](overview.md) suggest, and separates what was measured from what still has to be.

## Four places for precision

A preconditioned Krylov method uses numbers in four roles, and they need not share a format:

| role | share of the work | what it needs | lowest that worked |
|---|---|---|---|
| preconditioner | up to half the products | a rough answer | `posit<12,2>` (3 of 3 problems); stored apart, `posit<8,1>` (the heat sink) |
| inner solve in a refinement loop | nearly everything | contraction by 100 per outer step | `posit<20,2>` (5 of 10), `posit<24,2>` (9 of 10); `posit<16,2>` with multigrid or looser inner solves (the pressure projection) |
| matrix and vectors of the outer solver | the rest | the tolerance the user wants | `posit<48,2>` (10 of 10 at 1e-8) |
| accumulation of dots and rows | none of its own | no error growth with length | exact, where rows are long |

The preconditioner's role splits once more. On the [heat sink](heat-sink-2d.md#how-few-bits-does-the-preconditioner-need), an IC(0) factor
*stored* in 8 bits costs no iterations, if the matrix is first scaled by powers of two and the triangular solves run in `float`; in `posit<24,2>` they cost up to 7% more. *Applied* in 16 bits it
costs a quarter more, and in 8 bits most of its gain. So the first thing to narrow is the memory, not the arithmetic. The
[reservoir](reservoir-3d.md#how-few-bits-does-the-preconditioner-need) agrees: 8 bits to store, 24 to apply, and 12 to 16 to *compute* the
factor, below which its pivots break down. On the [beam](elasticity-3d.md#how-few-bits-does-the-preconditioner-need) 8 bits to store are enough
without any scaling, and applying takes 32, even for a diagonal. ILU(0) on the [recirculating flow](double-glazing-2d.md) takes factors in 8 and even 6 bits in
all eight solvers when they are applied in double. Multigrid on the
[pressure projection](pressure-projection-3d.md#how-few-bits-does-the-preconditioner-need) takes 12 bits, and not 8, though its matrices are exact in 8. The semiconductor is still to do.

## Data moved

Most of the time and energy of a sparse solver goes into moving data. Width saves only if it does not cost
iterations, so the number to look at is iterations × bits, relative to double:

| problem | `posit<40,2>` | `cfloat<48,11>` | `posit<48,2>` | `posit<56,2>` |
|---|---|---|---|---|
| [2D heat sink conduction](heat-sink-2d.md) | not reached | 0.75 | 0.75 | 0.88 |
| [2D convection-diffusion (double glazing)](double-glazing-2d.md) | 0.62 | 0.75 | 0.75 | 0.88 |
| [3D reservoir (Darcy) flow](reservoir-3d.md) | 0.63 | 0.76 | 0.76 | 0.88 |
| [3D linear elasticity](elasticity-3d.md) | not reached | not reached | 0.76 | 0.88 |
| [3D incompressible-flow pressure projection](pressure-projection-3d.md) | 0.62 | 0.75 | 0.75 | 0.88 |
| [3D Stokes flow](stokes-3d.md) | 0.63 | 0.75 | 0.75 | 0.88 |
| [3D Helmholtz wave scattering](helmholtz-3d.md) | 1.18 | 1.27 | 1.03 | 1.01 |
| [3D semiconductor drift-diffusion](semiconductor-3d.md) | not reached | 0.75 | 0.75 | 0.88 |
| [3D quantum orbital by shift and invert](quantum-orbital-3d.md) | not reached | not reached | 0.75 | 0.88 |
| [3D tomographic reconstruction](tomography-3d.md) | 0.76 | 0.86 | 0.87 | 0.93 |

Below 1 is a saving in value traffic to a residual of 1e-8. Column indices are extra: with 32-bit
indices beside 64-bit values, going to 48-bit values saves 17% of matrix traffic rather than 25%.
Helmholtz is the warning. There precision buys iterations, and a 48-bit posit saves nothing; the takums
saved 5 to 8%. [Number formats](number-formats.md) has the b-posits, takums and logarithmic formats.

## Is a 48-bit posit unit cheaper than a 64-bit float unit?

Probably, but nothing in this repository proves it. A first-order argument: a multiplier's area
grows roughly with the square of the significand.

| format | significand bits, at most | multiplier array, relative |
|---|---|---|
| double | 53 | 1.00 |
| `posit<56,2>` | 52 | 0.96 |
| `posit<48,2>`, `takum<48>` | 44 | 0.69 |
| `bposit<48,6,5>` | 41 | 0.60 |
| `cfloat<48,11>` | 37 | 0.49 |
| `posit<40,2>` | 36 | 0.46 |
| `cfloat<40,8>` | 32 | 0.36 |
| `posit<24,2>`, `takum<24>` | 20 | 0.14 |
| `bposit<24,6,5>` | 17 | 0.10 |
| `posit<20,2>` | 16 | 0.09 |
| `posit<12,2>` | 8 | 0.02 |

A logarithmic format has no multiplier array at all, and pays in its adder instead.

This leaves out the posit's variable-length decoder and encoder, the adder, and rounding. B-posits and takums
bound the length of what has to be decoded, which is their hardware argument. Those costs count
against posits, and only synthesis can settle the total. Note also that at equal width the
IEEE-style unit is the smaller one. The posit's advantage is accuracy per bit *moved*: on eight of
the ten problems `posit<48,2>` reached a residual 20 to 120 times below `cfloat<48,11>`.

## Units worth a study

1. **A 12- to 16-bit triangular-solve engine** for IC(0) and ILU(0): the
   [reservoir](reservoir-3d.md), [recirculating flow](double-glazing-2d.md) and
   [semiconductor](semiconductor-3d.md). Compare with IEEE half, which did as well as `posit<16,2>`
   on two and better on the reservoir, and with the logarithmic `takum_log<16>`, the best 16-bit format there.
   It has to be paired with the right solver: on the recirculating flow GMRES takes ILU(0) in 8 bits and IDR(4) in 12,
   while BiCG and QMR [need 40 to 48](double-glazing-2d.md#how-few-bits-the-preconditioner-needs-depends-on-the-solver).
   And with the size of the problem: with IDR(4) each halving of the cells
   [takes about two bits more](double-glazing-2d.md#on-a-finer-grid-the-preconditioner-needs-more-bits-the-rest-of-the-solve-does-not).
   Flexible GMRES [undoes most of the harm of rounded triangular solves](double-glazing-2d.md#flexible-gmres-forgives-a-rounded-solve-but-not-rounded-factors)
   for a second basis that is as narrow as the engine: with 12 bits and a long restart it needs double's
   iterations, or up to 15% more. And with the triangular solves in double
   [all eight nonsymmetric solvers take 8-bit factors](double-glazing-2d.md#every-solver-takes-8-bit-factors-if-it-applies-them-in-double).
2. **A 20- to 24-bit posit Krylov core** inside a 64-bit residual loop. `posit<24,2>` served nine of
   ten problems at a third of double's width, for 0.99 to 3.6 times the iterations.
3. **An exact dot-product unit for 81-term rows**, for [elasticity](elasticity-3d.md). By itself it lowers the residual about ten times and
   [the error at most three](elasticity-3d.md#exact-sums-help-the-residual-far-more-than-the-answer), since the matrix is rounded. Inside a double refinement it
   saves 30% of the iterations of `posit<32,2>` with Jacobi. Its emulated
   cost says nothing about its hardware cost: a quire is a wide fixed-point adder.
4. **A 48-bit posit vector unit** as a drop-in for double at engineering tolerances.
5. **A 16-bit matrix-free stencil engine** for the
   [pressure projection](pressure-projection-3d.md#on-finer-grids-ask-less-of-each-solve), the smallest of all and the one run most often. CG and multigrid run on it wholly, and only the divergence
   and one division for each mean it removes are in double. In `posit<16,2>` that takes up to half as many iterations again as double, at up to 110,592 unknowns. `cfloat<16,5>` needs an exact accumulator from 32,768 on.

## Still to be measured

- Synthesis: area, delay and energy of posit and IEEE-style units at 12, 20, 24, 40 and 48 bits.
- Logarithmic add units at 12 to 20 bits, by table and by polynomial.
- `es` other than 2. A larger exponent field trades precision for range, which the reservoir and
  the semiconductor may prefer.
- Scaling. Choosing the unit of density, which scales the right-hand side and the solution, gained four
  digits on the semiconductor. Scaling the matrix to a diagonal near 1 was tried only inside
  the heat sink's IC(0), where 8-bit storage needs it. For the system CG itself works on, it was not tried on any problem.
- Size. Nearly all of this is at a few thousand unknowns; the heat sink goes to 36,864.
