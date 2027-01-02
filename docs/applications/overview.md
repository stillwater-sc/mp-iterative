# Ten applications that need Krylov methods

These pages take ten problems from engineering and science, solve each with MTL5's Krylov
methods, and ask one question: *how much precision does each part of the solve really need?*
Two are in 2D, to learn on. Eight are in 3D, where sparse direct solvers run out of memory
and Krylov methods are not a choice but the way it is done.

All ten run today as small prototypes, and every number here comes from them. The full
applications are tracked in the epics linked from each page.

## The ten

| application | matrix | solver | what goes wrong numerically |
|---|---|---|---|
| [2D heat sink](heat-sink-2d.md) | SPD | CG | material contrast |
| [2D recirculating flow](double-glazing-2d.md) | nonsymmetric | eight solvers compared | nonnormality, near-breakdowns |
| [3D reservoir](reservoir-3d.md) | SPD, ten decades | CG + IC(0) | a converged residual can hide a region that is 95% wrong |
| [3D elasticity](elasticity-3d.md) | SPD, 81 per row | CG | cancellation in long sums, slender beams |
| [3D pressure projection](pressure-projection-3d.md) | singular | CG + multigrid | drift along the null space |
| [3D Stokes flow](stokes-3d.md) | symmetric indefinite | MINRES | saddle point |
| [3D Helmholtz](helmholtz-3d.md) | indefinite, nonnormal | IDR(s), BiCGSTAB(ell) | precision changes the iteration count |
| [3D semiconductor](semiconductor-3d.md) | nonsymmetric | BiCGSTAB + ILU(0) | twelve decades in one vector |
| [3D quantum orbital](quantum-orbital-3d.md) | nearly singular | MINRES | ill-conditioned on purpose |
| [3D tomography](tomography-3d.md) | normal equations | CGLS | squared condition number |

![Hydrogen's 2p orbital appears between iterations 4 and 14](../img/applications/quantum_orbital_3d.png)

## Krylov methods in five minutes

To solve $Ax=b$ when $A$ is too big to factor, use the one thing that is cheap: multiplying
by $A$. After $k$ products you can form any combination of $b, Ab, \dots, A^{k-1}b$, the
*Krylov space*. The methods differ in which combination they pick and in what they must store:

| method | for | picks | price |
|---|---|---|---|
| CG | symmetric positive definite | smallest energy error | 2 dots, 1 product |
| MINRES | symmetric | smallest residual | 2 dots, 1 product, more vectors |
| GMRES(m) | anything | smallest residual | about m/2 dots, m vectors, restarts |
| BiCG, QMR | nonsymmetric | two coupled sequences | needs $A^T$ |
| CGS, TFQMR | nonsymmetric | BiCG squared | no $A^T$, erratic residual |
| BiCGSTAB, BiCGSTAB(ell) | nonsymmetric | BiCG with smoothing | 4 dots or more, 2 products or more |
| IDR(s) | nonsymmetric | shrinking residual spaces | s+1 products per cycle |

In exact arithmetic CG, MINRES and GMRES without restarts finish in at most $n$ steps; restarted
GMRES can stagnate, and the short-recurrence nonsymmetric methods can break down. In real
arithmetic rounding does two separate things, and it pays to keep them apart:

- **It delays convergence.** Directions lose orthogonality and work is repeated.
- **It sets a floor.** The attainable residual is about $u\,\|A\|\,\|x\|/\|b\|$, with $u$ the unit
  roundoff. No number of iterations goes below it.

Every page has a graph of error and residual against iteration that shows which of the two is at work. On seven of the ten only the floor
is: all types converge equally fast and stop at different heights. On [Helmholtz](helmholtz-3d.md#convergence) and
[tomography](tomography-3d.md#convergence) low precision also delays. And the [pressure projection](pressure-projection-3d.md#convergence)
shows a third effect: go on for too long and the answer gets worse again.

## What we found

1. **48-bit posits reach a residual of 1e-8 on all ten problems, as double does.** On nine
   they take at most 17% more iterations; on Helmholtz, 37% more. The IEEE-style float of the
   same width, `cfloat<48,11>`, misses the tolerance on two. The error in the solution is
   within about twice double's on nine; on elasticity it is 3e-10 against 1e-11.
2. **They do not beat double's attainable accuracy.** On eight problems the lowest residual of
   `posit<48,2>` is 550 to 1600 times higher than double's, as nine fewer significand bits
   predict. On the semiconductor in raw units it is far worse. `posit<56,2>` comes within
   about 2 to 6 times of double on eight, and `posit<64,2>` beats it on nine.
3. **40 bits are not always enough.** `posit<40,2>` fails on elasticity and the quantum orbital,
   and in raw units on the semiconductor. On the heat sink it needs a quire to come close (1.25e-8).
4. **An exact accumulator helps where rows are long.** It lowers the
   residual floor about ten times on elasticity, though [the error at most three times](elasticity-3d.md#exact-sums-help-the-residual-far-more-than-the-answer). It does [not stop the drift](pressure-projection-3d.md#too-many-iterations) in the pressure projection. On
   Helmholtz it makes no consistent difference.
5. **Preconditioners can be very short.** Twelve-bit posits cost 11 to 62% more iterations, 16-bit
   posits and floats at most 41%, 16-bit bounded posits and takums up to 47%.
6. **Takums and bounded posits reach 1e-8 on all ten at 48 bits too.** They give up a factor of 2 to 8 in the
   floor against `posit<48,2>`, and in return lose far less when the units are badly chosen. Logarithmic formats match
   IEEE-style floats of their width; their place is a short preconditioner.
   See [number formats](number-formats.md).
7. **Posits need sensible units.** Moving the semiconductor from raw densities to units of the doping
   gains `posit<32,2>` four digits.

8. **16 bits can do all the iterating.** On the [pressure projection](pressure-projection-3d.md#a-hundred-time-steps-in-few-bits) CG and multigrid run wholly in
   `posit<16,2>`, with only the residual and the last step of each mean in double, and leave less than 1e-9 of the divergence in each of 100 time steps.

These are small systems, each run at one size. Larger ones are worse conditioned, and the
epics exist to find out where these statements stop being true.

[Number formats](number-formats.md) compares the families,
[hardware opportunities](hardware.md) turns this into units worth building, and
[the cost model](cost-model.md) says how long an emulated run will take.
