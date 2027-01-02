# How long will an emulated run take?

Universal computes in software. Here a posit addition or multiplication takes 40 to 75 ns, about
20 million operations per second, against billions in hardware. Exact accumulation runs at 2 to 5
million products per second. A solve that takes a second in double can take an hour, so estimate
first.

## The estimate

$$
\text{time} \approx \text{iterations} \times \sum_{\text{op}} \text{count per iteration} \times \text{time per op}
$$

**Count per iteration.** With $n$ unknowns, $z$ stored entries and no preconditioner, one iteration costs:

| solver | products with $A$ | dots | vector additions | multiplications | divisions |
|---|---|---|---|---|---|
| CG | 1 | 2 | $4n$ | $4n$ | |
| MINRES | 1 | 2 | $5n$ | $5n$ | $3n$ |
| BiCG | 2 | 2 | $6n$ | $6n$ | |
| CGS | 2 | 2 | $8n$ | $7n$ | |
| BiCGSTAB | 2 | 4 | $8n$ | $8n$ | |
| QMR | 2 | 2 | $11n$ | $11n$ | $4n$ |
| TFQMR | 2 | 2 | $12n$ | $12n$ | |
| GMRES(m) | $1+1/m$ | $(m+1)/2$ | $((m+1)/2+2+4/m)n$ | $((m+1)/2+2+3/m)n$ | $(1+1/m)n$ |
| BiCGSTAB(ell) | $2\ell$ | $4\ell+\ell(\ell-1)/2$ | $vn$ | $vn$ | |
| IDR(s) | 1 | $s+1/(s+1)$ | $\frac{2s^2+5s+7}{s+1}n$ | $\frac{2s^2+6s+7}{s+1}n$ | $\frac{n}{s+1}$ |

with $v=\ell(\ell+1)+\ell(\ell-1)/2+5\ell+1$. A product with $A$ is $z$ multiply-adds and a dot is $n$.
Vector counts include the norms. An IC(0) or ILU(0) apply adds $z+n$ additions, $z-n$ multiplications
and $2n$ or $n$ divisions; Jacobi adds $n$ multiplications.

These are not estimates. A counting number type runs through MTL5's own solvers, and
`test_cost_model` fails when the formulas and the solvers disagree by more than 3%.

**With a quire** the products and dots move to the accumulator. The vector updates do not, and neither
do the norms: MTL5's solvers always compute those in the working type.

**Time per operation**, in nanoseconds, on one performance core of an i7-12700K with gcc 15 at `-O3`:

| type | add | multiply | divide | quire product | quire round-out |
|---|---|---|---|---|---|
| `double` | 0.15 | 0.10 | 0.40 | 581 | 51 |
| `float` | 0.17 | 0.05 | 0.15 | 240 | 23 |
| `cfloat<40,8>` | 42 | 19 | 138 | 319 | 98 |
| `cfloat<48,11>` | 30 | 64 | 154 | 475 | 190 |
| `posit<24,2>` | 58 | 43 | 70 | 199 | 80 |
| `posit<32,2>` | 60 | 40 | 84 | 273 | 94 |
| `posit<40,2>` | 58 | 40 | 98 | 361 | 128 |
| `posit<48,2>` | 58 | 42 | 122 | 443 | 148 |
| `posit<56,2>` | 71 | 49 | 172 | 511 | 173 |
| `posit<64,2>` | 56 | 52 | 200 | 544 | 186 |
| `bposit<24,6,5>` | 28 | 14 | 52 | 202 | 45 |
| `bposit<32,6,5>` | 37 | 11 | 42 | 281 | 49 |
| `bposit<40,6,5>` | 37 | 17 | 61 | 357 | 51 |
| `bposit<48,6,5>` | 43 | 16 | 80 | 427 | 67 |
| `bposit<56,6,5>` | 49 | 17 | 135 | 502 | 87 |
| `bposit<64,6,5>` | 46 | 19 | 148 | 545 | 70 |
| `takum<24>` | 33 | 18 | 19 | 55 | 80 |
| `takum<32>` | 27 | 9.7 | 262 | 67 | 76 |
| `takum<40>` | 24 | 12 | 257 | 80 | 80 |
| `takum<48>` | 26 | 12 | 257 | 92 | 88 |
| `takum<56>` | 24 | 12 | 262 | 104 | 95 |
| `takum<64>` | 24 | 13 | 250 | 119 | 76 |
| `lns<24,15>` | 95 | 1.7 | 1.6 | n/a | n/a |
| `lns<32,23>` | 115 | 1.6 | 1.4 | n/a | n/a |
| `lns<40,31>` | 146 | 10 | 2.7 | n/a | n/a |
| `lns<48,36>` | 176 | 11 | 2.9 | n/a | n/a |
| `takum_log<32>` | 63 | 11 | 9.6 | n/a | n/a |
| `takum_log<40>` | 63 | 11 | 9.8 | n/a | n/a |
| `takum_log<48>` | 75 | 10 | 17 | n/a | n/a |

The quire product in the `double` and `float` rows is Universal's software quire, not hardware.
The quire columns of the takums were measured later, with a version of Universal whose quires are faster. Compare them with `posit<48,2>` in that version: 107 ns for a product and 147 ns for a
round-out. "n/a": most products of logarithmic types are irrational, and the binary fixed point of a quire cannot hold those exactly.

## How good is it?

Eight problem and type pairs of the first ten types were timed on pinned cores, the rest unpinned:

- naive accumulation: the prediction is 13 to 22% **below** the measured time;
- with a quire: from 18% below to 19% above, except `cfloat<40,8>`, which ran 1.7 times faster
  than predicted;
- for the newer types, without a quire, on the reservoir and Stokes: `bposit<48,6,5>` 29 to 31% below, `takum<48>` 6 to 18%
  below, `takum_log<48>` 5 to 11% below, `lns` from 4% below to 16% above;
- on the [heat sink](heat-sink-2d.md) at three sizes up to 36,864 unknowns, without a quire: posits 7 to 18% below, `cfloat<48,11>`
  20 to 31% below, `takum<48>` 28 to 32% below; with one, from 15% below to 15% above.

So add 25% to a naive estimate, 45% to 50% for a `bposit`, a `takum` or `cfloat<48,11>`, as the tables on the application pages do for posits. The iteration count is
the larger uncertainty: take it from a double run, then allow for the type. `posit<48,2>` needed at
most 1.4 times double's count, `posit<40,2>` up to 1.9 times where it converged.

The model does not describe native `float` and `double`, whose speed is set by memory and SIMD. It
is also serial. MTL5 threads products with $A$, dots and norms, but not vector updates.

## A rule of thumb

For a 3D problem with a 7-point stencil and IC(0), a CG iteration is about 40 operations per unknown,
or 2.5 µs per unknown in a posit. A $64^3$ grid therefore takes 0.6 s per iteration, and a 680-iteration
reservoir solve about 8 minutes. With a quire it takes about 20.

## Estimate your own

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DMPITERATIVE_BUILD_BENCHMARKS=ON
cmake --build build -j --target calibrate_arithmetic estimate_runtime
./build/benchmarks/krylov/calibrate_arithmetic > rates.csv     # on an idle machine
./build/benchmarks/krylov/estimate_runtime rates.csv reservoir_3d 4
```

The heat sink application does both in one step, with `--study cost`. The last argument above scales the grid. The tool solves the problem in double for the iteration count
and prints the predicted time for every type. In your own code, call `krylov_iteration_cost` and
`predict_seconds` from `sw/mp_iterative/benchmark/cost_model.hpp`.
