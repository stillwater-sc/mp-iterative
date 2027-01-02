# Number formats: tapered, bounded and logarithmic

The application pages compare six families of formats. This page says what each one trades, what
the ten problems made of it, and when a logarithmic format is worth having.

## The families

| family | how it spends its bits | range | here |
|---|---|---|---|
| IEEE style, `cfloat<n,es>` | fixed exponent field, same precision everywhere | set by `es` | `cfloat<16,5>`, `<40,8>`, `<48,11>` |
| posit, `posit<n,2>` | exponent grows with magnitude: most digits near 1, few far away | grows with $n$ | 8 to 64 bits |
| bounded posit, `bposit<n,6,5>` | a posit whose regime stops at 6 bits, so digits never run out | $2^{\pm192}$ | 16 to 64 bits; `<8,4,2>` and `<12,6,2>` below |
| linear takum, `takum<n>` | tapered like a posit, with a short exponent code at every width | $2^{\pm255}$ | 12 to 64 bits |
| logarithmic, `lns<n,r>` | the base-2 logarithm in fixed point, $r$ fraction bits | $2^{\pm2^{n-r-2}}$ | `<8,3>` to `<48,36>` |
| logarithmic takum, `takum_log<n>` | the takum's taper on a logarithm | about $10^{\pm55}$ | 12 to 48 bits |

Each `lns` of 24 to 48 bits has the range of `float` or `double`, so it can be read against the
`cfloat` of its width. Universal has an exact accumulator, a quire, and a fused multiply-add for the first four families, the linear takum among them.
There can be no exact accumulator for the last two: apart from whole powers of two, the values of `lns` and `takum_log`
and most of their products are irrational, and no fixed-point accumulator holds those exactly.

## Does the format reach 1e-8?

Problems out of ten, plain accumulation:

| bits | `cfloat` | `posit` | `bposit` | `takum` | `takum_log` | `lns` |
|---|---|---|---|---|---|---|
| 40 | 7 | 6 | 7 | 7 | 7 | 7 |
| 48 | 8 | 10 | 10 | 10 | 10 | 8 |
| 56 | | 10 | 10 | 10 | | |

At 48 bits all four tapered formats do the job, and `lns<48,36>` misses the two problems that
`cfloat<48,11>` misses, elasticity and the quantum orbital.

At 40 bits the difference is **the semiconductor in raw units**, with densities near $10^{17}$.
`posit<40,2>` has too few digits out there and fails. Every other family passes.

## How low does it go?

Lowest residual at 48 bits, as a multiple of `posit<48,2>`, on the seven problems where the
arithmetic alone sets the floor:

| format | multiple of `posit<48,2>` |
|---|---|
| `takum_log<48>` | 1.5 to 2.1 |
| `takum<48>` | 1.6 to 3.0 |
| `bposit<48,6,5>` | 3.0 to 7.7 |
| `lns<48,36>` | 16 to 130 |
| `cfloat<48,11>` | 20 to 120 |

The other three behave differently. The semiconductor in raw units turns the order around: there
the takums and the b-posit go about 300 times *lower* than the posit. On the pressure
projection the floor is drift along the null space, and on Helmholtz the iteration itself is erratic.

**With a quire the linear takum gains where the posit does**, and once where it does not. `takum<40>` and `posit<40,2>` both lower their floor on elasticity, 6 and 9 times, and on the heat sink, 4 and 5 times.
On the heat sink `takum<48>` goes from 6.8e-10 to 9.4e-11, below the 4.2e-10 of `posit<48,2>`, which gains nothing. The error does not follow: 7.4e-11 for the takum and 2.6e-11 for the posit.
On Stokes, the reservoir and the quantum orbital a quire changes either floor by less than a factor of two in 40 and 48 bits.

So the posit is the most accurate when the numbers are near 1, and the takum gives up a factor of about
two to be safe when they are not. That makes **takum the better default for a problem nobody has
scaled**, and posit the better one after scaling.

At 64 bits `takum<64>` goes below double on all ten problems, `posit<64,2>` on nine and
`bposit<64,6,5>` on eight.

## Helmholtz

Precision changes the iteration count there. Relative to double, iterations × bits is 1.03 for
`posit<48,2>`, 0.95 for `takum<48>`, 0.92 for `takum_log<48>` and `takum<40>`. The three takums below 1
are the only formats under 56 bits that saved any traffic on this problem. One run of an erratic method is thin evidence,
so treat it as something to check at larger sizes.

## Low precision inside a double solve

Problems out of ten that converge with the whole Krylov solve in the type, inside a double refinement loop:

| bits | `posit` | `bposit` | `takum` | `takum_log` | `lns` |
|---|---|---|---|---|---|
| 16 | 0 | 0 | 0 | 0 | 1 |
| 20 | 5 | 4 | 4 | | 4 |
| 24 | 9 | 6 | 6 | 7 | 6 |

Refinement hands each inner solve a right-hand side of unit norm, which is where posits are at their best.

Iterations with only the incomplete factorization in the type:

| type | [recirculating flow](double-glazing-2d.md) | [reservoir](reservoir-3d.md) | [semiconductor](semiconductor-3d.md) |
|---|---|---|---|
| double | 150 | 134 | 18 |
| `posit<12,2>` | 186 | 217 | 20 |
| `bposit<12,6,2>` | 173 | 223 | 25 |
| `takum<12>` | 199 | fails | 24 |
| `takum_log<12>` | 188 | fails | 26 |
| `lns<12,6>` | 206 | 285 | 20 |
| `cfloat<16,5>` | 150 | 164 | 17 |
| `posit<16,2>` | 153 | 189 | 17 |
| `bposit<16,6,5>` | 185 | 197 | 19 |
| `takum<16>` | 150 | 193 | 21 |
| `takum_log<16>` | 152 | **158** | 18 |
| `lns<16,10>` | 151 | 298 | 16 |
| `lns<20,13>` | 147 | 149 | 17 |

"Fails" is a pivot rounded to zero or below. `takum_log<16>` is the best 16-bit format on the reservoir. `lns<16,10>`
spends its bits on precision and has only the range $2^{\pm16}$, too little for ten decades of
permeability.

## Is a logarithmic format ever useful?

Yes, in one place in these solvers: the short preconditioner.

A logarithmic number turns multiplication and division into an integer addition, and a square root into a
shift. Addition is the hard one: $\log_2(2^a+2^b)=a+\log_2(1+2^{b-a})$ needs that last function, from
a table or a polynomial. The table grows quickly with the number of fraction bits.

- **As the working type at 40 to 48 bits: no.** A Krylov iteration has about as many additions as
  multiplications, so what the multiplier saves the adder pays back. And there is nothing to gain in accuracy: `lns` and
  `cfloat` of equal width reach much the same floor.
- **In an IC(0) or ILU(0) at 12 to 20 bits: worth a study.** The function is small enough for a table, the
  triangular solves divide by every pivot, which costs a logarithmic unit nothing extra, and the iteration counts above
  match the other formats at 20 bits. `takum_log<16>` adds the range that a plain `lns<16,10>` lacks.
- **For products along a chain**, scaling by diagonals or computing weights, where nothing is added.

That a logarithmic unit is smaller at these widths is an argument, not a measurement. It needs
synthesis, as every hardware statement here does. Universal also has double-base logarithms
(`dbns`), not tried.

## Emulation speed

`takum` and `bposit` add and multiply about twice as fast as `posit` in Universal, and `lns` adds 2 to 3 times
slower. [The cost model](cost-model.md) has the numbers. This is a property of the software, and
says nothing about hardware.
