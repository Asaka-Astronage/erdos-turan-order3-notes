# Order-3 Erdős–Turán Core Bounds and Research Notes

Research notes, proofs, and reproducible finite computations on finite-field $h=3$ sumset cores in $\mathbb{F}_p^3$, prime-power polynomial stage obstructions, and moment-relaxation limits for the order-3 Erdős–Turán conjecture.

## Lattice-cell variance estimate

A different rounding cell gives an asymptotic variance upper estimate below 157.148969 for $3p$ points without a plane cap. The rational certificate sums 15,625 frequencies. [Proof draft and replay](cell-rounding/README.md)

## Summary of Results

1. **Asymptotic $3p$-point triple-variance bracket tightened to $[109,\, 157.507875]$** (previously $[109, 159]$):
   - Rounding an affine cubic moment curve from the first prime $q > 3p$ yields an explicit asymptotic upper bound $162 - 27(11/20)^3 = 157.507875$ on every sufficiently large prime $p$, with constant pair and triple caps.
   - Under a constant plane cap, the bracket remains $[109, 159]$.
2. **Exact two-level $3p$-point 3-cover impossibility for all primes $p > 3$:**
   - Every exact two-level 3-sumset cover of $\mathbb{F}_p^3$ with $|A| = 3p$ is impossible for all primes $p > 3$ (Fourier support forces $p - 1 \mid 6$, and plane incidences exclude $p = 7$).
   - With $|A| \sim 3p$ and vanishing hole fraction, any two positive representation levels force a peak of size $\ge (1 - o(1))p^2$.
   - At $p = 71$ ($|A| = 213$), local search places $77{,}833 / 357{,}911$ targets on levels $12$ or $36$ with $2{,}588$ holes; a $244$-point cover achieves variance $211.851$ with pair/plane/triple caps $6/16/120$.
3. **Prime-power stage obstruction for deterministic integer lifts:**
   - Coherent polynomial rows modulo $\ell^e$ ($e \ge 2$) at retained graph density $\eta$ force a same-stage peak at least $\eta^2 \ell^{\lfloor e/2 \rfloor}$.
   - Prime-field histories escape this obstruction; boundedly many bounded-degree graphs per old prefix with a common bounded quadratic-coefficient dictionary admit a constant mixed cap, while full closure under integer re-encoding remains open.
4. **Moment-relaxation ceiling at $24$ and Erdős #158 equivalence:**
   - A complex circular Gaussian kernel model with normalized ratios $1, 2, 6$ and level probabilities $(2/3, 1/3)$ on $(6, 24)$ realizes mean $M = 12$ and variance $72 = 6M$ exactly, certifying that the tested sixth-moment scalar/kernel relaxation cannot push past ordered representation cap $24$ at $h = 3$.
   - For ordered pair caps $C \le 3$, $\delta_{\mathrm{low}}(C) = 0$; positivity of $\delta_{\mathrm{low}}(4)$ or $\delta_{\mathrm{low}}(5)$ is equivalent to the existence of an infinite $B_2[2]$ sequence with $\liminf A(x)/\sqrt{x} > 0$ (a counterexample to Erdős Problem #158).

## Contents

- [TLDR.md](TLDR.md) — Concise executive summary.
- [REPORT.md](REPORT.md) — Full proofs, prime-by-prime tables, prior-art audit, and reproduction commands.
- [verify.py](verify.py) & [verification.log](verification.log) — Independent verifier checking all bundled witnesses (`rounded_witnesses.jsonl`, `field_witnesses.jsonl`, `cover_witnesses.jsonl`, `grown_witnesses.jsonl`, `pair_repair.json`, `weighted_repair.json`, `stage_results.json`, `incidence.csv`).
- Search & table generators: `rounded_curve.py`, `field_search.py`, `cover_search.py`, `grow_cover.py`, `stage_search.py`, `pair_repair.py`, `weighted_repair.py`, `incidence.py`, `two_exchange.cpp`, `weighted_cover.cpp`, and bundled seed input [inputs/w7_scaling.jsonl](inputs/w7_scaling.jsonl).

## Reproduction

Requires Python 3, NumPy, SciPy (and a C++17 compiler to re-run `pair_repair.py` / `weighted_repair.py`):

```sh
python3 -B verify.py
```

See [REPORT.md](REPORT.md) §6 for full witness regeneration commands.

## Status & Attribution

- **Verification status:** All numerical witnesses and finite claims are deterministically verified by `verify.py` (see [verification.log](verification.log)). The analytic proofs in [REPORT.md](REPORT.md) are research notes that have not yet undergone Lean formalization, independent adversarial audit, or human expert peer review.
- **License:** MIT ([LICENSE](LICENSE)).
